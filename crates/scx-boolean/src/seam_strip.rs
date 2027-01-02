// Written for solidcorex. Apache-2.0.
//! The strip between a section and a seam beside it (#19680: the pin's
//! `coincident_strip::seam_strip_contacts` and `seam_strip_ends`, with
//! `normal_cone::seam_strip_width`, `point_strip_width`, `sweep_intersection_reach`,
//! `reach_of` and `least_crossing_sine`).
//!
//! A face whose loop uses an edge twice closes on itself along that seam. Where the other
//! operand's surface crosses the face at a small angle close beside the seam, the section of
//! the two faces runs a little way off the seam, and the seam lies within coincidence of the
//! other surface (stage 2's span of it, a [`Lying`] piece on the other face). Between the
//! section and the seam is a strip of the face. Where the two surfaces are proved to cross
//! along the section at no less than `theta`, a point of the face within the band of the
//! other surface lies within `band / sin theta` of the section (the width), and the gap
//! between the surfaces grows across the section: the strip between the section and the seam,
//! its far side within the band, lies within the band of both surfaces. No body of the
//! resolution holds such a strip apart from the seam, so the seam stands for the section
//! (docs/booleans.md of the pin, "Seams and poles"; without it the strip is a sliver face
//! the imprint cannot trace, or a fin the build reads as non-manifold).
//!
//! The decision is made once, on the stage-4 answer, from proofs, never retried:
//!
//! 1. the seam's piece is a [`Lying`] piece on the other face: stage 2 proved it within
//!    coincidence of that face's surface (the pin's `tube_within_band` of the seam piece);
//! 2. the width ([`width`]): the angle between the two surfaces is read over balls about the
//!    section's pieces widened by a radius `rho`, from each surface's normals over the uv box
//!    holding its points in the ball ([`Surface::normal_angle_over`] over
//!    [`general::ball_cover`]); the width `band / sin theta` is proved once it is within `rho`.
//!    What is read is the part of each surface in the ball that is joined there to the section's
//!    own trace on it ([`Wall::foot`]), no other part that comes into the ball;
//!    The band is the coincidence of the seam's recorded accuracy;
//! 3. each end of the section lies within the width of the seam piece's end it pairs with;
//! 4. the section and the seam piece are proved within the width of each other
//!    ([`Curve::proved_together`]);
//! 5. every entity the section's end point passes through is one the seam's end point passes
//!    through, or is bounded by one (the same edge, a face one of its edges or its vertex
//!    bounds, an edge ending at its vertex): the joined point is the seam's end, and nothing is
//!    cut twice.
//!
//! Then each end of the section is joined into the seam piece's end: that point stays and
//! records the distance as its gap (the vertex made there is `Measured` that far from what it
//! joins), the section is dropped (the seam's lying piece is that edge), and the pieces
//! between two joined points collapse. Anything not proved leaves the answer as it was.
//!
//! A touch held at its tangent answer ([`crate::mouth`], `PF3445`) proves no crossing angle,
//! and its line is no stand-in for a crossing: there the strip's distance from the other
//! surface is proved instead, and the seam beside the line, with the rim stretches from the
//! line's ends to its own, is dropped as lying inside the touch ([`touch_strip`]). The line
//! stays the touch's one contact. Where the line is itself one cylinder's seam lying on the
//! other's wall (two parallel cylinders, no section), the other's seam beside it is read the
//! same way ([`seam_lines`], `PF3885`).
//!
//! A net's seam beside a line at which the net meets a plane at a small angle is read by the strip's
//! distance too ([`net_strip`], `PF12231`), where nothing else ends at the seam's two points.
//!
//! Deviations from the pin: the pin declares the two ends as contacts before its proto
//! vertices are made; scx's points are merged in stage 3, before the sections exist, so the
//! join is made on the stage-4 answer. The pin reads its normal cones in closed form per kind
//! (a linear sweep from its generator's tangent cones); scx reads one cone for every kind
//! from the surface's certified normals over the ball's uv box.
//!
//! | scx | pin |
//! |-----|-----|
//! | [`seam_strips`] | `seam_strip_contacts` |
//! | `strip` | `seam_strip_ends` |
//! | `width` | `seam_strip_width`, `point_strip_width`, `sweep_intersection_reach`, `reach_of` |
//! | `least_sine`, `crossing` | `least_crossing_sine`, `crossing_over_ball` |
//! | `ball_uv` | `Surface::normal_cone_in_ball`, `ConeSource`, `Sweep` |

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, Entity, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_ssi::general;
use scx_surface::{Surface, SurfaceError};

use crate::classify::{BENT_CELLS, bent_gap};
use crate::contact::On;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::{FaceFace, Lying, Section, Touch, curve_failed, whole_turns_under};
use crate::geom::{Operands, Side, edge_foot, recorded, surface_foot};
use crate::points::Point;

/// A section's end joined to a seam piece's end: the point `from` goes into `into`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Join {
    pub(crate) from: usize,
    pub(crate) into: usize,
}

/// The index of `side`: 0 for `a`, 1 for `b`.
const fn idx(side: Side) -> usize {
    match side {
        Side::A => 0,
        Side::B => 1,
    }
}

/// The edges of `side`'s `face` that part nothing but its surface: those its loops use twice, and
/// those a split of the face left, with the same material either side ([`crate::mouth::split_of`],
/// PF8231).
///
/// perf: a look at each edge's fins, only for a held touch's face.
fn parting(ops: Operands<'_>, side: Side, face: Face<'_>) -> Result<Vec<EdgeId>, BooleanError> {
    let mut out = seams_of(face);
    let edges = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(scx_brep::Use::edge);
    for edge in edges {
        if !out.contains(&edge.id()) && crate::mouth::split_of(ops.of(side), edge, face)? {
            out.push(edge.id());
        }
    }
    Ok(out)
}

/// The seam edges of `face`: those its loops use twice.
fn seams_of(face: Face<'_>) -> Vec<EdgeId> {
    let mut used: Vec<EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    used.sort_unstable();
    let mut seams: Vec<EdgeId> = used
        .array_windows::<2>()
        .filter(|[x, y]| x == y)
        .map(|[x, _]| *x)
        .collect();
    seams.dedup();
    seams
}

/// Joins every section that a proved strip ties to a seam beside it into that seam (module
/// docs): `points` loses the joined section ends, every index in `ff` is renumbered, and the
/// dropped sections and collapsed pieces are gone. A point joined once is not joined again.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set, [`BooleanError::Exhausted`] when `budget`
/// runs out, and the proofs' surface and curve failures.
pub(crate) fn seam_strips(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut joins: Vec<Join> = Vec::new();
    let mut dropped: Vec<usize> = Vec::new();
    // The seams a section was joined into: each stands for that crossing.
    let mut stood: BTreeSet<(Side, EdgeId, FaceId)> = BTreeSet::new();
    // The pieces of `ff.lying` inside a held touch (PF3445, PF3885, [`touch_strip`]).
    let mut inside: BTreeSet<usize> = BTreeSet::new();
    for (si, s) in ff.sections.iter().enumerate() {
        let Some([r0, r1]) = s.ends else {
            continue;
        };
        // An opened pair's section is its mouth's edge, the zone off the plane's face; the
        // edges lying on that face there are inside the mouth (PF2786), no seam to join.
        // perf: the strip's sine is not proved for walls this near tangent, and asking it
        // reads every window's pieces.
        if r0 == r1 || ff.opened.contains(&s.faces) {
            continue;
        }
        let held = s.contact == Contact::Tangent && ff.touching.contains(&s.faces);
        'side: for side in Side::BOTH {
            let k = idx(side);
            let (Some(&own), Some(&other)) = (s.faces.get(k), s.faces.get(1 - k)) else {
                continue;
            };
            // perf: a section reads its faces' loops only where an edge of its own side lies
            // on its other face
            let mut lying = ff
                .lying
                .iter()
                .enumerate()
                .filter(|(_, l)| l.side == side && l.face == other)
                .peekable();
            if lying.peek().is_none() {
                continue;
            }
            let Some(face) = ops.of(side).face(own) else {
                continue;
            };
            let seams = if held {
                parting(ops, side, face)?
            } else {
                seams_of(face)
            };
            for (li, l) in lying.filter(|(_, l)| seams.contains(&l.edge)) {
                let used = |i: usize| joins.iter().any(|j| j.from == i || j.into == i);
                if inside.contains(&li) || [r0, r1, l.ends[0], l.ends[1]].into_iter().any(used) {
                    continue;
                }
                // A held touch's section is read by the strip's distance, chosen up front: a
                // tangent contact proves no crossing angle (PF3445).
                if held {
                    let line = Line::Section([r0, r1]);
                    // 5: the line's ends go into the seam's, cutting nothing twice
                    let through = match paired(points, [r0, r1], l.ends) {
                        Some(pairs) => covered_both(ops, &pairs, budget, stop)?,
                        None => false,
                    };
                    if through
                        && let Some(found) =
                            touch_strip(ops, points, &ff.lying, line, li, [own, other])
                    {
                        // the other side's seam may lie beside the line too (two parallel
                        // cylinders, a seam inside the lens either side of the ruling: PF3978)
                        inside.extend(found);
                        continue 'side;
                    }
                    continue;
                }
                if let Some(found) = strip(
                    ops,
                    points,
                    s,
                    [r0, r1],
                    l,
                    side,
                    [own, other],
                    budget,
                    stop,
                )? {
                    joins.extend(found);
                    dropped.push(si);
                    stood.insert((l.side, l.edge, l.face));
                    break 'side;
                }
                if s.contact == Contact::Tangent
                    && net_strip(ops, points, ff, [r0, r1], li, face, other, budget, stop)?
                {
                    inside.insert(li);
                }
            }
        }
    }
    seam_lines(ops, points, ff, &mut inside)?;
    let parted: Vec<(Side, EdgeId, [usize; 2])> = inside
        .iter()
        .filter_map(|&i| ff.lying.get(i))
        .map(|l| (l.side, l.edge, l.ends))
        .collect();
    // A held touch's seam beside its line, and the pieces from the line's ends to the seam's,
    // lie inside the touch: no contact of their own (PF3445, [`touch_strip`]).
    if !inside.is_empty() {
        let mut i = 0;
        ff.lying.retain(|_| {
            let keep = !inside.contains(&i);
            i += 1;
            keep
        });
    }
    let gone = left_over(points, ff, &joins, &parted);
    if !joins.is_empty() || !gone.is_empty() {
        ff.left_over = gone
            .iter()
            .filter_map(|&i| points.get(i).cloned())
            .collect();
        apply(points, ff, &joins, &dropped, &gone);
    }
    beside_contact(ops, points, ff, &stood, budget, stop)
}

/// Drops the pieces of an edge that bounds nothing (a seam, or a line its surface was split along:
/// [`crate::mouth::split_of`]) that lie on a face of the other side beside the place the two surfaces
/// touch or cross, where the pair's own answer is whole without them (PF9273, PF9191).
///
/// Near a touch or a shallow crossing the two surfaces lie within coincidence of each other over a patch
/// about it, millimetres long for two rods leaning a tenth of a degree. An edge of the operand crossing
/// that patch lies on the other surface there (stage 2's span), but it bounds no material: where it runs
/// says nothing of where the bodies meet. Read as a contact, it cuts the other wall along a line the
/// bodies do not meet at, a loop that closes nowhere (`pcurve_loop_winds`), or it cuts a strip off
/// between itself and the true section, narrower than the resolution.
///
/// The pair's own answer is whole without the piece where it is
/// - a touch at a point inside both faces and no section, the strip from it to the edge proved within
///   coincidence ([`strip_to`]); or
/// - sections that run on past the run of pieces: an even number of the pair's section ends meet at each
///   of its ends, or none where the run ends only for such an edge of the other side, and at one some do
///   ([`run_on`]). A run standing for a crossing itself (the section on the edge) leaves one section ending
///   where it joins the others, and stays.
///
/// Each connected stretch of an edge on a face is read on its own evidence ([`runs`]).
///
/// Where the one touch stands on such an edge the edge is cut there all the same: the two bodies meet at
/// that point, which stage 3 made none of, as the edge lay on the face through it.
///
/// The pieces stay where the pair has a wall of another kind than [`read_here`] names, or a section that
/// turns tighter than its trace can show ([`Tight`]).
///
/// A pair held at its line, opened, or sharing a region is not read here: [`touch_strip`], [`seam_lines`]
/// and the mouth say what stands inside those.
///
/// The point two such edges meet at beside a pair's one touch goes too: the crossing of two seams inside
/// the patch is no contact, and would be a second pinch of the union beside the true one. A point one
/// such edge has on the other side's face goes only where a piece went.
///
/// So does the end of such an edge on its rim (a cylinder's seam vertex) where the rim touches the other
/// wall's rim at a point of its own beside it, of the pair's own touch ([`rim_end`]): that point is the two
/// rims' contact, and the vertex cuts the other rim beside it into a piece within the resolution of this one.
///
/// perf: a pass over the lying pieces, and for each run of an edge that bounds nothing, one over the sections
/// and the touches, and over the run for each touch of its own ([`reached`]).
fn beside_contact(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    stood: &BTreeSet<(Side, EdgeId, FaceId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if ff.lying.is_empty() && ff.touches.is_empty() {
        return Ok(());
    }
    let mut tight = Tight::default();
    one_crossing(ops, points, ff, stood, &mut tight, budget, stop)?;
    let beside = |side: Side, e: EdgeId| beside(ops, side, e);
    let pair = |side: Side, own: FaceId, other: FaceId| match side {
        Side::A => [own, other],
        Side::B => [other, own],
    };
    let settled = |p: &[FaceId; 2]| {
        read_here(ops, &ff.readings, *p)
            && !ff.touching.contains(p)
            && !ff.opened.contains(p)
            && !ff.coincident.iter().any(|c| c.faces == *p)
            && !ff.welds.iter().chain(&ff.held).any(|w| w.faces == *p)
    };
    // The two walls' own touch, inside both: at a rim or a pole the edge or the vertex is what touches,
    // and says nothing of the walls about it.
    let inner = |t: &Touch| matches!(t.on, [Entity::Face(_), Entity::Face(_)]);
    let mut gone: BTreeSet<usize> = BTreeSet::new();
    // The pairs a piece went from.
    let mut freed: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    let idle = |side: Side, e: EdgeId| Ok(beside(side, e)?.is_some());
    for run in runs(&ff.lying, stood, idle, budget, stop)? {
        let Some(l) = run.first().and_then(|&i| ff.lying.get(i)) else {
            continue;
        };
        let Some(own) = beside(l.side, l.edge)? else {
            continue;
        };
        let pairs: BTreeSet<[FaceId; 2]> = own.iter().map(|&f| pair(l.side, f, l.face)).collect();
        if !pairs.iter().all(settled) {
            continue;
        }
        budget.charge((ff.sections.len() + ff.touches.len()) as u64)?;
        let sections: Vec<Option<[usize; 2]>> = (ff.sections.iter())
            .filter(|s| pairs.contains(&s.faces))
            .map(|s| s.ends)
            .collect();
        let whole = if sections.is_empty() {
            let own = |t: &Touch| inner(t) && pairs.contains(&t.faces);
            let pieces = (&ff.lying[..], &run[..]);
            reached(&ff.touches, own, pieces, budget, stop, |t, l, budget| {
                strip_to(ops, ff, t, l, budget, stop)
            })?
        } else {
            run_on(&ff.lying, &run, &sections, |e| {
                split_there(ops, points, e, l.side.other())
            })?
        };
        if whole && !tight.any(ops, &ff.sections, &pairs, budget, stop)? {
            gone.extend(run);
            freed.extend(pairs);
        }
    }
    // The touch on an edge left out: a point there, on the edge.
    let mut made: Vec<(usize, Point)> = Vec::new();
    let mut feet: BTreeSet<(Side, EdgeId)> = BTreeSet::new();
    for (ti, t) in ff.touches.iter().enumerate() {
        if t.point.is_some() || !inner(t) || !settled(&t.faces) {
            continue;
        }
        stop.check()?;
        budget.charge(gone.len() as u64)?;
        let mut on: [Vec<On>; 2] = Default::default();
        let mut gap = 0.0_f64;
        for (side, slot) in Side::BOTH.into_iter().zip(&mut on) {
            let Some(&of) = t.faces.get(idx(side)) else {
                continue;
            };
            for l in gone.iter().filter_map(|&k| ff.lying.get(k)) {
                if l.side != side
                    || slot
                        .iter()
                        .any(|o| matches!(o, On::Edge { edge, .. } if *edge == l.edge))
                {
                    continue;
                }
                let Some(edge) = ops
                    .of(side)
                    .edge(l.edge)
                    .filter(|e| e.fins().any(|f| f.face == of))
                else {
                    continue;
                };
                let reach = ops.coincidence(recorded(edge.accuracy()), None);
                budget.charge(points.len() as u64)?;
                if let Some(f) = edge_foot(edge, side, t.at, reach, budget, stop)?
                    && f.distance <= reach
                    && f.t > l.t.min()
                    && f.t < l.t.max()
                    && !points.iter().any(|p| p.at.distance(t.at) <= reach + p.gap)
                {
                    if f.owed.is_some() {
                        feet.insert((side, l.edge));
                    }
                    gap = gap.max(f.distance);
                    slot.push(On::Edge {
                        edge: l.edge,
                        t: f.t,
                    });
                }
            }
        }
        if on.iter().all(Vec::is_empty) {
            continue;
        }
        for (side, slot) in Side::BOTH.into_iter().zip(&mut on) {
            let face = (t.faces.get(idx(side))).and_then(|&f| ops.of(side).face(f));
            if let (true, Some(face)) = (slot.is_empty(), face) {
                let (uv, _, by) = surface_foot(face, side, t.at, budget, stop)?;
                gap = gap.max(by);
                slot.push(On::Face {
                    face: face.id(),
                    uv,
                });
            }
        }
        made.push((
            ti,
            Point {
                at: t.at,
                anchor: None,
                gap,
                on,
                tangent: true,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            },
        ));
    }
    ff.feet.extend(feet);
    for (ti, p) in made {
        if let Some(t) = ff.touches.get_mut(ti) {
            t.point = Some(points.len());
            points.push(p);
        }
    }
    let mut i = 0;
    ff.lying.retain(|_| {
        let keep = !gone.contains(&i);
        i += 1;
        keep
    });
    let mut loose: BTreeSet<usize> = BTreeSet::new();
    let crossed: BTreeSet<[FaceId; 2]> = ff.sections.iter().map(|s| s.faces).collect();
    // the points nothing holds, and those two edges touch at: read once for every touch
    let held = held(ff);
    let free: Vec<(usize, &Point)> = (points.iter().enumerate())
        .filter(|(i, _)| !held.contains(i))
        .collect();
    let kisses = Kisses::of(points);
    for t in &ff.touches {
        if !inner(t) || !settled(&t.faces) || crossed.contains(&t.faces) {
            continue;
        }
        stop.check()?;
        budget.charge(free.len() as u64)?;
        for &(i, p) in &free {
            if rim_end(ops, points, &kisses, ff, t, i, budget, stop)? {
                loose.insert(i);
                continue;
            }
            let crossing = (p.on.iter()).all(|on| on.iter().any(|o| matches!(o, On::Edge { .. })));
            if !crossing && !freed.contains(&t.faces) {
                continue;
            }
            let mut inside = true;
            for side in Side::BOTH {
                let k = idx(side);
                let (Some(&of), Some(on)) = (t.faces.get(k), p.on.get(k)) else {
                    inside = false;
                    break;
                };
                for o in on {
                    inside &= match *o {
                        On::Edge { edge, .. } => {
                            beside(side, edge)?.is_some_and(|f| f.iter().all(|&f| f == of))
                        }
                        On::Face { face, .. } => face == of,
                        On::Vertex(_) => false,
                    };
                }
                inside &= !on.is_empty();
            }
            if inside {
                loose.insert(i);
            }
        }
    }
    if !loose.is_empty() {
        apply(points, ff, &[], &[], &loose);
    }
    Ok(())
}

/// [`FaceFace::readings`].
type Readings = BTreeMap<[FaceId; 2], ([Surface; 2], [f64; 2])>;

/// Whether [`beside_contact`] reads the pair `p`: two walls each a plane, a cylinder or a torus, or a net
/// answered as one ([`FaceFace::readings`]). Not a cone: where a second cone's seam crosses the first one's
/// wall at a small angle stage 3 may have no point (two cones leaning 2 degrees, `9e-6` deep), so what is left
/// without the first one's seam is a section the other seam runs across, and stage 6 has no strip
/// bound for a cone's wall to tell the sides of a thin lens by.
fn read_here(ops: Operands<'_>, readings: &Readings, p: [FaceId; 2]) -> bool {
    let known = |s: &Surface| {
        matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Torus(_)
        )
    };
    if let Some((read, _)) = readings.get(&p) {
        return read.iter().all(known);
    }
    let [a, b] = p;
    [ops.a.face(a), ops.b.face(b)]
        .iter()
        .all(|f| f.is_some_and(|f| known(f.surface())))
}

/// The face pairs asked so far whether a section of theirs turns tighter than its trace shows to be the
/// walls' own ([`whole_turns_under`]): the pointed ends of a long thin lens, a tenth of a degree and
/// `2.5e-6` deep, turn on `2e-6`, and a body bounded by such a curve fails its check. [`beside_contact`]
/// takes nothing away there: what stands without it is that curve alone.
///
/// perf: one proved curve search a traced section, only for pairs a piece would go from or a crossing be joined on.
#[derive(Default)]
struct Tight(BTreeMap<[FaceId; 2], bool>);

impl Tight {
    /// Whether one of `pairs` has such a section among `sections`.
    fn any<'p>(
        &mut self,
        ops: Operands<'_>,
        sections: &[Section],
        pairs: impl IntoIterator<Item = &'p [FaceId; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        for p in pairs {
            let known = if let Some(&known) = self.0.get(p) {
                known
            } else {
                let mut found = false;
                for (n, s) in sections.iter().enumerate().filter(|(_, s)| s.faces == *p) {
                    let asked =
                        (sections.iter().take(n)).any(|o| o.faces == s.faces && o.curve == s.curve);
                    if !asked && whole_turns_under(ops, sections, s, budget, stop)? {
                        found = true;
                        break;
                    }
                }
                self.0.insert(*p, found);
                found
            };
            if known {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The points an edge of each side touches the other's at, by the two edges (`a`'s, then `b`'s), each with
/// the parameters of both there.
struct Kisses(BTreeMap<(EdgeId, EdgeId), Vec<Kiss>>);

/// A point two edges touch at, by its index, with the parameters of both there.
type Kiss = (usize, [f64; 2]);

impl Kisses {
    fn of(points: &[Point]) -> Self {
        let mut out: BTreeMap<_, Vec<Kiss>> = BTreeMap::new();
        for (i, p) in points.iter().enumerate().filter(|(_, p)| p.tangent) {
            let [a, b] = &p.on;
            if let ([On::Edge { edge: ea, t: ta }], [On::Edge { edge: eb, t: tb }]) =
                (a.as_slice(), b.as_slice())
            {
                out.entry((*ea, *eb)).or_default().push((i, [*ta, *tb]));
            }
        }
        Self(out)
    }

    /// The touches of `side`'s edge `own` and the other side's `other`, the parameters `own`'s first.
    fn at(&self, side: Side, own: EdgeId, other: EdgeId) -> impl Iterator<Item = Kiss> + '_ {
        let key = match side {
            Side::A => (own, other),
            Side::B => (other, own),
        };
        (self.0.get(&key).into_iter().flatten()).map(move |&(i, [a, b])| match side {
            Side::A => (i, [a, b]),
            Side::B => (i, [b, a]),
        })
    }
}

/// Whether the point `i` is the end of a seam of one of the touch `t`'s two walls on that wall's rim, a whole
/// circle, lying on a rim of the other wall, a line or a circle, where those two rims touch at a point of
/// their own that is of the same touch, all of it proved: the wall from `t` to that point within coincidence
/// of the other wall ([`joined`]), and the two rims from there to this one within coincidence of each other
/// ([`arcs_together`]). A rim of another shape may leave the other and come back to it. Rims of any other
/// pair, or a touch of this one elsewhere, say nothing of the point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn rim_end(
    ops: Operands<'_>,
    points: &[Point],
    kisses: &Kisses,
    ff: &FaceFace,
    t: &Touch,
    i: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(p) = points.get(i) else {
        return Ok(false);
    };
    let [a, b] = &p.on;
    let (side, v, other, u) = match (a.as_slice(), b.as_slice()) {
        ([On::Vertex(v)], [On::Edge { edge, t }]) => (Side::A, *v, *edge, *t),
        ([On::Edge { edge, t }], [On::Vertex(v)]) => (Side::B, *v, *edge, *t),
        _ => return Ok(false),
    };
    let k = idx(side);
    let (Some(&own), Some(&far)) = (t.faces.get(k), t.faces.get(1 - k)) else {
        return Ok(false);
    };
    let bounds = |side: Side, e: EdgeId, of: FaceId| {
        (ops.of(side).edge(e)).is_some_and(|e| e.fins().any(|f| f.face == of))
    };
    let Some(vertex) = ops.of(side).vertex(v) else {
        return Ok(false);
    };
    if !bounds(side.other(), other, far) {
        return Ok(false);
    }
    // the vertex's edges: one closed rim of the wall, and seams of the wall
    let mut rim = None;
    for e in vertex.edges() {
        if let Some(faces) = beside(ops, side, e.id())? {
            if faces.iter().any(|&f| f != own) {
                return Ok(false);
            }
            continue;
        }
        let [x, y] = e.ends();
        if x != y || !bounds(side, e.id(), own) || rim.is_some_and(|r| r != e.id()) {
            return Ok(false);
        }
        rim = Some(e.id());
    }
    let Some(rim) = rim else {
        return Ok(false);
    };
    let (Some(re), Some(oe)) = (ops.of(side).edge(rim), ops.of(side.other()).edge(other)) else {
        return Ok(false);
    };
    let (
        EdgeShape::Curve {
            curve: round @ Curve::Circle(_),
            interval,
        },
        EdgeShape::Curve {
            curve: along @ (Curve::Line(_) | Curve::Circle(_)),
            ..
        },
    ) = (re.shape(), oe.shape())
    else {
        return Ok(false);
    };
    let within = ops.coincidence(recorded(re.accuracy()), recorded(oe.accuracy()));
    let [x, y] = oe.ends();
    let turns = x == y && matches!(along, Curve::Circle(_));
    for (j, [r, o]) in kisses.at(side, rim, other) {
        budget.charge(1)?;
        let Some(q) = points.get(j) else {
            continue;
        };
        // the short way on both: to the nearer of the rim's two ends, the seam's vertex, and round the
        // other where it is whole
        let end = if r - interval.min() <= interval.max() - r {
            interval.min()
        } else {
            interval.max()
        };
        let whole = 2.0 * PI;
        let u = if turns {
            u + whole * ((o - u) / whole).round()
        } else {
            u
        };
        if arcs_together([round, along], [r, o], [end, u], within, budget, stop)?
            && joined(ops, ff, side, t, q.at, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the two curves are proved within `within` of each other all the way from the parameters `from`,
/// one on each, to those `to` ([`Curve::proved_along`], which draws on no budget: a unit is charged here for
/// its bounded search).
fn arcs_together(
    [a, b]: [&Curve; 2],
    from: [f64; 2],
    to: [f64; 2],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    budget.charge(1)?;
    a.proved_along(b, from, to, within, budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            _ => BooleanError::Cancelled,
        })
}

/// The faces beside the edge `e` of `side` where it bounds nothing ([`crate::mouth::split_of`]); `None`
/// for every other edge.
fn beside(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
) -> Result<Option<BTreeSet<FaceId>>, BooleanError> {
    let body = ops.of(side);
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let Some(face) = edge.fins().next().and_then(|f| body.face(f.face)) else {
        return Ok(None);
    };
    if !crate::mouth::split_of(body, edge, face)? {
        return Ok(None);
    }
    Ok(Some(edge.fins().map(|f| f.face).collect()))
}

/// Joins the two points a section crossing an edge that bounds nothing was cut at, one on each side of
/// it: the section of one face beside the edge ends at one, that of the other face at the other, with a
/// piece of the edge lying between them. A section that crosses at a small angle is fixed along the edge
/// only to the reach over that angle, so the two readings of one crossing stand apart by more than the
/// reach (a ring 2.5e-6 over a plate split 0.001 inside its circle: 3.5e-5). One place holds images no
/// further apart than the capture distance ([`Operands::capture`]); past it they stay two.
fn one_crossing(
    ops: Operands<'_>,
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    stood: &BTreeSet<(Side, EdgeId, FaceId)>,
    tight: &mut Tight,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut joins: Vec<Join> = Vec::new();
    // the points no join may take: those joined already, and a dip's or a corner's
    let mut taken: BTreeSet<usize> = (ff.dips.iter().map(|d| d.point))
        .chain(ff.shared_corners.iter().map(|&(_, i)| i))
        .collect();
    for l in &ff.lying {
        stop.check()?;
        let [p, q] = l.ends;
        if p == q
            || l.along.is_some()
            || stood.contains(&(l.side, l.edge, l.face))
            || l.ends.iter().any(|i| taken.contains(i))
        {
            continue;
        }
        let (Some(a), Some(b)) = (points.get(p), points.get(q)) else {
            continue;
        };
        if a.at.distance(b.at) > ops.capture() || !covered_paid(ops, a, b, budget, stop)? {
            continue;
        }
        let Some(own) = beside(ops, l.side, l.edge)?.filter(|f| f.len() == 2) else {
            continue;
        };
        budget.charge(ff.sections.len() as u64)?;
        // the one face beside the edge whose section ends at the point, if one does
        let at = |i: usize| {
            let k = idx(l.side);
            let mut on = ff.sections.iter().filter(|s| {
                s.ends.is_some_and(|e| e.contains(&i))
                    && s.faces.get(1 - k) == Some(&l.face)
                    && s.faces.get(k).is_some_and(|f| own.contains(f))
            });
            match (on.next(), on.next()) {
                (Some(s), None) => s.faces.get(k).copied(),
                _ => None,
            }
        };
        let pair = |f: FaceId| match l.side {
            Side::A => [f, l.face],
            Side::B => [l.face, f],
        };
        if let (Some(f), Some(g)) = (at(p), at(q))
            && f != g
            && [f, g]
                .iter()
                .all(|&f| read_here(ops, &ff.readings, pair(f)))
            && !tight.any(ops, &ff.sections, &[f, g].map(pair), budget, stop)?
        {
            joins.push(Join { from: p, into: q });
            taken.extend([p, q]);
        }
    }
    if !joins.is_empty() {
        apply(points, ff, &joins, &[], &BTreeSet::new());
    }
    Ok(())
}

/// Whether the strip of the cylinder beside the lying piece `l`'s edge, from the touch `t` to the edge, is
/// proved within coincidence of the other wall ([`crate::classify::strip_gap`]): the edge then lies there
/// for the touch's sake. An edge that lies on the other wall away from the touch is a crossing of its own
/// (a horn torus's equator in a box's top, the pole touching it 10 off). A net is read as the cylinder it
/// was answered as ([`FaceFace::readings`]); `false` for every other wall.
fn strip_to(
    ops: Operands<'_>,
    ff: &FaceFace,
    t: &Touch,
    l: &Lying,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let k = idx(l.side);
    let (Some(&own), Some(&other)) = (t.faces.get(k), t.faces.get(1 - k)) else {
        return Ok(false);
    };
    let (Some(fo), Some(fx), Some(edge)) = (
        ops.of(l.side).face(own),
        ops.of(l.side.other()).face(other),
        ops.of(l.side).edge(l.edge),
    ) else {
        return Ok(false);
    };
    let read = ff.readings.get(&t.faces);
    let (so, sx) = match read.map(|(s, _)| (s.get(k), s.get(1 - k))) {
        Some((Some(a), Some(b))) => (a, b),
        _ => (fo.surface(), fx.surface()),
    };
    let off = read.map_or(0.0, |(_, by)| by.iter().sum::<f64>());
    let (EdgeShape::Curve { curve, .. }, Surface::Cylinder(c)) = (edge.shape(), so) else {
        return Ok(false);
    };
    let foot = curve
        .invert_within(t.at, Some(&l.t), budget, stop)
        .map_err(|e| curve_failed(e, l.edge, l.side))?
        .foot()
        .point;
    let uv = |p: Point3| match c.closest(p) {
        scx_surface::Closest::One(f) => Some(f.at),
        _ => None,
    };
    let (Some(a), Some(b)) = (uv(t.at), uv(foot)) else {
        return Ok(false);
    };
    let period = 2.0 * PI * c.radius().mm();
    let du = b.x - a.x;
    let b = Point2::new(a.x + du - period * (du / period).round(), b.y);
    let Some(over) = Extent2d::hull([a, b]) else {
        return Ok(false);
    };
    Ok(crate::classify::strip_gap(c, &over, sx)
        .is_some_and(|(gap, _)| gap + off <= ops.coincidence(fo.accuracy(), fx.accuracy())))
}

/// Whether `strip` ([`strip_to`]) holds from one of the `touches` that are the run's `own` to a piece of the
/// run (the lying pieces, and which of them are in it): the first that does ends the walk.
///
/// perf: one look at a touch that isn't the run's own; for one that is, a unit of work a piece looked at,
/// whatever `strip` finds. The stop is asked at each touch and each piece.
fn reached(
    touches: &[Touch],
    own: impl Fn(&Touch) -> bool,
    (lying, run): (&[Lying], &[usize]),
    budget: &mut Budget,
    stop: &Stop,
    mut strip: impl FnMut(&Touch, &Lying, &mut Budget) -> Result<bool, BooleanError>,
) -> Result<bool, BooleanError> {
    for t in touches {
        stop.check()?;
        if !own(t) {
            continue;
        }
        for l in run.iter().filter_map(|&k| lying.get(k)) {
            stop.check()?;
            budget.charge(1)?;
            if strip(t, l, budget)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `side`'s wall of the touch `t`, a cylinder, is proved within coincidence of the other wall all the
/// way from the touch to the place `to` on it, along the straight line of its parameters. The line is read in
/// [`BOXES`] boxes: two leaning rods lie close along a slanted line, and one box over all of it reaches far
/// to either side.
///
/// perf: a unit of work a box.
fn joined(
    ops: Operands<'_>,
    ff: &FaceFace,
    side: Side,
    t: &Touch,
    to: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    /// A box is off the line by its own width, so the bound's excess falls with their number.
    const BOXES: u32 = 16;
    let line = || {
        let k = idx(side);
        let fo = ops.of(side).face(*t.faces.get(k)?)?;
        let fx = ops.of(side.other()).face(*t.faces.get(1 - k)?)?;
        let (own, other, off) = match ff.readings.get(&t.faces) {
            Some((s, by)) => (s.get(k)?, s.get(1 - k)?, by.iter().sum::<f64>()),
            None => (fo.surface(), fx.surface(), 0.0),
        };
        let Surface::Cylinder(c) = own else {
            return None;
        };
        let uv = |p: Point3| match c.closest(p) {
            scx_surface::Closest::One(f) => Some(f.at),
            _ => None,
        };
        let (a, b) = (uv(t.at)?, uv(to)?);
        // the short way round
        let period = 2.0 * PI * c.radius().mm();
        let du = b.x - a.x;
        let (du, dv) = (du - period * (du / period).round(), b.y - a.y);
        let at = |i: u32| {
            let s = f64::from(i) / f64::from(BOXES);
            Point2::new(a.x + du * s, a.y + dv * s)
        };
        let within = ops.coincidence(fo.accuracy(), fx.accuracy()) - off;
        Some((c, other, within, (0..=BOXES).map(at).collect::<Vec<_>>()))
    };
    let Some((c, other, within, at)) = line() else {
        return Ok(false);
    };
    for ends in at.windows(2) {
        stop.check()?;
        budget.charge(1)?;
        let gap = Extent2d::hull(ends.iter().copied())
            .and_then(|over| crate::classify::strip_gap(c, &over, other));
        if !gap.is_some_and(|(gap, _)| gap <= within) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the point `i` is one `side`'s surface runs on through: inside an edge that bounds nothing
/// ([`beside`]), so what ends there ends for that edge alone.
fn split_there(
    ops: Operands<'_>,
    points: &[Point],
    i: usize,
    side: Side,
) -> Result<bool, BooleanError> {
    let on = points.get(i).and_then(|p| p.on.get(idx(side)));
    match on.map(Vec::as_slice) {
        Some([On::Edge { edge, .. }]) => Ok(beside(ops, side, *edge)?.is_some()),
        _ => Ok(false),
    }
}

/// The pieces of `lying` that [`beside_contact`] may take away, by the connected stretch of one edge on one
/// face they make up: pieces that share an end. A piece along a boundary edge of the face is that contact,
/// and one of an edge a section was joined into stands for that crossing (`stood`): neither is in a run,
/// nor joins two.
///
/// Only the pieces of an edge that bounds nothing are in one (`idle`, asked once an edge: [`beside`]).
///
/// perf: one pass over the pieces, and each of such an edge is looked up once by its ends and walked once,
/// a unit of work each time. The pass itself is not charged, as no pass over the pieces is.
fn runs(
    lying: &[Lying],
    stood: &BTreeSet<(Side, EdgeId, FaceId)>,
    idle: impl Fn(Side, EdgeId) -> Result<bool, BooleanError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<usize>>, BooleanError> {
    let key = |l: &Lying| (l.side, l.edge, l.face);
    // the pieces that end at each point, by their edge and face
    let mut at: BTreeMap<_, Vec<usize>> = BTreeMap::new();
    let mut left: BTreeSet<usize> = BTreeSet::new();
    let mut asked: BTreeMap<(Side, EdgeId), bool> = BTreeMap::new();
    for (i, l) in lying.iter().enumerate() {
        stop.check()?;
        if l.along.is_some() || stood.contains(&key(l)) {
            continue;
        }
        let known = match asked.get(&(l.side, l.edge)) {
            Some(&known) => known,
            None => idle(l.side, l.edge)?,
        };
        asked.insert((l.side, l.edge), known);
        if !known {
            continue;
        }
        budget.charge(1)?;
        left.insert(i);
        for e in l.ends {
            at.entry((key(l), e)).or_default().push(i);
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    while let Some(first) = left.pop_first() {
        let mut run: Vec<usize> = Vec::new();
        let mut next = vec![first];
        while let Some(i) = next.pop() {
            stop.check()?;
            budget.charge(1)?;
            run.push(i);
            let Some(l) = lying.get(i) else {
                continue;
            };
            for e in l.ends {
                // taken out: the pieces at a point are read once
                let met = at.remove(&(key(l), e)).unwrap_or_default();
                next.extend(met.into_iter().filter(|k| left.remove(k)));
            }
        }
        run.sort_unstable();
        out.push(run);
    }
    Ok(out)
}

/// Whether the pair's sections, given by their ends, run on past the `run` of `lying`: an even number end
/// at each of its ends, or none where the other side's surface runs on there (`split`), and at one of them
/// some do. The ends of the run are the points an odd number of its pieces end at.
fn run_on(
    lying: &[Lying],
    run: &[usize],
    sections: &[Option<[usize; 2]>],
    split: impl Fn(usize) -> Result<bool, BooleanError>,
) -> Result<bool, BooleanError> {
    let mut ends: BTreeSet<usize> = BTreeSet::new();
    for e in (run.iter().filter_map(|&k| lying.get(k))).flat_map(|x| x.ends) {
        if !ends.remove(&e) {
            ends.insert(e);
        }
    }
    let (mut some, mut whole) = (false, true);
    for &e in &ends {
        let n = (sections.iter().flatten().flatten())
            .filter(|&&x| x == e)
            .count();
        some |= n > 0;
        whole &= if n == 0 { split(e)? } else { n % 2 == 0 };
    }
    Ok(some && whole)
}

/// The points anything of `ff` ends at, stands on or records ([`holds`]).
fn held(ff: &FaceFace) -> BTreeSet<usize> {
    (ff.sections.iter().filter_map(|s| s.ends).flatten())
        .chain(ff.lying.iter().flat_map(|l| l.ends))
        .chain(ff.touches.iter().filter_map(|t| t.point))
        .chain(ff.dips.iter().map(|d| d.point))
        .chain(ff.shared_corners.iter().map(|&(_, p)| p))
        .collect()
}

/// Whether anything of `ff` ends at, stands on or records the point `i`.
fn holds(ff: &FaceFace, i: usize) -> bool {
    (ff.sections.iter().filter_map(|s| s.ends)).any(|e| e.contains(&i))
        || ff.lying.iter().any(|l| l.ends.contains(&i))
        || ff.touches.iter().any(|t| t.point == Some(i))
        || ff.dips.iter().any(|d| d.point == i)
        || ff.shared_corners.iter().any(|&(_, p)| p == i)
}

/// A line's end and the seam piece's end it goes with, each with its point.
type Pair<'a> = (usize, &'a Point, usize, &'a Point);

/// The ends `r` of a line with those of a seam's piece `[q0, q1]`, each with the nearer one; `None` where
/// the two share an end or either has one end alone.
fn paired(points: &[Point], r: [usize; 2], [q0, q1]: [usize; 2]) -> Option<[Pair<'_>; 2]> {
    if q0 == q1 || r[0] == r[1] || r.contains(&q0) || r.contains(&q1) {
        return None;
    }
    let pt = |i: usize| points.get(i);
    let (p0, p1, e0, e1) = (pt(r[0])?, pt(r[1])?, pt(q0)?, pt(q1)?);
    let straight = p0.at.distance(e0.at) + p1.at.distance(e1.at);
    let crossed = p0.at.distance(e1.at) + p1.at.distance(e0.at);
    Some(if straight <= crossed {
        [(r[0], p0, q0, e0), (r[1], p1, q1, e1)]
    } else {
        [(r[0], p0, q1, e1), (r[1], p1, q0, e0)]
    })
}

/// Whether each of the line's ends goes into its seam end cutting nothing twice ([`covered_paid`]).
fn covered_both(
    ops: Operands<'_>,
    pairs: &[Pair<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (_, from, _, into) in pairs {
        if !covered_paid(ops, from, into, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The joins of the section `s` (ends `r`) into the seam piece `l` of `side`'s face `own`,
/// lying on the other side's face `other`, where the strip between them is proved (module
/// docs); `None` where it is not.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn strip(
    ops: Operands<'_>,
    points: &[Point],
    s: &Section,
    r: [usize; 2],
    l: &Lying,
    side: Side,
    [own, other]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Join; 2]>, BooleanError> {
    let Some(pairs) = paired(points, r, l.ends) else {
        return Ok(None);
    };
    // 5: the joined point is the seam's end, cutting nothing twice
    if !covered_both(ops, &pairs, budget, stop)? {
        return Ok(None);
    }
    let (Some(seam), Some(fo), Some(fx)) = (
        ops.of(side).edge(l.edge),
        ops.of(side).face(own),
        ops.of(side.other()).face(other),
    ) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: seam_curve, ..
    } = seam.shape()
    else {
        return Ok(None);
    };
    // 2: the width the crossing's angle proves
    let band = ops.coincidence(recorded(seam.accuracy()), None);
    // 3 before 2's balls: a width is proved only within its radius, so no width exceeds the
    // last radius [`width`] tries; an end farther than that from its seam end is never within
    // the width, and no ball is read (SD162: most strips tried are the seam's far end, mm off).
    // perf: SD162 stays where the ends lie within the last radius and the proof fails
    // (strip_plane_cylinder, +116%).
    let gap = |f: &Point, t: &Point| {
        f.at.distance(t.at) + gamma(8) * (f.at.to_vec().length() + t.at.to_vec().length())
    };
    let widest = widest(band);
    if !pairs.iter().all(|(_, f, _, t)| gap(f, t) <= widest) {
        return Ok(None);
    }
    let trace = |side: Side| {
        let i = idx(side);
        // a pcurve given by the surface's own chart states 0: it is off by the curve's distance
        let stated = s.stated.as_ref()?;
        let off = stated.on_surface.get(i)? + stated.curve.to_surfaces().mm();
        Some((s.pcurves.get(i)?.as_ref()?, off * (1.0 + gamma(2))))
    };
    let walls = [
        Wall {
            surface: fo.surface(),
            side,
            face: own,
            trace: trace(side),
        },
        Wall {
            surface: fx.surface(),
            side: side.other(),
            face: other,
            trace: trace(side.other()),
        },
    ];
    let Some(width) = width(walls, &s.curve, &s.t, band, budget, stop)? else {
        return Ok(None);
    };
    // 3: each end within the width of its seam end
    if !pairs.iter().all(|(_, f, _, t)| gap(f, t) <= width) {
        return Ok(None);
    }
    // 4: the section and the seam piece within the width of each other
    let together = s
        .curve
        .proved_together(&s.t, seam_curve, &l.t, width, &[], budget, stop)
        .map_err(|e| curve_failed(e, l.edge, side))?;
    if !together {
        return Ok(None);
    }
    Ok(Some(pairs.map(|(from, _, into, _)| Join { from, into })))
}

/// The line of a touch held at its tangent answer ([`FaceFace::touching`]), as
/// [`touch_strip`] reads it.
#[derive(Debug, Clone, Copy)]
enum Line {
    /// The pair's tangent section, its ends.
    Section([usize; 2]),
    /// One cylinder's seam lying on the other's wall along the ruling the two touch at (two
    /// parallel cylinders, PF3356): its piece in [`FaceFace::lying`], which stands for the
    /// pair's section (PF3885).
    Seam(usize),
}

/// The pieces of `lying` inside a held touch beside its line (`PF3445`, `PF3885`): the seam
/// piece `seam` of a cylinder face `own`, lying on the other side's face `other` beside the
/// touch's `line`, where the strip of `own` between the two lies within coincidence of
/// `other` (with any lying piece between the seam piece's two points: the other side's seam
/// standing with it, the two seams' ends merged), and the lying stretches (a rim of either side on the other's face) from each of
/// the line's ends to the seam end it pairs with (one rim's run through the other seam's end
/// where that seam stands between, [`stretch`]). `None` where it is not proved.
///
/// A touch's line stands for the whole place the two surfaces lie within coincidence of each
/// other about it (the depth ruling of 12-12: an overlap under the coincidence is a line
/// touch). A seam lying on `other` inside that place (a cylinder's seam on a chord end of a
/// block face crossing it 6e-6 deep, `strip_plane_cylinder`; a cylinder's seam beside the
/// ruling of a parallel cylinder 2e-6 into it, `parallel_cylinders_seam`) is no second
/// contact: read as one, with the rim stretches between its ends and the line's, it splits
/// the touch into two lines and a strip, whose pieces are one place ([`crate::classify`]'s
/// strips), so the walls join along both lines and the touch is no sole link
/// ([`crate::mouth::sole_links`]); the union is one solid where the seam anywhere else gives
/// two at the line (D5). Read alone, with no stretch joining it to the line (the seam just
/// outside the lens of two cylinders, the rims there read on neither wall), it is an edge
/// lying inside the other's wall that the build cannot close round (`Defect(Build)`). The
/// seam cannot stand for the line itself either: at a chord end the surfaces cross there at
/// the cap's angle, and the fins' radial order reads the crossing. So these pieces are
/// dropped and the touch keeps its one line, as with the seam three times as far off
/// (outside the coincidence, never lying).
///
/// The proof is the strip's distance from `other` over the cylinder's uv box holding both
/// lines' ends ([`crate::classify::strip_gap`], the bound the strips are read by): within the
/// coincidence, every point of the strip lies within it of `other`. Each line end is paired
/// with the nearer seam end. The stretches go with the seam only both or neither: one
/// stretch alone would be left ending at a point nothing else reaches; one whose rim runs on there,
/// lying on the same face, stays ([`runs_on`]). A section's end must
/// pass through no entity its seam end does not (step 5 of the module docs), which the caller
/// asks first ([`covered_both`]), so the pair's stretch runs along an entity both lie on; a lying
/// line's end is on its own seam, which bounds the wall the stretch lies in, and the stretch, where
/// there is one, is itself a lying piece. The same up-front choice as the crossing's strip: nothing is built twice.
///
/// Its work is four cylinder feet and the strip's bound, and a pass over `lying` for the
/// stretches.
fn touch_strip(
    ops: Operands<'_>,
    points: &[Point],
    lying: &[Lying],
    line: Line,
    seam: usize,
    [own, other]: [FaceId; 2],
) -> Option<Vec<usize>> {
    let l = lying.get(seam)?;
    let side = l.side;
    let r = match line {
        Line::Section(r) => r,
        Line::Seam(k) => lying.get(k)?.ends,
    };
    let pairs = paired(points, r, l.ends)?;
    let pt = |i: usize| points.get(i);
    let (p0, p1, e0, e1) = (pt(r[0])?, pt(r[1])?, pt(l.ends[0])?, pt(l.ends[1])?);
    let (fo, fx) = (ops.of(side).face(own)?, ops.of(side.other()).face(other)?);
    // The strip is the cylinder's: `own`'s, or, where `own` is the plane it lies on (a seam that
    // parts a block's side, PF8231), the other's. A place of the plane between the two lines
    // stands no farther from the wall than the wall's place over it, square to the plane, from it.
    let ((Surface::Cylinder(c), against) | (against @ Surface::Plane(_), Surface::Cylinder(c))) =
        (fo.surface(), fx.surface())
    else {
        return None;
    };
    // The cylinder's uv box over the four ends, each `u` taken the short way from the seam
    // end's: the strip is a sliver of the turn ([`crate::classify::strip_gap`] takes none
    // reaching a radius from its middle).
    let period = 2.0 * PI * c.radius().mm();
    let uv = |p: &Point| match c.closest(p.at) {
        scx_surface::Closest::One(f) => Some(f.at),
        _ => None,
    };
    let base = uv(e0)?;
    let mut corners = Vec::with_capacity(4);
    for p in [e0, e1, p0, p1] {
        let at = uv(p)?;
        let du = at.x - base.x;
        corners.push(Point2::new(
            base.x + du - period * (du / period).round(),
            at.y,
        ));
    }
    let (gap, _) = crate::classify::strip_gap(c, &Extent2d::hull(corners)?, against)?;
    if gap > ops.coincidence(fo.accuracy(), fx.accuracy()) {
        return None;
    }
    // Each pair's stretch: a rim of either side lying on the other's face between the two.
    let same = |x: [usize; 2], y: [usize; 2]| x == y || x == [y[1], y[0]];
    let stretches = pairs.map(|(a, _, b, _)| stretch(lying, a, b));
    let [one, two] = &stretches;
    if one.is_empty() != two.is_empty() {
        return None;
    }
    // The seam piece, and every lying piece between the same two points: the other side's
    // seam where the two seams stand together (merged ends), as main's match by ends dropped it.
    let mut out: Vec<usize> = lying
        .iter()
        .enumerate()
        .filter(|(_, s)| same(s.ends, l.ends))
        .map(|(i, _)| i)
        .collect();
    out.extend(
        (stretches.into_iter().zip(pairs))
            .filter(|(run, (_, _, end, _))| !runs_on(lying, run, *end))
            .flat_map(|(run, _)| run),
    );
    Some(out)
}

/// Whether the seam piece `seam` of a net's `face`, lying on the plane face `other` of the other side, is
/// joined to both ends `r` of a section of the two faces within the coincidence, so that the section is the
/// contact there and the seam none of its own (PF12231).
///
/// A spline wall can run along a plane within the coincidence for millimetres and then go through it.
/// Its seam lies on the plane along that strip wherever the net is cut. Read as a contact it parts the
/// plane's face along a line in the middle of a gap, and the union touches itself along it.
///
/// Proved over one box of the net's own parameters, spanned by the seam piece and the section's two ends:
/// all of it lies within the coincidence of the plane, facing it one way ([`bent_gap`]), so a path across
/// it joins each end to the seam. That is said of the whole net and the whole plane. It says nothing of the
/// section between its ends, which may leave the box, nor of the faces' trims, nor that the two meet
/// nowhere else. Read only where nothing else ends at the seam's two points: no stretch of a rim ties
/// the seam to the line, and nothing is left ending where it goes.
///
/// perf: for a net's seam lying on a plane that a section of the pair meets at a small angle: every list
/// walked is paid for by the item ([`looked`]), and the most cells the bound reads before it is asked.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn net_strip(
    ops: Operands<'_>,
    points: &[Point],
    ff: &FaceFace,
    r: [usize; 2],
    seam: usize,
    face: Face<'_>,
    other: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(l), Surface::Nurbs(_)) = (ff.lying.get(seam), face.surface()) else {
        return Ok(false);
    };
    let Some(flat) = ops.of(l.side.other()).face(other) else {
        return Ok(false);
    };
    let Surface::Plane(plane) = flat.surface() else {
        return Ok(false);
    };
    let [q0, q1] = l.ends;
    if q0 == q1 || l.along.is_some() {
        return Ok(false);
    }
    let met = |i: usize| i == q0 || i == q1;
    let shared = looked(&ff.sections, budget, stop, |s| {
        s.ends.is_some_and(|e| e.into_iter().any(met))
    })? || looked(ff.lying.iter().enumerate(), budget, stop, |(i, x)| {
        i != seam && x.ends.into_iter().any(met)
    })? || looked(&ff.touches, budget, stop, |t| t.point.is_some_and(met))?
        || looked(&ff.dips, budget, stop, |d| met(d.point))?
        || looked(&ff.shared_corners, budget, stop, |c| met(c.1))?;
    if shared {
        return Ok(false);
    }
    let of = |i: usize| points.get(i);
    let (Some(a), Some(b), Some(c), Some(d)) = (of(r[0]), of(r[1]), of(q0), of(q1)) else {
        return Ok(false);
    };
    // each end of the section goes with one of the seam's (module docs, 5)
    let mut goes = |x: &Point, y: &Point| covered_paid(ops, x, y, budget, stop);
    let joined = goes(a, c)? && goes(b, d)? || goes(a, d)? && goes(b, c)?;
    if !joined {
        return Ok(false);
    }
    let Some(line) = seam_line(face, l.edge, l.t, budget, stop)? else {
        return Ok(false);
    };
    let (at, domain) = (line.mid(), face.surface().domain());
    let mut hull = vec![line.min(), line.max()];
    for p in [a, b] {
        let mut foot = None;
        looked(
            p.on.get(idx(l.side)).into_iter().flatten(),
            budget,
            stop,
            |o| {
                if let On::Face { face: f, uv } = *o
                    && f == face.id()
                {
                    foot = Some(uv);
                }
                foot.is_some()
            },
        )?;
        let Some(uv) = foot else {
            return Ok(false);
        };
        let (Some(x), Some(y)) = (
            nearest_copy(domain.u, uv.x, at.x),
            nearest_copy(domain.v, uv.y, at.y),
        ) else {
            return Ok(false);
        };
        hull.push(Point2::new(x, y));
    }
    let Some(over) = Extent2d::hull(hull) else {
        return Ok(false);
    };
    stop.check()?;
    budget.charge(BENT_CELLS as u64)?;
    let within = ops.coincidence(face.accuracy(), flat.accuracy());
    let near = bent_gap(face.surface(), over, plane, within).is_some();
    // the cells are one block
    stop.check()?;
    Ok(near)
}

/// How many items of a walk are looked at between two looks at the stop.
pub(crate) const BLOCK: usize = 64;

/// The price of looking at the item `i` of a walk: a unit of work, and a look at the stop once a block.
pub(crate) fn pay(i: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    if i.is_multiple_of(BLOCK) {
        stop.check()?;
    }
    budget.charge(1)?;
    Ok(())
}

/// Whether `found` holds for one of `items`, looked at in order up to the first: a unit of work each, paid
/// before the look, and the stop looked at in blocks.
pub(crate) fn looked<T>(
    items: impl IntoIterator<Item = T>,
    budget: &mut Budget,
    stop: &Stop,
    mut found: impl FnMut(T) -> bool,
) -> Result<bool, BooleanError> {
    for (i, x) in items.into_iter().enumerate() {
        pay(i, budget, stop)?;
        if found(x) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The box of `edge` over `t` on `face`'s chart, from the lowest of its uses there ([`lowest`]); `None`
/// where it has none or an image is no line.
///
/// A seam is used twice, at places whole periods apart that need not be the domain's ends, and either use
/// may be listed first: every use is read, and what is told does not hang on their order.
fn seam_line(
    face: Face<'_>,
    edge: EdgeId,
    t: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, BooleanError> {
    let mut boxes = Vec::new();
    let uses = face.loops().flat_map(scx_brep::Loop::uses);
    looked(uses, budget, stop, |u| {
        if u.record().edge == edge {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                boxes.push(None);
                return false;
            };
            // a line, whose box is its ends'
            let ends = || Extent2d::hull([t.min(), t.max()].map(|t| curve.point(t)));
            boxes.push(curve.as_line().and_then(|_| ends()));
        }
        false
    })?;
    Ok(lowest(&boxes))
}

/// The box with the least `u`, then the least `v`, of its lower corner, then of its upper one: the same one
/// in whatever order they are listed. `None` for no box, or where one could not be read.
fn lowest(boxes: &[Option<Extent2d>]) -> Option<Extent2d> {
    let key = |b: &Extent2d| [b.min().x, b.min().y, b.max().x, b.max().y];
    let read: Option<Vec<Extent2d>> = boxes.iter().copied().collect();
    read?.into_iter().min_by(|a, b| {
        let by = key(a).into_iter().zip(key(b));
        by.map(|(x, y)| x.total_cmp(&y))
            .fold(core::cmp::Ordering::Equal, core::cmp::Ordering::then)
    })
}

/// The copy of `x` nearest `to` in a direction that repeats, `x` itself in any other. `None` half a period
/// off, to rounding: both copies are as near there.
fn nearest_copy(d: ParamDomain, x: f64, to: f64) -> Option<f64> {
    /// How near half a turn is a tie, in turns.
    const TIE: f64 = 1e-9;
    let ParamDomain::Periodic { period, .. } = d else {
        return Some(x);
    };
    let turns = (x - to) / period;
    let whole = turns.round();
    ((turns - whole).abs() < 0.5 - TIE).then_some(x - period * whole)
}

/// Whether the rim of the stretch `run` lies on the same face past the stretch's end `end` too: the stretch is then a
/// part of a longer cut, no piece of the touch's own (a post's flange cutting a rod sunk into the post, the post's seam a hair
/// beside the line they touch along: the cut follows the rim from one of its crossings to the other, through the line's end
/// and the seam's; without the stretch it ended at both, and the rod was not cut, PF8128).
fn runs_on(lying: &[Lying], run: &[usize], end: usize) -> bool {
    let on = |l: &Lying| (l.side, l.edge, l.face);
    let rims: Vec<_> = run.iter().filter_map(|&i| lying.get(i)).map(on).collect();
    (lying.iter().enumerate())
        .any(|(i, l)| !run.contains(&i) && l.ends.contains(&end) && rims.contains(&on(l)))
}

/// The lying pieces of a rim stretch from the point `a` to the point `b` ([`touch_strip`]):
/// every piece between the two, or else the one run of a single edge's pieces from `a` to
/// `b`, split where the other side's seam stands between them (both seams inside the lens on
/// one side of the ruling, PF3978): the stretch from the line's end to the farther seam runs
/// through the nearer seam's end. Empty where there is neither.
///
/// perf: a pass over `lying` for the pieces between the two; only where there are none, a
/// pass for each piece ending at `a` and one for each step of its run.
fn stretch(lying: &[Lying], a: usize, b: usize) -> Vec<usize> {
    let same = |x: [usize; 2], y: [usize; 2]| x == y || x == [y[1], y[0]];
    let direct: Vec<usize> = lying
        .iter()
        .enumerate()
        .filter(|(_, s)| same(s.ends, [a, b]))
        .map(|(i, _)| i)
        .collect();
    if !direct.is_empty() {
        return direct;
    }
    let far = |s: &Lying, from: usize| {
        if s.ends[0] == from {
            s.ends[1]
        } else {
            s.ends[0]
        }
    };
    for (first, s) in lying.iter().enumerate() {
        if !s.ends.contains(&a) || s.ends[0] == s.ends[1] {
            continue;
        }
        let mut run = vec![first];
        let mut at = far(s, a);
        // each step moves to the one other piece of the same edge on the same face ending
        // where the run stands; at most every piece once
        while at != b && run.len() < lying.len() {
            let mut next = lying.iter().enumerate().filter(|&(i, l)| {
                !run.contains(&i)
                    && l.side == s.side
                    && l.edge == s.edge
                    && l.face == s.face
                    && l.ends.contains(&at)
                    && l.ends[0] != l.ends[1]
            });
            let (Some((i, l)), None) = (next.next(), next.next()) else {
                break;
            };
            run.push(i);
            at = far(l, at);
        }
        if at == b {
            return run;
        }
    }
    Vec::new()
}

/// The held touches whose line is one cylinder's seam lying on the other's wall (two
/// parallel cylinders touching along A's seam, PF3356), with the other's seam lying beside
/// it (PF3885): their [`touch_strip`] pieces go into `inside`. No section stands for such a
/// line (the seam's lying piece is it), so [`seam_strips`]'s sections never reach it.
///
/// Both seams lie on the other's wall within coincidence, so either could be read as the
/// line: the line is the one on the ruling the two touch at, the ruling where the walls come
/// nearest ([`on_ruling`]: its standoff into the other's wall is the pair's own depth, within
/// rounding); about that ruling the gap between the two grows both ways. Two seams both on
/// the ruling are one line; where neither is on it (both beside the ruling, inside the lens
/// at near-equal depths), neither is the line and nothing is dropped: the touch's pieces stay
/// as they were read (PF3885 review: dropping the shallower of two seams off the ruling built
/// the union as one solid).
///
/// perf: a pass over the lying pieces only where a pair is held; for each lying edge of a
/// held pair, its face's loops (the seams) and two ruling reads, and a [`touch_strip`] for a
/// seam of the other side lying beside it.
fn seam_lines(
    ops: Operands<'_>,
    points: &[Point],
    ff: &FaceFace,
    inside: &mut BTreeSet<usize>,
) -> Result<(), BooleanError> {
    if ff.touching.is_empty() {
        return Ok(());
    }
    for (li, line) in ff.lying.iter().enumerate() {
        if inside.contains(&li) {
            continue;
        }
        let Some(edge) = ops.of(line.side).edge(line.edge) else {
            continue;
        };
        // the line's own faces, each held with the face it lies on
        let held: Vec<FaceId> = edge
            .fins()
            .map(|f| f.face)
            .filter(|&f| {
                ff.touching.contains(&match line.side {
                    Side::A => [f, line.face],
                    Side::B => [line.face, f],
                })
            })
            .collect();
        if held.is_empty() {
            continue;
        }
        let Some(theirs) = ops.of(line.side.other()).face(line.face) else {
            continue;
        };
        let seams = parting(ops, line.side.other(), theirs)?;
        for f in held {
            for (k, l) in ff.lying.iter().enumerate() {
                if l.side == line.side
                    || l.face != f
                    || !seams.contains(&l.edge)
                    || inside.contains(&k)
                    || inside.contains(&li)
                {
                    continue;
                }
                // the line on the ruling, the seam beside it off it
                if on_ruling(ops, line, f) != Some(true)
                    || on_ruling(ops, l, line.face) != Some(false)
                {
                    continue;
                }
                if let Some(found) =
                    touch_strip(ops, points, &ff.lying, Line::Seam(li), k, [line.face, f])
                {
                    inside.extend(found);
                }
            }
        }
    }
    Ok(())
}

/// Whether the middle of the lying piece `l`, an edge of the cylinder face `own`, lies on
/// the ruling where `own` comes nearest the cylinder wall of the face it lies on (two
/// parallel cylinders, [`seam_lines`]): its standoff into that wall (along the wall's normal,
/// negative inside it) is the pair's own depth there, the least standoff of `own`'s circle
/// through it (`r1 + r2 - |axes|` for two convex walls), within the rounding of the closed
/// forms ([`crate::guard::coords_rounding`]). Off the ruling by the angle `t` the standoff
/// grows as `t^2` (by the depth at the lens's chord ends, where it is 0), far past rounding
/// at every depth the strip proof takes. `None` for a face not a cylinder or an edge with no
/// curve.
fn on_ruling(ops: Operands<'_>, l: &Lying, own: FaceId) -> Option<bool> {
    let EdgeShape::Curve { curve, .. } = ops.of(l.side).edge(l.edge)?.shape() else {
        return None;
    };
    let p = curve.point(l.t.mid());
    let mine = ops.of(l.side).face(own)?.surface();
    let theirs = ops.of(l.side.other()).face(l.face)?.surface();
    let (a, k) = match (mine, theirs) {
        (Surface::Cylinder(a), Surface::Cylinder(k)) => (a, k),
        (Surface::Cylinder(c), Surface::Plane(q)) | (Surface::Plane(q), Surface::Cylinder(c)) => {
            return Some(on_plane_ruling(c, q, p));
        }
        _ => return None,
    };
    let (ra, rk) = (a.radius().mm(), k.radius().mm());
    let (oa, ok) = (a.frame().origin(), k.frame().origin());
    let (za, zk) = (a.frame().z().as_vec(), k.frame().z().as_vec());
    let off = |q: Point3| {
        let d = q - ok;
        (d - zk * d.dot(zk)).length()
    };
    let standoff = (off(p) - rk) * k.sense().sign();
    // `own`'s axis point level with `p`, and its distance from the wall's axis
    let centre = oa + za * (p - oa).dot(za);
    let apart = off(centre);
    let depth = if k.sense().sign() > 0.0 {
        (apart - ra).abs() - rk
    } else {
        rk - apart - ra
    };
    let origin = |q: Point3| (q - Point3::ORIGIN).length();
    let rounding = crate::guard::coords_rounding(
        origin(p) + ra + rk,
        origin(oa).max(origin(ok)) + origin(centre),
    );
    // Axes leaning by `t` (PF4035): `own`'s circle through `p` stands square to its own axis,
    // not the wall's, so its nearest approach differs from `apart - ra` by up to
    // `ra (1 - cos t)`, and the wall's section by its circle's plane is wider by up to
    // `rk (sec t - 1)`; both read `sin^2 / (1 + cos)` (no cancellation), next to nothing
    // beside the `t^2` growth off the ruling.
    let cos = za.dot(zk).abs();
    let sin2 = za.cross(zk).length_squared();
    // Past 60 degrees the pair is no lean and gets none.
    let lean = if cos >= 0.5 {
        (ra + rk / cos) * sin2 / (1.0 + cos)
    } else {
        0.0
    };
    Some(standoff - depth <= rounding + lean)
}

/// [`on_ruling`] for a cylinder `c` along the plane `q`, `p` on either: across the axis the ruling
/// stands straight from it to the plane, and off it by the angle `t` the two part by
/// `r (1 - cos t)` more, held to the rounding of the closed forms as there.
fn on_plane_ruling(c: &scx_surface::Cylinder, q: &scx_surface::Plane, p: Point3) -> bool {
    let (o, z, n) = (
        c.frame().origin(),
        c.frame().z().as_vec(),
        q.frame().z().as_vec(),
    );
    let d = p - o;
    let across = d - z * d.dot(z);
    let toward = n - z * n.dot(z);
    let (off, lean) = (across.length(), toward.length());
    let origin = |x: Point3| (x - Point3::ORIGIN).length();
    let rounding = crate::guard::coords_rounding(
        origin(p) + c.radius().mm(),
        origin(o) + origin(q.frame().origin()),
    );
    off - (across.dot(toward) / lean).abs() <= rounding
}

/// Whether every entity `from` passes through is one `into` passes through, or bounded by
/// one of them, on each side (module docs, 5): a unit for each pair of entities asked, and for each use of a
/// face walked to tell whether it holds an edge or a vertex.
pub(crate) fn covered_paid(
    ops: Operands<'_>,
    from: &Point,
    into: &Point,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for side in Side::BOTH {
        let (Some(mine), Some(theirs)) = (from.on.get(idx(side)), into.on.get(idx(side))) else {
            return Ok(false);
        };
        let body = ops.of(side);
        let ends = |e: EdgeId, v| body.edge(e).is_some_and(|ed| ed.ends().contains(&v));
        for m in mine {
            let mut held = false;
            for (i, t) in theirs.iter().enumerate() {
                pay(i, budget, stop)?;
                held = match (*m, *t) {
                    (On::Vertex(v), On::Vertex(w)) => v == w,
                    (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) => e == g,
                    (On::Edge { edge: e, .. }, On::Vertex(w)) => ends(e, w),
                    (On::Face { face: f, .. }, On::Face { face: g, .. }) => f == g,
                    (On::Face { face: f, .. }, On::Edge { edge: g, .. }) => {
                        let uses = body.face(f).into_iter().flat_map(Face::loops);
                        let uses = uses.flat_map(scx_brep::Loop::uses);
                        looked(uses, budget, stop, |u| u.record().edge == g)?
                    }
                    (On::Face { face: f, .. }, On::Vertex(w)) => {
                        let uses = body.face(f).into_iter().flat_map(Face::loops);
                        let uses = uses.flat_map(scx_brep::Loop::uses);
                        looked(uses, budget, stop, |u| ends(u.record().edge, w))?
                    }
                    _ => false,
                };
                if held {
                    break;
                }
            }
            if !held {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// How many radii, each four times the last, [`width`] tries (the pin's `REACH_WINDOWS`).
const REACH_WINDOWS: usize = 8;

/// The last radius [`width`] tries for `band`, by the same products: no width it proves is
/// wider.
fn widest(band: f64) -> f64 {
    let mut rho = 4.0 * band;
    for _ in 1..REACH_WINDOWS {
        rho *= 4.0;
    }
    rho
}

/// The most curve pieces [`least_sine`] reads for one radius (the pin's `MAX_PIECES`).
const MAX_PIECES: usize = 4096;

/// The two surfaces' normal spreads together (radians) below which a piece is not halved
/// further (the pin's `FINE`).
const FINE: f64 = 0.02;

/// The strip's width (module docs, 2): how far across itself the section `curve` over `t`
/// of `own` and `other` is known where each surface is known to `band`, `band / sin theta`
/// with `theta` a lower bound of the angle between the surfaces wherever the exact curve can
/// lie on the part of each surface the section runs on (the pin's `seam_strip_width` through `sweep_intersection_reach` and `reach_of`).
/// The radius `rho` about the curve the angle is read over starts at four bands and grows
/// fourfold until the width is within it; `None` where no radius proves it.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set.
fn width(
    surfaces: [Wall<'_>; 2],
    curve: &Curve,
    t: &Extent1d,
    band: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    if !(band > 0.0 && band.is_finite() && t.min() < t.max()) {
        return Ok(None);
    }
    let mut rho = 4.0 * band;
    for _ in 0..REACH_WINDOWS {
        let Some(sine) = least_sine(surfaces, curve, t, rho, budget, stop)? else {
            return Ok(None);
        };
        let reach = band / sine * (1.0 + gamma(4));
        if reach <= rho {
            return Ok(Some(reach));
        }
        rho *= 4.0;
    }
    Ok(None)
}

/// A lower bound of the sine of the angle between the two surfaces at every point of both
/// within `rho` of `curve` over `t` on the part of each surface the section runs on: what is
/// joined to the section's trace within the ball it is read in (the pin's
/// `least_crossing_sine`). `None` where a surface may come into the ball in another part and the
/// section's trace on it is not known to within `rho` ([`Wall::traced`]). The curve is cut at
/// its hull breaks into pieces, each in a ball ([`Curve::piece_ball`]) widened by `rho`;
/// over each ball the angle is read from each surface's normals over the uv box that holds
/// the surface's points in that ball ([`general::ball_cover`] about [`Wall::foot`], its reach
/// the ball plus the foot's distance): [`Surface::normal_angle_over`]
/// reads the angles of `own`'s normals and of `other`'s to `other`'s normal at the foot, and
/// the crossing is at least the first's least angle as lines less the second's spread. A
/// piece is halved while the spreads together are wider than [`FINE`] and it is larger than
/// `rho`, [`MAX_PIECES`] pieces at most; `None` where a piece no larger than `rho` proves no
/// angle, or the pieces run out.
fn least_sine(
    [own, other]: [Wall<'_>; 2],
    curve: &Curve,
    t: &Extent1d,
    rho: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    if ![own, other].iter().all(|w| w.traced(t, rho)) {
        return Ok(None);
    }
    let Some(cuts) = curve.hull_breaks(t.min(), t.max()) else {
        return Ok(None);
    };
    let mut stack: Vec<(f64, f64)> = cuts
        .array_windows::<2>()
        .filter(|[x, y]| x < y)
        .map(|&[x, y]| (x, y))
        .collect();
    if stack.is_empty() {
        return Ok(None);
    }
    let mut least = f64::INFINITY;
    let mut tried = 0_usize;
    while let Some((x, y)) = stack.pop() {
        stop.check().map_err(|_| BooleanError::Cancelled)?;
        tried += 1;
        if tried > MAX_PIECES {
            return Ok(None);
        }
        let Some((centre, piece)) = curve.piece_ball(x, y) else {
            return Ok(None);
        };
        let ball = (piece + rho) * (1.0 + gamma(2));
        let mid = 0.5 * (x + y);
        let read = crossing(own, other, centre, ball, mid, budget, stop)?;
        let halves = piece > rho && x < mid && mid < y;
        match read {
            Some((theta, wide)) if wide <= FINE || !halves => {
                least = least.min(fmath::sin(theta) * (1.0 - gamma(4)));
            }
            _ if halves => {
                stack.push((mid, y));
                stack.push((x, mid));
            }
            _ => return Ok(None),
        }
    }
    Ok((least.is_finite() && least > 0.0).then_some(least))
}

/// How `own` and `other` cross at every point of both within `ball` of `centre` joined there to
/// the section's trace, `mid` a parameter of the section's piece in the ball: a lower
/// bound of the angle between them (above zero, below a quarter turn) and the two normal
/// spreads together; `None` where either surface has no box or normal there, or no angle is
/// proved.
fn crossing(
    own: Wall<'_>,
    other: Wall<'_>,
    centre: Point3,
    ball: f64,
    mid: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, BooleanError> {
    let (Some((bo, _)), Some((bx, axis))) = (
        ball_uv(own, centre, ball, mid, budget, stop)?,
        ball_uv(other, centre, ball, mid, budget, stop)?,
    ) else {
        return Ok(None);
    };
    let mut none = |_: Extent2d| false;
    let (Some([_, spread]), Some([lo, hi])) = (
        other
            .surface
            .normal_angle_over(bx, axis, &mut none, budget, stop)
            .map_err(|e| other.failed(e))?,
        own.surface
            .normal_angle_over(bo, axis, &mut none, budget, stop)
            .map_err(|e| own.failed(e))?,
    ) else {
        return Ok(None);
    };
    // `own`'s normals as lines against `other`'s axis, less `other`'s spread about it
    let theta = lo.min(PI - hi) * (1.0 - gamma(8)) - gamma(8) - spread;
    let wide = (hi - lo) + spread;
    Ok((theta > 0.0 && theta < FRAC_PI_2).then_some((theta, wide)))
}

/// The uv box of `on`'s surface that holds every point of it within `ball` of `centre` joined there to
/// the section's trace, and the unit normal at the foot ([`Wall::foot`]): [`general::ball_cover`]
/// about the foot, its reach the ball plus the foot's distance from `centre`.
///
/// The trace over the section's piece is a connected curve on the surface that stays in the ball
/// ([`Wall::traced`]), and its own parameters at `mid` are proved in the box ([`Wall::on_trace`]), so
/// the box holds all of it, and what is joined to it. `None` where they are not proved there.
fn ball_uv(
    on: Wall<'_>,
    centre: Point3,
    ball: f64,
    mid: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent2d, Vec3)>, BooleanError> {
    let s = on.surface;
    let Some(foot) = on.foot(centre, mid, budget, stop)? else {
        return Ok(None);
    };
    let reach = (ball + s.point(foot).distance(centre)) * (1.0 + gamma(8));
    let (Some(bx), Some(n)) = (
        general::ball_cover(s, foot, reach, None),
        s.normal(foot, [Approach::Above; 2]),
    ) else {
        return Ok(None);
    };
    Ok(on.on_trace(bx, mid).then(|| (bx, Vec3::from(n))))
}

/// A face's surface as the proof reads it, with where its failures are reported.
#[derive(Clone, Copy)]
struct Wall<'s> {
    surface: &'s Surface,
    side: Side,
    face: FaceId,
    /// The section's pcurve on the surface, on the section's own parameter, and how far the
    /// surface along it may stand from the section, where the section has them.
    trace: Option<(&'s Curve2, f64)>,
}

impl Wall<'_> {
    /// Whether all of the surface in any ball about a point of it is one connected part. So it is on a
    /// plane and on a surface of a line or a circle turned about an axis it does not cross (a
    /// cylinder, a cone's nappe, a sphere, a ring or horn torus): of the points of one ring the nearer
    /// in angle is the nearer, so each point in the ball is joined there to one on the point's own
    /// meridian, and the ball cuts a line in one stretch and a circle in one arc.
    const fn one_part(&self) -> bool {
        self.surface.is_analytic()
    }

    /// Whether the part of the surface the section runs on over `t` is told from any other: there is
    /// no other ([`Self::one_part`]), or the section's trace is known over `t` to within `rho`, so
    /// it stays in the ball of a piece of the section widened by `rho`.
    fn traced(&self, t: &Extent1d, rho: f64) -> bool {
        self.one_part()
            || self.trace.is_some_and(|(p, off)| {
                let over = match p {
                    Curve2::Nurbs(n) => n.domain().min() <= t.min() && t.max() <= n.domain().max(),
                    _ => true,
                };
                over && off <= rho
            })
    }

    /// The parameters the ball about `centre` is read from: on the section's trace at `mid`, a
    /// parameter of the section's piece in the ball, or the nearest to `centre` where every point in
    /// the ball is of one part. A net's nearest point may be on another part of it, which the section
    /// does not run on.
    fn foot(
        &self,
        centre: Point3,
        mid: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, BooleanError> {
        if self.one_part() {
            let inv = self
                .surface
                .invert(centre, None, None, budget, stop)
                .map_err(|e| self.failed(e))?;
            return Ok(Some(inv.foot().at));
        }
        Ok(self.trace.map(|(p, _)| p.point(mid)))
    }

    /// Whether the exact parameters of the section's trace at `mid` are proved in `bx`: the foot is
    /// their rounding, which may stand on another part of the surface where the trace's poles are far
    /// larger than its point (t2 1258M). Both are read of one curve with no turn put on or taken off,
    /// so in one period. True where every point in the ball is of one part.
    fn on_trace(&self, bx: Extent2d, mid: f64) -> bool {
        self.one_part()
            || self.trace.is_some_and(|(p, _)| {
                let at = p.enclose_over(mid, mid);
                bx.x_min() <= at.x.lo
                    && at.x.hi <= bx.x_max()
                    && bx.y_min() <= at.y.lo
                    && at.y.hi <= bx.y_max()
            })
    }

    /// `e`, a failure of a query of this face's surface, as the stage reports it.
    const fn failed(self, e: SurfaceError) -> BooleanError {
        BooleanError::of_surface(e, self.side.operand(), self.face, NurbsSite::SeamStrip)
    }
}

/// The points that stood only for the pieces dropped inside a held touch, each the side, edge and
/// ends of one: where an edge that runs on past the other body's rim passed that rim, beside the
/// touch and no contact of its own (PF8231). Left, they would part both edges and the two solids
/// would share them. A point at a vertex of either side, on a further edge, or that anything kept
/// ends at stays. They are
/// kept in [`FaceFace::left_over`] for a second ask that opens the touch, whose mouth they bound.
fn left_over(
    points: &[Point],
    ff: &FaceFace,
    joins: &[Join],
    parted: &[(Side, EdgeId, [usize; 2])],
) -> BTreeSet<usize> {
    let mut out = BTreeSet::new();
    for &(side, edge, ends) in parted {
        for i in ends {
            let Some(p) = points.get(i) else {
                continue;
            };
            let [mine, theirs] = [side, side.other()].map(|s| p.on.get(idx(s)));
            // One edge of the side, the dropped piece's for its own, and no vertex.
            let crosses = |on: &Vec<On>, of: Option<EdgeId>| {
                let mut edges = on.iter().filter(|x| !matches!(x, On::Face { .. }));
                let one = edges.next().is_some_and(
                    |x| matches!(x, On::Edge { edge, .. } if of.is_none_or(|e| e == *edge)),
                );
                one && edges.next().is_none()
            };
            let crossed = mine.is_some_and(|on| crosses(on, Some(edge)))
                && theirs.is_some_and(|on| crosses(on, None));
            let used = joins.iter().any(|j| j.from == i || j.into == i) || holds(ff, i);
            if crossed && !used {
                out.insert(i);
            }
        }
    }
    out
}

/// Joins the points of `joins` (each `from` into its `into`), drops the sections `dropped` and the
/// points `gone`, which nothing in `ff` ends at, and renumbers every index in `ff`; pieces both of
/// whose ends join into one point go.
pub(crate) fn apply(
    points: &mut Vec<Point>,
    ff: &mut FaceFace,
    joins: &[Join],
    dropped: &[usize],
    gone: &BTreeSet<usize>,
) {
    let mut into: BTreeMap<usize, usize> = BTreeMap::new();
    for j in joins {
        into.insert(j.from, j.into);
    }
    // the gaps the joins record
    for j in joins {
        let (Some(f), Some(t)) = (points.get(j.from), points.get(j.into)) else {
            continue;
        };
        let by = f.gap + f.at.distance(t.at);
        if let Some(t) = points.get_mut(j.into) {
            t.gap = t.gap.max(by);
        }
    }
    // the new number of each kept point
    let mut renumber = vec![None; points.len()];
    let mut n = 0;
    for (i, slot) in renumber.iter_mut().enumerate() {
        if !into.contains_key(&i) && !gone.contains(&i) {
            *slot = Some(n);
            n += 1;
        }
    }
    let to = |i: usize| -> Option<usize> {
        let j = into.get(&i).copied().unwrap_or(i);
        renumber.get(j).copied().flatten()
    };
    let pairs: BTreeSet<[usize; 2]> = joins
        .iter()
        .map(|j| [j.from.min(j.into), j.from.max(j.into)])
        .collect();
    let joined_pair = |a: usize, b: usize| pairs.contains(&[a.min(b), a.max(b)]);
    let mut k = 0;
    ff.sections.retain(|_| {
        let keep = !dropped.contains(&k);
        k += 1;
        keep
    });
    ff.sections
        .retain(|s| !s.ends.is_some_and(|[a, b]| joined_pair(a, b)));
    for s in &mut ff.sections {
        if let Some([a, b]) = s.ends {
            s.ends = to(a).zip(to(b)).map(|(a, b)| [a, b]);
        }
    }
    ff.lying.retain(|l| !joined_pair(l.ends[0], l.ends[1]));
    for l in &mut ff.lying {
        if let (Some(a), Some(b)) = (to(l.ends[0]), to(l.ends[1])) {
            l.ends = [a, b];
        }
    }
    for t in &mut ff.touches {
        t.point = t.point.and_then(to);
    }
    for i in (ff.dips.iter_mut().map(|d| &mut d.point))
        .chain(ff.shared_corners.iter_mut().map(|(_, i)| i))
    {
        if let Some(n) = to(*i) {
            *i = n;
        }
    }
    let mut i = 0;
    points.retain(|_| {
        let keep = !into.contains_key(&i) && !gone.contains(&i);
        i += 1;
        keep
    });
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use scx_brep::{Brep, Document};
    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Plane;
    use scx_testkit::bodies::made::{Hole, plate};
    use scx_testkit::bodies::net_tube;
    use scx_testkit::data::slowed_net;

    use super::*;

    /// A plate with 200 round holes.
    fn holed() -> Brep {
        let holes: Vec<Hole> = (0..200)
            .map(|i| Hole {
                centre: [f64::from(i % 20) + 0.5, f64::from(i / 20) + 0.5],
                radius: 0.25,
            })
            .collect();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        plate(&at, [20.0, 10.0], Length::from_mm(1.0), &holes, &doc)
            .unwrap()
            .body
    }

    /// What `ask` costs is each item it looked at: that grant answers, one unit less runs out, and a stop
    /// that is set cancels it.
    fn costs<T: PartialEq + core::fmt::Debug>(
        ask: impl Fn(&mut Budget, &Stop) -> Result<T, BooleanError>,
        want: &T,
    ) -> u64 {
        let mut budget = Budget::unlimited();
        assert_eq!(&ask(&mut budget, &Stop::new()).unwrap(), want);
        let cost = budget.used();
        assert_eq!(&ask(&mut Budget::new(cost), &Stop::new()).unwrap(), want);
        let short = ask(&mut Budget::new(cost - 1), &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let late = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(late, Err(BooleanError::Cancelled)), "{late:?}");
        cost
    }

    /// PF12231: on a face with many holes the walks that look for a seam's use, and for the edge that a
    /// point's face holds, are paid for by the use: the last one, a miss, and a grant a unit short.
    #[test]
    fn a_seam_s_walks_over_a_face_with_many_holes_are_paid_for() {
        let body = holed();
        let face = (body.faces()).max_by_key(|f| f.loops().count()).unwrap();
        let uses: Vec<EdgeId> = (face.loops().flat_map(scx_brep::Loop::uses))
            .map(|u| u.record().edge)
            .collect();
        let n = uses.len() as u64;
        assert!(n >= 200, "{n}");
        let last = *uses.last().unwrap();
        let off = (body.edges().map(scx_brep::Edge::id))
            .find(|e| !uses.contains(e))
            .unwrap();
        let t = Extent1d::new(0.0, 1.0).unwrap();
        // a circle's image is no line, so both are `None`: every use is looked at, hit or not
        for edge in [last, off] {
            let ask = |b: &mut Budget, s: &Stop| seam_line(face, edge, t, b, s);
            assert_eq!(costs(ask, &None), n);
        }
        let point = |on: On| Point {
            at: Point3::ORIGIN,
            anchor: None,
            gap: 0.0,
            on: [vec![on], Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let ops = Operands { a: &body, b: &body };
        let from = point(On::Face {
            face: face.id(),
            uv: Point2::new(0.0, 0.0),
        });
        for (edge, want) in [(last, true), (off, false)] {
            let into = point(On::Edge { edge, t: 0.0 });
            let ask = |b: &mut Budget, s: &Stop| covered_paid(ops, &from, &into, b, s);
            // the pair, and the uses
            assert_eq!(costs(ask, &want), n + 1);
        }
    }

    /// Whether the joined point would cut a face along its border is asked on the caller's work and stop,
    /// wherever a seam's piece is read beside a section or beside the piece across an edge.
    #[test]
    fn what_a_joined_point_is_asked_is_paid_for() {
        let body = holed();
        let face = (body.faces()).max_by_key(|f| f.loops().count()).unwrap();
        let uses = face.loops().flat_map(scx_brep::Loop::uses);
        let on_face: BTreeSet<EdgeId> = uses.map(|u| u.record().edge).collect();
        let n = face.loops().flat_map(scx_brep::Loop::uses).count() as u64;
        let edge = (body.edges().map(scx_brep::Edge::id))
            .find(|e| !on_face.contains(e))
            .unwrap();
        let point = |on: On| Point {
            at: Point3::ORIGIN,
            anchor: None,
            gap: 0.0,
            on: [vec![on], Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let inner = point(On::Face {
            face: face.id(),
            uv: Point2::new(0.0, 0.0),
        });
        let rim = point(On::Edge { edge, t: 0.0 });
        // 0 and 1 in the face, 2 and 3 on an edge that is not one of its own: each use is looked at
        let points = [inner.clone(), inner, rim.clone(), rim];
        let ops = Operands { a: &body, b: &body };
        let faces = [face.id(); 2];
        let s = Section {
            faces,
            curve: Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
            t: Extent1d::new(0.0, 1.0).unwrap(),
            contact: Contact::Transversal,
            ends: Some([0, 1]),
            pcurves: [None, None],
            stated: None,
            gaps: [None, None],
            near: Length::ZERO,
            near_faces: false,
            sampled: None,
        };
        let seam = piece(0, 0, [2, 3]);
        let joined = |b: &mut Budget, stop: &Stop| {
            let found = strip(ops, &points, &s, [0, 1], &seam, Side::A, faces, b, stop);
            found.map(|j| j.is_some())
        };
        assert_eq!(costs(joined, &false), n + 1);
        let across = FaceFace {
            lying: vec![piece(0, 0, [0, 2])],
            ..FaceFace::default()
        };
        let crossed = |b: &mut Budget, stop: &Stop| {
            let (mut points, mut ff) = (points.to_vec(), across.clone());
            let none = BTreeSet::new();
            one_crossing(
                ops,
                &mut points,
                &mut ff,
                &none,
                &mut Tight::default(),
                b,
                stop,
            )?;
            Ok(points.len())
        };
        assert_eq!(costs(crossed, &4), n + 1);
    }

    /// The stop is looked at again after each block of a walk.
    #[test]
    fn a_stop_set_on_the_way_ends_a_walk_at_the_next_block() {
        let (stop, mut seen) = (Stop::new(), 0);
        let mut budget = Budget::unlimited();
        let out = looked(0..10 * BLOCK, &mut budget, &stop, |_| {
            seen += 1;
            stop.set();
            false
        });
        assert!(matches!(out, Err(BooleanError::Cancelled)), "{out:?}");
        assert_eq!(seen, BLOCK);
    }

    /// The nearest copy is the same one from either use of the seam, a period apart, and none is taken
    /// half a period off.
    #[test]
    fn a_foot_half_a_period_off_the_seam_has_no_nearest_copy() {
        let d = ParamDomain::periodic(1.0, 0.0).unwrap();
        for (x, off) in [(0.01, 0.01), (0.99, -0.01), (0.49, 0.49), (0.51, -0.49)] {
            for to in [0.0, 1.0] {
                let got = nearest_copy(d, x, to).unwrap();
                assert!((got - to - off).abs() < 1e-12, "{x} {to}: {got}");
            }
        }
        for x in [0.5, 0.5_f64.next_up(), 0.5_f64.next_down()] {
            assert_eq!([0.0, 1.0].map(|to| nearest_copy(d, x, to)), [None, None]);
        }
    }

    /// A seam's two uses give one box and one answer in whichever order they are listed, at the domain's ends
    /// and away from them, and beside the tie.
    #[test]
    fn a_seam_s_uses_are_answered_alike_in_either_order() {
        let d = ParamDomain::periodic(1.0, 0.0).unwrap();
        let at = |x: f64| Extent2d::hull([Point2::new(x, 0.0), Point2::new(x, 2.0)]);
        for (seam, x, want) in [
            (0.1, 0.599_999_999_5, None),
            (0.1, 0.599_999_998, Some(0.599_999_998)),
            (0.1, 0.600_000_002, Some(-0.399_999_998)),
            (-9e-10, 0.499_999_998_9, None),
            (-9e-10, 0.499_999_998, Some(0.499_999_998)),
            (0.0, 0.499_999_999_5, None),
            (0.0, 0.499_999_998, Some(0.499_999_998)),
        ] {
            let uses = [at(seam), at(seam + 1.0)];
            for listed in [uses, [uses[1], uses[0]]] {
                let line = lowest(&listed);
                assert_eq!(line, uses[0], "{seam}");
                let got = nearest_copy(d, x, line.unwrap().mid().x);
                assert_eq!(got.is_some(), want.is_some(), "{seam} {x}: {got:?}");
                if let (Some(got), Some(want)) = (got, want) {
                    assert!((got - want).abs() < 1e-14, "{seam} {x}: {got}");
                }
            }
        }
        // on the edge of the tie itself a rounding decides, for both orders at once
        for (seam, x) in [(0.1, 0.599_999_999), (0.999_999_999, 0.5)] {
            let [a, b] = [[seam, seam + 1.0], [seam + 1.0, seam]].map(|listed| {
                let line = lowest(&listed.map(at)).unwrap();
                nearest_copy(d, x, line.mid().x)
            });
            assert_eq!(a, b, "{seam} {x}");
        }
        assert_eq!(lowest(&[at(0.0), None]), None);
        assert_eq!(lowest(&[]), None);
    }

    /// A closed wall's seam is told at the lower of its two uses, whichever its loop has first, and each use
    /// of the face is paid for.
    #[test]
    fn a_closed_wall_s_seam_is_read_at_its_lower_use() {
        let u = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
        let points = (ring.iter())
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(2, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let cap = |z: f64, n: Vec3| Frame::new(Point3::new(0.0, 0.0, z), n, Vec3::X).unwrap();
        let doc = Document::default();
        let tube = net_tube(&net, [cap(0.0, -Vec3::Z), cap(1.0, Vec3::Z)], &doc).unwrap();
        let body = tube.finish(&doc).unwrap().0;
        let wall = (body.faces())
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let [seam] = seams_of(wall)[..] else {
            panic!("one seam")
        };
        let t = Extent1d::new(0.25, 0.75).unwrap();
        let want = Extent2d::hull([Point2::new(0.0, 0.25), Point2::new(0.0, 0.75)]);
        let ask = |b: &mut Budget, s: &Stop| seam_line(wall, seam, t, b, s);
        let n = wall.loops().flat_map(scx_brep::Loop::uses).count() as u64;
        assert_eq!(costs(ask, &want), n);
    }

    /// The stop is looked at in blocks along a long list of plain comparisons too, each one paid for.
    #[test]
    fn a_long_list_at_a_point_is_paid_for_and_stopped_in_blocks() {
        let point = |on: Vec<On>| Point {
            at: Point3::ORIGIN,
            anchor: None,
            gap: 0.0,
            on: [on, Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let body = holed();
        let ops = Operands { a: &body, b: &body };
        let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let (last, rest) = ids.split_last().unwrap();
        assert!(rest.len() > 2 * BLOCK);
        let on = |e: &EdgeId| On::Edge { edge: *e, t: 0.0 };
        let from = point(vec![on(last)]);
        for (list, want) in [(&ids[..], true), (rest, false)] {
            let into = point(list.iter().map(on).collect());
            let ask = |b: &mut Budget, s: &Stop| covered_paid(ops, &from, &into, b, s);
            assert_eq!(costs(ask, &want), list.len() as u64);
        }
        let stop = Stop::new();
        stop.set();
        for i in 0..=2 * BLOCK {
            let mut budget = Budget::unlimited();
            let out = pay(i, &mut budget, &stop);
            assert_eq!(out.is_err(), i.is_multiple_of(BLOCK), "{i}");
        }
    }

    /// The angle two surfaces cross at within a ball is no more than theirs at a ridge in it that
    /// lies past the parameters the partials at the middle ask for (row `PF7997`).
    #[test]
    fn a_crossing_s_angle_is_read_over_all_of_the_ball() {
        let net = slowed_net(5.0, |x| if (6.0..6.4).contains(&x) { 1.0 } else { 0.0 });
        let points = Net::new(net.points.len() / 2, 2, net.points).unwrap();
        let us = KnotVector::new(3, net.knots_u).unwrap();
        let vs = KnotVector::new(1, net.knots_v).unwrap();
        let ridged = NurbsSurface::new(us, vs, points, None).unwrap();
        let ridged = Surface::Nurbs(std::sync::Arc::new(ridged));
        let at = |u: f64| ridged.point(Point2::new(u, 0.0));
        // up the ridge's near side, in the ball
        let ball = 6.5;
        let steep = (120..200)
            .map(|i| 0.1 * f64::from(i))
            .filter(|&u| (at(u) - Point3::ORIGIN).length() < ball)
            .map(|u| {
                let n = ridged
                    .normal(Point2::new(u, 0.0), [Approach::Above; 2])
                    .unwrap();
                n.as_vec().dot(Vec3::X).abs()
            })
            .fold(0.0, f64::max);
        assert!(steep > 0.9, "{steep}");
        // the plane square to `x` through the middle
        let across = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let plane = Surface::Plane(Plane::new(across));
        // the section: the net's ruling through the middle
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
        let line = Curve2::Line(line);
        let wall = |surface| Wall {
            surface,
            side: Side::A,
            face: FaceId::from_raw(0),
            trace: Some((&line, 0.0)),
        };
        let mut budget = Budget::unlimited();
        let read = |own, other, budget: &mut Budget| {
            crossing(
                wall(own),
                wall(other),
                Point3::ORIGIN,
                ball,
                0.0,
                budget,
                &Stop::new(),
            )
            .unwrap()
        };
        for (own, other) in [(&plane, &ridged), (&ridged, &plane)] {
            let angle = read(own, other, &mut budget);
            assert!(
                angle.is_none_or(|(a, _)| fmath::cos(a) >= steep),
                "{angle:?}"
            );
        }
    }

    /// A net folded back over itself, its two parts 1 apart: the ball about a point nearer the upper
    /// part is read on the lower one, where the section runs. With no trace known neither is read (t2
    /// 1255E).
    #[test]
    fn a_ball_is_read_on_the_part_the_section_runs_on() {
        let us = KnotVector::new(1, vec![0.0, 0.0, 10.0, 11.0, 21.0, 21.0]).unwrap();
        let vs = KnotVector::new(1, vec![-9.0, -9.0, 9.0, 9.0]).unwrap();
        let points = [(0.0, 0.0), (10.0, 0.0), (10.0, 1.0), (0.0, 1.0)]
            .iter()
            .flat_map(|&(x, z)| [-9.0, 9.0].map(|y| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(us, vs, Net::new(4, 2, points).unwrap(), None).unwrap();
        let fold = Surface::Nurbs(std::sync::Arc::new(net));
        let line = Line2::new(Point2::new(3.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
        let line = Curve2::Line(line);
        let mut wall = Wall {
            surface: &fold,
            side: Side::A,
            face: FaceId::from_raw(0),
            trace: Some((&line, 1e-6)),
        };
        let centre = Point3::new(3.0, 0.0, 0.6);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        // the nearest point is on the upper part
        let near = fold.invert(centre, None, None, &mut budget, &stop).unwrap();
        assert!((near.foot().at.x - 18.0).abs() < 1e-9, "{near:?}");
        let (bx, _) = ball_uv(wall, centre, 0.7, 0.0, &mut budget, &stop)
            .unwrap()
            .unwrap();
        assert!(
            bx.x_min() < 3.0 && 3.0 < bx.x_max() && bx.x_max() < 10.0,
            "{bx:?}"
        );
        let t = Extent1d::new(-1.0, 1.0).unwrap();
        assert!(wall.traced(&t, 1e-6) && !wall.traced(&t, 1e-7));
        wall.trace = None;
        assert!(!wall.traced(&t, 1.0));
        assert!(
            ball_uv(wall, centre, 0.7, 0.0, &mut budget, &stop)
                .unwrap()
                .is_none()
        );
    }

    /// The section's pcurve at its middle is u = 3/8, on the upper part of a fold, but its poles are so
    /// large that the rounded point is u = 0, on the lower part: no box about that is taken for the
    /// section's part. The same trace with small poles is read (t2 1258M).
    #[test]
    fn a_trace_whose_rounded_point_is_on_another_part_is_declined() {
        // over u in [-1/8, 1/8] at z = 0, back over [1/4, 1/2] at z = 1
        let us = KnotVector::new(1, vec![-0.125, -0.125, 0.125, 0.25, 0.5, 0.5]).unwrap();
        let vs = KnotVector::new(1, vec![-9.0, -9.0, 9.0, 9.0]).unwrap();
        let points = [(-5.0, 0.0), (5.0, 0.0), (5.0, 1.0), (-5.0, 1.0)]
            .iter()
            .flat_map(|&(x, z)| [-9.0, 9.0].map(|y| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(us, vs, Net::new(4, 2, points).unwrap(), None).unwrap();
        let fold = Surface::Nurbs(std::sync::Arc::new(net));
        let trace = |poles: [f64; 4]| {
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let poles = poles.iter().map(|&u| [u, 0.0]).collect();
            Curve2::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots, poles, None).unwrap(),
            ))
        };
        let large = 72_057_594_037_927_936.0; // 2^56
        // the large terms leave nothing of the point or of its first derivative at 1/2: u = 3/8 there
        let bad = trace([2.0 * large, 1.0, -2.0 * large, 4.0 * large]);
        let good = trace([0.375; 4]);
        assert!(bad.point(0.5).x.abs() < 0.125, "{:?}", bad.point(0.5));
        let centre = fold.point(Point2::new(0.375, 0.0));
        assert!((centre.z - 1.0).abs() < 1e-12, "{centre:?}");
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut read = |trace: &Curve2| {
            let wall = Wall {
                surface: &fold,
                side: Side::A,
                face: FaceId::from_raw(0),
                trace: Some((trace, 1e-6)),
            };
            ball_uv(wall, centre, 0.2, 0.5, &mut budget, &stop).unwrap()
        };
        let (bx, _) = read(&good).unwrap();
        assert!(bx.x_min() > 0.25 && bx.x_max() < 0.5, "{bx:?}");
        let bx = read(&bad).map(|(bx, _)| bx);
        assert!(bx.is_none(), "{bx:?}");
    }

    fn piece(edge: u32, face: u32, ends: [usize; 2]) -> Lying {
        Lying {
            side: Side::A,
            edge: EdgeId::from_raw(edge),
            face: FaceId::from_raw(face),
            t: Extent1d::new(0.0, 1.0).unwrap(),
            along: None,
            ends,
        }
    }

    /// Every index moves by one map at a compaction, whether a point is joined or left out: a dip and a
    /// shared corner at a later point stay at that point, and those at a joined one go where it goes (t2
    /// 1320W).
    #[test]
    fn a_later_dip_and_corner_move_with_their_point() {
        let point = |x: f64| Point {
            at: Point3::new(x, 0.0, 0.0),
            anchor: None,
            gap: 0.0,
            on: [Vec::new(), Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let faces = [FaceId::from_raw(0); 2];
        let dip = |point: usize| crate::faceface::DipLens {
            point,
            faces,
            at: Point3::ORIGIN,
            gap: 0.0,
        };
        let wall = crate::points::SharedWall {
            corner: Side::A,
            walls: faces,
            edges: Vec::new(),
        };
        let before: Vec<Point> = [0.0, 1.0, 2.0, 3.0].map(point).to_vec();
        let ff = FaceFace {
            lying: vec![piece(0, 0, [2, 3])],
            dips: vec![dip(1), dip(3)],
            shared_corners: vec![(wall.clone(), 1), (wall, 3)],
            ..FaceFace::default()
        };
        let at = |ps: &[Point], i: usize| ps.get(i).map(|p| p.at.x);
        // 1 joined into 0
        let (mut ps, mut joined) = (before.clone(), ff.clone());
        let joins = [Join { from: 1, into: 0 }];
        apply(&mut ps, &mut joined, &joins, &[], &BTreeSet::new());
        assert_eq!(ps.len(), 3);
        let dips: Vec<_> = joined.dips.iter().map(|d| at(&ps, d.point)).collect();
        assert_eq!(dips, [Some(0.0), Some(3.0)]);
        let corners = joined.shared_corners.iter().map(|&(_, i)| at(&ps, i));
        assert_eq!(corners.collect::<Vec<_>>(), [Some(0.0), Some(3.0)]);
        assert_eq!(joined.lying[0].ends, [1, 2]);
        // 0 left out
        let (mut ps, mut left) = (before, ff);
        assert!(!holds(&left, 0) && holds(&left, 1) && holds(&left, 3));
        apply(&mut ps, &mut left, &[], &[], &BTreeSet::from([0]));
        let dips: Vec<_> = left.dips.iter().map(|d| at(&ps, d.point)).collect();
        assert_eq!(dips, [Some(1.0), Some(3.0)]);
        let corners = left.shared_corners.iter().map(|&(_, i)| at(&ps, i));
        assert_eq!(corners.collect::<Vec<_>>(), [Some(1.0), Some(3.0)]);
    }

    fn stretches(lying: &[Lying], stood: &BTreeSet<(Side, EdgeId, FaceId)>) -> Vec<Vec<usize>> {
        runs(
            lying,
            stood,
            |_, _| Ok(true),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// Two stretches of one edge on one face are read each on its own sections, whichever comes first, and
    /// a piece along a boundary edge is in neither and joins nothing (t2 1320W).
    #[test]
    fn a_stretch_without_its_own_evidence_stays() {
        // sections run on through 0 and 1, the ends of the first stretch, and none ends at the second's
        let sections = [Some([0, 8]), Some([0, 9]), Some([1, 8]), Some([1, 9])];
        let bound = Lying {
            along: Some(EdgeId::from_raw(7)),
            ..piece(0, 0, [1, 3])
        };
        let first = [piece(0, 0, [0, 2]), piece(0, 0, [2, 1])];
        let second = [piece(0, 0, [3, 4]), piece(0, 0, [4, 5])];
        let other = piece(1, 0, [2, 4]);
        for swap in [false, true] {
            let (x, y) = if swap {
                (second, first)
            } else {
                (first, second)
            };
            let lying = [x[0], y[0], bound, x[1], other, y[1]];
            let runs = stretches(&lying, &BTreeSet::new());
            let whole: Vec<Vec<usize>> = (runs.into_iter())
                .filter(|r| run_on(&lying, r, &sections, |_| Ok(false)).unwrap())
                .collect();
            let want = if swap { [1, 5] } else { [0, 3] };
            assert_eq!(whole, [want.to_vec()], "swapped {swap}");
        }
        // a piece that closes the gap makes them one stretch
        let lying = [first[0], second[0], piece(0, 0, [2, 3])];
        assert_eq!(stretches(&lying, &BTreeSet::new()), [vec![0, 1, 2]]);
        // the edge of a section joined into it stands for that crossing
        let key = (Side::A, EdgeId::from_raw(0), FaceId::from_raw(0));
        assert!(stretches(&lying, &BTreeSet::from([key])).is_empty());
    }

    /// Grouping costs a few units a piece, however many edges the pieces are of, and in whatever order one
    /// stretch's pieces come; it stops when asked to, and when its work runs out (t2 1326M).
    #[test]
    fn stretches_are_grouped_in_the_work_of_their_pieces() {
        let n = 20_000_u32;
        let apart: Vec<Lying> = (0..n)
            .map(|i| piece(i, 0, [2 * i as usize, 2 * i as usize + 1]))
            .collect();
        // one stretch, its even pieces first, then the odd ones that bridge them
        let one: Vec<Lying> = (0..n)
            .step_by(2)
            .chain((1..n).step_by(2))
            .map(|i| piece(0, 0, [i as usize, i as usize + 1]))
            .collect();
        let all = |_: Side, _: EdgeId| Ok(true);
        for (lying, count) in [(&apart, n as usize), (&one, 1)] {
            let mut budget = Budget::unlimited();
            let found = runs(lying, &BTreeSet::new(), all, &mut budget, &Stop::new()).unwrap();
            assert_eq!(found.len(), count);
            assert_eq!(found.iter().map(Vec::len).sum::<usize>(), n as usize);
            assert!(budget.used() <= 2 * u64::from(n), "{}", budget.used());
            let limit = budget.used() - 1;
            let short = runs(
                lying,
                &BTreeSet::new(),
                all,
                &mut Budget::new(limit),
                &Stop::new(),
            );
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{short:?}"
            );
            let stop = Stop::new();
            stop.set();
            let stopped = runs(
                lying,
                &BTreeSet::new(),
                all,
                &mut Budget::unlimited(),
                &stop,
            );
            assert!(
                matches!(stopped, Err(BooleanError::Cancelled)),
                "{stopped:?}"
            );
        }
        // an edge that bounds something is in no stretch, is asked for once, and costs nothing
        let asked = core::sync::atomic::AtomicUsize::new(0);
        let none = |_: Side, _: EdgeId| {
            asked.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            Ok(false)
        };
        let mut nothing = Budget::new(0);
        let found = runs(&one, &BTreeSet::new(), none, &mut nothing, &Stop::new()).unwrap();
        assert!(found.is_empty() && asked.into_inner() == 1);
        // the third piece makes one stretch of the first two; the fourth is of another face
        let lying = [
            piece(0, 0, [0, 1]),
            piece(0, 0, [2, 3]),
            piece(0, 0, [1, 2]),
            piece(0, 1, [1, 2]),
        ];
        assert_eq!(
            stretches(&lying, &BTreeSet::new()),
            [vec![0, 1, 2], vec![3]]
        );
    }

    /// A long run is not walked for the touches of other pairs. For its own it is walked and paid for piece by
    /// piece whatever the strip says, up to the first that is proved: it ends there, when the work runs
    /// out, and when asked to stop on the way (t2 1344I).
    #[test]
    fn a_run_is_walked_for_its_own_touches_alone() {
        let touch = |own: u32| Touch {
            faces: [FaceId::from_raw(own), FaceId::from_raw(0)],
            at: Point3::ORIGIN,
            point: None,
            on: [own, 0].map(|f| Entity::Face(FaceId::from_raw(f))),
            alone: false,
        };
        let n = 20_000;
        let lying: Vec<Lying> = (0..n).map(|i| piece(0, 0, [i, i + 1])).collect();
        let run: Vec<usize> = (0..n).collect();
        // the walk's answer, the work it drew and the pieces it looked at, the strip holding at piece `hit`,
        // and the stop set at piece `halt`
        let walk = |touches: &[Touch], limit: u64, hit: usize, halt: usize| {
            let (mut budget, stop, mut seen) = (Budget::new(limit), Stop::new(), 0);
            let own = |t: &Touch| t.faces[0] == FaceId::from_raw(0);
            let pieces = (&lying[..], &run[..]);
            let found = reached(touches, own, pieces, &mut budget, &stop, |_, l, _| {
                seen += 1;
                if l.ends[0] == halt {
                    stop.set();
                }
                Ok(l.ends[0] == hit)
            });
            (found, budget.used(), seen)
        };
        let others: Vec<Touch> = (1..=1_000).map(touch).collect();
        assert!(matches!(walk(&others, 0, 0, n), (Ok(false), 0, 0)));
        // its own touch after them, twice: the second is not looked at once the first has it
        let mut all = others;
        all.extend([touch(0), touch(0)]);
        let first = walk(&all, 10, 9, n);
        assert!(matches!(first, (Ok(true), 10, 10)), "{first:?}");
        let short = walk(&all, 9, 9, n);
        assert!(
            matches!(short, (Err(BooleanError::Exhausted { .. }), _, 9)),
            "{short:?}"
        );
        let none = walk(&all, u64::MAX, n, n);
        assert!(matches!(none, (Ok(false), 40_000, 40_000)), "{none:?}");
        let stopped = walk(&all, u64::MAX, n, 5);
        assert!(
            matches!(stopped, (Err(BooleanError::Cancelled), 6, 6)),
            "{stopped:?}"
        );
    }

    /// A rod standing against a block's side, its top rim's seam vertex `turn` round the wall from the ruling
    /// the two touch along, and the block's top edge at that vertex's height. With `slope` the rod's top is
    /// cut along a plane that rises toward the block by it: an ellipse that meets the edge's height at the
    /// vertex and again as far the other side of the ruling, and stands over it between. Whether the vertex
    /// is taken for the rims' touch at `-turn` (the ellipse) or on the ruling (a flat top), and the largest
    /// distance of the rim from the edge between the two.
    fn rod_against_a_block(
        slope: f64,
        turn: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> (Result<bool, BooleanError>, bool, f64) {
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{block, cylinder};
        let (doc, mm) = (Document::default(), Length::from_mm);
        let seam = Vec3::new(fmath::sin(turn), fmath::cos(turn), 0.0);
        let stand = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
        let mut rod = cylinder(
            &stand,
            mm(2.0),
            mm(if slope > 0.0 { 80.0 } else { 30.0 }),
            &doc,
        )
        .unwrap()
        .body;
        let mut high = 30.0;
        if slope > 0.0 {
            let up = Vec3::new(0.0, -slope, 1.0);
            let up = up * (1.0 / up.length());
            let out = up.cross(Vec3::X);
            let low = Point3::new(0.0, 0.0, 30.0) - Vec3::X * 50.0 - out * 100.0;
            let tool = block(
                &Frame::new(low, up, Vec3::X).unwrap(),
                [mm(100.0), mm(200.0), mm(200.0)],
                &doc,
            )
            .unwrap()
            .body;
            let op = crate::BooleanOp::Subtract;
            rod = crate::boolean(&rod, &tool, op, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            high += slope * 2.0 * fmath::cos(turn);
        }
        let low = Frame::new(Point3::new(-10.0, 2.0, high - 20.0), Vec3::Z, Vec3::X).unwrap();
        let wall = block(&low, [mm(20.0), mm(10.0), mm(20.0)], &doc)
            .unwrap()
            .body;
        let ops = Operands { a: &rod, b: &wall };
        let at = Point3::new(2.0 * seam.x, 2.0 * seam.y, high);
        let near = |p: Point3, q: Point3| p.distance(q) < 1e-9;
        let v = rod.vertices().find(|v| near(v.point(), at)).unwrap();
        let rim = (v.edges()).find(|e| e.ends()[0] == e.ends()[1]).unwrap();
        let curve = |e: scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, .. } => curve.clone(),
            EdgeShape::Collapsed => unreachable!(),
        };
        let edge = (wall.edges())
            .find(|e| {
                let mid = e.ends().map(|v| wall.vertex(v).unwrap().point());
                near(mid[0].midpoint(mid[1]), Point3::new(0.0, 2.0, high))
            })
            .unwrap();
        let (round, line) = (curve(rim), curve(edge));
        let t = |c: &Curve, p: Point3| c.invert(p, None).unwrap().foot().at;
        let meet = if slope > 0.0 {
            Point3::new(-at.x, at.y, high)
        } else {
            Point3::new(0.0, 2.0, high)
        };
        let point = |at: Point3, on: [On; 2], tangent: bool| Point {
            at,
            anchor: None,
            gap: 0.0,
            on: on.map(|o| vec![o]),
            tangent,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let [r, o, u] = [t(&round, meet), t(&line, meet), t(&line, at)];
        let on = |edge: EdgeId, t: f64| On::Edge { edge, t };
        let points = [
            point(at, [On::Vertex(v.id()), on(edge.id(), u)], false),
            point(meet, [on(rim.id(), r), on(edge.id(), o)], true),
        ];
        let own = (rod.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let far = (edge.fins().map(|f| f.face))
            .find(|&f| {
                let n = wall
                    .face(f)
                    .unwrap()
                    .surface()
                    .normal(Point2::ORIGIN, [Approach::Above; 2]);
                Vec3::from(n.unwrap()).dot(Vec3::Y).abs() > 0.5
            })
            .unwrap();
        let faces = [own, far];
        let touch = Touch {
            faces,
            at: Point3::new(0.0, 2.0, high - 5.0),
            point: None,
            on: faces.map(Entity::Face),
            alone: true,
        };
        let (kisses, ff) = (Kisses::of(&points), FaceFace::default());
        let found = rim_end(ops, &points, &kisses, &ff, &touch, 0, budget, stop);
        // the vertex's parameter on the rim, the short way from the meeting
        let whole = 2.0 * PI;
        let end = t(&round, at);
        let end = end + whole * ((r - end) / whole).round();
        let mut free = Budget::unlimited();
        let arcs = arcs_together(
            [&round, &line],
            [r, o],
            [end, u],
            1e-5,
            &mut free,
            &Stop::new(),
        );
        let off = (0..=100)
            .map(|i| {
                let p = round.point(r + (end - r) * f64::from(i) / 100.0);
                fmath::hypot(p.y - 2.0, p.z - high)
            })
            .fold(0.0, f64::max);
        (found, arcs.unwrap(), off)
    }

    /// The end of a seam goes with its rim's touch only where the two rims stay together between the two: a
    /// circle does, near its touch; a sloping cut's ellipse meets the other rim again at the same height and
    /// stands `9e-5` over it between (t2 1326M).
    #[test]
    fn a_rim_that_leaves_and_comes_back_keeps_its_seam_s_end() {
        let free = Budget::unlimited;
        let go = Stop::new();
        // 9e-6 off the edge at the vertex, and no further between
        let (found, arcs, off) = rod_against_a_block(0.0, 3e-3, &mut free(), &go);
        assert!(found.unwrap() && arcs && off < 1e-5, "{off}");
        // the vertex 1e-4 off
        let (found, arcs, off) = rod_against_a_block(0.0, 1e-2, &mut free(), &go);
        assert!(!found.unwrap() && !arcs && off > 5e-5, "{off}");
        let (found, arcs, off) = rod_against_a_block(10.0, 3e-3, &mut free(), &go);
        assert!(!found.unwrap() && !arcs && off > 5e-5, "{off}");
        // the search is charged, and stops
        let (short, ..) = rod_against_a_block(0.0, 3e-3, &mut Budget::new(4), &go);
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let (stopped, ..) = rod_against_a_block(0.0, 3e-3, &mut free(), &stop);
        assert!(
            matches!(stopped, Err(BooleanError::Cancelled)),
            "{stopped:?}"
        );
    }
}
