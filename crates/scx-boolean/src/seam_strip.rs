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

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_ssi::general;
use scx_surface::{Surface, SurfaceError};

use crate::contact::On;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::{FaceFace, Lying, Section, curve_failed};
use crate::geom::{Operands, Side, recorded};
use crate::points::Point;

/// A section's end joined to a seam piece's end: the point `from` goes into `into`.
#[derive(Debug, Clone, Copy)]
struct Join {
    from: usize,
    into: usize,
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
                    if let Some(found) = touch_strip(ops, points, &ff.lying, line, li, [own, other])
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
                    break 'side;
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
    if joins.is_empty() && gone.is_empty() {
        return Ok(());
    }
    ff.left_over = gone
        .iter()
        .filter_map(|&i| points.get(i).cloned())
        .collect();
    apply(points, ff, &joins, &dropped, &gone);
    Ok(())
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
    let [q0, q1] = l.ends;
    if q0 == q1 || r.contains(&q0) || r.contains(&q1) {
        return Ok(None);
    }
    let pt = |i: usize| points.get(i);
    let (Some(p0), Some(p1), Some(e0), Some(e1)) = (pt(r[0]), pt(r[1]), pt(q0), pt(q1)) else {
        return Ok(None);
    };
    // the pairing of the section's ends with the seam piece's: the nearer one
    let straight = p0.at.distance(e0.at) + p1.at.distance(e1.at);
    let crossed = p0.at.distance(e1.at) + p1.at.distance(e0.at);
    let pairs = if straight <= crossed {
        [(r[0], p0, q0, e0), (r[1], p1, q1, e1)]
    } else {
        [(r[0], p0, q1, e1), (r[1], p1, q0, e0)]
    };
    // 5: the joined point is the seam's end, cutting nothing twice
    if !pairs.iter().all(|(_, f, _, t)| covered(ops, f, t)) {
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
/// pass through no entity its seam end does not (step 5 of the module docs), so the pair's
/// stretch runs along an entity both lie on; a lying line's end is on its own seam, which
/// bounds the wall the stretch lies in, and the stretch, where there is one, is itself a
/// lying piece. The same up-front choice as the crossing's strip: nothing is built twice.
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
    let [q0, q1] = l.ends;
    if q0 == q1 || r[0] == r[1] || r.contains(&q0) || r.contains(&q1) {
        return None;
    }
    let pt = |i: usize| points.get(i);
    let (p0, p1, e0, e1) = (pt(r[0])?, pt(r[1])?, pt(q0)?, pt(q1)?);
    let straight = p0.at.distance(e0.at) + p1.at.distance(e1.at);
    let crossed = p0.at.distance(e1.at) + p1.at.distance(e0.at);
    let pairs = if straight <= crossed {
        [(r[0], p0, q0, e0), (r[1], p1, q1, e1)]
    } else {
        [(r[0], p0, q1, e1), (r[1], p1, q0, e0)]
    };
    if matches!(line, Line::Section(_)) && !pairs.iter().all(|(_, f, _, t)| covered(ops, f, t)) {
        return None;
    }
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
/// one of them, on each side (module docs, 5).
fn covered(ops: Operands<'_>, from: &Point, into: &Point) -> bool {
    Side::BOTH.into_iter().all(|side| {
        let (Some(mine), Some(theirs)) = (from.on.get(idx(side)), into.on.get(idx(side))) else {
            return false;
        };
        let body = ops.of(side);
        mine.iter().all(|m| {
            theirs.iter().any(|t| match (*m, *t) {
                (On::Vertex(v), On::Vertex(w)) => v == w,
                (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) => e == g,
                (On::Edge { edge: e, .. }, On::Vertex(w)) => {
                    body.edge(e).is_some_and(|ed| ed.ends().contains(&w))
                }
                (On::Face { face: f, .. }, On::Face { face: g, .. }) => f == g,
                (On::Face { face: f, .. }, On::Edge { edge: g, .. }) => body
                    .face(f)
                    .is_some_and(|fc| fc.loops().any(|l| l.uses().any(|u| u.record().edge == g))),
                (On::Face { face: f, .. }, On::Vertex(w)) => body.face(f).is_some_and(|fc| {
                    fc.loops().any(|l| {
                        l.uses().any(|u| {
                            body.edge(u.record().edge)
                                .is_some_and(|ed| ed.ends().contains(&w))
                        })
                    })
                }),
                _ => false,
            })
        })
    })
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
        matches!(
            self.surface,
            Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
        )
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
            let used = joins.iter().any(|j| j.from == i || j.into == i)
                || ff.lying.iter().any(|l| l.ends.contains(&i))
                || ff
                    .sections
                    .iter()
                    .any(|s| s.ends.is_some_and(|e| e.contains(&i)))
                || ff.touches.iter().any(|t| t.point == Some(i))
                || ff.dips.iter().any(|d| d.point == i);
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
fn apply(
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
    let joined_pair = |a: usize, b: usize| {
        joins
            .iter()
            .any(|j| (j.from == a && j.into == b) || (j.from == b && j.into == a))
    };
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
    for d in &mut ff.dips {
        if let Some(i) = to(d.point) {
            d.point = i;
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
    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;
    use scx_testkit::data::slowed_net;

    use super::*;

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
}
