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
//!    [`general::ball_box`]); the width `band / sin theta` is proved once it is within `rho`.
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
use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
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
                .filter(|l| l.side == side && l.face == other)
                .peekable();
            if lying.peek().is_none() {
                continue;
            }
            let Some(face) = ops.of(side).face(own) else {
                continue;
            };
            let seams = seams_of(face);
            for l in lying.filter(|l| seams.contains(&l.edge)) {
                let used = |i: usize| joins.iter().any(|j| j.from == i || j.into == i);
                if [r0, r1, l.ends[0], l.ends[1]].into_iter().any(used) {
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
    if joins.is_empty() {
        return Ok(());
    }
    apply(points, ff, &joins, &dropped);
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
    let walls = [
        Wall {
            surface: fo.surface(),
            side,
            face: own,
        },
        Wall {
            surface: fx.surface(),
            side: side.other(),
            face: other,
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
/// lie (the pin's `seam_strip_width` through `sweep_intersection_reach` and `reach_of`).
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
/// within `rho` of `curve` over `t` (the pin's `least_crossing_sine`). The curve is cut at
/// its hull breaks into pieces, each in a ball ([`Curve::piece_ball`]) widened by `rho`;
/// over each ball the angle is read from each surface's normals over the uv box that holds
/// the surface's points in that ball ([`general::ball_box`] about the foot of the ball's
/// centre, its reach the ball plus the foot's distance): [`Surface::normal_angle_over`]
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
        let read = crossing(own, other, centre, ball, budget, stop)?;
        let mid = 0.5 * (x + y);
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

/// How `own` and `other` cross at every point of both within `ball` of `centre`: a lower
/// bound of the angle between them (above zero, below a quarter turn) and the two normal
/// spreads together; `None` where either surface has no box or normal there, or no angle is
/// proved.
fn crossing(
    own: Wall<'_>,
    other: Wall<'_>,
    centre: Point3,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, BooleanError> {
    let (Some((bo, _)), Some((bx, axis))) = (
        ball_uv(own, centre, ball, budget, stop)?,
        ball_uv(other, centre, ball, budget, stop)?,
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

/// The uv box of `s` that holds every point of it within `ball` of `centre`, and the unit
/// normal at the foot of `centre`: [`general::ball_box`] about the foot, its reach the ball
/// plus the foot's distance from `centre`.
fn ball_uv(
    on: Wall<'_>,
    centre: Point3,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent2d, Vec3)>, BooleanError> {
    let s = on.surface;
    let inv = s
        .invert(centre, None, None, budget, stop)
        .map_err(|e| on.failed(e))?;
    let foot = inv.foot();
    let reach = (ball + foot.distance) * (1.0 + gamma(4));
    let (Some(bx), Some(n)) = (
        general::ball_box(s, foot.at, reach),
        s.normal(foot.at, [Approach::Above; 2]),
    ) else {
        return Ok(None);
    };
    Ok(Some((bx, Vec3::from(n))))
}

/// A face's surface as the proof reads it, with where its failures are reported.
#[derive(Clone, Copy)]
struct Wall<'s> {
    surface: &'s Surface,
    side: Side,
    face: FaceId,
}

impl Wall<'_> {
    /// `e`, a failure of a query of this face's surface, as the stage reports it.
    const fn failed(self, e: SurfaceError) -> BooleanError {
        BooleanError::of_surface(e, self.side.operand(), self.face, NurbsSite::SeamStrip)
    }
}

/// Joins the points of `joins` (each `from` into its `into`), drops the sections `dropped`,
/// and renumbers every index in `ff`; pieces both of whose ends join into one point go.
fn apply(points: &mut Vec<Point>, ff: &mut FaceFace, joins: &[Join], dropped: &[usize]) {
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
        if !into.contains_key(&i) {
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
    let mut i = 0;
    points.retain(|_| {
        let keep = !into.contains_key(&i);
        i += 1;
        keep
    });
}
