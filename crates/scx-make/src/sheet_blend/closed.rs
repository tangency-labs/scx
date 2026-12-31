// Written for solidcorex. Apache-2.0.
//! [`blend_edges`](super::blend_edges) between two closed edges: one band all the way round.
//!
//! **Pairing.** The first rim is read from its own vertex, the way its edge runs. The second runs
//! the way round that the band itself carries over from the first ([`carried`]), from the point
//! that puts its stations closest to the first's ([`ChainLine::nearest_start`]). Both ways are read
//! and weighed alike ([`chosen`]), so which of them the edge was drawn does not decide; nor does
//! where it starts, but for a second rim with several starts equally near, of which the first met
//! is taken (a rim of two lobes over one turned by a quarter). The rims' own planes
//! ([`rings_run_against`](super::rings::rings_run_against)) are not asked: round a bend of more
//! than a right angle they say the wrong way, and the band crossed itself.
//!
//! **The seam.** The stations' last is their first, and every section and derivative is the
//! periodic cubic through them ([`section_blend_closed`](crate::section_blend_closed)): the band
//! runs on over its seam as over any other station. Its sheet has the two rims, each one closed
//! edge, and the seam between them, used from both sides.
//!
//! **Refused**, by name: a rim that turns a corner at its vertex
//! ([`SheetBlendUnsupported::ClosedCorner`]), which the periodic cubic would round off, and fewer
//! than four stations ([`SheetBlendRefusal::RingStations`]), which go round nothing; and a choice
//! the rims do not make, to within the resolution: of the way round
//! ([`SheetBlendRefusal::BothWays`]) or of the face left by ([`SheetBlendRefusal::BothFaces`]).
//! Within the resolution means: one rim moved by it as a whole or in part, its stations staying
//! paired and its directions as they are read. How far that can move each number the choice is made
//! by is bounded where it is read ([`across`], [`plane_turn`]), up to all it can be where a
//! direction is hardly there; faces that lead alike count with all they say, on either way round.
//!
//! **Not claimed.** The start is the nearest that the search meets, every station tried and the best
//! moved between its neighbours: on a rim of many turns a nearer one can lie between two others.
//!
//! **What is paid.** One grant pays for all of it, from the pairing over the frames and the sheet to
//! the seams' gaps and angles, and the stop is polled with every charge: a point of a rim
//! [`READ`] units before it is read, a unit for every 64 distances compared, before the surface
//! is made a unit for each station of both rims and again before its sheet is, and a unit for every
//! span of a rim's curve before its gap is bounded there, of which no more than [`SPANS`] are copied
//! at once.

use core::ops::RangeInclusive;
use std::borrow::Cow;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, SurfaceError};

use super::chain::{ChainLine, ChainPoint};
use super::definition::SectionBlendDefinition;
use super::edges::{BlendSide, EdgeBlend, Seam, SeamGap, piece_gap, tilt};
use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use super::rings::{ChainWay, loop_area};
use super::uses::{READ, Work};
use crate::Bound;
use crate::blend::{EndOrder, SectionFrame};

/// The fewest stations round a rim: three apart, and the first again.
const MIN_RING_STATIONS: usize = 4;
/// The stations two rims are paired at: the blend's own count within these. Fewer do not tell the
/// way round; the start is found between them, so more place it no better.
// perf: every start at a station is tried against every station, paid for by the block
const PAIRED: RangeInclusive<usize> = 33..=401;

/// Whether the side's edge is a ring: a curve whose two ends are one vertex.
pub(super) fn is_ring(side: &BlendSide<'_>) -> bool {
    side.body.edge(side.edge).is_some_and(|e| {
        let [s, t] = e.ends();
        s == t && matches!(e.shape(), EdgeShape::Curve { .. })
    })
}

/// The spans of a rim's curve its gap is bounded over at once.
const SPANS: usize = 64;

/// More than all the turns of a station round a unit vector by: some ten roundings a turn.
const ROUNDED: f64 = 1e-13;

/// The turns a section's direction is followed in, from one rim to the other.
const SECTION_STEPS: usize = 16;

/// A point of a rim and its unit tangent the way the band runs ([`ChainLine::even`]).
type Station = (Point3, Vec3);

/// The second rim run one way round, from the start nearest the first's.
struct Pairing {
    /// Between what [`carried`] lies, over every face the rims may be left by and with its doubt.
    carried: [f64; 2],
    /// The mean distance between the rims' stations.
    apart: f64,
    way: ChainWay,
    /// How each rim is left.
    left: [Left; 2],
}

/// How a rim is left ([`leaving`]): the faces beside it that lead as well to the other rim, one
/// where they don't leave it open, each with the way out across it at the rim's stations.
struct Left(Vec<(FaceId, Vec<Vec3>)>);

/// Which of the two ways round joins the rims better, by [`Pairing::carried`] and
/// [`Pairing::apart`]: the one whose way the band carries over better whatever the faces and the
/// doubt, else the one whose stations stand nearer by more than a rim shifted by `zone` makes good.
/// The same of the two in either order; `None` where neither tells them apart.
fn chosen([x, y]: [[f64; 2]; 2], apart: [f64; 2], zone: f64) -> Option<usize> {
    let nearer = apart[1] - apart[0];
    if x[0] > y[1] {
        Some(0)
    } else if y[0] > x[1] {
        Some(1)
    } else if nearer.abs() > 2.0 * zone {
        Some(usize::from(nearer < 0.0))
    } else {
        None
    }
}

/// One rim of the band.
struct Rim<'b> {
    side: BlendSide<'b>,
    line: ChainLine<'b>,
    way: ChainWay,
}

impl Rim<'_> {
    /// Station `k` of `n` round the rim the way the band runs, the last the first again.
    fn station(&self, k: usize, n: usize) -> Result<ChainPoint, SheetBlendError> {
        if k == 0 || k == n {
            return Ok(self.way.from);
        }
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let d = self.line.length() * k as f64 / n as f64;
        let from = self.way.from.along();
        self.line.exactly(if self.way.backwards {
            from - d
        } else {
            from + d
        })
    }
}

/// [`blend_edges`](super::blend_edges) for two rings ([`is_ring`]).
pub(super) fn band(
    [from, to]: [BlendSide<'_>; 2],
    stations: usize,
    crown: [f64; 2],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<EdgeBlend, SheetBlendError> {
    if stations < MIN_RING_STATIONS {
        return Err(refused(SheetBlendRefusal::RingStations { count: stations }));
    }
    band_paid(
        [from, to],
        stations,
        crown,
        *cx.doc,
        &mut Work::new(budget, cx.stop),
    )
}

/// [`band`] of a fit count of stations, paid from `work`.
fn band_paid(
    [from, to]: [BlendSide<'_>; 2],
    stations: usize,
    crown: [f64; 2],
    doc: Document,
    work: &mut Work<'_>,
) -> Result<EdgeBlend, SheetBlendError> {
    let res = doc.resolution();
    let zone = res.zone().mm();
    let (la, lb) = (ring(&from, 0, res, work)?, ring(&to, 1, res, work)?);
    let count = stations.clamp(*PAIRED.start(), *PAIRED.end());
    let wa = ChainWay {
        from: la.start()?,
        backwards: false,
    };
    let at_a = la.even_paid(wa, count, work)?;
    let mut paired = |backwards: bool| -> Result<Pairing, SheetBlendError> {
        let wb = lb.nearest_start_paid(&at_a, &[backwards], work)?;
        let at_b = lb.even_paid(wb, count, work)?;
        let left = [
            leaving(&la, wa, from.order, [&at_a, &at_b], zone, work)?,
            leaving(&lb, wb, to.order, [&at_b, &at_a], zone, work)?,
        ];
        let between = over_faces([&at_a, &at_b], &left, crown, zone, work)?;
        Ok(Pairing {
            carried: between,
            apart: mean(&at_a, &at_b, Point3::distance),
            way: wb,
            left,
        })
    };
    let ways = [paired(false)?, paired(true)?];
    let of = ways.each_ref();
    let taken = chosen(of.map(|w| w.carried), of.map(|w| w.apart), zone)
        .ok_or(refused(SheetBlendRefusal::BothWays))?;
    let [ahead, back] = ways;
    let Pairing { way: wb, left, .. } = if taken == 0 { ahead } else { back };
    // held in position alone the band is the same by any of the faces
    for (section, order) in [from.order, to.order].into_iter().enumerate() {
        if order != EndOrder::G0 && left.get(section).is_some_and(|l| l.0.len() > 1) {
            return Err(refused(SheetBlendRefusal::BothFaces { section }));
        }
    }
    let first = |l: &Left| {
        let face = l.0.first().map(|(f, _)| *f);
        face.ok_or(refused(SheetBlendRefusal::NoFace))
    };
    let [face_a, face_b] = [first(&left[0])?, first(&left[1])?];
    let rims = [
        Rim {
            line: la.left_by(face_a),
            side: from,
            way: wa,
        },
        Rim {
            line: lb.left_by(face_b),
            side: to,
            way: wb,
        },
    ];
    let mut frames = |r: &Rim<'_>| -> Result<Vec<SectionFrame>, SheetBlendError> {
        let from = &r.way.from;
        (r.line).frames_paid([from; 2], r.way.backwards, stations, [None; 2], work)
    };
    let [ra, rb] = &rims;
    let sections = vec![frames(ra)?, frames(rb)?];
    work.charge(2 * stations as u64)?;
    let (definition, blended) =
        SectionBlendDefinition::new_closed(sections, [from.order, to.order], crown)?;
    // the sheet's edges are one pass over the net each
    work.charge(2 * stations as u64)?;
    let surface = Arc::new(blended.surface);
    let made = crate::face_nurbs::nurbs_face(
        &Surface::Nurbs(Arc::clone(&surface)),
        &surface,
        &Bound::Box(surface.domain()),
        work.budget,
        doc,
    )
    .map_err(SheetBlendError::Make)?;
    work.charge(0)?;
    let tol = Accuracy::new(res.zone()).ok_or(SheetBlendError::Defect {
        why: "the resolution as an accuracy",
    })?;
    let mut seam = |r: &Rim<'_>, u: f64| -> Result<Seam, SheetBlendError> {
        Ok(Seam {
            edge: rim_at(&made.body, made.faces, u).ok_or(SheetBlendError::Defect {
                why: "a rim of the band",
            })?,
            gap: gap(&surface, r, u, stations, tol, work)?,
            angle_at_stations: angle(&surface, r, u, stations, res, work)?,
        })
    };
    let seams = [seam(ra, 0.0)?, seam(rb, 1.0)?];
    Ok(EdgeBlend {
        made,
        definition,
        through: blended.through,
        seams,
    })
}

/// The side's edge read by arc length; refused where it turns a corner at its vertex.
fn ring<'b>(
    side: &BlendSide<'b>,
    section: usize,
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<ChainLine<'b>, SheetBlendError> {
    let line = ChainLine::ring(side.body, side.edge, side.order, res, work)?;
    if !line.corners()?.is_empty() {
        return Err(SheetBlendError::Unsupported(
            SheetBlendUnsupported::ClosedCorner { section },
        ));
    }
    Ok(line)
}

/// The face beside `line` that the band continues, and the way out across it at each of the rim's
/// own stations `own`: of the faces there, the one that leads furthest towards the other rim's
/// stations `to`, summed over them all, so that no one point of the rim decides. Two lead as far
/// where a rim shifted by `zone` could turn the choice, as at a drum's edge whose flat end and wall
/// lead to a rim twice as wide at that height: then it is the one that stands most square to the
/// rim's own plane, the wall. All that stand alike there too are given. Every face is held against
/// the best, so their order says nothing.
///
/// Held in position alone, a band whose faces say no way out leaves straight for the other rim.
fn leaving(
    line: &ChainLine<'_>,
    way: ChainWay,
    order: EndOrder,
    [own, to]: [&[Station]; 2],
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Left, SheetBlendError> {
    let runs: Vec<Vec3> = own
        .iter()
        .zip(to)
        .map(|((p, _), (q, _))| (*q - *p).normalized().map_or(Vec3::ZERO, Vec3::from))
        .collect();
    let n = own.len().saturating_sub(1);
    let sign = if way.backwards { -1.0 } else { 1.0 };
    let mut outs = |face: FaceId| -> Result<Vec<Vec3>, SheetBlendError> {
        (0..own.len())
            .map(|k| {
                work.charge(READ)?;
                #[allow(clippy::cast_precision_loss)] // a count of stations
                let share = (k % n) as f64 / n as f64;
                line.out_of(
                    face,
                    &line.exactly(way.from.along() + sign * line.length() * share)?,
                )
            })
            .collect()
    };
    if let [face] = line.beside() {
        return match outs(*face) {
            Err(e) if order != EndOrder::G0 || e.ends_the_choice() => Err(e),
            read => Ok(Left(vec![(*face, read.unwrap_or(runs))])),
        };
    }
    let ring: Vec<Point3> = own.iter().map(|(p, _)| *p).collect();
    let square = loop_area(&ring).normalized().map_or(Vec3::ZERO, Vec3::from);
    let mut read: Vec<(f64, f64, FaceId, Vec<Vec3>)> = Vec::new();
    for &face in line.beside() {
        let outs = match outs(face) {
            Ok(outs) => outs,
            Err(e) if e.ends_the_choice() => return Err(e),
            Err(_) => continue,
        };
        let over = |by: &dyn Fn(usize) -> Vec3| -> f64 {
            let round = outs.iter().take(n).enumerate();
            let sum: f64 = round.map(|(k, o)| o.dot(by(k))).sum();
            #[allow(clippy::cast_precision_loss)] // a count of stations
            let mean = sum / n as f64;
            mean
        };
        let far = over(&|k| runs.get(k).copied().unwrap_or(Vec3::ZERO));
        let upright = over(&|_| square).abs();
        read.push((far, upright, face, outs));
    }
    // each of the two that are compared can be off by as much
    let even = 2.0 * mean(own, to, |p, q| turned_by(half_turn(zone, p.distance(q))));
    let level = 2.0 * turned_by(plane_turn(&ring, zone));
    let most = |of: &[(f64, f64, FaceId, Vec<Vec3>)], by: fn(&(f64, f64)) -> f64| {
        of.iter()
            .map(|(f, u, ..)| by(&(*f, *u)))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let furthest = most(&read, |r| r.0);
    read.retain(|r| furthest - r.0 <= even);
    let squarest = most(&read, |r| r.1);
    read.retain(|r| squarest - r.1 <= level);
    match line.beside().first() {
        _ if !read.is_empty() => Ok(Left(
            read.into_iter().map(|(.., f, outs)| (f, outs)).collect(),
        )),
        Some(&face) if order == EndOrder::G0 => Ok(Left(vec![(face, runs)])),
        _ => Err(refused(SheetBlendRefusal::NoFace)),
    }
}

/// Between what [`carried`] lies whichever of its faces each rim is left by, its doubt with it.
fn over_faces(
    at: [&[Station]; 2],
    [left_a, left_b]: &[Left; 2],
    crown: [f64; 2],
    zone: f64,
    work: &mut Work<'_>,
) -> Result<[f64; 2], SheetBlendError> {
    let mut between = [f64::INFINITY, f64::NEG_INFINITY];
    for (_, out_a) in &left_a.0 {
        for (_, out_b) in &left_b.0 {
            let (c, doubt) = carried(at, [out_a, out_b], crown, zone, work)?;
            between = [between[0].min(c - doubt), between[1].max(c + doubt)];
        }
    }
    Ok(between)
}

/// How well the band carries the first rim's way round over to the second's, from `-1` to `1`:
/// the first's tangent at each station, turned by the [`SECTION_STEPS`] least turns from each to the
/// next of the section's directions at evenly spaced parameters, both ends' among them, against the
/// second's, the mean over the stations. That is all it is: a number read at those directions, which
/// says nothing of how the section or the band runs between them. A tube that bends round onto
/// itself, whose two rims lie side by side in one plane, runs round them opposite ways as seen
/// from above, where one cup within another is joined at the lip the same way round; the rims'
/// planes alone don't tell the two apart.
///
/// The section is the cubic of tangents at the ends, `crown` its speeds
/// ([`section_blend`](crate::section_blend)), at every order: what a higher one adds near the ends
/// does not change which way it goes, and a band held in position alone is paired as one that
/// leaves the faces, or the inside of a bend would go to its outside there.
///
/// With it, how far it can be off where one rim is shifted by `zone` ([`across`]).
fn carried(
    [a, b]: [&[Station]; 2],
    [out_a, out_b]: [&[Vec3]; 2],
    crown: [f64; 2],
    zone: f64,
    work: &mut Work<'_>,
) -> Result<(f64, f64), SheetBlendError> {
    let n = a.len().saturating_sub(1);
    let (mut sum, mut off) = (0.0, 0.0);
    for ((p, q), outs) in a.iter().zip(b).zip(out_a.iter().zip(out_b)).take(n) {
        work.charge(1)?;
        let (c, doubt) = across([*p, *q], [*outs.0, *outs.1], crown, zone);
        sum += c;
        off += doubt;
    }
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let n = n as f64;
    Ok((sum / n, off / n))
}

/// What one station says to [`carried`], and how much that changes at most where one of the two
/// points is moved by `zone` and the directions there stay.
///
/// **The bound.** The tangent is carried along the great arcs from each direction read to the next.
/// Moving a point moves the chord and with it each place of that path by an angle [`half_turn`]
/// bounds; its two ends are the directions out of the faces, which stay. The carried tangent then
/// turns by the area between the two paths, the sum over the arcs of what each sweeps: an end moved
/// by `x` sweeps no more than `x tan(d / 2)`, `d` the most the arc is long on the way. Where that is
/// not bounded, a direction near nothing or an arc near half a turn, the part can be anything, which
/// is 2 off at most.
///
/// Rounding is in it: each direction, the ends' too, moves by what forming it rounds by beside, which
/// an arc near half a turn makes much of, and [`ROUNDED`] is for the turning itself.
fn across(
    [(p, t), (q, s)]: [Station; 2],
    [out_a, out_b]: [Vec3; 2],
    crown: [f64; 2],
    zone: f64,
) -> (f64, f64) {
    let chord = q - p;
    let speed = crown.map(|c| (1.0 + c) / 3.0);
    let sped = speed.map(f64::abs);
    let [da, db] = [out_a * speed[0], out_b * -speed[1]].map(|d| d * chord.length());
    let mut turned = t;
    // the area swept, as long as it is bounded
    let mut swept = (chord.length() > zone).then_some(ROUNDED);
    let mut from: Option<(Vec3, Option<f64>)> = None;
    for k in 0..=SECTION_STEPS {
        #[allow(clippy::cast_precision_loss)] // a few steps
        let x = k as f64 / SECTION_STEPS as f64;
        let y = 1.0 - x;
        let part = [y * (1.0 - 3.0 * x), 6.0 * x * y, x * (3.0 * x - 2.0)];
        // the cubic's derivative there, and the most it moves
        let terms = [da * part[0], chord * part[1], db * part[2]];
        let along = terms[0] + terms[1] + terms[2];
        let moved = if k == 0 || k == SECTION_STEPS {
            0.0
        } else {
            zone * (part[1] + part[0].abs() * sped[0] + part[2].abs() * sped[1])
        };
        let rounds = 16.0 * f64::EPSILON * terms.map(Vec3::length).iter().sum::<f64>();
        let moves = half_turn(moved + rounds, along.length());
        let Some(to) = along.normalized().map(Vec3::from) else {
            swept = None;
            continue;
        };
        if let Some((from, moves_from)) = from {
            let after = swung(turned, from, to);
            swept = (after.and(swept).zip(moves_from.zip(moves)))
                .and_then(|(sum, (a, b))| Some(sum + sweep(from, to, [a, b])?));
            turned = after.unwrap_or(turned);
        }
        from = Some((to, moves));
    }
    (turned.dot(s), swept.map_or(2.0, |angle| angle.min(2.0)))
}

/// The most area between the great arc from `from` to `to` and that between the two moved, by
/// angles whose halves have the tangents `moved`; `None` where the arc could come to half a turn.
fn sweep(from: Vec3, to: Vec3, [a, b]: [f64; 2]) -> Option<f64> {
    // not by the cosine, which has lost the angle near half a turn; the sum there is exact
    let half = (from - to).length() / (from + to).length();
    let more = (a + b) / (1.0 - a * b);
    let longest = (half + more) / (1.0 - half * more);
    // an angle is less than twice the tangent of its half
    (a * b < 1.0 && half * more < 1.0 && longest.is_finite()).then_some(2.0 * (a + b) * longest)
}

/// The tangent of half the most a vector of length `length` turns where it is moved by `moved`;
/// `None` where it can come to point anywhere.
fn half_turn(moved: f64, length: f64) -> Option<f64> {
    let sine = moved / length;
    (sine < 1.0).then(|| sine / (1.0 + (1.0 - sine * sine).sqrt()))
}

/// How much at most the part of a unit vector along another changes where one turns by the angle
/// whose half has the tangent `half` ([`half_turn`]).
fn turned_by(half: Option<f64>) -> f64 {
    half.map_or(2.0, |h| (2.0 * h).min(2.0))
}

/// [`half_turn`] of the plane of `ring`, the last point the first again, each point moved by `zone`:
/// its vector area changes by half of `zone` along the ring's chords from each point to the next but
/// one, and by half of `zone` squared a point. A long narrow ring has little area for its length.
fn plane_turn(ring: &[Point3], zone: f64) -> Option<f64> {
    let length: f64 = (ring.windows(2))
        .filter_map(|w| Some(w.first()?.distance(*w.get(1)?)))
        .sum();
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let moved = zone * length + 0.5 * zone * zone * ring.len() as f64;
    half_turn(moved, loop_area(ring).length())
}

/// `v` turned as the least turn from the unit vector `from` to `to` does: by half a turn about
/// `from` and half a turn about the middle of the two, which keeps `v`'s length however near they
/// are to opposite. `None` where the two are too near it to have a middle.
fn swung(v: Vec3, from: Vec3, to: Vec3) -> Option<Vec3> {
    let middle = Vec3::from((from + to).normalized()?);
    let about = |axis: Vec3, v: Vec3| axis * (2.0 * axis.dot(v)) - v;
    Some(about(middle, about(from, v)))
}

/// The mean of `of` over two rims' stations, the last, which is the first again, left out.
fn mean(a: &[Station], b: &[Station], of: impl Fn(Point3, Point3) -> f64) -> f64 {
    let n = a.len().saturating_sub(1);
    let sum: f64 = a.iter().zip(b).take(n).map(|(p, q)| of(p.0, q.0)).sum();
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let mean = sum / n as f64;
    mean
}

/// The edge of the band's face along the side `u` of its surface's square.
fn rim_at(body: &Brep, face: FaceId, u: f64) -> Option<EdgeId> {
    body.face(face)?.uses().find_map(|x| {
        let UseGeom::Pcurve { curve, interval } = x.geom() else {
            return None;
        };
        let along = |t: f64| curve.point(t).x == u;
        (along(interval.min()) && along(interval.max())).then_some(x.record().edge)
    })
}

/// The proved gap between the band's side `u` and the rim, over each run of the rim from one
/// station to the next: the two are at one point there, so the bound's correspondence starts out
/// close all the way round, also over the band's seam. The run over the rim's vertex is in two
/// pieces.
fn gap(
    surface: &NurbsSurface<3>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    tol: Accuracy,
    work: &mut Work<'_>,
) -> Result<SeamGap, SheetBlendError> {
    let vertex = r.line.start()?;
    let n = stations - 1;
    let mut worst = Length::ZERO;
    let mut from = r.way.from;
    for k in 0..n {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let [v, end] = [k, k + 1].map(|k| k as f64 / n as f64);
        work.charge(READ)?;
        let to = r.station(k + 1, n)?;
        let pieces = r.line.pieces(&from, &to, r.way.backwards)?;
        let last = pieces.len().saturating_sub(1);
        let mut at = v;
        for (i, (_, curve, over)) in pieces.into_iter().enumerate() {
            let next = if i == last {
                end
            } else {
                v + r.line.between(&from, &vertex, r.way.backwards) / r.line.length()
            };
            let ends = if r.way.backwards {
                [next, at]
            } else {
                [at, next]
            };
            match run_gap(surface, curve, over, u, ends, tol, work)? {
                SeamGap::Proved(l) if l.mm() > worst.mm() => worst = l,
                SeamGap::Proved(_) => {}
                SeamGap::Unproved => return Ok(SeamGap::Unproved),
            }
            at = next;
        }
        from = to;
    }
    Ok(SeamGap::Proved(worst))
}

/// [`piece_gap`] of one run of a rim, read from what lies along the run alone: a rim drawn with many
/// spans and a band of many stations are not copied for each of their runs. A run of more than
/// [`SPANS`] spans of the rim's curve is taken in parts, cut at its knots where the bound itself
/// cuts it, and a part paid for by its spans before it is read.
fn run_gap(
    surface: &NurbsSurface<3>,
    curve: &Curve,
    over: Extent1d,
    u: f64,
    [va, vb]: [f64; 2],
    tol: Accuracy,
    work: &mut Work<'_>,
) -> Result<SeamGap, SheetBlendError> {
    let (lo, hi) = (over.min(), over.max());
    let at = |t: f64| {
        if t >= hi {
            vb
        } else {
            va + (vb - va) * ((t - lo) / (hi - lo))
        }
    };
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let mut worst = Length::ZERO;
    let mut from = lo;
    while from < hi {
        let next = knots.partition_point(|&k| k <= from);
        let to = (knots.get(next + SPANS - 1).copied()).map_or(hi, |k| k.min(hi));
        let spans = knots.partition_point(|&k| k < to).saturating_sub(next) + 1;
        work.charge(spans as u64)?;
        let part = Extent1d::new(from, to).ok_or(SheetBlendError::Defect {
            why: "a part of a rim's run",
        })?;
        let Some(local) = local_curve(curve, part) else {
            return Ok(SeamGap::Unproved);
        };
        let v = [at(from), at(to)];
        let (low, high) = (v[0].min(v[1]), v[0].max(v[1]));
        let near = if low < high {
            surface
                .spans(ParamAxis::V, low, high)
                .map_err(SurfaceError::from)?
        } else {
            None
        };
        let near = near.as_ref().unwrap_or(surface);
        match piece_gap(near, &local, part, u, v, tol, work.budget, work.stop)? {
            SeamGap::Proved(l) if l.mm() > worst.mm() => worst = l,
            SeamGap::Proved(_) => {}
            SeamGap::Unproved => return Ok(SeamGap::Unproved),
        }
        from = to;
    }
    Ok(SeamGap::Proved(worst))
}

/// `curve` with no more to copy than `over` needs: a net curve on the knot spans `over` meets alone,
/// the same curve there, and any other as it is. `None` where `over` is past the net's domain.
fn local_curve(curve: &Curve, over: Extent1d) -> Option<Cow<'_, Curve>> {
    let Curve::Nurbs(n) = curve else {
        return Some(Cow::Borrowed(curve));
    };
    let (domain, p, knots) = (n.domain(), n.degree(), n.knots());
    if over.min() < domain.min() || over.max() > domain.max() {
        return None;
    }
    let first = knots
        .partition_point(|&k| k <= over.min())
        .checked_sub(p + 1)?;
    let end = knots.partition_point(|&k| k < over.max());
    let kept = KnotVector::new(p, knots.get(first..=end + p)?.to_vec()).ok()?;
    let local = match n.weighted_points().zip(n.weights()) {
        None => NurbsCurve::new(kept, n.points().get(first..end)?.to_vec(), None),
        Some((points, weights)) => NurbsCurve::from_homogeneous(
            kept,
            points.get(first..end)?.to_vec(),
            weights.get(first..end)?.to_vec(),
        ),
    };
    Some(Cow::Owned(Curve::Nurbs(Arc::new(local.ok()?))))
}

/// The largest angle between the band's tangent plane at `u` and the rim's face's at the stations;
/// not a number where one of them has none.
///
/// # Errors
///
/// Where the grant runs out or the caller stops alone.
fn angle(
    surface: &Arc<NurbsSurface<3>>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    match worst_tilt(surface, r, u, stations, res, work) {
        Err(e) if !e.ends_the_choice() || e.is_no_way() => Ok(f64::NAN),
        read => read,
    }
}

/// [`angle`], whatever is missing an error.
fn worst_tilt(
    surface: &Arc<NurbsSurface<3>>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    let none = refused(SheetBlendRefusal::NoSupport);
    let face = *r.line.supports().first().ok_or_else(|| none.clone())?;
    // the normal takes the face's own side also where a band held in position alone does not
    let line = ChainLine::ring(r.side.body, r.side.edge, EndOrder::G1, res, work)?.left_by(face);
    let band = Surface::Nurbs(Arc::clone(surface));
    let n = stations - 1;
    let mut worst: f64 = 0.0;
    for k in 0..n {
        work.charge(READ)?;
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let v = k as f64 / n as f64;
        let normal = band.normal(Point2::new(u, v), [Approach::Above; 2]);
        let of_band = normal.ok_or_else(|| none.clone())?;
        worst = worst.max(tilt(of_band.into(), line.normal(&r.station(k, n)?)?));
    }
    Ok(worst)
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs_surface::Net;
    use scx_surface::Cylinder;

    use super::*;

    /// The tube of radius 5 from `z` up, and its rim at the height `at`.
    fn tube(z: f64, at: f64) -> (Brep, EdgeId) {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let wall = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, TAU * 5.0, 10.0).unwrap();
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let made = crate::face(
            &Surface::Cylinder(wall),
            &Bound::Box(whole),
            &mut cx.cx(&doc),
        );
        let body = made.unwrap().body;
        let on = |e: &scx_brep::Edge<'_>| {
            let [s, t] = [e.start(), e.end()].map(|v| v.point().z);
            (s - at).abs() < 1e-9 && (t - at).abs() < 1e-9
        };
        let rim = body.edges().find(on).unwrap().id();
        (body, rim)
    }

    /// A stop that is set while the work goes on ends it at the next charge, in whichever part:
    /// while the starts at the stations are tried, while the best is moved between them, over the
    /// frames and over the seams.
    #[test]
    fn a_stop_ends_the_band_in_every_part() {
        let ((low, a), (high, b)) = (tube(-10.0, 0.0), tube(5.0, 5.0));
        let doc = Document::default();
        for stations in [33, 401] {
            let run = |at: Option<u64>| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let side = |body, edge| BlendSide {
                    body,
                    edge,
                    order: EndOrder::G1,
                };
                let mut work = Work::new(&mut budget, &stop);
                work.stop_at = at;
                let rims = [side(&low, a), side(&high, b)];
                let made = band_paid(rims, stations, [0.0; 2], doc, &mut work);
                (made, budget.used())
            };
            let (made, all) = run(None);
            made.unwrap();
            for share in 0..=40 {
                let at = (all - READ) * share / 40;
                let (made, used) = run(Some(at));
                let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
                assert_eq!(made.unwrap_err(), stopped, "{stations}: {at} of {all}");
                // where only the seams' bounds charge, they poll the stop themselves
                let next = 2 * stations as u64;
                assert!(used < at + next, "{stations}: {used} for {at} of {all}");
            }
        }
    }

    /// The two parts of the search for a start, each alone: a grant that covers the starts at the
    /// stations runs out while the best is moved, and a stop set there ends it.
    #[test]
    fn the_search_for_a_start_is_paid_and_stopped_in_both_parts() {
        let ((low, a), (high, b)) = (tube(-10.0, 0.0), tube(5.0, 5.0));
        let res = Document::default().resolution();
        for count in [33_usize, 401] {
            let (mut free, never) = (Budget::unlimited(), Stop::new());
            let mut work = Work::new(&mut free, &never);
            let [la, lb] = [(&low, a), (&high, b)]
                .map(|(body, e)| ChainLine::ring(body, e, EndOrder::G1, res, &mut work).unwrap());
            let way = ChainWay {
                from: la.start().unwrap(),
                backwards: false,
            };
            let at_a = la.even(way, count).unwrap();
            let search = |grant: u64, stop_at: Option<u64>| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.stop_at = stop_at;
                let found = lb.nearest_start_paid(&at_a, &[false], &mut work);
                (found, budget.used())
            };
            let (found, all) = search(u64::MAX, None);
            assert_eq!(found, lb.nearest_start(&at_a, &[false]));
            let n = count as u64 - 1;
            // the ring once, and every start against every station
            let tried = READ * (n + 1) + n * n.div_ceil(64);
            // then a pass over the ring at each end of the span and at least one between
            assert!(all >= tried + 3 * READ * n, "{count}: {all}");
            assert!((all - tried).is_multiple_of(READ * n), "{count}: {all}");
            assert!(search(all, None).0.is_ok());
            for at in [tried / 2, tried - 1, tried + READ * n / 2, all - 1] {
                let (short, used) = search(at, None);
                let e = short.unwrap_err();
                assert!(
                    matches!(e, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                    "{e}"
                );
                assert!(used <= at + READ, "{count}: {used} of {at}");
            }
            for at in [tried / 2, tried + READ * n / 2, all - READ] {
                let (ended, used) = search(u64::MAX, Some(at));
                let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
                assert_eq!(ended.unwrap_err(), stopped);
                assert!(used < at + READ, "{count}: {used} at {at}");
            }
        }
    }

    /// One station, and its first again to close the sum.
    fn one(p: [f64; 3], along: Vec3) -> [Station; 2] {
        [(Point3::from(p), along); 2]
    }

    fn told(a: &[Station], b: &[Station], outs: [Vec3; 2], crown: [f64; 2]) -> (f64, f64) {
        let outs = outs.map(|o| [o; 2]);
        let [oa, ob] = outs.each_ref().map(<[Vec3; 2]>::as_slice);
        super::super::uses::unpaid(|work| carried([a, b], [oa, ob], crown, ZONE, work)).unwrap()
    }

    const ZONE: f64 = 1e-5;

    /// The tangent carried over moves by more than the zone over the chord where the section turns
    /// hard; the doubt covers it.
    #[test]
    fn the_doubt_of_a_turning_section_covers_a_rim_moved_by_the_zone() {
        for (z, change) in [(0.0, 7.501_902_73e-5), (0.02, 7.389_486_35e-5)] {
            let a = one([0.0; 3], Vec3::Y);
            let of = |z: f64| {
                told(
                    &a,
                    &one([-1.0, 0.2, z], Vec3::Z),
                    [Vec3::X, Vec3::Y],
                    [0.0; 2],
                )
            };
            let ((c, doubt), (moved, _)) = (of(z), of(z + ZONE));
            assert!(
                ((moved - c).abs() - change).abs() < 1e-9,
                "{z}: {}",
                moved - c
            );
            assert!((change..1e-2).contains(&doubt), "{z}: {doubt}");
        }
    }

    /// Whatever the station, moving a point by the zone changes what it says by no more than its
    /// doubt; where the section stands still or turns right back that is all there is, and a plain
    /// station's doubt stays small.
    #[test]
    fn the_doubt_covers_every_way_a_point_moves() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)] // 32 bits
            let x = (state >> 32) as f64 / f64::from(u32::MAX);
            2.0 * x - 1.0
        };
        let (mut open, mut tight, mut closest) = (0, 0, 0.0_f64);
        for k in 0..20_000 {
            let mut way = || loop {
                let v = Vec3::new(next(), next(), next());
                if let (true, Some(u)) = (v.length() < 1.0, v.normalized()) {
                    return Vec3::from(u);
                }
            };
            let [t, s, out_a, by] = [way(), way(), way(), way()];
            // every fourth section comes back almost the way it left
            let out_b = if k % 4 == 0 {
                Vec3::from((out_a + way() * 1e-4).normalized().unwrap())
            } else {
                way()
            };
            // chords from a tenth of the zone to 10
            let size = scx_num::fmath::exp(way().x * 8.1 - 5.8);
            let to = way() * size;
            let crown = [way().x.abs(), way().x.abs()];
            let a = one([0.0; 3], t);
            let b = |v: Vec3| one([v.x, v.y, v.z], s);
            let (c, doubt) = told(&a, &b(to), [out_a, out_b], crown);
            let (moved, _) = told(&a, &b(to + by * ZONE), [out_a, out_b], crown);
            let change = (moved - c).abs();
            assert!(change <= doubt + 1e-12, "{k}: {change} of {doubt}, {size}");
            open += usize::from(doubt >= 2.0);
            tight += usize::from(doubt < 1e-2);
            if doubt < 1e-2 {
                closest = closest.max(change / doubt);
            }
        }
        assert!(open > 100 && tight > 5_000, "{open} {tight}");
        assert!(closest > 0.1, "{closest}");
    }

    /// Where the section turns back by all but nothing less than half a turn between two of its
    /// directions, the tangent is still carried over as it is, and what its doubt says holds. All in
    /// one plane here, so that it ends against the second's whatever the numbers.
    #[test]
    fn a_section_that_all_but_reverses_keeps_its_digits() {
        let score = |long: f64, y: f64| {
            let b = one([-long, y, 0.0], Vec3::Y);
            told(&one([0.0; 3], Vec3::Y), &b, [Vec3::X; 2], [0.0; 2])
        };
        let holds = |long: f64, y: f64| {
            let ((c, doubt), (moved, _)) = (score(long, y), score(long, y + 9.99e-6));
            for c in [c, moved] {
                assert!((c + 1.0).abs() <= doubt, "{long} {y}: {c}, {doubt}");
            }
            assert!(
                (moved - c).abs() <= doubt,
                "{long} {y}: {c} to {moved}, {doubt}"
            );
            doubt
        };
        // the cosine loses the first two, and the third is far enough off
        for (long, y) in [(1e5, 3.882e-4), (1e6, 0.014_361)] {
            holds(long, y);
            for y in [y, y + 9.99e-6] {
                assert!((score(long, y).0 + 1.0).abs() < 1e-9, "{long} {y}");
            }
        }
        assert!(holds(1e6, 100.0) < 1e-6);
        for long in [1.0, 1e3, 1e5, 1e6, 1e8] {
            for k in 0..=400 {
                let y = scx_num::fmath::exp(f64::from(k) * 0.08 - 28.0);
                holds(long, y);
            }
        }
    }

    /// The same out of the plane, against the exact turn: `from` nearly opposite `to`, `v` square to
    /// both stays, and `from` itself goes to `to`.
    #[test]
    fn the_least_turn_near_half_a_turn_is_a_turn() {
        assert_eq!(swung(Vec3::Y, Vec3::X, -Vec3::X), None);
        // and a station with such a turn can say anything
        let back = one([-1e8, 0.0, 0.0], Vec3::Y);
        assert!(told(&one([0.0; 3], Vec3::Y), &back, [Vec3::X; 2], [0.0; 2]).1 >= 2.0);
        for gap in [1e-12_f64, 1e-8, 1e-4, 1.0, 3.0] {
            let (s, c) = scx_num::fmath::sin_cos(gap);
            let (from, to) = (Vec3::X, Vec3::new(-c, s, 0.0));
            // `to` is itself rounded, which turns the middle by as much over the gap
            let off = 1e-14 + 4.0 * f64::EPSILON / gap;
            assert!(
                (swung(Vec3::Z, from, to).unwrap() - Vec3::Z).length() < 1e-14,
                "{gap}"
            );
            assert!(
                (swung(from, from, to).unwrap() - to).length() < off,
                "{gap}"
            );
            // square to `from` in their plane, it goes a quarter turn past `to`
            let past = Vec3::new(-s, -c, 0.0);
            assert!(
                (swung(Vec3::Y, from, to).unwrap() - past).length() < off,
                "{gap}"
            );
        }
    }

    /// Long sections that all but turn back on themselves, a little out of the plane any way: the
    /// doubt covers a point moved by the zone.
    #[test]
    fn the_doubt_holds_beside_a_reversal() {
        let (mut open, mut tight) = (0, 0);
        for long in [1.0, 1e3, 1e5, 1e6] {
            for k in 0..4_000_u32 {
                let a = f64::from(k) * 2.399_963;
                let (sin, cos) = scx_num::fmath::sin_cos(a);
                let side = scx_num::fmath::exp(f64::from(k % 400) * 0.07 - 21.0);
                let out = Vec3::new(1.0, 1e-9 * side * cos, 0.0).normalized().unwrap();
                let at = [-long, side * cos, side * sin];
                let by = Vec3::new(0.3, -sin, cos).normalized().unwrap();
                let by = Vec3::from(by) * ZONE;
                let read = |p| {
                    told(
                        &one([0.0; 3], Vec3::Y),
                        &one(p, Vec3::Z),
                        [Vec3::X, out.into()],
                        [0.0; 2],
                    )
                };
                let (c, doubt) = read(at);
                let (moved, _) = read([at[0] + by.x, at[1] + by.y, at[2] + by.z]);
                let change = (moved - c).abs();
                assert!(
                    c.abs().max(moved.abs()) <= 1.0 + 1e-12,
                    "{long} {side}: {c}"
                );
                assert!(change <= doubt, "{long} {side}: {change} of {doubt}");
                open += usize::from(doubt >= 2.0);
                tight += usize::from(doubt < 1e-2);
            }
        }
        assert!(open > 100 && tight > 100, "{open} {tight}");
    }

    /// The plane of a long narrow ring turns by the zone over its width, not over its length; one
    /// narrower than the zone has none to speak of.
    #[test]
    fn the_plane_of_a_narrow_ring_turns_by_its_width() {
        let ring = |wide: f64, up: f64| {
            [
                [0.0, 0.0, 0.0],
                [100.0, 0.0, 0.0],
                [100.0, wide, up],
                [0.0, wide, up],
                [0.0; 3],
            ]
            .map(Point3::from)
        };
        let normal = |wide, up| Vec3::from(loop_area(&ring(wide, up)).normalized().unwrap());
        let turned = (normal(0.01, ZONE) - normal(0.01, 0.0)).length();
        assert!((turned - 1e-3).abs() < 1e-6, "{turned}");
        let allowed = turned_by(plane_turn(&ring(0.01, 0.0), ZONE));
        assert!((turned..4.0 * turned).contains(&allowed), "{allowed}");
        // and with its corners rounded a little
        let rounded: Vec<Point3> = ring(0.01, 0.0)
            .windows(2)
            .flat_map(|w| [w[0].lerp(w[1], 1e-5), w[0].lerp(w[1], 1.0 - 1e-5)])
            .collect();
        let rounded = [rounded.clone(), rounded[..1].to_vec()].concat();
        assert!(turned_by(plane_turn(&rounded, ZONE)) >= turned);
        assert!(turned_by(plane_turn(&ring(1e-6, 0.0), ZONE)) >= 2.0);
        assert!(turned_by(plane_turn(&ring(100.0, 0.0), ZONE)) < 1e-6);
    }

    /// Two faces that lead alike count with all both say: neither their order nor the one met first
    /// decides the way round, also where it is the losing way that has them.
    #[test]
    fn faces_that_lead_alike_do_not_choose_the_way_by_their_order() {
        let face = |i: usize| {
            let (body, _) = tube(0.0, 0.0);
            let mut ids = body.faces().map(scx_brep::Face::id).cycle();
            ids.nth(i).unwrap()
        };
        let (a, b) = (one([0.0; 3], Vec3::Y), one([1.0, 0.0, 1.0], Vec3::Y));
        let [out, other] = [Vec3::X, Vec3::Y].map(|o| (face(0), vec![o; 2]));
        let single = Left(vec![(face(0), vec![Vec3::Z; 2])]);
        let of = |faces: Vec<_>| {
            let left = [Left(faces), Left(single.0.clone())];
            super::super::uses::unpaid(|w| over_faces([&a, &b], &left, [0.0; 2], ZONE, w)).unwrap()
        };
        let [x, y] = [of(vec![out.clone()]), of(vec![other.clone()])];
        let both = [of(vec![out.clone(), other.clone()]), of(vec![other, out])];
        assert_eq!(both[0], both[1]);
        assert_eq!(both[0], [x[0].min(y[0]), x[1].max(y[1])]);
        let (low, high) = if x[1] < y[0] { (x, y) } else { (y, x) };
        assert!(low[1] < high[0], "{x:?} {y:?}");
        // another way between the two: by either face alone it wins or loses
        let mid = 0.5 * (low[1] + high[0]);
        let way = [mid, mid];
        let near = [1.0, 1.0];
        assert_eq!(chosen([way, low], near, ZONE), Some(0));
        assert_eq!(chosen([way, high], near, ZONE), Some(1));
        assert_eq!(chosen([way, both[0]], near, ZONE), None);
        assert_eq!(chosen([both[0], way], near, ZONE), None);
        assert_eq!(chosen([way, both[0]], [2.0, 1.0], ZONE), Some(1));
        assert_eq!(chosen([both[0], way], [1.0, 2.0], ZONE), Some(0));
    }

    /// A straight side of a band of 32 runs against a net of 64 spans and of 10,000 along it, and
    /// half a millimetre beside: each run copies what lies along it alone and pays for that first.
    #[test]
    fn a_rims_gap_reads_only_the_spans_along_it() {
        const RUNS: u32 = 32;
        let length = 100.0;
        let clamped = |p: usize, n: u32| {
            let inside = (0..=n).map(|k| f64::from(k) / f64::from(n));
            let ends = |x| core::iter::repeat_n(x, p);
            KnotVector::new(p, ends(0.0).chain(inside).chain(ends(1.0)).collect()).unwrap()
        };
        let row =
            |x: f64| (0..=RUNS).map(move |k| [x, length * f64::from(k) / f64::from(RUNS), 0.0]);
        let net = [0.0, 1.0].into_iter().flat_map(row).collect();
        let net = Net::new(2, RUNS as usize + 1, net).unwrap();
        let side = NurbsSurface::new(clamped(1, 1), clamped(1, RUNS), net, None).unwrap();
        let tol = Accuracy::new(Length::from_mm(ZONE)).unwrap();
        let mut paid = Vec::new();
        for spans in [64_u32, 10_000] {
            let k = clamped(3, spans);
            let t = k.knots();
            let along = |i: usize| (t[i + 1] + t[i + 2] + t[i + 3]) / 3.0;
            let points = (0..k.point_count())
                .map(|i| [-0.5, length * along(i), 0.0])
                .collect();
            let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()));
            let run = |grant: u64, stop_at: Option<u64>| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.stop_at = stop_at;
                let mut worst = 0.0_f64;
                let mut all = || {
                    for i in 0..RUNS {
                        let v = [i, i + 1].map(|i| f64::from(i) / f64::from(RUNS));
                        let over = Extent1d::new(v[0], v[1]).unwrap();
                        match run_gap(&side, &curve, over, 0.0, v, tol, &mut work)? {
                            SeamGap::Proved(l) => worst = worst.max(l.mm()),
                            SeamGap::Unproved => panic!("{spans}: {i}"),
                        }
                    }
                    Ok(())
                };
                let done = all();
                (done.map(|()| worst), budget.used())
            };
            let (gap, all) = run(u64::MAX, None);
            let gap = gap.unwrap();
            assert!((0.5..0.5 + 1e-4).contains(&gap), "{spans}: {gap}");
            assert!(all >= u64::from(spans), "{spans}: {all}");
            assert!(run(all, None).0.is_ok());
            for share in 0..10 {
                let at = all * share / 10;
                let (short, used) = run(at, None);
                let e = short.unwrap_err();
                let ran_out = matches!(e, SheetBlendError::Surface(SurfaceError::Exhausted(_)));
                assert!(
                    ran_out && used <= at + SPANS as u64,
                    "{spans}: {used} of {at}, {e}"
                );
                let (ended, used) = run(u64::MAX, Some(at));
                let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
                assert_eq!(ended.unwrap_err(), stopped, "{spans}: {at}");
                assert!(used < at + all / 10, "{spans}: {used} at {at} of {all}");
            }
            // no copy is longer than the part's own spans
            let part = Extent1d::new(0.5, 0.5 + 1.0 / f64::from(spans)).unwrap();
            let Curve::Nurbs(n) = local_curve(&curve, part).unwrap().into_owned() else {
                panic!("a net");
            };
            assert!(n.points().len() <= 6, "{}", n.points().len());
            assert!(
                Point3::from(n.point(0.5, Approach::Above).unwrap()).distance(curve.point(0.5))
                    < 1e-12
            );
            paid.push(all);
        }
        // by the spans, not by the spans times the runs
        assert!(paid[1] - paid[0] < 3 * 10_000, "{paid:?}");
    }
}
