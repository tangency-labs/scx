// Written for solidcorex. Apache-2.0.
//! A smooth round whose section passes out through one of its two faces (issue #3382).
//!
//! Beside a face that bends across the round, a section of order 2 or more is drawn from how the feet
//! travel as well as from where they are, and is not held between the faces by its form. One that
//! passes a face leaves material outside the part at an outer edge, or takes some inside it at an
//! inner one. The body closes and checks clean, and its volume may even be about right.
//!
//! So the sections themselves are looked at, at both ends and the middle of each traced span: a point
//! of one that lies past a face by more than the resolution, on the side away from the ball, is a
//! witness, and the size is refused with it ([`SizeError::SectionLeavesFace`]). No size is refused
//! without such a point. One that leaves a face between two sections looked at only, or by no more than
//! the resolution, is not found.
//!
//! **Equal area.** A round of equal area has the weight of a wedge between straight walls, so beside a
//! bend it does not take just what the circle takes. Beside a wall that bends towards the ball it takes
//! ever more, past the size where the walls close in on the ball. At the same sections the area is
//! compared with the circle's, and one more than [`OFF`] of that away is refused
//! ([`SizeError::AreaNotEqual`]). That is an estimate at the sections checked, from points on the section
//! and the walls, with no bound proved. [`OFF`] is a chosen share, to go when the weight is solved for the
//! section as it is. Where a wall bends away from the ball the area is not held to it: those sections
//! stay between the walls. Where the edge does not lie on both surfaces (a round that rolled on past
//! a face) what the circle takes is read between the tangent planes at its feet, which is no less than
//! between walls that bend towards the ball.
//!
//! Between faces whose sections square to the edge are straight no
//! section can pass, and none is looked at.

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::invert::Foot;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::SurfaceError;
use scx_surface::blend::{
    Blend, Fullness, Section, SectionMemo, Side, Station, StationCache, Support,
};

use crate::{Run, SizeError, TraceError};

/// The points read on a section, evenly over its parameter.
const POINTS: u32 = 32;

/// How far the area a round of equal area takes beside a face that bends towards the ball may be off the
/// circle's, as a share of that (module docs).
const OFF: f64 = 0.05;

/// A wall whose curvature is under this share of the ball's is straight for [`OFF`].
const STRAIGHT: f64 = 1e-6;

/// The points read along each wall between the foot and the edge.
const ALONG: u32 = 16;

/// What a section is refused for.
enum Fault {
    /// It passes the face of this support by this much, millimetres.
    Past(usize, f64),
    /// It takes this share more than the circle.
    Area(f64),
}

/// Whether `section` is one of those that may pass a face: a lead-in is refused beside every face that
/// bends (`crate::touching`).
const fn may_pass(section: Section) -> bool {
    matches!(
        section,
        Section::Smooth { fullness, .. } if !matches!(fullness, Fullness::LeadIn(_))
    )
}

/// The refusal of `run` where a section of it passes one of its faces by more than the resolution, or
/// one of equal area is further off it than [`OFF`] (module docs); `None` where none is found to.
///
/// perf: for a smooth round beside a face that bends only, three stations a span and [`POINTS`] nearest
/// points a station and face.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn refused(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TraceError>, TraceError> {
    if !may_pass(run.blend().section()) || !crate::touching::bends(body, run, budget, stop)? {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let mut memo = SectionMemo::new();
    let mut look =
        |station: Option<Station>, budget: &mut Budget| -> Result<Option<Fault>, TraceError> {
            match station {
                Some(s) => {
                    let past = passed(run.blend(), &s, (zone, &mut memo), budget, stop)?;
                    Ok(match past {
                        Some((j, by)) => Some(Fault::Past(j, by)),
                        None => unequal(run.blend(), &s, (zone, &mut memo), budget, stop)?
                            .map(Fault::Area),
                    })
                }
                None => Ok(None),
            }
        };
    let mut found = None;
    if run.spans().is_empty() {
        // one section carried along the edge, or turned about its axis
        let [[a, b], [c, d]] = run.rails();
        let t = 0.5 * (a.max(c) + b.min(d));
        let station = run.blend().station_in(t, &mut StationCache::new()).ok();
        found = look(station, budget)?;
    }
    for (i, span) in run.spans().iter().enumerate() {
        if found.is_some() {
            break;
        }
        let [lo, hi] = span.t();
        let first = (i == 0).then_some(lo);
        for t in first.into_iter().chain([0.5 * (lo + hi), hi]) {
            stop.check().map_err(|_| TraceError::Stopped)?;
            found = look(run.blend().station_on(t, span), budget)?;
            if found.is_some() {
                break;
            }
        }
    }
    let edge = run.lead();
    Ok(found.and_then(|fault| {
        let cause = match fault {
            Fault::Past(j, by) => {
                let &face = run.faces().get(j)?;
                SizeError::SectionLeavesFace { edge, face, by }
            }
            Fault::Area(more) => SizeError::AreaNotEqual { edge, more },
        };
        Some(TraceError::Size { edge, cause })
    }))
}

/// How much more than the circle a section of equal area takes at `station`, as a share of what the
/// circle takes, where that is more than [`OFF`] either way and a wall bends towards the ball there and
/// none away.
///
/// The areas are those of the fans from the ball's centre `C`: `S` to the section, `W` to the two walls
/// from the feet to the edge (to the tangent planes' line where the edge is not on both), and the
/// ball's sector. The section takes `W - S`, the circle `W - sector`.
fn unequal(
    blend: &Blend,
    station: &Station,
    (zone, memo): (f64, &mut SectionMemo),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let equal = matches!(
        blend.section(),
        Section::Smooth {
            fullness: Fullness::EqualArea,
            ..
        }
    );
    let (c, r, feet) = (station.centre(), station.radius(), station.feet());
    let [a, b] = feet.map(|f| f - c);
    let Some(across) = a.cross(b).normalized().filter(|_| equal) else {
        return Ok(None);
    };
    let across = Vec3::from(across);
    let mut towards = false;
    for ((s, uv), foot) in blend.supports().iter().zip(station.uv()).zip([a, b]) {
        let along = across.cross(foot);
        let Some(bend) = s
            .surface()
            .normal_curvature(uv, [Approach::Above; 2], along)
        else {
            return Ok(None);
        };
        // the wall's curvature in the ball's, above 0 where it bends towards the ball
        let bend = s.side().sign() * bend.along * r;
        if bend < -STRAIGHT {
            return Ok(None);
        }
        towards |= bend > STRAIGHT;
    }
    if !towards {
        return Ok(None);
    }
    let fan = |points: &[Point3]| -> f64 {
        let sides = points.iter().zip(points.iter().skip(1));
        sides
            .map(|(&p, &q)| 0.5 * (p - c).cross(q - c).dot(across))
            .sum()
    };
    let corner = blend.spine().point(station.t());
    let mut walls = Some(0.0);
    for ((s, foot), way) in blend.supports().iter().zip(feet).zip([1.0, -1.0]) {
        let mut wall = vec![foot];
        for k in 1..=ALONG {
            if walls.is_none() {
                break;
            }
            budget.charge(1).map_err(TraceError::Exhausted)?;
            let p = foot + (corner - foot) * (f64::from(k) / f64::from(ALONG));
            let Some(on) = nearest(s, p, budget, stop)? else {
                return Ok(None);
            };
            if k == ALONG && on.distance > zone {
                walls = None;
            }
            wall.push(on.point);
        }
        walls = walls.map(|w| w + way * fan(&wall));
    }
    let angle = fmath::atan2(a.cross(b).length(), a.dot(b));
    let walls = walls.unwrap_or_else(|| r * r * fmath::tan(0.5 * angle));
    let Ok(section) = blend.section_at(station, memo) else {
        return Ok(None);
    };
    budget
        .charge(u64::from(POINTS))
        .map_err(TraceError::Exhausted)?;
    let points = (0..=2 * POINTS).map(|k| {
        let u = f64::from(k) / f64::from(2 * POINTS);
        let [x, y, z] = section.curve().point(u, Approach::Above).ok()?;
        Some(Point3::new(x, y, z))
    });
    let Some(points) = points.collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let sector = 0.5 * r * r * angle;
    let more = (sector - fan(&points)) / (walls - sector);
    Ok((walls > sector && more.abs() > OFF).then_some(more))
}

/// The support the section at `station` passes farthest and by how much, millimetres, where that is
/// more than `zone`.
fn passed(
    blend: &Blend,
    station: &Station,
    (zone, memo): (f64, &mut SectionMemo),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, f64)>, TraceError> {
    let Ok(section) = blend.section_at(station, memo) else {
        return Ok(None);
    };
    let mut most: Option<(usize, f64)> = None;
    for k in 1..POINTS {
        budget.charge(1).map_err(TraceError::Exhausted)?;
        let u = f64::from(k) / f64::from(POINTS);
        let Ok([x, y, z]) = section.curve().point(u, Approach::Above) else {
            continue;
        };
        for (j, s) in blend.supports().iter().enumerate() {
            let Some(by) = past(s, Point3::new(x, y, z), zone, budget, stop)? else {
                continue;
            };
            if most.is_none_or(|(_, m)| by > m) {
                most = Some((j, by));
            }
        }
    }
    Ok(most)
}

/// How far `p` lies past the surface of `s`, on the side away from the ball, where that is more than
/// `zone` and square to the surface: past its border it lies past nothing.
fn past(
    s: &Support,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Some(foot) = nearest(s, p, budget, stop)? else {
        return Ok(None);
    };
    if foot.distance <= zone {
        return Ok(None);
    }
    let Some(n) = s.surface().normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let side: Side = s.side();
    let by = -side.sign() * (p - foot.point).dot(Vec3::from(n));
    Ok((by > zone && foot.distance - by <= 0.5 * zone).then_some(by))
}

/// The point of the surface of `s` nearest `p`; `None` where none is found.
fn nearest(
    s: &Support,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot<Point2>>, TraceError> {
    match s.surface().invert(p, None, None, budget, stop) {
        Ok(found) => Ok(Some(found.into_foot())),
        Err(SurfaceError::Exhausted(e)) => Err(TraceError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(None),
    }
}
