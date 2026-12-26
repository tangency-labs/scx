// Written for solidcorex. Apache-2.0.
//! The filling between two boss walls of which at least one is a cone.
//!
//! The ball's centre no longer runs along the axes. Where the walls draw apart upwards it
//! climbs in front, crosses over the gap at the *saddle* and comes down behind
//! ([`super::track`]), so what the straight walls build as two rounds may be one here:
//!
//! - **Two rounds**, where the lowest point over the saddle is above both walls' height: as
//!   between straight walls, and with no lean the same. The two may differ in size.
//! - **One round**, where it is not. A point then has nothing to choose, and two sizes are
//!   refused ([`BetweenError::AskedTwice`]). Where the ball leaves a wall at its upper end
//!   before it is over the saddle, the filling ends there on that end's plane.
//! - **A ridge**, where the rounds in front and behind cross below the saddle. It is refused with
//!   its lowest point ([`BetweenError::Ridge`]).
//!
//! Walls that draw apart downwards are read upside down, so the saddle is always above.

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_bodyq::closest_to_point;
use scx_boolean::NoItems;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, Entity, FaceId, Origin, RegionId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Blend;
use scx_surface::{Cone, Cylinder, Surface};

use super::section::Pair;
use super::sheet::{Rounds, Shop, filling};
use super::track::{Flank, Run, Track};
use super::wall::{Cut, CutKind, End, Level, Reach, Read, Rim, STRAY, Seat, Strip};
use super::wall::{material, rim, turned_out};
use super::{
    BetweenAsk, BetweenError, Filled, LEAST_ZONES, MadeBetween, Placing, one, operand_origins,
    placed, radius, rounds_asked, shared_edge, united,
};
use crate::MadeBlend;

/// How many places an edge of a wall is read at to see whether it reaches under the filling.
/// One that does so between them is still met by the union ([`placed`]).
const READ: usize = 129;

/// How many heights the material between two rounds is measured at.
const HEIGHTS: usize = 17;

/// The face of `faces`, those of one wall, that a contact line starts on at `start` and runs on
/// along: of the faces that reach the start to a zone, the one nearest to `above`, a point of
/// the line farther up. So an edge at the start itself, which may lie a zone off it, is passed,
/// and a face that starts above the start is not taken, however near it is.
fn first_face(
    body: &Brep,
    faces: &[FaceId],
    [start, above]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceId, BetweenError> {
    let mut nearest = |of: &[FaceId], p: Point3| {
        closest_to_point(body, of, &[], p, budget, stop)
            .map_err(|e| match e.kind() {
                ErrorKind::Cancelled => BetweenError::Stopped,
                ErrorKind::Exhausted => BetweenError::Exhausted(Exhausted {
                    limit: budget.limit(),
                }),
                _ => BetweenError::Definition,
            })?
            .ok_or(BetweenError::Definition)
    };
    let start = nearest(faces, start)?.point;
    let mut reach = Vec::with_capacity(faces.len());
    for face in faces {
        if nearest(&[*face], start)?.distance <= body.resolution().zone() {
            reach.push(*face);
        }
    }
    match nearest(&reach, above)?.member {
        Entity::Face(face) => Ok(face),
        _ => Err(BetweenError::Definition),
    }
}

/// Whether a side of the gap is, or holds, a cone.
pub(super) fn is_tapered(body: &Brep, sides: &[Vec<FaceId>; 2]) -> bool {
    let cone = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Cone(_)))
    };
    sides.iter().flatten().any(cone)
}

/// A wall's surface: a cone or a cylinder by its axis, and its radius along it.
#[derive(Debug, Clone, Copy)]
struct Round {
    frame: Frame,
    /// A cone's half angle.
    lean: Option<f64>,
    origin: Point3,
    axis: Vec3,
    /// The radius at the origin, and how much it falls per length along the axis.
    flank: Flank,
}

impl Round {
    /// The cylinder or cone of a face, and whether its own normal points away from its axis;
    /// `None` for any other surface.
    fn read(surface: &Surface, near: Point3) -> Option<(Self, bool)> {
        match surface {
            Surface::Cylinder(c) => Some((
                Self {
                    frame: *c.frame(),
                    lean: None,
                    origin: c.frame().origin(),
                    axis: c.frame().z().into(),
                    flank: Flank {
                        radius: c.radius().mm(),
                        fall: 0.0,
                    },
                },
                turned_out(c),
            )),
            Surface::Cone(c) => {
                let (origin, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
                let at = Point2::new(0.0, (near - origin).dot(axis));
                let n = Vec3::from(c.normal(at)?);
                let from = c.point(at) - origin;
                let out = from - axis * from.dot(axis);
                Some((
                    Self {
                        frame: *c.frame(),
                        lean: Some(c.half_angle()),
                        origin,
                        axis,
                        flank: Flank {
                            radius: c.radius().mm(),
                            fall: -c.slope(),
                        },
                    },
                    n.dot(out) > 0.0,
                ))
            }
            _ => None,
        }
    }

    /// This surface with its normal away from the axis and its seam towards `away`.
    fn seamed(&self, away: Vec3) -> Option<Surface> {
        let frame = Frame::new(self.frame.origin(), self.frame.z().into(), away)?;
        let radius = Length::from_mm(self.flank.radius);
        Some(match self.lean {
            None => Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).ok()?),
            Some(lean) => Surface::Cone(Cone::new(frame, radius, lean, Sense::Forward).ok()?),
        })
    }

    /// This wall's radius along `axis` from `origin`, both on its axis's line.
    fn along(&self, origin: Point3, axis: Vec3) -> Flank {
        let sign = if self.axis.dot(axis) < 0.0 { -1.0 } else { 1.0 };
        Flank {
            radius: self.flank.at((origin - self.origin).dot(self.axis)),
            fall: self.flank.fall * sign,
        }
    }

    /// How far `points` reach along the axis from its origin.
    fn length(&self, points: &[Point3]) -> f64 {
        let along = points
            .iter()
            .map(|p| (*p - self.origin).dot(self.axis).abs());
        along.fold(0.0, f64::max)
    }

    /// Whether `other` is this surface within `tol` over `length` from its own origin.
    fn same(&self, other: &Self, length: f64, tol: f64) -> bool {
        let off = (other.origin - self.origin).cross(self.axis).length();
        let lean = self.axis.cross(other.axis).length();
        let here = self.along(other.origin, other.axis);
        let wider = (here.radius - other.flank.radius).abs();
        let steeper = (here.fall - other.flank.fall).abs();
        off + lean * length <= tol && wider + steeper * length <= tol
    }
}

/// One side of the gap: its faces, on one cylinder or cone.
struct Wall<'a> {
    faces: &'a [FaceId],
    round: Round,
    solid: RegionId,
}

/// Points on the edges of `face`: their starts.
fn starts(body: &Brep, face: FaceId) -> Vec<Point3> {
    let uses = body.face(face).into_iter().flat_map(scx_brep::Face::uses);
    uses.map(|u| u.edge().start().point()).collect()
}

/// The cylinder or cone `face` is on, and whether its normal points away from the axis.
fn round_of(body: &Brep, face: FaceId) -> Option<(Round, bool)> {
    let near = starts(body, face).first().copied()?;
    Round::read(body.face(face)?.surface(), near)
}

impl<'a> Wall<'a> {
    /// The wall `faces` (ascending, at least one, in `body`) are.
    fn read(body: &Brep, faces: &'a [FaceId]) -> Result<Self, BetweenError> {
        let tol = body.resolution().zone().mm() * STRAY;
        let mut first: Option<(Round, RegionId)> = None;
        for &face in faces {
            let (round, out) = round_of(body, face).ok_or(BetweenError::Wall { face })?;
            let (front, solid) = material(body, face).ok_or(BetweenError::NotSolid { face })?;
            if front == out {
                return Err(BetweenError::Wall { face });
            }
            match &first {
                None => first = Some((round, solid)),
                Some((one, _)) if !one.same(&round, round.length(&starts(body, face)), tol) => {
                    return Err(BetweenError::SeveralWalls { face });
                }
                Some((_, one)) if *one != solid => return Err(BetweenError::TwoSolids),
                Some(_) => {}
            }
        }
        first
            .map(|(round, solid)| Self {
                faces,
                round,
                solid,
            })
            .ok_or(BetweenError::NoFaces)
    }

    /// How far the wall's corners reach along its axis.
    fn length(&self, body: &Brep) -> f64 {
        let all = self.faces.iter().flat_map(|&f| starts(body, f));
        self.round.length(&all.collect::<Vec<_>>())
    }
}

/// The two walls in one seat, with the axes upwards the way the walls draw apart.
struct Gap {
    seat: Seat,
    flanks: [Flank; 2],
    apart: f64,
    /// Whether the seat stands against side A's axis: in front is then behind.
    turned: bool,
}

impl Gap {
    /// The seat of two walls, or why they have none.
    fn read(body: &Brep, [a, b]: [&Wall<'_>; 2]) -> Result<Self, BetweenError> {
        let zone = body.resolution().zone().mm();
        let z = a.round.axis;
        let lean = z.cross(b.round.axis).length();
        if lean * (a.length(body) + b.length(body)) > zone * STRAY {
            return Err(BetweenError::AxesLean {
                angle: fmath::asin(lean.min(1.0)),
            });
        }
        let origin = a.round.origin;
        let to = b.round.origin - origin;
        let (apart, x) = (to - z * to.dot(z))
            .length_and_unit()
            .filter(|(d, _)| *d > zone)
            .ok_or(BetweenError::NoBall)?;
        let x = Vec3::from(x);
        let up = |z: Vec3| {
            [
                a.round.along(origin, z),
                b.round.along(origin + x * apart, z),
            ]
        };
        let [fa, fb] = up(z).map(|f| f.fall);
        let turned = fa + fb < 0.0;
        let z = if turned { -z } else { z };
        Ok(Self {
            seat: Seat {
                origin,
                x,
                y: z.cross(x),
                z,
            },
            flanks: up(z),
            apart,
            turned,
        })
    }

    /// The path of a ball of radius `size`.
    fn track(&self, size: f64) -> Track {
        Track {
            flanks: self.flanks,
            apart: self.apart,
            size,
        }
    }

    /// The point at `x` between the axes and the height `z`.
    fn middle(&self, x: f64, z: f64) -> Point3 {
        self.seat.at(Point2::new(x, 0.0), z)
    }

    /// Side `i`'s axis in the seat's plane, and the way along x to the other wall.
    fn axis(&self, i: usize) -> (Point2, f64) {
        if i == 0 {
            (Point2::new(0.0, 0.0), 1.0)
        } else {
            (Point2::new(self.apart, 0.0), -1.0)
        }
    }

    /// The part of side `i`'s wall between its contacts with the balls in front and behind at
    /// the height `z`; `None` where a ball there is past its saddle.
    fn strip(&self, tracks: &[Track; 2], i: usize, z: f64) -> Option<Strip> {
        let s = if i == 0 { 1.0 } else { -1.0 };
        let contact = |t: &Track, behind: bool| {
            if t.foot_height(i, t.saddle()) <= z {
                return None;
            }
            let p = t.level_point(Run::Half { behind }, s, z)?;
            Some(Point2::new(p.x, p.y))
        };
        let [front, behind] = tracks;
        let contacts = [contact(front, false)?, contact(behind, true)?];
        let (centre, toward) = self.axis(i);
        Some(Strip {
            centre,
            radius: self.flanks.get(i)?.at(z),
            contacts,
            toward,
        })
    }

    /// What stands on side `i`'s wall under the filling: its rims there and what else cuts it.
    fn over(
        &self,
        body: &Brep,
        (wall, i): (&Wall<'_>, usize),
        tracks: &[Track; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Read, BetweenError> {
        let zone = body.resolution().zone().mm();
        let tol = zone * STRAY;
        let (centre, toward) = self.axis(i);
        let mut out = Read {
            rims: Vec::new(),
            cuts: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        for &face in wall.faces {
            let Some(f) = body.face(face) else { continue };
            for edge in f.uses().map(scx_brep::Use::edge) {
                let two = edge.fins().len() == 2;
                let other = edge
                    .fins()
                    .map(|x| x.face)
                    .find(|x| *x != face)
                    .filter(|_| two);
                // a seam, or an edge between two faces of this side
                let inner = two && other.is_none_or(|g| wall.faces.binary_search(&g).is_ok());
                if inner || !seen.insert(edge.id()) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                if let (Some(across), Curve::Circle(c)) = (other, curve) {
                    let z = self.seat.height(c.frame().origin());
                    let strip = self.strip(tracks, i, z);
                    // past the saddle the wall is still read towards the other one
                    let on = strip.unwrap_or_else(|| Strip {
                        centre,
                        radius: self.flanks.get(i).map_or(f64::NAN, |f| f.at(z)),
                        contacts: [centre; 2],
                        toward,
                    });
                    if let Some((height, span)) = rim(&edge, &self.seat, &on, tol) {
                        let rim = Rim {
                            edge: edge.id(),
                            face,
                            across,
                            height,
                            span,
                        };
                        let gap = if toward > 0.0 { 0.0 } else { PI };
                        let under = match &strip {
                            Some(strip) => rim.within(strip) * strip.radius > zone,
                            None => rim.covers(gap),
                        };
                        if under {
                            out.rims.push(rim);
                        }
                        continue;
                    }
                }
                stop.check()?;
                budget
                    .charge(READ as u64)
                    .map_err(BetweenError::Exhausted)?;
                let (lo, hi) = (interval.min(), interval.max());
                let mut span: Option<[f64; 2]> = None;
                for k in 0..READ {
                    let p = curve.point(lo + (hi - lo) * k as f64 / (READ - 1) as f64);
                    let z = self.seat.height(p);
                    let d = p - self.seat.origin;
                    let q = Vec2::new(d.dot(self.seat.x) - centre.x, d.dot(self.seat.y));
                    let under = self.strip(tracks, i, z).is_some_and(|s| {
                        let angle = |v: Vec2| fmath::atan2(v.y, v.x * toward);
                        let [front, behind] = s.contacts.map(|c| angle(c - centre));
                        let slack = zone / s.radius;
                        let at = angle(q);
                        at >= behind - slack && at <= front + slack
                    });
                    if under {
                        let [a, b] = span.unwrap_or([z, z]);
                        span = Some([a.min(z), b.max(z)]);
                    }
                }
                let Some(span) = span else { continue };
                let own = |g: FaceId| {
                    round_of(body, g)
                        .is_some_and(|(r, _)| wall.round.same(&r, r.length(&starts(body, g)), tol))
                };
                let kind = if other.is_some_and(own) {
                    CutKind::Join
                } else if matches!(curve, Curve::Line(_)) {
                    CutKind::Along
                } else {
                    CutKind::End
                };
                out.cuts.push(Cut {
                    edge: edge.id(),
                    across: other,
                    kind,
                    span,
                });
            }
        }
        out.rims
            .sort_by(|a, b| a.height.total_cmp(&b.height).then(a.edge.cmp(&b.edge)));
        Ok(out)
    }

    /// The faces of the two `walls` the round in front, or the one `behind`, starts on at the
    /// height `low` ([`first_face`]), whichever faces a wall is parted into.
    fn starts_on(
        &self,
        body: &Brep,
        walls: &[Wall<'_>; 2],
        (tracks, behind): (&[Track; 2], bool),
        low: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[FaceId; 2], BetweenError> {
        let above = low + body.resolution().zone().mm() * LEAST_ZONES;
        let mut on = |wall: &Wall<'_>, i: usize| {
            if let [one] = wall.faces {
                return Ok(*one);
            }
            let contact = |z: f64| {
                let [front, back] = self.strip(tracks, i, z)?.contacts;
                Some(if behind { back } else { front })
            };
            let start = contact(low).ok_or(BetweenError::Definition)?;
            let line = [
                self.seat.at(start, low),
                self.seat.at(contact(above).unwrap_or(start), above),
            ];
            first_face(body, wall.faces, line, budget, stop)
        };
        let [a, b] = walls;
        Ok([on(a, 0)?, on(b, 1)?])
    }

    /// The heights both walls stand over under the balls of `tracks`. A wall whose upper end is
    /// not under them has none.
    fn levels(reads: [&Read; 2], tracks: &[Track; 2], zone: f64) -> Result<[f64; 2], BetweenError> {
        let stretches = reads.map(|read| {
            let mut heights: Vec<f64> = Vec::new();
            for r in &read.rims {
                if heights.last().is_none_or(|h| r.height - h > zone) {
                    heights.push(r.height);
                }
            }
            if heights.len() % 2 == 1 {
                heights.push(f64::INFINITY);
            }
            heights.as_chunks::<2>().0.to_vec()
        });
        let feet = tracks.iter().flat_map(|t| {
            let saddle = t.saddle();
            [0, 1].map(|i| t.foot_height(i, saddle))
        });
        let top = feet.fold(f64::NEG_INFINITY, f64::max);
        let [a, b] = &stretches;
        let mut common: Vec<[f64; 2]> = Vec::new();
        for s in a {
            for t in b {
                let both = [s[0].max(t[0]), s[1].min(t[1])];
                // one that starts above the balls is no matter
                if both[1] - both[0] > zone && (both[0] < top || common.is_empty()) {
                    common.push(both);
                }
            }
        }
        let all = [f64::NEG_INFINITY, f64::INFINITY];
        let cut = |over: [f64; 2]| reads.iter().find_map(|r| r.cut_over(over, zone));
        let least = LEAST_ZONES * zone;
        let fills = |[lo, hi]: &&[f64; 2]| common.len() > 1 || hi - lo > least;
        let Some(&heights) = common.first().filter(fills) else {
            return Err(cut(all).unwrap_or(BetweenError::Apart));
        };
        if let Some(e) = cut(heights) {
            return Err(e);
        }
        if common.len() > 1 {
            // the rim that ends the first stretch parts a wall in two
            let edge = reads
                .iter()
                .flat_map(|r| &r.rims)
                .find(|r| (r.height - heights[1]).abs() <= zone)
                .map(|r| r.edge);
            return Err(edge.map_or(BetweenError::Apart, |edge| BetweenError::WallCut { edge }));
        }
        Ok(heights)
    }

    /// The height of the lowest centre whose ball's contacts reach up to the height `z`.
    fn lowest_centre(&self, size: f64, z: f64) -> f64 {
        let [a, b] = self.flanks.map(|f| f.sine());
        z + size * a.min(b)
    }

    /// The least height above `low` at which the ball of radius `size` in front meets the one
    /// behind, as far as the height `high`: the lowest point over the saddle, or of a ridge.
    fn meets(&self, size: f64, [low, high]: [f64; 2]) -> f64 {
        let t = self.track(size);
        let floor = t.saddle_floor();
        // a ball farther above does not reach down to it
        let top = t.saddle().min(high + size);
        let ridge = t.crossing(self.lowest_centre(size, low), top);
        ridge.map_or(floor, |c| c.z.min(floor))
    }

    /// Whether the round of the ball of radius `size` runs over the middle with no ridge above
    /// `low`, and turns there with `spare` to its own radius.
    fn smooth(&self, size: f64, low: f64, spare: f64) -> bool {
        let t = self.track(size);
        t.saddle_turn() - size > spare
            && t.crossing(self.lowest_centre(size, low), t.saddle())
                .is_none()
    }
}

/// The ask of the smaller ball, the one in front where they are alike.
fn smaller_of(asks: [usize; 2], sizes: [f64; 2]) -> usize {
    let [front, behind] = sizes;
    *one(&asks, usize::from(behind < front))
}

/// The shares of a ball's radius a smaller one is sought at for a refusal, and how much wider
/// than itself, as a share, its path must turn.
const SMALLER: [f64; 5] = [0.95, 0.9, 0.8, 0.7, 0.5];
const SPARE: f64 = 0.02;

/// What the balls of `gap` close between the heights `levels`, or why they close nothing.
fn rounds(
    gap: &Gap,
    sizes: [f64; 2],
    asked: &Asked,
    [low, high]: [f64; 2],
    zone: f64,
) -> Result<Rounds, BetweenError> {
    let least = LEAST_ZONES * zone;
    let tracks = sizes.map(|r| gap.track(r));
    let asks = asked.either();
    let radii = gap.flanks.map(|f| f.at(low));
    let [ra, rb] = radii;
    if (ra - rb).abs() >= gap.apart {
        return Err(BetweenError::NoBall);
    }
    let across = gap.apart - ra - rb;
    if across <= least {
        return Err(BetweenError::WallsCross);
    }
    let halves = [Run::Half { behind: false }, Run::Half { behind: true }];
    let pair = Pair {
        radii,
        apart: gap.apart,
    };
    let most = zone / (64.0 * f64::EPSILON);
    // the least radius for `ask`, the other round as asked, that leaves material at the bottom
    let fits = |ask: usize| {
        let open = |r: f64| {
            let [f, b] = [0, 1].map(|i| {
                let asked = *one(&asks, i) == ask;
                gap.track(if asked { r } else { *one(&sizes, i) })
            });
            let apart = [&f, &b].iter().all(|t| t.saddle_floor() > low + least);
            apart && f.thickness(&b, halves, low).is_some_and(|[t, _]| t > least)
        };
        pair.least(most, open).map(Length::from_mm)
    };
    let smaller = smaller_of(asks, sizes);
    for (t, ask) in tracks.iter().zip(asks) {
        // the feet are placed within a few roundings of the radius
        if t.size * f64::EPSILON * 64.0 > zone {
            return Err(BetweenError::TooLarge { ask });
        }
        let saddle = t.saddle();
        if (0..2).any(|i| t.foot_height(i, saddle) <= low) || 2.0 * t.size <= across {
            return Err(BetweenError::TooSmall {
                ask,
                gap: Length::from_mm(across),
                fits: fits(ask),
            });
        }
        if t.saddle_floor() <= low + least {
            return Err(BetweenError::RollsThrough {
                asks,
                ask: smaller,
                fits: fits(smaller),
            });
        }
        // a round that bows less than the zone between its feet is no round there
        let first = t
            .at_level(halves[0], 0.0, low)
            .and_then(|p| t.station(halves[0], p))
            .ok_or(BetweenError::TooLarge { ask })?;
        if t.size * (1.0 - fmath::cos(first.half)) <= zone {
            return Err(BetweenError::TooLarge { ask });
        }
    }
    let [front, behind] = &tracks;
    let thick = |z: f64| {
        front
            .thickness(behind, halves, z)
            .ok_or(BetweenError::TooLarge { ask: asks[0] })
    };
    if thick(low)?[0] <= least {
        return Err(BetweenError::RollsThrough {
            asks,
            ask: smaller,
            fits: fits(smaller),
        });
    }
    let alike = sizes[0].to_bits() == sizes[1].to_bits();
    let ridge = |x: f64, z: f64| {
        // the nearer of a ball that runs smoothly over and one that stays apart
        let size = sizes[0];
        let larger = (alike && high.is_finite())
            .then(|| pair.least(most, |r| gap.meets(r, [low, high]) > high + least))
            .flatten();
        let smaller = SMALLER.iter().map(|share| share * size).find(|&r| {
            alike && gap.meets(r, [low; 2]) > low + least && gap.smooth(r, low, SPARE * r)
        });
        let near = match (smaller, larger) {
            (Some(a), Some(b)) => Some(if size / a <= b / size { a } else { b }),
            (a, b) => a.or(b),
        };
        BetweenError::Ridge {
            ask: smaller_of(asks, sizes),
            at: gap.middle(x, z),
            fits: near.map(Length::from_mm),
        }
    };
    if tracks.iter().all(|t| t.saddle_floor() > high + least) {
        for k in 1..HEIGHTS {
            let z = low + (high - low) * k as f64 / (HEIGHTS - 1) as f64;
            let [thin, x] = thick(z)?;
            if thin <= least {
                return Err(ridge(x, z));
            }
        }
        // two large balls meet again beyond the smaller wall
        for z in [low, high] {
            for i in 0..2 {
                let feet = gap.strip(&tracks, i, z).map(|s| s.contacts);
                if feet.is_none_or(|[f, b]| (f - b).length() <= least) {
                    return Err(BetweenError::TooLarge { ask: asks[0] });
                }
            }
        }
        return Ok(Rounds::Two(tracks));
    }
    if !alike {
        return Err(BetweenError::AskedTwice { asks });
    }
    let saddle = front.saddle();
    if let Some(c) = front.crossing(gap.lowest_centre(front.size, low), saddle) {
        return Err(ridge(c.x, c.z));
    }
    let over = front.station(Run::Over, 0.0).ok_or(BetweenError::NoBall)?;
    // A ball that would touch a cone past its tip is refused here too: over the gap the path turns
    // no wider than the ball that touches the tip itself.
    if front.saddle_turn() - front.size <= least {
        return Err(ridge(over.centre.x, front.saddle_floor()));
    }
    let mut cut = [false; 2];
    for (i, cut) in cut.iter_mut().enumerate() {
        let foot = front.foot_height(i, saddle);
        if (foot - high).abs() <= least {
            return Err(BetweenError::Grazes {
                ask: asks[0],
                at: gap.middle(one(&over.feet, i).x, foot),
            });
        }
        *cut = foot > high;
    }
    if (front.saddle_floor() - high).abs() <= least {
        return Err(BetweenError::Grazes {
            ask: asks[0],
            at: gap.middle(over.centre.x, front.saddle_floor()),
        });
    }
    Ok(Rounds::One { track: *front, cut })
}

/// The asks of a gap: of the round in front and the one behind as they name them, or, where all
/// name one size, any of them for a round that is both.
struct Asked {
    /// The two rounds' asks, or why only one is asked.
    halves: Result<[usize; 2], BetweenError>,
    /// The first ask, where all have one size.
    one: Option<usize>,
}

impl Asked {
    /// The asks to name in a refusal.
    fn either(&self) -> [usize; 2] {
        let one = self.one.unwrap_or(0);
        self.halves.as_ref().copied().unwrap_or([one; 2])
    }
}

/// Whether `sides`, of an ask of the gap `first` asks for first, are named the other way round.
fn turned(sides: &[Vec<FaceId>; 2], asks: &[BetweenAsk], first: usize) -> bool {
    let [a, _] = sides;
    // the two sides of a gap share no face
    asks.get(first)
        .is_some_and(|f| !a.iter().any(|x| f.sides[0].contains(x)))
}

/// `blend` with its supports the other way round.
fn swapped(blend: &Blend) -> Option<Blend> {
    let [a, b] = blend.supports().clone();
    let (spine, size) = (blend.spine().clone(), blend.size().clone());
    Blend::new([b, a], spine, size, blend.section()).ok()
}

/// The gap between `sides` (of `body`, ascending), at least one of them tapered, filled between
/// the rounds `asked` ([`super::fill`]).
pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    near: &[(usize, Option<Point3>)],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let zone = body.resolution().zone().mm();
    let [a, b] = sides;
    let walls = [Wall::read(body, a)?, Wall::read(body, b)?];
    let [wall_a, wall_b] = &walls;
    if let Some(edge) = shared_edge(body, a, b) {
        return Err(BetweenError::SharedEdge { edge });
    }
    if wall_a.solid != wall_b.solid {
        return Err(BetweenError::TwoSolids);
    }
    let gap = Gap::read(body, [wall_a, wall_b])?;
    let first = near.first().map(|n| n.0).ok_or(BetweenError::NoAsks)?;
    let size = radius(asks, first);
    let alike = near
        .iter()
        .all(|n| radius(asks, n.0).to_bits() == size.to_bits());
    let asked = Asked {
        halves: rounds_asked(&gap.seat, near, asks, zone),
        one: alike.then_some(first),
    };
    // two sizes are for two rounds, each of which must be asked
    let sizes = match (&asked.halves, alike) {
        (Ok(halves), _) => halves.map(|i| radius(asks, i)),
        (Err(_), true) => [size; 2],
        (Err(e), false) => return Err(e.clone()),
    };
    let tracks = sizes.map(|r| gap.track(r));
    let before = budget.used();
    let reads = [
        gap.over(body, (wall_a, 0), &tracks, budget, cx.stop)?,
        gap.over(body, (wall_b, 1), &tracks, budget, cx.stop)?,
    ];
    let [read_a, read_b] = &reads;
    let levels = Gap::levels([read_a, read_b], &tracks, zone)?;
    let rounds = rounds(&gap, sizes, &asked, levels, zone)?;
    let halves = match (&rounds, asked.halves) {
        (Rounds::Two(_), halves) => halves?.to_vec(),
        (Rounds::One { .. }, halves) => vec![halves.map_or(first, |h| h[0])],
    };
    let level = |height: f64, upper: bool| -> Result<Level, BetweenError> {
        let mut end = End::Cap;
        for (i, r) in reads.iter().enumerate() {
            // a plane the filling does not reach may be any
            if upper && !rounds.cut(i) {
                continue;
            }
            if r.end(body, &gap.seat, (height, upper), zone)? == Some(End::Floor) {
                end = End::Floor;
            }
        }
        Ok(Level { height, upper, end })
    };
    let reach = Reach {
        lower: level(levels[0], false)?,
        upper: level(levels[1], true)?,
    };
    let mut starts = Vec::with_capacity(2);
    for behind in [false, true].into_iter().take(halves.len()) {
        starts.push(gap.starts_on(body, &walls, (&tracks, behind), levels[0], budget, cx.stop)?);
    }
    let away = |i: usize| {
        let x = gap.seat.x * -gap.axis(i).1;
        let wall = &one(&walls, i).round;
        wall.seamed(x).ok_or(BetweenError::Definition)
    };
    let mut shop = Shop {
        seat: &gap.seat,
        walls: &[away(0)?, away(1)?],
        doc: *cx.doc,
        budget,
        stop: cx.stop,
    };
    let made = filling(&mut shop, &rounds, levels)?;
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let united: Done<NoItems> = united(body, &made.body, budget, cx)?;
    let faces = placed(
        [body, &united.body],
        &united.changes,
        &Placing {
            start: made.start,
            ends: &made.ends,
            walls: &made.walls,
            rounds: &made.rounds.iter().map(|r| r.0).collect::<Vec<_>>(),
        },
        sides,
        &gap.seat,
        &reach,
    )?;
    let mut out = Vec::with_capacity(faces.len());
    let rounds = faces.into_iter().zip(halves).zip(made.rounds).zip(starts);
    for (((face, ask), (_, mut blend)), mut between) in rounds {
        // the ask's own side A first
        if asks.get(ask).is_some_and(|a| turned(&a.sides, asks, first)) {
            between.reverse();
            blend = swapped(&blend).ok_or(BetweenError::Definition)?;
        }
        out.push(MadeBetween {
            face,
            between,
            ask,
            blend: MadeBlend::Rolled(blend),
        });
    }
    // in front is told along side A's own axis
    if gap.turned {
        out.reverse();
    }
    Ok(Filled {
        body: united.body,
        // the filling's faces stand for nothing of the body
        changes: operand_origins(united.changes, |_| vec![Origin::Free]),
        made: out,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{Tool, split_faces};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_surface::Plane;

    use super::*;

    /// A cone parted at heights near the start, 10: just above it, a zone and a half, where the
    /// line starts below the edge; at it, or half a zone off, where it starts above; and at it
    /// and again just above, where it starts between the two.
    #[test]
    fn the_first_face_reaches_the_start_and_runs_on_from_it() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
        let [r, to, h] = [20.0, 10.0, 40.0].map(Length::from_mm);
        let whole = (scx_make::cone(&level(0.0), [r, to], h, &mut cx).unwrap()).body;
        let zone = whole.resolution().zone().mm();
        let start = 10.0;
        for (cuts, first) in [
            (vec![1.5], 0),
            (vec![6.0], 0),
            (vec![0.0], 1),
            (vec![0.5], 1),
            (vec![-0.5], 1),
            (vec![0.0, 6.0], 1),
        ] {
            let walls = |b: &Brep| -> Vec<FaceId> {
                b.faces()
                    .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                    .map(scx_brep::Face::id)
                    .collect()
            };
            let mut b = whole.clone();
            for z in &cuts {
                let plane = Surface::Plane(Plane::new(level(start + z * zone)));
                let tools = [Tool::Surface(&plane)];
                b = split_faces(&b, &walls(&b), &tools, &mut cx).unwrap().body;
            }
            let faces = walls(&b);
            assert_eq!(faces.len(), cuts.len() + 1, "{cuts:?}");
            let line = [start, start + LEAST_ZONES * zone].map(|z| {
                let r = 20.0 - z / 4.0;
                Point3::new(0.8 * r, 0.6 * r, z)
            });
            let on = first_face(&b, &faces, line, &mut Budget::unlimited(), &stop).unwrap();
            // how many of the faces lie below it
            let foot = |f: FaceId| {
                let uses = b.face(f).unwrap().uses();
                uses.map(|u| u.edge().start().point().z)
                    .fold(f64::INFINITY, f64::min)
            };
            let below = faces.iter().filter(|f| foot(**f) < foot(on)).count();
            assert_eq!(below, first, "{cuts:?}");
        }
    }
}
