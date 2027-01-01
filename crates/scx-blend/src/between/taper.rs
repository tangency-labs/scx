// Written for solidcorex. Apache-2.0.
//! The filling between two boss walls where at least one is a cone or the ball varies.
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
//! - **A ridge**, where the rounds in front and behind cross below the saddle: both are cut off
//!   along it ([`super::crest`], [`super::ridge`]). Only the rounds of one ball are, which are
//!   mirror images. A crossing of two different ones, and a crest that is not one falling line
//!   from each wall, are refused with the lowest place ([`BetweenError::Ridge`]).
//!
//! Walls that draw apart downwards are read upside down, so the saddle is always above.

use core::f64::consts::PI;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, RegionId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Blend;
use scx_surface::{Cone, Cylinder, Surface};

use super::crest::Crest;
use super::lid::{self, Work};
use super::ridge::WHOLE;
use super::section::{Pair, Shape};
use super::sheet::{Rounds, Shop, filling};
use super::track::{Flank, Run, Track};
use super::wall::{
    self, Cut, CutKind, End, Floors, Level, Reach, Read, Rim, STRAY, Seat, Stands, Strip,
};
use super::wall::{first_face, material, outlines_paid, rim, turned_out};
use super::{
    Asked, BetweenAsk, BetweenError, Filled, LEAST_ZONES, MadeBetween, Placing, of_the_body, one,
    placed, radius, rounds_asked, shared_edges, united,
};
use super::{apart, height};
use crate::MadeBlend;

/// How many places an edge of a wall is read at to see whether it reaches under the filling of
/// a ball that keeps its radius; under a law it is bounded instead ([`height::Rolled::under`]).
/// One that does so between them is still met by the union ([`placed`]).
const READ: usize = 129;

/// How often the stretch in which two rounds meet is halved, to name where: to a part in ten
/// million of it.
const HALVES: usize = 24;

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
    /// A cone's half angle along `frame`'s z.
    lean: Option<f64>,
    origin: Point3,
    axis: Vec3,
    /// The radius at the origin, and how much it falls per length along the axis.
    flank: Flank,
}

impl Round {
    /// The cylinder or cone of a face, and whether its own normal points away from its axis;
    /// `None` for any other surface.
    fn read(surface: &Surface) -> Option<(Self, bool)> {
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
                // a reversed cone's heights run against its frame's axis, and its radius with them
                let along = c.sense().sign();
                Some((
                    Self {
                        frame: *c.frame(),
                        lean: Some(c.half_angle() * along),
                        origin,
                        axis,
                        flank: Flank {
                            radius: c.radius().mm(),
                            fall: -c.slope() * along,
                        },
                    },
                    // the cone lies where its radius is positive: there its normal's side of the axis
                    // is its sense. Read from a point, it is lost where that is by the tip.
                    matches!(c.sense(), Sense::Forward),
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
        off + wider + (lean + steeper) * length <= tol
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
    Round::read(body.face(face)?.surface())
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

    /// The walls' circles at the height `z`.
    fn pair(&self, z: f64) -> Pair {
        Pair {
            shapes: self.flanks.map(|f| Shape::Round(f.at(z))),
            apart: self.apart,
        }
    }

    /// The path of a ball of radius `size`.
    fn track(&self, size: f64) -> Track<'static> {
        Track {
            law: None,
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
            shape: Shape::Round(self.flanks.get(i)?.at(z)),
            contacts,
            toward,
            through: None,
        })
    }

    /// The corners of a box round the filling's section at the height `z`: across from contact to
    /// contact, or to the other axis at a wall the balls there have left, and as deep as the
    /// contacts lie, since a round's own curve bows in from them.
    fn corners(&self, tracks: &[Track; 2], z: f64) -> Option<[Point2; 4]> {
        let strips = [0, 1].map(|i| self.strip(tracks, i, z));
        let feet: Vec<Point2> = strips.iter().flatten().flat_map(|s| s.contacts).collect();
        if feet.is_empty() {
            return None;
        }
        let left = [0, 1].into_iter().zip(&strips).filter(|(_, s)| s.is_none());
        let axes = left.map(|(i, _)| self.axis(i).0.x);
        let across = feet.iter().map(|p| p.x).chain(axes);
        let (lo, hi) = across.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
        let deep = feet.iter().map(|p| p.y.abs()).fold(0.0, f64::max);
        Some([(lo, deep), (lo, -deep), (hi, deep), (hi, -deep)].map(|(x, y)| Point2::new(x, y)))
    }

    /// What stands on side `i`'s wall under the filling of `tracks` between two heights: its rims
    /// there and what else cuts it. Without tracks, the rims across the line that faces the
    /// other wall, which every filling covers.
    fn over(
        &self,
        body: &Brep,
        (wall, i): (&Wall<'_>, usize),
        under: Option<(&[Track; 2], [f64; 2])>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Read, BetweenError> {
        let zone = body.resolution().zone().mm();
        let tol = zone * STRAY;
        let (centre, toward) = self.axis(i);
        let strip = |z: f64| {
            let (tracks, [low, high]) = under?;
            (z >= low - zone && z <= high + zone)
                .then(|| self.strip(tracks, i, z))
                .flatten()
        };
        let mut out = Read {
            rims: Vec::new(),
            beside: Vec::new(),
            cuts: Vec::new(),
        };
        // a varying ball's strip is judged over its whole height, not at stations
        let rolled = under.and_then(|(tracks, heights)| {
            Some(height::Rolled {
                law: tracks[0].law?,
                heights,
                seat: &self.seat,
                centre,
                radius: self.flanks.get(i)?.radius,
                toward,
                contacts: move |z: f64| {
                    let strip = self.strip(tracks, i, z)?;
                    Some(strip.contacts.map(|c| c - centre))
                },
                zone,
            })
        });
        // whether a face across an edge is this wall's own surface, read once for all of them
        let mut own = BTreeMap::new();
        let mut seen = BTreeSet::new();
        for &face in wall.faces {
            let Some(f) = body.face(face) else { continue };
            for edge in f.uses().map(scx_brep::Use::edge) {
                // a unit an edge before it is looked at, whatever it turns out to be
                stop.check()?;
                budget.charge(1).map_err(BetweenError::Exhausted)?;
                let two = edge.fins().len() == 2;
                let other = edge
                    .fins()
                    .map(|x| x.face)
                    .take(2)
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
                    let strip = strip(z);
                    // past the saddle the wall is still read towards the other one
                    let on = strip.unwrap_or_else(|| Strip {
                        centre,
                        shape: Shape::Round(self.flanks.get(i).map_or(f64::NAN, |f| f.at(z))),
                        contacts: [centre; 2],
                        toward,
                        through: None,
                    });
                    if let Some((level, span)) = rim(&edge, &self.seat, &on, tol) {
                        let rim = Rim {
                            edge: edge.id(),
                            across,
                            height: level.mid(),
                            level,
                            // they tell a slanted end's surface, and there is none here
                            on: Vec::new(),
                            lid: None,
                            span,
                        };
                        let gap = if toward > 0.0 { 0.0 } else { PI };
                        let under = match &strip {
                            Some(strip) => strip.length(rim.within(strip)) > zone,
                            None => rim.covers(gap),
                        };
                        if under {
                            out.rims.push(rim);
                        }
                        continue;
                    }
                }
                if under.is_none() {
                    continue;
                }
                let mut span: Option<[f64; 2]> = None;
                let stations = if let Some(rolled) = &rolled {
                    span = rolled.under(curve, *interval, budget, stop)?;
                    0
                } else {
                    READ
                };
                stop.check()?;
                budget
                    .charge(stations as u64)
                    .map_err(BetweenError::Exhausted)?;
                let (lo, hi) = (interval.min(), interval.max());
                for k in 0..stations {
                    let p = curve.point(lo + (hi - lo) * k as f64 / (READ - 1) as f64);
                    let z = self.seat.height(p);
                    let d = p - self.seat.origin;
                    let q = Vec2::new(d.dot(self.seat.x) - centre.x, d.dot(self.seat.y));
                    let under = strip(z).is_some_and(|s| {
                        let angle = |v: Vec2| fmath::atan2(v.y, v.x * toward);
                        let [front, behind] = s.contacts.map(|c| angle(c - centre));
                        let slack = zone / s.shape.radius();
                        let at = angle(q);
                        at >= behind - slack && at <= front + slack
                    });
                    if under {
                        let [a, b] = span.unwrap_or([z, z]);
                        span = Some([a.min(z), b.max(z)]);
                    }
                }
                let Some(span) = span else { continue };
                if let Some(g) = other
                    && let Entry::Vacant(own) = own.entry(g)
                {
                    outlines_paid(body, &[g], budget, stop)?;
                    own.insert(round_of(body, g).is_some_and(|(r, _)| {
                        wall.round.same(&r, r.length(&starts(body, g)), tol)
                    }));
                }
                let kind = if other.is_some_and(|g| own.get(&g) == Some(&true)) {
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
    /// height `low`: those its contact lines run on just above it, whichever faces a wall is
    /// parted into.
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
        let common = shared(a, b, top, zone);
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

/// `e`, met in making the filling of balls of `sizes` in front and behind. A ball larger than both
/// walls at the height `low` whose round is not fitted or not proved is too large for them;
/// beside a smaller one it stays the fault it is.
fn unmade(
    e: BetweenError,
    gap: &Gap,
    (sizes, asks): ([f64; 2], [usize; 2]),
    low: f64,
) -> BetweenError {
    let [front, behind] = sizes;
    let larger = usize::from(behind > front);
    let past = gap.flanks.iter().all(|f| f.at(low) < front.max(behind));
    let unfit = match &e {
        BetweenError::Definition => true,
        BetweenError::Net(e) => !matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted),
        _ => false,
    };
    if past && unfit {
        BetweenError::TooLarge {
            ask: *one(&asks, larger),
        }
    } else {
        e
    }
}

/// The largest radius a ball is tried with: its feet are placed within a few roundings of it.
const fn most(zone: f64) -> f64 {
    zone / (64.0 * f64::EPSILON)
}

/// The refusal of the rounds of `sizes` that cross between the heights `[low, high]`, the lowest
/// place at `x` between the axes and the height `z`.
fn ridge(
    gap: &Gap,
    sizes: [f64; 2],
    asks: [usize; 2],
    [low, high]: [f64; 2],
    [x, z]: [f64; 2],
    zone: f64,
) -> BetweenError {
    let least = LEAST_ZONES * zone;
    // the nearer of a ball that runs smoothly over and one that stays apart
    let [size, other] = sizes;
    let alike = size.to_bits() == other.to_bits();
    let larger = (alike && high.is_finite())
        .then(|| {
            let fits = |r| gap.meets(r, [low, high]) > high + least;
            gap.pair(low).least(most(zone), fits)
        })
        .flatten();
    let smaller = SMALLER
        .iter()
        .map(|share| share * size)
        .find(|&r| alike && gap.meets(r, [low; 2]) > low + least && gap.smooth(r, low, SPARE * r));
    let near = match (smaller, larger) {
        (Some(a), Some(b)) => Some(if size / a <= b / size { a } else { b }),
        (a, b) => a.or(b),
    };
    BetweenError::Ridge {
        ask: smaller_of(asks, sizes),
        at: gap.middle(x, z),
        fits: near.map(Length::from_mm),
    }
}

/// What the balls of `gap` close between the heights `levels`, or why they close nothing.
/// Two rounds are proved to stay apart ([`apart::meet`]).
fn rounds(
    gap: &Gap,
    sizes: [f64; 2],
    asked: &Named,
    [low, high]: [f64; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounds<'static>, BetweenError> {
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
    let (pair, most) = (gap.pair(low), most(zone));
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
    let ridge = |[x, z]: [f64; 2]| ridge(gap, sizes, asks, [low, high], [x, z], zone);
    let mut meet = None;
    if tracks.iter().all(|t| t.saddle_floor() > high + least) {
        if let Some([x, z]) = apart::meet(&tracks, [low, high], (least, zone), budget, stop)? {
            // the height they meet at, from the lower level on; a place that is only not proved
            // stands as it is
            let (mut under, mut at) = (low, [x, z]);
            if thick(z)?[0] <= least {
                for _ in 0..HALVES {
                    let mid = f64::midpoint(under, at[1]);
                    let [thin, x] = thick(mid)?;
                    if thin <= least {
                        at = [x, mid];
                    } else {
                        under = mid;
                    }
                }
            }
            meet = Some(at);
        }
        if meet.is_none() {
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
    }
    if !alike {
        return Err(meet.map_or(BetweenError::AskedTwice { asks }, ridge));
    }
    let over = front.station(Run::Over, 0.0).ok_or(BetweenError::NoBall)?;
    let saddle = front.saddle();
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
    if let Some(c) = front.crossing(gap.lowest_centre(front.size, low), saddle) {
        return Crest::read(*front, [low, high], least)
            .map(Rounds::Crest)
            .ok_or_else(|| ridge([c.x, c.z]));
    }
    // A ball that would touch a cone past its tip is refused here too: over the gap the path turns
    // no wider than the ball that touches the tip itself.
    if meet.is_some() || front.saddle_turn() - front.size <= least {
        return Err(ridge(
            meet.unwrap_or_else(|| [over.centre.x, front.saddle_floor()]),
        ));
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
struct Named {
    /// The two rounds' asks, `y > 0` of the seat first, or why only one is asked.
    halves: Result<[usize; 2], BetweenError>,
    /// The first ask, where all have one size.
    one: Option<usize>,
}

impl Named {
    /// The asks to name in a refusal.
    fn either(&self) -> [usize; 2] {
        let one = self.one.unwrap_or(0);
        self.halves.as_ref().copied().unwrap_or([one; 2])
    }
}

/// The stretches of heights in both lists, each of which rises: what ends first meets nothing
/// further on in the other. One that starts above the balls, at `top`, counts only as the first.
fn shared(a: &[[f64; 2]], b: &[[f64; 2]], top: f64, zone: f64) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    let (mut a, mut b) = (a.iter().peekable(), b.iter().peekable());
    while let (Some(s), Some(t)) = (a.peek(), b.peek()) {
        let both = [s[0].max(t[0]), s[1].min(t[1])];
        if both[1] - both[0] > zone && (both[0] < top || out.is_empty()) {
            out.push(both);
        }
        if s[1] <= t[1] {
            a.next();
        } else {
            b.next();
        }
    }
    out
}

/// The rim that ends the stretch `levels` short of the heights a law is `placed` on.
fn rim_inside(
    reads: &[Read; 2],
    (levels, placed): ([f64; 2], [f64; 2]),
    zone: f64,
) -> Option<EdgeId> {
    let (z, _) = levels
        .into_iter()
        .zip(placed)
        .find(|(z, want)| (z - want).abs() > zone)?;
    let rims = reads.iter().flat_map(|r| &r.rims);
    rims.min_by(|a, b| (a.height - z).abs().total_cmp(&(b.height - z).abs()))
        .map(|r| r.edge)
}

/// `blend` with its supports the other way round.
pub(super) fn swapped(blend: &Blend) -> Option<Blend> {
    let [a, b] = blend.supports().clone();
    let (spine, size) = (blend.spine().clone(), blend.size().clone());
    Blend::new([b, a], spine, size, blend.section()).ok()
}

/// The gap between `sides` (of `body`, ascending), at least one of them tapered, filled between
/// the rounds `asked` ([`super::fill`]).
pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    near: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let zone = body.resolution().zone().mm();
    let [a, b] = sides;
    let before = budget.used();
    for side in sides {
        outlines_paid(body, side, budget, cx.stop)?;
    }
    let walls = [Wall::read(body, a)?, Wall::read(body, b)?];
    let [wall_a, wall_b] = &walls;
    if let Some(&edge) = shared_edges(body, a, b).first() {
        return Err(BetweenError::SharedEdge { edge });
    }
    if wall_a.solid != wall_b.solid {
        return Err(BetweenError::TwoSolids);
    }
    let gap = Gap::read(body, [wall_a, wall_b])?;
    let first = near.first().map(|n| n.ask).ok_or(BetweenError::NoAsks)?;
    let size = radius(asks, first);
    let alike = near
        .iter()
        .all(|n| radius(asks, n.ask).to_bits() == size.to_bits());
    let stands = |i: usize, budget: &mut Budget| {
        let side = if i == 0 { a } else { b };
        wall::axes(body, side, budget, cx.stop).map(Stands::Along)
    };
    let mut halves = match rounds_asked(zone, stands, near, asks, budget, cx.stop) {
        Err(e) if matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => return Err(e),
        halves => halves,
    };
    // in front is told along side A's own axis, which a turned seat stands against
    if let (Ok(halves), true) = (&mut halves, gap.turned) {
        halves.reverse();
    }
    let asked = Named {
        halves,
        one: alike.then_some(first),
    };
    // two sizes are for two rounds, each of which must be asked
    let sizes = match (&asked.halves, alike) {
        (Ok(halves), _) => halves.map(|i| radius(asks, i)),
        (Err(_), true) => [size; 2],
        (Err(e), false) => return Err(e.clone()),
    };
    let tracks = sizes.map(|r| gap.track(r));
    let mut read = |under: Option<(&[Track; 2], [f64; 2])>| -> Result<[Read; 2], BetweenError> {
        Ok([
            gap.over(body, (wall_a, 0), under, budget, cx.stop)?,
            gap.over(body, (wall_b, 1), under, budget, cx.stop)?,
        ])
    };
    let common = |[a, b]: &[Read; 2]| Gap::levels([a, b], &tracks, zone);
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    // How wide a varying ball's filling is at a height follows from the common height, on which
    // its law is placed. So that is read first, where the walls face each other: whatever the
    // radius, the filling covers that line. What stands beside it is judged by the law's own
    // contacts at its height, never by those of a wider ball.
    let law = match near.first().and_then(|n| n.from) {
        None => None,
        Some(from) => {
            let request = asks.get(first).ok_or(BetweenError::NoAsks)?;
            let levels = match common(&read(None)?) {
                Ok(levels) if levels[1].is_finite() => levels,
                // walls that have no common height have no law either: the largest ball's strip
                // tells what they end on
                _ => {
                    let widest = read(Some((&tracks, all)))?;
                    return Err(common(&widest).err().unwrap_or(BetweenError::Apart));
                }
            };
            let start = gap.seat.height(from);
            let pair = gap.pair(levels[0]);
            let law = height::place(pair, &request.size, first, start, levels, zone)?;
            Some((law, levels))
        }
    };
    let tracks = tracks.map(|track| Track {
        law: law.as_ref().map(|(law, _)| law),
        ..track
    });
    let reads = read(Some((&tracks, law.as_ref().map_or(all, |l| l.1))))?;
    let levels = common(&reads)?;
    if let Some((_, placed)) = &law
        && let Some(edge) = rim_inside(&reads, (levels, *placed), zone)
    {
        return Err(BetweenError::WallCut { edge });
    }
    let rounds = if let Some((law, _)) = &law {
        let both = Rounds::Two(tracks);
        // The two arcs are mirrors, so the caps cut both over the same heights.
        let over = super::sheet::reach(&both, 0, levels).ok_or(BetweenError::LawExtent)?;
        height::check(
            gap.pair(levels[0]),
            law,
            first,
            [over.min(), over.max()],
            zone,
        )
        .map_err(|_| BetweenError::LawExtent)?;
        both
    } else {
        rounds(&gap, sizes, &asked, levels, zone, budget, cx.stop)?
    };
    let halves = match (&rounds, asked.halves.clone()) {
        (Rounds::Two(_), halves) => halves?,
        (_, halves) => [halves.map_or(first, |h| h[0]); 2],
    };
    // each face across the walls' ends is read once for all their rims, at both ends
    let mut floors = Floors::new(body, &gap.seat);
    let mut level = |height: f64, upper: bool| -> Result<Level, BetweenError> {
        let mut work = Work {
            budget: &mut *budget,
            stop: cx.stop,
        };
        let mut end = End::Cap;
        for (i, r) in reads.iter().enumerate() {
            // a plane the filling does not reach may be any
            if upper && !rounds.cut(i) {
                continue;
            }
            if r.end(&mut floors, (height, upper), zone, &mut work)? == Some(End::Floor) {
                end = End::Floor;
            }
        }
        let mut drawn_in = Vec::new();
        for (i, r) in reads.iter().enumerate() {
            if !upper || rounds.cut(i) {
                drawn_in.extend(wall::drawn_in(&mut floors, [r], height, &mut work)?);
            }
        }
        Ok(Level {
            height,
            upper,
            end,
            lid: None,
            on: Vec::new(),
            drawn_in,
        })
    };
    let reach = Reach {
        lower: level(levels[0], false)?,
        upper: level(levels[1], true)?,
    };
    let mut on =
        |behind| gap.starts_on(body, &walls, (&tracks, behind), levels[0], budget, cx.stop);
    let on = [on(false)?, on(true)?];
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
    let made = filling(&mut shop, &rounds, levels).map_err(|e| match (&rounds, e) {
        // a crest whose rounds are not proved, or whose edges do not lie on them
        (Rounds::Crest(c), e)
            if matches!(
                e,
                BetweenError::Definition | BetweenError::Net(_) | BetweenError::Edge(_)
            ) && !matches!(e.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) =>
        {
            ridge(&gap, sizes, halves, levels, c.lowest, zone)
        }
        (_, e) if law.is_some() => e,
        (_, e) => unmade(e, &gap, (sizes, halves), levels[0]),
    })?;
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    let united = united(body, &made.body, budget, cx)?;
    let corners = [levels[0], levels[1]].map(|z| gap.corners(&tracks, z));
    let lies_at = |f: FaceId, level: &Level| {
        let end = (level.height, level.faces_up());
        let corners = one(&corners, usize::from(level.upper));
        corners.is_some_and(|c| lid::on_level(body, f, end, (&gap.seat, &c)))
    };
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
        (&gap.seat, lies_at),
        &reach,
        &mut Work {
            budget,
            stop: cx.stop,
        },
    )?;
    let mut out = Vec::with_capacity(faces.len());
    for (k, (face, (_, mut blend))) in faces.into_iter().zip(made.rounds).enumerate() {
        // in front and behind in turn
        let half = k % 2;
        // the wings, after the two rounds' own nets
        if k >= WHOLE {
            cx.scratch.owe(Owed::RidgeWingNet, Some(Entity::Face(face)));
        }
        let (ask, mut between) = (*one(&halves, half), *one(&on, half));
        // the ask's own side A first
        if near.iter().any(|n| n.ask == ask && n.turned) {
            between.reverse();
            blend = swapped(&blend).ok_or(BetweenError::Definition)?;
        }
        out.push(MadeBetween {
            face,
            between,
            ask,
            blend: MadeBlend::Rolled(blend),
            contact: None,
        });
    }
    // in front is told along side A's own axis
    if gap.turned {
        for pair in out.as_chunks_mut::<2>().0 {
            pair.reverse();
        }
    }
    let mut work = Work {
        budget,
        stop: cx.stop,
    };
    let changes = of_the_body(united.changes, &mut work)?;
    Ok(Filled {
        body: united.body,
        changes,
        made: out,
        warnings: united.report.warnings,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::TAU;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::extent1d::Extent1d;

    use super::super::blocks::tests::circle;
    use super::*;

    /// The walls of the two [`posts`].
    fn walls_of(body: &Brep) -> [FaceId; 2] {
        let wall = |x: f64| {
            let on = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Cylinder(c) => {
                    c.radius() == Length::from_mm(15.0) && (c.frame().origin().x - x).abs() < 1e-9
                }
                _ => false,
            };
            body.faces().find(on).unwrap().id()
        };
        [wall(0.0), wall(40.0)]
    }

    /// Two posts of 15 on a plate, 40 apart and 30 high, the top rim of the first in `n` edges.
    fn posts(n: u32) -> (Brep, [FaceId; 2]) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let mut post = |x: f64, z: f64, r: f64, h: f64| {
            let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(&f, mm(r), mm(h), &mut cx).unwrap().body
        };
        let parts = [post(20.0, -5.0, 60.0, 5.0), post(0.0, 0.0, 15.0, 30.0)];
        let last = post(40.0, 0.0, 15.0, 30.0);
        let [plate, one] = parts;
        let two = boolean(&plate, &one, BooleanOp::Union, &mut cx).unwrap();
        let body = boolean(&two.body, &last, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let circle = |x: f64, z: f64| {
            let at = Point3::new(x, 0.0, z);
            let on = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, .. } => match curve {
                    Curve::Circle(c) => c.frame().origin().distance(at) < 1e-9,
                    _ => false,
                },
                EdgeShape::Collapsed => false,
            };
            body.edges().find(on).unwrap()
        };
        let top = circle(0.0, 30.0);
        let EdgeShape::Curve { interval, .. } = top.shape() else {
            unreachable!()
        };
        let cuts: Vec<f64> = (1..n)
            .map(|k| interval.min() + interval.length() * f64::from(k) / f64::from(n))
            .collect();
        let mut draft = body.edit();
        draft.split_edge_at(top.id(), &cuts).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let ids = walls_of(&body);
        (body, ids)
    }

    /// Every edge of a wall is paid for before it is looked at, though a circle's height costs
    /// nothing: a grant one short of the outline ends at its last edge, and a stop at its first,
    /// in the first reading and in the one under the balls.
    #[test]
    fn a_rim_in_many_circles_is_paid_for_and_polls_the_stop() {
        let mut works = Vec::new();
        for n in [64, 128, 256] {
            let (body, [a, b]) = posts(n);
            let (a, b) = ([a], [b]);
            let walls = [&a, &b].map(|f| Wall::read(&body, f).unwrap());
            let gap = Gap::read(&body, walls.each_ref()).unwrap();
            let tracks = [gap.track(10.0); 2];
            let all = [f64::NEG_INFINITY, f64::INFINITY];
            for under in [None, Some((&tracks, all))] {
                let read = |limit: u64, stop: &Stop| {
                    let mut budget = Budget::new(limit);
                    let read = gap.over(&body, (&walls[0], 0), under, &mut budget, stop);
                    (read.map(|r| r.rims.len()), budget.used())
                };
                let (rims, used) = read(u64::MAX, &Stop::new());
                assert!(rims.unwrap() >= if under.is_none() { 2 } else { 12 });
                let uses = body.face(a[0]).unwrap().uses().count() as u64;
                assert_eq!(used, uses);
                let (short, used) = read(uses - 1, &Stop::new());
                assert!(matches!(short, Err(BetweenError::Exhausted(_))));
                assert_eq!(used, uses);
                let stop = Stop::new();
                stop.set();
                let (stopped, used) = read(u64::MAX, &stop);
                assert!(matches!(stopped, Err(BetweenError::Stopped)));
                assert_eq!(used, 0);
            }
            works.push(body.face(a[0]).unwrap().uses().count());
        }
        assert_eq!(works[1] - works[0], 64);
        assert_eq!(works[2] - works[1], 128);
    }

    /// The floor of two posts with holes away from the round, each rim a circle in `n` spans, is
    /// paid for by all its spans before they are read, once for both walls and both ends.
    #[test]
    fn a_floor_with_holes_is_paid_for_once_however_often_it_is_asked() {
        let (posts, _) = posts(2);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let holes = [2.0, 2.5, 3.0, 3.5, 4.0].map(|turn: f64| {
            let (s, c) = fmath::sin_cos(turn);
            Point3::new(20.0 + 50.0 * c, 50.0 * s, 0.0)
        });
        let mut drilled = posts;
        for p in holes {
            let f = Frame::new(p - Vec3::Z * 9.0, Vec3::Z, Vec3::X).unwrap();
            let drill = scx_make::cylinder(&f, mm(3.0), mm(18.0), &mut cx).unwrap();
            drilled = boolean(&drilled, &drill.body, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
        }
        for n in [64, 10_000] {
            let mut draft = drilled.edit();
            for edge in drilled.edges() {
                let p = edge.start().point();
                let Some(o) = holes.iter().find(|o| (p - **o).length() < 3.1) else {
                    continue;
                };
                let x = (p - *o) / 3.0;
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    continue;
                };
                if matches!(curve, Curve::Circle(_)) {
                    draft.edge_mut(edge.id()).unwrap().shape = EdgeShape::Curve {
                        curve: circle(*o, [x, Vec3::Z.cross(x)], 3.0, n),
                        interval: Extent1d::new(0.0, TAU).unwrap(),
                    };
                }
            }
            let body = draft.finish(&doc).unwrap().0;
            let [a, b] = walls_of(&body).map(|id| [id]);
            let walls = [&a, &b].map(|f| Wall::read(&body, f).unwrap());
            let gap = Gap::read(&body, walls.each_ref()).unwrap();
            let free = Stop::new();
            let reads = [0, 1].map(|i| {
                let budget = &mut Budget::unlimited();
                gap.over(&body, (&walls[i], i), None, budget, &free)
                    .unwrap()
            });
            let rims = |r: &Read| r.rims.len() as u64;
            let foot = |r: &Read| r.rims[0].across;
            let floor = foot(&reads[0]);
            assert_eq!(floor, foot(&reads[1]));
            let uses = body.face(floor).unwrap().uses().count() as u64;
            // every other edge is one circle
            let spans = uses - 5 + 5 * u64::from(n);
            let zone = body.resolution().zone().mm();
            let ends = |limit: u64, stop: &Stop| {
                let mut floors = Floors::new(&body, &gap.seat);
                let mut budget = Budget::new(limit);
                let mut out = Vec::new();
                for r in &reads {
                    let mut work = Work {
                        budget: &mut budget,
                        stop,
                    };
                    out.push(r.end(&mut floors, (0.0, false), zone, &mut work));
                    let drawn = wall::drawn_in(&mut floors, [r], 0.0, &mut work);
                    out.push(drawn.map(|d| d.is_empty().then_some(End::Floor)));
                }
                (out, budget.used())
            };
            let all = rims(&reads[0]) + rims(&reads[1]);
            let (told, used) = ends(u64::MAX, &free);
            assert!(told.iter().all(|t| matches!(t, Ok(Some(End::Floor)))));
            assert_eq!(used, spans + all);
            // a small grant ends inside the first hole, whatever its length
            let (short, used) = ends(uses, &free);
            assert!(matches!(short[0], Err(BetweenError::Exhausted(_))));
            assert!(used <= 4 * (uses + 17), "{used}");
            let stop = Stop::new();
            stop.set();
            let (stopped, used) = ends(u64::MAX, &stop);
            assert!(matches!(stopped[0], Err(BetweenError::Stopped)));
            assert_eq!(used, 0);
        }
    }

    /// The merge finds what every pair of stretches gives, in the same order.
    #[test]
    fn the_shared_heights_are_those_of_every_pair() {
        let every = |a: &[[f64; 2]], b: &[[f64; 2]], top: f64| {
            let mut out: Vec<[f64; 2]> = Vec::new();
            for s in a {
                for t in b {
                    let both = [s[0].max(t[0]), s[1].min(t[1])];
                    if both[1] - both[0] > 0.1 && (both[0] < top || out.is_empty()) {
                        out.push(both);
                    }
                }
            }
            out
        };
        // steps of 1 to 7 from a fixed row of numbers, the last stretch open or not
        let list = |mut k: u32, n: usize, open: bool| {
            let mut z = 0.0;
            let mut step = || {
                k = (k * 75 + 74) % 65_537;
                z += f64::from(k % 7 + 1);
                z
            };
            let mut out: Vec<[f64; 2]> = (0..n).map(|_| [step(), step()]).collect();
            if let (true, Some(last)) = (open, out.last_mut()) {
                last[1] = f64::INFINITY;
            }
            out
        };
        for k in 0..200 {
            let (n, m) = (k as usize % 9, k as usize % 7);
            let (a, b) = (list(k + 1, n, k % 2 == 0), list(k + 300, m, k % 3 == 0));
            for top in [f64::INFINITY, 12.0, -1.0] {
                assert_eq!(shared(&a, &b, top, 0.1), every(&a, &b, top), "{k} {top}");
            }
        }
    }
}
