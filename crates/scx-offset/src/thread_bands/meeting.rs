// Written for solidcorex. Apache-2.0.
//! Whether two flanks of a thread come together once the faces of its body have moved (row
//! `PF11388`), asked where faces are offset or a body is shelled, before the faces are moved one by one.
//!
//! **Why it is asked.** A flank is a line swept by a screw, so its edges on the cylinders beside it
//! are helices, and a helix moved up by a whole pitch is the same curve. Where the flanks on both
//! sides of a thread's land pass each other at every radius, the land's two edges do not cross:
//! the land closes up one turn further on, and the faces moved one by one are a sound body, with a
//! groove of (width - pitch) in place of none. No check of that body can tell. Where they pass at
//! some radii only, the moved faces cross and are refused as they are.
//!
//! **What is asked.** A flank reaches from the least to the greatest radius of the cylinders beside it,
//! moved. Two flanks of one screw bound a strip at every radius both reach, a groove's floor or a land.
//! Between the two there must stay at least the resolution both ways along the axis, at each of those
//! radii: of the space ([`ThreadGroove::wider`]) and of the material ([`ThreadGroove::land_wider`]).
//! Both are asked of every such pair. For flanks that are not next to each other the strip between holds
//! another groove or land and is only wider, so it says nothing false of a thread of several starts.
//! The radii are what counts and not the faces: a floor or a crest cut along a helix is two faces, and
//! no face of it lies beside both flanks. The widths are of the exact sweeps: what a stored net stands off
//! its sweep is not taken for room lost. Of a cylinder whose axis is not the screw's to the last bit, the
//! radii are grown by how far it stands off.
//!
//! **The limit** is the resolution itself. Land or groove of exactly it stays (D190): that is proved
//! where its enclosure is nowhere below it. Land is gone only where its enclosure is below it. Between
//! the two neither is said ([`Land::Unread`]), and the flanks are not shown to stay apart.
//!
//! A flank of another start may be drawn at another place round the axis. Its line is carried by its own
//! screw into the first one's half-plane, which leaves its sweep as it is.
//!
//! **Neighbours.** The two strips lie between given turns of the two flanks. Where the faces, each
//! end grown by what the move adds round the axis, have no angle in common at which those turns
//! are both there, nothing meets: a groove of less than a turn has no neighbour.
//!
//! Flanks with no radius in common, or that are no line's sweeps of one screw, are not read.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{FlankLine, OverRadii, Surface, ThreadGroove};

use super::{Flank, Groove, Halted, Work, beside, halted};
use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};

/// Two flanks that come together ([`flanks_meet`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meeting {
    /// The two.
    pub(crate) flanks: [FaceId; 2],
    /// What is left of the land between them.
    pub(crate) land: Land,
    /// The radii, moved, over which `land` is said.
    pub(crate) radii: [f64; 2],
    /// The line of the first of the two, whose screw the radii are about.
    pub(crate) line: FlankLine,
}

/// The land between two flanks that come together, over the radii they share.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Land {
    /// Proved gone, less than the resolution of it left, at every radius.
    Gone,
    /// Proved gone at some radius.
    InPart,
    /// Neither is proved, or it is the groove that closes.
    Unread,
}

impl Meeting {
    /// The refusal of the offset that would move the two so.
    pub(crate) fn refusal(self) -> OffsetError {
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: self.flanks.to_vec(),
            cause: Some(TopologyCause::ThreadFlanksMeet { faces: self.flanks }),
        })
    }
}

/// The point `p` turned by `angle` about the axis of `line`, and carried along it as its screw does.
fn screwed(line: &FlankLine, p: Point3, angle: f64) -> Point3 {
    let axis = line.axis.as_vec();
    let v = p - line.origin;
    let along = axis * v.dot(axis);
    let out = v - along;
    let (sin, cos) = fmath::sin_cos(angle);
    line.origin + along + out * cos + axis.cross(out) * sin + axis * (line.pitch * angle / TAU)
}

/// `other` with its line in the half-plane of `line`'s, the same sweep.
fn beside_line(line: &FlankLine, other: &FlankLine) -> FlankLine {
    let axis = line.axis.as_vec();
    let out = |p: Point3| {
        let v = p - line.origin;
        v - axis * v.dot(axis)
    };
    let (a, b): (Vec3, Vec3) = (out(line.points[0]), out(other.points[0]));
    let ahead = fmath::atan2(axis.dot(a.cross(b)), a.dot(b));
    // the reader's own bound on a line beside its half-plane: such a line is left as it is
    if ahead.abs() <= 1.0e-12 || !ahead.is_finite() {
        return *other;
    }
    let turn = other.turn;
    let points = other.points.map(|p| screwed(other, p, -ahead));
    FlankLine {
        points,
        turn: Extent1d::new(turn.min() + ahead, turn.max() + ahead).unwrap_or(turn),
        ..*other
    }
}

/// How high the line of `line` stands at the radius `r` over `from` along its axis.
fn height(line: &FlankLine, from: Point3, r: f64) -> f64 {
    let axis = line.axis.as_vec();
    let [p, q] = line.points.map(|p| {
        let v = p - from;
        let z = v.dot(axis);
        ((v - axis * z).length(), z)
    });
    p.1 + (q.1 - p.1) * (r - p.0) / (q.0 - p.0)
}

/// Two flanks of `body` that come within the resolution of each other, or pass, once each face `f`
/// has moved `moved(f)` out of the solid, or that are not shown to stay apart; `None` where no two
/// do (module docs).
///
/// # Errors
///
/// [`OffsetError::Stopped`], and [`OffsetError::Exhausted`] where the budget runs out: a net or a
/// procedural face is read as [`super::turns`] reads it, any other costs nothing.
pub(crate) fn flanks_meet(
    body: &Brep,
    moved: impl Fn(FaceId) -> f64,
    work: &mut Work<'_>,
) -> Result<Option<Meeting>, OffsetError> {
    read(body, &moved, work).map_err(halted)
}

/// Every flank of `body`.
fn flanks_of(body: &Brep, work: &mut Work<'_>) -> Result<Vec<Flank>, Halted> {
    // perf: a look at every face; more only for a net or a procedural one.
    let mut flanks: Vec<Flank> = Vec::new();
    for face in body.faces() {
        work.pay(0)?;
        if matches!(face.surface(), Surface::Procedural(_) | Surface::Nurbs(_)) {
            flanks.extend(Flank::of(face, Groove::Space, work)?);
        }
    }
    Ok(flanks)
}

/// The faces of `body` that are flanks of a thread.
///
/// # Errors
///
/// As [`flanks_meet`].
pub(crate) fn flank_faces(
    body: &Brep,
    work: &mut Work<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let flanks = flanks_of(body, work).map_err(halted)?;
    Ok(flanks.iter().map(|f| f.face).collect())
}

fn read(
    body: &Brep,
    moved: &impl Fn(FaceId) -> f64,
    work: &mut Work<'_>,
) -> Result<Option<Meeting>, Halted> {
    let flanks = flanks_of(body, work)?;
    if flanks.len() < 2 {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let mut reach: Vec<Option<Reach>> = Vec::new();
    for flank in &flanks {
        reach.push(match body.face(flank.face) {
            Some(face) => Reach::of(body, face, &flank.line, moved, zone, work)?,
            None => None,
        });
    }
    let all: Vec<(&Flank, Reach)> = (flanks.iter().zip(reach))
        .filter_map(|(f, r)| Some((f, r?)))
        .collect();
    // perf: every pair of flanks, a unit each; more only for two of one screw that reach one radius.
    for (k, &(a, of_a)) in all.iter().enumerate() {
        for &(b, of_b) in all.iter().skip(k + 1) {
            work.pay(1)?;
            let radii = [
                of_a.radii[0].max(of_b.radii[0]),
                of_a.radii[1].min(of_b.radii[1]),
            ];
            if radii[0] > radii[1] || !(of_a.moves || of_b.moves) {
                continue;
            }
            let off = of_a.off.max(of_b.off);
            if let Some(land) = meet(body, [a, b], (radii, off), zone, moved, work)? {
                return Ok(Some(Meeting {
                    flanks: [a.face, b.face],
                    land,
                    radii: [radii[0] - off, radii[1] + off],
                    line: a.line,
                }));
            }
        }
    }
    Ok(None)
}

/// How far a flank reaches: the least and the greatest radius of the cylinders beside it, moved.
#[derive(Clone, Copy)]
struct Reach {
    radii: [f64; 2],
    /// How far from those a point of the cylinders may be.
    off: f64,
    /// Whether the flank or one of those cylinders moves.
    moves: bool,
}

impl Reach {
    /// `None` where no cylinder about the screw of `line` is beside `face`.
    fn of(
        body: &Brep,
        face: Face<'_>,
        line: &FlankLine,
        moved: &impl Fn(FaceId) -> f64,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, Halted> {
        let (beside, off) = beside(body, face, line, moved, zone, work)?;
        let ends = |[lo, hi]: [f64; 2], r: f64| [lo.min(r), hi.max(r)];
        let radii = (beside.iter().map(|x| x.1)).fold([f64::INFINITY, f64::NEG_INFINITY], ends);
        Ok((!beside.is_empty()).then(|| Self {
            radii,
            // `beside` adds the zone, which is room it asks for its nets
            off: off - zone,
            moves: moved(face.id()) != 0.0 || beside.iter().any(|x| moved(x.0) != 0.0),
        }))
    }
}

/// The parts a pcurve is enclosed in, those of a face's own boundary.
const PARTS: u8 = 8;

/// The first parameters `face` lies between, from an enclosure of its loops: on a sweep by a screw, whose
/// parameters do not close, the loops hold the face. `None` where one is not enclosed.
///
/// A unit is paid for each part of a pcurve and each span or chart piece read with it, before it is read.
fn turned(face: Face<'_>, work: &mut Work<'_>) -> Result<Option<[f64; 2]>, Halted> {
    let mut ends = [f64::INFINITY, f64::NEG_INFINITY];
    for u in face.uses() {
        let (curve, over) = match u.geom() {
            UseGeom::Point(p) => {
                work.pay(1)?;
                ends = [ends[0].min(p.x), ends[1].max(p.x)];
                continue;
            }
            UseGeom::Pcurve { curve, interval } => (curve, *interval),
        };
        let at = |k: u8| match k {
            PARTS => over.max(),
            _ => over.min() + over.length() * f64::from(k) / f64::from(PARTS),
        };
        for k in 0..PARTS {
            let (from, to) = (at(k), at(k + 1));
            work.pay(match curve {
                Curve2::Nurbs(n) => {
                    let past = n.knots().partition_point(|&t| t <= from);
                    let to = n.knots().partition_point(|&t| t < to);
                    1 + to.saturating_sub(past) as u64
                }
                Curve2::OnChart(on) => on.spans_over(from, to) as u64,
                _ => 1,
            })?;
            let x = curve.enclose_over(from, to).x;
            if !(x.lo.is_finite() && x.hi.is_finite()) {
                return Ok(None);
            }
            ends = [ends[0].min(x.lo), ends[1].max(x.hi)];
        }
    }
    Ok((ends[0] <= ends[1]).then_some(ends))
}

/// What is left of the land between the two flanks over the radii `inner`, which a point of their
/// cylinders may miss by `off`, where they come together at one of them or are not shown to stay apart;
/// `None` where they are.
fn meet(
    body: &Brep,
    [a, b]: [&Flank; 2],
    (inner, off): ([f64; 2], f64),
    zone: f64,
    moved: &impl Fn(FaceId) -> f64,
    work: &mut Work<'_>,
) -> Result<Option<Land>, Halted> {
    let radii = [inner[0] - off, inner[1] + off];
    // a cylinder moved to its axis or past it is refused as that
    let [least_radius, _] = radii;
    if least_radius <= 0.0 {
        return Ok(None);
    }
    let (of_a, of_b) = (a.line, beside_line(&a.line, &b.line));
    let Some(groove) = ThreadGroove::new([(&of_a, a.grows), (&of_b, b.grows)]) else {
        return Ok(None);
    };
    // The groove grows as its flanks move into the solid.
    let (by_a, by_b) = (-moved(a.face), -moved(b.face));
    let moves = [by_a, by_b];
    // The angles each face is there at, about the first line's half-plane; a sweep's first parameter
    // is its turn, a net's read as one too, or the whole of the net's sweep is taken.
    let mut there = |flank: &Flank, line: &FlankLine| -> Result<[f64; 2], Halted> {
        let whole = flank.line.turn;
        let shift = line.turn.min() - whole.min();
        let own = match body.face(flank.face) {
            Some(face) => turned(face, work)?,
            None => None,
        };
        let own = own.filter(|[lo, hi]| *lo >= whole.min() - 1.0e-6 && *hi <= whole.max() + 1.0e-6);
        Ok(own
            .unwrap_or_else(|| [whole.min(), whole.max()])
            .map(|x| x + shift))
    };
    let (at_a, at_b) = ((there(a, &of_a)?, of_a), (there(b, &of_b)?, of_b));
    let ((l, low), (h, high)) = if groove.lower() == 0 {
        (at_a, at_b)
    } else {
        (at_b, at_a)
    };
    let (pitch, from) = (of_a.pitch, of_a.origin);
    let [p, _] = of_a.points;
    let r = (p - from).cross(of_a.axis.as_vec()).length();
    let rise = height(&high, from, r) - height(&low, from, r);
    // the upper flank stands over the lower one within the pitch this many turns on
    let on = -(rise / pitch.abs()).floor() * pitch.signum();
    let grown = 2.0 * fmath::asin((by_a.abs().max(by_b.abs()) / least_radius).min(1.0));
    let both = |up: f64, down: f64| {
        let from = (l[0] - TAU * down).max(h[0] - TAU * up);
        let to = (l[1] - TAU * down).min(h[1] - TAU * up);
        to - from + grown > 0.0
    };
    let (floor, land) = (both(on, 0.0), both(on, pitch.signum()));
    if !floor && !land {
        return Ok(None);
    }
    let budget = &mut *work.budget;
    // A width not read at an end of the radii is not decided over them: the cells are not searched.
    for r in radii {
        if groove
            .width(moves, Ivl::from(r), budget, work.stop)?
            .is_none()
        {
            return Ok(Some(Land::Unread));
        }
    }
    if floor && groove.wider(moves, radii, zone, budget, work.stop)? != OverRadii::Everywhere {
        return Ok(Some(Land::Unread));
    }
    if !land {
        return Ok(None);
    }
    let left = groove.land_wider(moves, radii, zone, budget, work.stop)?;
    if left == OverRadii::Everywhere {
        return Ok(None);
    }
    let gone = groove.land_gone(moves, radii, zone, budget, work.stop)?;
    if gone == OverRadii::Everywhere {
        return Ok(Some(Land::Gone));
    }
    // Gone at a radius that is the cylinders' own, whatever they are off by: at an end of them, where a
    // thread's land is least, or at some radius between.
    let own = [inner[0] + off, inner[1] - off];
    let own = if own[0] <= own[1] { own } else { inner };
    let between = (left == OverRadii::Fails).then_some(own);
    for at in own.map(|r| [r, r]).into_iter().chain(between) {
        if groove.land_wider(moves, at, zone, budget, work.stop)? == OverRadii::Fails {
            return Ok(Some(Land::InPart));
        }
    }
    Ok(Some(Land::Unread))
}

#[cfg(test)]
pub(super) mod tests;
