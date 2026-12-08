// Written for solidcorex. Apache-2.0.
//! The bead along one edge: a line between two planes swept here, any other joint (and legs
//! that leave a toe obtuse) by toes along it ([`crate::foot`]).

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{budget::Budget, fmath};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use std::borrow::Cow;

use crate::corner::WallCut;
use crate::error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported};
use crate::foot::Planar;
use crate::room::{Strip, room};
use crate::run::BeadRun;
use crate::section::{Crown, Legs, Section};

/// The bead has no items to skip: it is made whole or refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The joint a bead fills: an edge, the legs, and the two faces of its corner, in order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// The edge in an inside corner.
    pub edge: EdgeId,
    /// The legs.
    pub legs: Legs,
    /// The face the first leg runs along, one of the edge's faces; `None` for the face of the
    /// edge's first fin, or the face that is not `across`.
    pub along: Option<FaceId>,
    /// The face the second leg runs along; `None` for the edge's other face. On an edge of
    /// more than two faces both are named: they are the bead's corner (the pin's face pair,
    /// `bead_pair`).
    pub across: Option<FaceId>,
}

/// The faces of a bead body by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BeadFaces {
    /// The crown, through both toes' curves: one plane or cylinder on a straight joint
    /// between planes, else a net per segment along the joint.
    pub crowns: Vec<FaceId>,
    /// The faces lying on the joint's first and second face, one per segment.
    pub sides: [Vec<FaceId>; 2],
    /// The square end caps, in order along the edge: each span's start and end (none for a
    /// shaped end, where two spans meet across a closed joint's seam, or on a ring).
    pub ends: Vec<FaceId>,
}

/// A bead body, its faces and its section.
#[derive(Debug, Clone)]
pub struct Bead {
    /// The new body (no changes: every entity is new) and the work done.
    pub done: Done<NoItems>,
    /// Its faces.
    pub faces: BeadFaces,
    /// Its section, the same all along a straight joint between planes; `None` along any
    /// other joint, where the toes' chord changes.
    pub section: Option<Section>,
}

impl Outcome for Bead {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// One of the joint's faces as the bead reads it.
struct Side {
    face: FaceId,
    /// The unit direction into the face from the edge, square to it.
    into: Vec3,
    /// The unit normal out of the material.
    out: Vec3,
}

/// Which sides of a face its part's material is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Material {
    /// The front (the natural normal's side) only: a solid's face.
    Front,
    /// The back only: a solid's face.
    Back,
    /// Neither: a sheet's face, both of its sides the void's.
    Neither,
    /// Both: a face inside a solid.
    Both,
}

impl Material {
    /// Where `face`'s material is.
    pub(crate) fn of(face: scx_brep::Face<'_>) -> Self {
        let solid = |side| face.shell(side).region().is_solid();
        match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (true, false) => Self::Front,
            (false, true) => Self::Back,
            (false, false) => Self::Neither,
            (true, true) => Self::Both,
        }
    }
}

/// The uses of the two faces of `edge` a bead along it lies between, in `joint`'s order
/// (the pin's `bead_pair`): the faces on the void's side of the edge (a face inside a solid
/// is no side of a bead), the pair `along` and `across` name, else the edge's two such faces
/// with the one named first, in the order of their fins.
///
/// # Errors
///
/// Refused [`BeadRefusal::AlongNotOnEdge`] for a face named that is not one of them (or
/// both named the same), and [`BeadRefusal::NotTwoFaces`] for a face using the edge twice
/// (a seam), fewer than two faces, or more than two with the pair not named.
pub(crate) fn pair_uses<'b>(
    edge: scx_brep::Edge<'b>,
    joint: &Joint,
) -> Result<[scx_brep::Use<'b>; 2], BeadError> {
    let refused = |r| BeadError::Refused(r);
    let id = edge.id();
    let mut uses: Vec<scx_brep::Use<'b>> = Vec::with_capacity(2);
    for u in edge.uses() {
        let face = u.face();
        if uses.iter().any(|v| v.face().id() == face.id()) {
            return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
        }
        if Material::of(face) != Material::Both {
            uses.push(u);
        }
    }
    let of = |f: FaceId| {
        uses.iter()
            .copied()
            .find(|u| u.face().id() == f)
            .ok_or_else(|| refused(BeadRefusal::AlongNotOnEdge { face: f }))
    };
    match (joint.along, joint.across, uses.as_slice()) {
        (Some(a), Some(b), _) if a == b => Err(refused(BeadRefusal::AlongNotOnEdge { face: b })),
        (Some(a), Some(b), _) => Ok([of(a)?, of(b)?]),
        (along, across, &[u, v]) => {
            let named = along.or(across);
            if let Some(f) = named
                && f != u.face().id()
                && f != v.face().id()
            {
                return Err(refused(BeadRefusal::AlongNotOnEdge { face: f }));
            }
            let swap = along.is_some_and(|f| f == v.face().id())
                || across.is_some_and(|f| f == u.face().id());
            Ok(if swap { [v, u] } else { [u, v] })
        }
        _ => Err(refused(BeadRefusal::NotTwoFaces { edge: id })),
    }
}

/// Whether the direction `other` into a face from the edge lies strictly between the
/// directions `first` and `second` into the bead's two faces, on the same turn from each
/// (each sine read against the angle zero): that face stands in the bead's corner (the
/// pin's `bead_pair`).
pub(crate) fn in_corner(first: Vec3, second: Vec3, other: Vec3) -> bool {
    let turn = first.cross(second);
    let margin = EFF_ZERO_RAD * turn.length();
    first.cross(other).dot(turn) > margin && other.cross(second).dot(turn) > margin
}

/// The side of a sheet's face (unit normal `n`) a bead reads at an edge (the pin's
/// `bead_pair`, #24127): the normal that points toward the other face (`toward`, the unit
/// direction from the edge into it), so the bead lies in the angle under 180 degrees
/// between them whichever way the sheet's faces run. `None` where the face's plane holds
/// that direction within the angle zero: the faces meet in a tangent edge.
pub(crate) fn sheet_side(n: Vec3, toward: Vec3) -> Option<Vec3> {
    let rise = n.dot(toward);
    if rise.abs() <= EFF_ZERO_RAD * toward.length() {
        None
    } else if rise > 0.0 {
        Some(n)
    } else {
        Some(-n)
    }
}

/// The bead filling the inside corner at `joint.edge` of `body` with `crown`, as a new body
/// of its own: the section (the edge's point, the toes at the legs along each face, and the
/// crown between them) swept along the edge over `run`'s spans, each end square or shaped
/// ([`BeadRun`]; [`BeadRun::whole`] for the whole edge, square). `body` is only read.
///
/// Spans and shaped ends are built by the toes along the joint ([`crate::foot`]), on a line
/// between planes too, at the planar section's legs: a span is placed by arc length, a
/// shaped end's zone is as long as the section is high (a taper) or reaches (a round), and
/// over it the legs and the sagitta shrink to the end's point on the edge. A sagitta past
/// its bound names its fit only where every span holds its shaped ends at it.
///
/// On a sheet (the pin's `bead_pair`, #24127), both sides of a face are the void's: each
/// face is read from its side toward the other face, so the bead lies in the angle under 180
/// degrees between them whichever way the sheet's faces run and whichever face `along`
/// names. An edge of more than two faces is refused as [`BeadRefusal::NotTwoFaces`] (the
/// pin's face pair on such an edge is not ported).
///
/// # Errors
///
/// - Refused: [`BeadRefusal::OtherDocument`], [`BeadRefusal::NoEdge`],
///   [`BeadRefusal::NotTwoFaces`], [`BeadRefusal::AlongNotOnEdge`],
///   [`BeadRefusal::NotInsideCorner`], and those of [`Section::new`]; then
///   [`BeadRefusal::LegPastFace`] naming the room on the face.
/// - Unsupported: [`BeadUnsupported::ObtuseToe`] for legs given by an angle or a chord
///   (two distances leaving a toe obtuse are built by the toes along the joint, as any
///   other joint), [`BeadUnsupported::TrimKind`].
/// - Along any other joint, those of the toes' path ([`crate::foot`]): refused
///   [`BeadRefusal::NoToe`], [`BeadRefusal::ToeOffFace`], [`BeadRefusal::BeadCutsFace`];
///   unsupported [`BeadUnsupported::CurvedJoint`] (legs not two distances),
///   [`BeadUnsupported::ArcOnSupport`], [`BeadUnsupported::FootNotConverged`],
///   [`BeadUnsupported::NetPastCap`]; with spans or shaped ends, refused
///   [`BeadRefusal::SpanShort`] and [`BeadRefusal::EndCutsFace`].
/// - [`BeadError::Exhausted`] (a unit per trim read) and [`BeadError::Stopped`].
/// - A defect when the checked section is not built.
pub fn bead(
    body: &Brep,
    joint: Joint,
    crown: Crown,
    run: &BeadRun,
    cx: &mut Cx<'_>,
) -> Result<Bead, BeadError> {
    bead_cut(body, joint, &[joint.edge], crown, run, &[], [0.0; 2], cx)
}

/// Where the bead along `edges` of `body` runs: their curve, from the first one's start to
/// the last one's end, and whether that closes (the last ends at the first one's start
/// vertex). One edge is its own; several are edges that run on along one curve, in order
/// (`crate::beads` joins them, the pin's one edge where a Boolean cut it at seams). `None`
/// where an edge is missing or has no curve, or the interval is empty.
pub(crate) fn reach<'b>(body: &'b Brep, edges: &[EdgeId]) -> Option<(&'b Curve, Extent1d, bool)> {
    let first = body.edge(*edges.first()?)?;
    let last = body.edge(*edges.last()?)?;
    let EdgeShape::Curve { curve, interval } = first.shape() else {
        return None;
    };
    let EdgeShape::Curve { interval: end, .. } = last.shape() else {
        return None;
    };
    let joined = Extent1d::new(interval.min(), end.max())?;
    Some((curve, joined, first.start().id() == last.end().id()))
}

/// [`bead`] along `chain` ([`reach`]; its first edge `joint.edge`, whose faces and their
/// senses every edge of it shares) with the blocks a neighbour's wall cuts from it
/// afterwards at an inside corner ([`WallCut`]): a toe inside one of them counts as on its
/// face (the pin's `toes_on_faces_except`), as the cut removes it. A mitred bead is carried
/// `carry` past the chain's start and its end (the pin's `FootBlend::carried_past`): built
/// past the joint along its line, its toes checked on the joint only (the planar section
/// swept farther, or the toes' build along the carried line).
#[allow(clippy::too_many_arguments)]
pub(crate) fn bead_cut(
    body: &Brep,
    joint: Joint,
    chain: &[EdgeId],
    crown: Crown,
    run: &BeadRun,
    cuts: &[WallCut],
    carry: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Bead, BeadError> {
    let refused = |r| BeadError::Refused(r);
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(refused(BeadRefusal::OtherDocument));
    }
    let zone = res.zone();
    let mut budget = cx.budget();
    let id = joint.edge;
    let edge = body
        .edge(id)
        .ok_or_else(|| refused(BeadRefusal::NoEdge { edge: id }))?;
    let Some((curve, interval, _)) = reach(body, chain) else {
        return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
    };
    let interval = &interval;
    // The closed form takes a straight joint between flat faces (the pin's `straight` and
    // `flat_plane`): a line, or a NURBS curve proved within the approximation tolerance of
    // one, between planes, or NURBS faces proved within it of the plane through the joint.
    // Every other joint is the toes' build.
    let approx = res.approx().mm();
    let along_toes = |cx: &mut Cx<'_>| {
        crate::foot::bead_along(body, joint, chain, crown, run, Planar::No, cuts, carry, cx)
    };
    let Some((start, _)) = curve.line_within(*interval, approx) else {
        return along_toes(cx);
    };
    let (len, along) = (curve.point(interval.max()) - start)
        .length_and_unit()
        .ok_or_else(|| refused(BeadRefusal::NotTwoFaces { edge: id }))?;
    let along = along.as_vec();
    let middle = start + along * (0.5 * len);
    let pair = pair_uses(edge, &joint)?;
    let mut normals: Vec<Vec3> = Vec::with_capacity(2);
    for u in pair {
        match flat_normal(u.face(), start, along, middle, approx, &mut budget, cx)? {
            Some(n) => normals.push(n),
            None => return along_toes(cx),
        }
    }
    if len <= zone.mm() {
        return Err(refused(BeadRefusal::BelowResolution {
            length: Length::from_mm(len),
            floor: zone,
        }));
    }
    let mut sides: Vec<Side> = Vec::with_capacity(2);
    // whether each is a sheet's face (no material on either side)
    let mut sheet: Vec<bool> = Vec::with_capacity(2);
    for (u, n) in pair.into_iter().zip(normals) {
        budget.charge(1)?;
        let face = u.face();
        // A forward use has its face on its left seen from the front: into the face is
        // `n × run`, `run` the use's direction.
        let run = along * u.sense().sign();
        let into = n
            .cross(run)
            .normalized()
            .ok_or_else(|| refused(BeadRefusal::NotTwoFaces { edge: id }))?
            .as_vec();
        // a sheet's face takes its side toward the other face, below
        let (out, open) = match Material::of(face) {
            Material::Back => (n, false),
            Material::Front => (-n, false),
            Material::Neither => (n, true),
            Material::Both => return Err(refused(BeadRefusal::NotTwoFaces { edge: id })),
        };
        sides.push(Side {
            face: face.id(),
            into,
            out,
        });
        sheet.push(open);
    }
    let [mut first, mut second] =
        <[Side; 2]>::try_from(sides).map_err(|_| refused(BeadRefusal::NotTwoFaces { edge: id }))?;
    // on a sheet both sides of a face are the void's: the one toward the other face
    let [into1, into2] = [first.into, second.into];
    for ((this, other), open) in [(&mut first, into2), (&mut second, into1)]
        .into_iter()
        .zip(sheet)
    {
        if open {
            this.out = sheet_side(this.out, other)
                .ok_or_else(|| refused(BeadRefusal::NotInsideCorner { edge: id }))?;
        }
    }
    // An inside corner: each face rises on the other one's air side (the pin's `bead_pair`
    // reads both: faces of two parts meeting at an edge need not agree). `out1 · into2` is
    // the sine of that rise; at or below the angle zero the edge is outside or tangent.
    if first.out.dot(second.into) <= EFF_ZERO_RAD || second.out.dot(first.into) <= EFF_ZERO_RAD {
        return Err(refused(BeadRefusal::NotInsideCorner { edge: id }));
    }
    // no other face of the edge stands in the corner, read at the middle (after the
    // corner is found inside, as the pin's `bead_pair` reads them)
    for u in edge.uses() {
        let face = u.face();
        if face.id() == first.face
            || face.id() == second.face
            || Material::of(face) == Material::Both
        {
            continue;
        }
        let into = crate::foot::use_into(u, middle, along, &mut budget, cx)?
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        if in_corner(first.into, second.into, into) {
            return Err(refused(BeadRefusal::FaceInCorner {
                edge: id,
                face: face.id(),
            }));
        }
    }
    let wedge = fmath::atan2(
        first.into.cross(second.into).length(),
        first.into.dot(second.into),
    );
    // The planar crown or the foot blend (the pin's `planar_and_foot`): legs leaving a toe
    // obtuse have no swept section, and two distances name the toes along any joint, so
    // they are the foot blend's, built along this line between its planes.
    let section = match Section::new(joint.legs, wedge, crown, zone) {
        Err(BeadError::Unsupported(BeadUnsupported::ObtuseToe { .. }))
            if matches!(joint.legs, Legs::Distances(_)) =>
        {
            return along_toes(cx);
        }
        // spans or shaped ends: the foot blend's build, the planar section's legs and its
        // refusal, which names a fit only where the spans hold their ends at it
        Err(e @ BeadError::Refused(BeadRefusal::BeadCutsFace { .. })) if !run.is_whole() => {
            let legs = Section::new(joint.legs, wedge, Crown::Flat, zone)?.legs();
            let joint = Joint {
                legs: Legs::Distances(legs),
                ..joint
            };
            return crate::foot::bead_along(
                body,
                joint,
                chain,
                crown,
                run,
                Planar::Refused(e),
                cuts,
                carry,
                cx,
            );
        }
        made => made?,
    };
    if !run.is_whole() {
        let joint = Joint {
            legs: Legs::Distances(section.legs()),
            ..joint
        };
        return crate::foot::bead_along(
            body,
            joint,
            chain,
            crown,
            run,
            Planar::Fits,
            cuts,
            carry,
            cx,
        );
    }
    let legs = section.legs();
    // the first leg past its face, and each side's room (read up to that side)
    let mut past: Option<BeadError> = None;
    let mut rooms = [f64::INFINITY; 2];
    // a leg past its flat face where the face runs on over a round is carried over it where
    // nothing else shapes the bead (a flat crown, no wall cut, not carried past a mitre; the
    // run is whole here): then the other side's room is read too
    let plain = crown == Crown::Flat && cuts.is_empty() && carry == [0.0; 2];
    for ((side, leg), space_of) in [&first, &second].into_iter().zip(legs).zip(&mut rooms) {
        if past.is_some() && !plain {
            break;
        }
        cx.stop.check()?;
        let strip = Strip {
            start,
            along,
            into: side.into,
            len,
            zone: zone.mm(),
            slack: crate::corner::slack(legs.map(Length::mm)),
            approx,
        };
        let Some(face) = body.face(side.face) else {
            return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
        };
        let mut space = room(&[face], chain, &strip, cuts, &mut budget)?;
        if leg.mm() > space + zone.mm() {
            // a toe past its face: the faces it runs on onto past a split of the face (an
            // imprint, a seam, a plate of two faces), read only then (the pin's
            // `toes_on_faces`, #27211)
            let onward = crate::onward::onward(body, side.face, &mut budget, cx.stop)?;
            if !onward.is_empty() {
                let faces: Vec<_> = core::iter::once(face)
                    .chain(onward.iter().filter_map(|&g| body.face(g)))
                    .collect();
                space = room(&faces, chain, &strip, cuts, &mut budget)?;
            }
        }
        *space_of = space;
        if leg.mm() > space + zone.mm() && past.is_none() {
            past = Some(refused(BeadRefusal::LegPastFace {
                face: side.face,
                leg,
                room: Length::from_mm(space),
            }));
        }
    }
    if let Some(past) = past {
        // carried over the round, chosen from the closed-form room and the round's own
        // surface, not after a failed build (the pin's `carried_beads`, #27217)
        if plain {
            let sides = [(&first, legs[0], rooms[0]), (&second, legs[1], rooms[1])].map(
                |(s, leg, room)| crate::carry::CarrySide {
                    body,
                    face: s.face,
                    into: s.into,
                    leg: leg.mm(),
                    room,
                },
            );
            if let Some(bead) =
                crate::carry::carried(sides, start, along, len, &[[0.0, len]], cx, &mut budget)?
            {
                return Ok(bead);
            }
        }
        return Err(past);
    }
    cx.stop.check()?;
    // carried past the joint along its line (a mitre): the same section, from `carry[0]`
    // before the start to `carry[1]` past the end
    let [before, after] = carry;
    let from = start - along * before;
    build(
        &section,
        from,
        along,
        [&first, &second],
        len + before + after,
        cx,
        &budget,
    )
}

/// The unit normal of `face` at the joint through `start` along the unit `along` when the
/// face is flat there (the pin's `flat_plane`): a plane's own, or for a NURBS face with
/// positive weights whose control points all lie within `tol` (the approximation tolerance,
/// or the face's recorded accuracy when coarser) of the plane through the joint, that
/// plane's. The face lies in its control points' hull, so all of it lies that close to the
/// plane, and the bead is built on the plane. The plane's normal is the face's at the
/// joint's `middle`, made square to the joint, so the net is tested against the very plane
/// the bead stands on. `None` for any other face.
///
/// # Errors
///
/// [`BeadError::Exhausted`] and [`BeadError::Stopped`] from dropping `middle` on the face.
fn flat_normal(
    face: scx_brep::Face<'_>,
    start: Point3,
    along: Vec3,
    middle: Point3,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, BeadError> {
    let surface = face.surface();
    let net = match surface {
        Surface::Plane(p) => return Ok(Some(p.frame().z().as_vec())),
        Surface::Nurbs(n) => n,
        _ => return Ok(None),
    };
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(|&w| w > 0.0))
    {
        return Ok(None);
    }
    let Some(uv) = crate::foot::dropped(surface, middle, None, budget, cx)? else {
        return Ok(None);
    };
    let Some(n) = crate::foot::normal_at(surface, uv)
        .and_then(|n| (n - along * n.dot(along)).normalized())
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let tol = face
        .accuracy()
        .map_or(tol, |a| a.reveal_length().mm().max(tol));
    let flat = net.points().points().iter().all(|p| {
        let off = (Point3::new(p[0], p[1], p[2]) - start).dot(n).abs();
        off <= tol
    });
    Ok(flat.then_some(n))
}

/// The section swept along the edge from `start` over `len`.
fn build(
    section: &Section,
    start: Point3,
    along: Vec3,
    [first, second]: [&Side; 2],
    len: f64,
    cx: &mut Cx<'_>,
    budget: &Budget,
) -> Result<Bead, BeadError> {
    let defect = BeadError::Defect;
    let frame = Frame::new(start, along, first.into).ok_or_else(|| defect(BeadDefect::Frame))?;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let [d1, d2] = section.legs().map(Length::mm);
    let p0 = Point2::new(0.0, 0.0);
    let f1 = Point2::new(d1 * first.into.dot(x), d1 * first.into.dot(y));
    let f2 = Point2::new(d2 * second.into.dot(x), d2 * second.into.dot(y));
    let crown = match section.arc() {
        None => Segment::Line { start: f1, end: f2 },
        Some((radius, _)) => {
            let h = section.sagitta();
            let e = (f2 - f1)
                .normalized()
                .ok_or_else(|| defect(BeadDefect::Frame))?
                .as_vec();
            let mid = f1 + (f2 - f1) * 0.5;
            // `w`: the chord's square pointing away from the edge's point.
            let mut w = Vec2::new(-e.y, e.x);
            if w.dot(mid - p0) < 0.0 {
                w *= -1.0;
            }
            let apex = mid + w * h;
            let centre = apex - w * (h.signum() * radius);
            // Counter-clockwise when the centre-to-apex direction turns left into the chord's.
            let r = apex - centre;
            let sense = if r.x * e.y - r.y * e.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::Arc {
                centre,
                start: f1,
                end: f2,
                sense,
            }
        }
    };
    let outer = vec![
        Segment::Line { start: p0, end: f1 },
        crown,
        Segment::Line { start: f2, end: p0 },
    ];
    let region = Region::new(outer, Vec::new(), cx.doc.resolution())
        .map_err(|e| defect(BeadDefect::Section(e)))?;
    let made = extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, Length::from_mm(len)),
        cx,
    )
    .map_err(|e| defect(BeadDefect::Build(e)))?;
    let walls = made.faces.walls.first();
    let wall = |i: usize| walls.and_then(|w| w.get(i)).copied();
    let (Some(s1), Some(cr), Some(s2)) = (wall(0), wall(1), wall(2)) else {
        return Err(defect(BeadDefect::Frame));
    };
    let faces = BeadFaces {
        crowns: vec![cr],
        sides: [vec![s1], vec![s2]],
        ends: vec![made.faces.start, made.faces.end],
    };
    Ok(Bead {
        done: Done::new(made.body, Changes::default(), Report::empty(budget.used())),
        faces,
        section: Some(*section),
    })
}
