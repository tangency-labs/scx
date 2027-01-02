// Written for solidcorex. Apache-2.0.
//! The hollow of two bars that cross, past the wall at which their moved sides no longer meet
//! (issue #4755).
//!
//! Two round bars whose axes cross at a distance `D` meet in a concave edge while `D < R1 + R2`.
//! Moved in by a wall `w` their sides meet as long as `D < R1 + R2 - 2 w`. From then on
//! the points at least `w` inside are still one space: near the old edge they end on the tube
//! of radius `w` about it, tangent to both moved sides. With no edge left between the moved sides, nothing
//! is there for the extended offset to end them on, and a union of the moved bars leaves material
//! between two hollows that is thicker than the wall.
//!
//! **The route.** Points at least `w` inside a body are those at least `w - v` inside its points
//! at least `v` inside. So the body is moved in by a `v` at which the sides still meet, half the wall at
//! which they part, with the tube of radius `v` about each such edge ([`crate::round`]). The
//! rest of the way every face moves as it stands: the tube is then a face between two others, tangent
//! to both, and moves along its normals ([`crate::moved_round`]), as there is no edge to roll a
//! ball on again ([`rolls_on_nothing`]). Every other edge is sharp in both steps, as in one.
//!
//! **Where the tube folds.** From some wall on the tube of its radius folds over itself (bars of radius 5,
//! 8 apart, from 3.479). The hollow goes on there with a crease in the round, which is not built: the wall is
//! refused ([`OffsetError::TubeFolds`]), also where the way between the bars has closed, as a strip of
//! it stays along the edge.
//!
//! **Where the round would run into another face.** The round moves as it stands, so nothing trims it against
//! a face it has no edge with: the end of a short bar, moved in, can pass into it, and the wall there is
//! thinner than asked. So each round that lies between two parted bars is shown clear of every face it
//! shares no edge with ([`rounds_clear`]), by boxes that hold its pieces, or the move is refused
//! ([`ShellWhy::RoundMeets`]). A round and a face that come within the resolution are refused too.
//!
//! solidcore rounds the same edges (`find_parted_edges`), in one step, and refuses the same walls.
//!
//! **When it is asked.** Once the sides have parted the extended offset has no edge there and refuses the change of
//! topology; only then are the edges looked at, so a shell that builds pays nothing for it. Whether a
//! pair has parted is decided from the two cylinders: the distance of their axes and their radii. A wall on
//! a net is read as the cylinder it is proved to be. A pair that meets by less than the resolution
//! has parted.

use core::cell::OnceCell;
use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_local::Offsetting;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{RecognizeKinds, Surface, SurfaceError, recognize_kinds};

use crate::error::{
    OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, ShellWhy,
};
use crate::join::{Join, Offset, offset_faces_opened};
use crate::regions::outward;
use crate::round::{SMOOTH, round_some, tubes_regular};
use crate::terms::{pay, rounding};
use crate::thin::{net_part, outward_plane};

/// Under this sine two axes run one way: their moved sides are read in a section (`crate::terms`).
const ONE_WAY: f64 = 1e-12;

/// A cylinder with the material inside.
#[derive(Debug, Clone, Copy)]
struct Bar {
    o: Point3,
    z: Vec3,
    r: f64,
}

impl Bar {
    /// The bar `face` is a wall of, if it is one.
    fn of(
        face: Face<'_>,
        zone: scx_num::units::Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        let c = match face.surface() {
            Surface::Cylinder(c) => *c,
            s @ Surface::Nurbs(net) => {
                pay(budget, stop, 1 + net.points().points().len())?;
                let Some(over) = face.uv_box() else {
                    return Ok(None);
                };
                match recognize_kinds(s, &over, zone, RecognizeKinds::Cylinder, budget, stop) {
                    Ok(Some(seen)) => match seen.surface {
                        Surface::Cylinder(c) => c,
                        _ => return Ok(None),
                    },
                    Err(SurfaceError::Exhausted(_)) => return Err(OffsetError::Exhausted),
                    Err(SurfaceError::Stopped) => return Err(OffsetError::Stopped),
                    Ok(None) | Err(_) => return Ok(None),
                }
            }
            _ => return Ok(None),
        };
        let Some((q, n)) = outward(face) else {
            return Ok(None);
        };
        let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
        let out = (q - o) - z * (q - o).dot(z);
        Ok((out.dot(n) > 0.0).then_some(Self {
            o,
            z,
            r: c.radius().mm(),
        }))
    }

    /// By how much the two radii together pass the distance of the axes; `None` for axes that run one way.
    fn overlap(&self, other: &Self) -> Option<f64> {
        let n = self.z.cross(other.z);
        let sine = n.length();
        (sine > ONE_WAY)
            .then(|| self.r + other.r - ((other.o - self.o).dot(n) / sine).abs())
            .filter(|by| *by > 0.0)
    }

    /// Whether the two, on axes that do not run one way, have parted, moved in by `wall`.
    fn apart(
        &self,
        other: &Self,
        wall: f64,
        least: &mut Least<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        if self.z.cross(other.z).length() <= ONE_WAY {
            return Ok(false);
        }
        match self.overlap(other) {
            Some(by) => least.passes(by - 2.0 * wall, budget, stop),
            None => Ok(true),
        }
    }
}

/// The least that two bars overlap by, or that is left of one, which still counts: the resolution less the
/// rounding of `body`'s coordinates. That rounding is of the body's box, so the boxes are paid for before
/// they are read, once, and only for what is below the resolution.
struct Least<'a> {
    body: &'a Brep,
    kept: Option<f64>,
}

impl<'a> Least<'a> {
    fn of(body: &'a Brep) -> Self {
        Self { body, kept: None }
    }

    /// The least, with the boxes of the body paid for and built.
    fn read(&mut self, budget: &mut Budget, stop: &Stop) -> Result<f64, OffsetError> {
        if let Some(least) = self.kept {
            return Ok(least);
        }
        self.body.read_boxes_by(|n| pay(budget, stop, n))?;
        let least = self.body.resolution().zone().mm() - rounding(self.body);
        self.kept = Some(least);
        Ok(least)
    }

    /// Whether `left` is less than the least.
    fn passes(&mut self, left: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        Ok(left < self.body.resolution().zone().mm() && left < self.read(budget, stop)?)
    }
}

/// The edges between two bars whose sides part on the way in by `wall`, and the least overlap of them.
fn parting(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(BTreeSet<EdgeId>, f64)>, OffsetError> {
    let zone = body.resolution().zone_accuracy();
    let mut least = Least::of(body);
    let round = |f: FaceId| {
        (body.face(f)).filter(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Nurbs(_)))
    };
    let mut edges = BTreeSet::new();
    let mut thinnest = f64::INFINITY;
    for edge in body.edges() {
        pay(budget, stop, 1)?;
        let Some([f, g]) = body.edge_face_pair(edge.id()) else {
            continue;
        };
        if f == g || opened.contains(&f) || opened.contains(&g) {
            continue;
        }
        let (Some(f), Some(g)) = (round(f), round(g)) else {
            continue;
        };
        let Some(a) = Bar::of(f, zone, budget, stop)? else {
            continue;
        };
        let Some(b) = Bar::of(g, zone, budget, stop)? else {
            continue;
        };
        let Some(overlap) = a.overlap(&b) else {
            continue;
        };
        // one the wall takes whole has no hollow to go on into
        if !least.passes(overlap - 2.0 * wall, budget, stop)?
            || least.passes(a.r.min(b.r) - wall, budget, stop)?
        {
            continue;
        }
        match convex_along(body, edge.id(), SMOOTH, budget, stop) {
            Ok(ConvexAlong::Concave) => {}
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => continue,
        }
        edges.insert(edge.id());
        thinnest = thinnest.min(overlap);
    }
    Ok((!edges.is_empty()).then_some((edges, thinnest)))
}

/// The hollow of `body` by the inward wall `t < 0` with `opened` faces open and the faces of `asks` moved,
/// where two of its bars part on the way (module docs); `None` where none do, and then `spent` grows by the
/// look, which is noted in the scratch too, as no report carries it.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`], and what either step refuses: no other route
/// has the way between the bars.
pub(crate) fn hollow(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    asks: &[(FaceId, Length)],
    t: f64,
    spent: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    cx.own_budget(|budget, cx| {
        let read = parting(body, opened, -t, budget, cx.stop)?;
        let Some((edges, overlap)) = read else {
            cx.scratch.note_unreported(budget.used());
            *spent = spent.saturating_add(budget.used());
            return Ok(None);
        };
        // the whole tube is asked first, on the edge itself, so a wall at which it folds is told as such
        pay(budget, cx.stop, edges.len())?;
        let tubes: Vec<(EdgeId, f64, bool)> = edges.iter().map(|&e| (e, -t, false)).collect();
        tubes_regular(body, &tubes, budget, cx.stop)?;
        // what is counted here and in no step's report
        let mut looked = budget.used();
        let first = 0.25 * overlap;
        let by = |faces: &mut dyn Iterator<Item = FaceId>, d: f64| -> Vec<(FaceId, Length)> {
            faces.map(|f| (f, Length::from_mm(-d))).collect()
        };
        let asked = by(&mut asks.iter().map(|a| a.0), first);
        let whole = Offsetting::Body {
            open: opened,
            inset: true,
        };
        let rounded = cx.metered(budget, |cx| {
            round_some(body, &asked, Some(&edges), whole, cx)
        })?;
        let faces = rounded.body.faces().len();
        pay(budget, cx.stop, faces)?;
        looked = looked.saturating_add(u64::try_from(faces).unwrap_or(u64::MAX));
        let rest = by(
            &mut (rounded.body.faces().map(Face::id)).filter(|f| !opened.contains(f)),
            -t - first,
        );
        let moved = cx
            .metered(budget, |cx| {
                offset_faces_opened(&rounded.body, &rest, opened, Join::Extend, cx)
            })
            .map_err(|e| from_the_start(e, first))?;
        let mut made = rounded.then(moved.done);
        made.report.extend(Report::empty(looked));
        Ok(Some(made))
    })
}

/// That every round of `body` that lies between two bars whose sides do not meet, moved there as it
/// stood, keeps clear of each face it shares no edge with (module docs); what the reading took. `body`
/// is an inward offset of `input`, which the refusal names a face of.
///
/// # Errors
///
/// [`ShellWhy::RoundMeets`]; [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
pub(crate) fn rounds_clear(input: &Brep, body: &Brep, cx: &mut Cx<'_>) -> Result<u64, OffsetError> {
    let mut budget = cx.budget();
    let read = clear_rounds(input, body, &mut budget, cx.stop);
    // all it took is told on whichever way out, and where it refuses, as in no report
    cx.scratch.note_charged(budget.used());
    if read.is_err() {
        cx.scratch.note_unreported(budget.used());
    }
    read.map(|()| budget.used())
}

/// [`rounds_clear`] on `budget`.
fn clear_rounds(
    input: &Brep,
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let zone = body.resolution().zone_accuracy();
    let mut least = Least::of(body);
    pay(budget, stop, body.faces().len())?;
    // each face with its box, made for the first round that is asked
    let mut boxed: Option<Vec<(Face<'_>, Option<Extent3d>)>> = None;
    for f in body.faces() {
        let Surface::Nurbs(net) = f.surface() else {
            continue;
        };
        let mut moved = false;
        for u in f.uses() {
            pay(budget, stop, 1)?;
            let edge = u.edge();
            moved |= edge.accuracy().is_some_and(|r| {
                matches!(
                    r.basis.lead(),
                    Basis::Sampled {
                        owed: Owed::MovedRound
                    }
                )
            });
        }
        if !moved {
            continue;
        }
        // an edge may have any number of faces
        let mut beside = BTreeSet::from([f.id()]);
        for u in f.uses() {
            for fin in u.edge().fins() {
                pay(budget, stop, 1)?;
                beside.insert(fin.face);
            }
        }
        let mut bars: Vec<Bar> = Vec::new();
        for g in beside.iter().filter(|g| **g != f.id()) {
            pay(budget, stop, 1)?;
            let Some(g) = body.face(*g) else { continue };
            bars.extend(Bar::of(g, zone, budget, stop)?);
        }
        pay(budget, stop, bars.len().saturating_mul(bars.len()))?;
        let mut apart = false;
        for (i, a) in bars.iter().enumerate() {
            for b in bars.iter().skip(i + 1) {
                apart = apart || a.apart(b, 0.0, &mut least, budget, stop)?;
            }
        }
        if !apart {
            continue;
        }
        let boxed = match &mut boxed {
            Some(boxed) => boxed,
            none => none.insert(boxes(&mut least, budget, stop)?),
        };
        pay(budget, stop, boxed.len())?;
        let round = Round {
            face: f,
            net,
            bx: (boxed.iter().find(|(g, _)| g.id() == f.id())).and_then(|(_, b)| *b),
            part: OnceCell::new(),
        };
        for &(g, box_g) in boxed.iter().filter(|(g, _)| !beside.contains(&g.id())) {
            if !clear(&round, (g, box_g), zone.length().mm(), budget, stop)? {
                // the face by a name the input has, else the round
                let face = if input.face(g.id()).is_some() {
                    g.id()
                } else {
                    f.id()
                };
                let why = ShellWhy::RoundMeets { face };
                return Err(OffsetError::Unsupported(OffsetUnsupported::Shell(why)));
            }
        }
    }
    Ok(())
}

/// How often a piece of a round is cut in four before it is given up as not clear.
const CUTS: u32 = 10;

/// The faces of the body of `least`, each with its box. The boxes, if `least` has not, and the rims they are
/// widened by are paid for before they are read.
fn boxes<'a>(
    least: &mut Least<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Face<'a>, Option<Extent3d>)>, OffsetError> {
    least.read(budget, stop)?;
    let mut all = Vec::new();
    for f in least.body.faces() {
        pay(budget, stop, 1)?;
        for _ in f.uses() {
            pay(budget, stop, 1)?;
        }
        all.push((f, f.bounding_box()));
    }
    Ok(all)
}

/// The part of its net a face is on, and how far from the net over it the face goes ([`net_part`]).
type Part = (Extent2d, f64);

/// A round moved in place.
struct Round<'a> {
    face: Face<'a>,
    net: &'a NurbsSurface<3>,
    bx: Option<Extent3d>,
    /// The [`part`] of it, once a face whose box it meets has asked for it.
    part: OnceCell<Option<Part>>,
}

/// The [`Part`] of `net` that `face` is on, paid for before each read: its trim and, where it runs on past
/// an open end, the weights and the control points.
fn part(
    face: Face<'_>,
    net: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Part>, OffsetError> {
    let cover = face
        .net_cover_past_within(|n| pay(budget, stop, usize::try_from(n).unwrap_or(usize::MAX)))?;
    let Some((uv, past)) = cover else {
        return Ok(None);
    };
    if past != 0.0 {
        let weights = net.weights().map_or(0, |w| w.points().len());
        pay(budget, stop, net.points().points().len() + weights)?;
    }
    Ok(net_part(net, (uv, past)))
}

/// Whether the `round` is shown more than `zone` from the face `g` with its box: by the two boxes, else
/// piece by piece. Each piece of the net is held by the box of its control points. It is clear where
/// that box stands off the box of `g`, where `g` is a plane and the box lies on its hollow side, or where a
/// bound of the distance from `g`'s surface says so; a piece that is not is cut in four. Against a net the
/// two are cut by turns.
fn clear(
    round: &Round<'_>,
    (g, box_g): (Face<'_>, Option<Extent3d>),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    pay(budget, stop, 1)?;
    let Some(box_g) = box_g else {
        return Ok(false);
    };
    if (round.bx).is_some_and(|b| b.min_distance(&box_g) > zone) {
        return Ok(true);
    }
    let net = round.net;
    let of_round = if let Some(read) = round.part.get() {
        *read
    } else {
        let read = part(round.face, net, budget, stop)?;
        *round.part.get_or_init(|| read)
    };
    let Some((over, past)) = of_round else {
        return Ok(false);
    };
    let plane = outward_plane(g);
    let other = match g.surface() {
        Surface::Nurbs(n) => part(g, n, budget, stop)?.map(|(over, past)| (&**n, over, past)),
        _ => None,
    };
    let far = zone + past + other.map_or(0.0, |o| o.2);
    let mut left = vec![(over, other.map(|o| o.1), 0_u32)];
    while let Some((uv, uv_g, cuts)) = left.pop() {
        let Some(piece) = hull(net, &uv, budget, stop)? else {
            return Ok(false);
        };
        let c = piece.mid();
        let r = 0.5 * (piece.max() - piece.min()).length() + far;
        let off = piece.min_distance(&box_g) > far
            || plane.is_some_and(|(o, n)| {
                let half = (piece.max() - piece.min()) * 0.5;
                let reach = half.x * n.x.abs() + half.y * n.y.abs() + half.z * n.z.abs();
                n.dot(c - o) + reach < -far
            })
            || match (other, uv_g) {
                (Some((n, ..)), Some(uv_g)) => {
                    hull(n, &uv_g, budget, stop)?.is_some_and(|b| b.min_distance(&piece) > far)
                }
                // a closed form's bound is one evaluation
                _ => {
                    !matches!(g.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
                        && plane.is_none()
                        && (g.surface().distance_floor(c, None, r)).is_some_and(|d| d > r)
                }
            };
        if off {
            continue;
        }
        let most = if uv_g.is_some() { 2 * CUTS } else { CUTS };
        if cuts == most {
            return Ok(false);
        }
        let quarters = |uv: &Extent2d| {
            let (u, v) = (
                0.5 * (uv.x_min() + uv.x_max()),
                0.5 * (uv.y_min() + uv.y_max()),
            );
            [
                (uv.x_min(), uv.y_min(), u, v),
                (u, uv.y_min(), uv.x_max(), v),
                (uv.x_min(), v, u, uv.y_max()),
                (u, v, uv.x_max(), uv.y_max()),
            ]
            .map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d))
        };
        let of_g = uv_g.filter(|_| cuts % 2 == 1);
        for part in quarters(of_g.as_ref().unwrap_or(&uv)) {
            let Some(part) = part else { return Ok(false) };
            left.push(match of_g {
                Some(_) => (uv, Some(part), cuts + 1),
                None => (part, uv_g, cuts + 1),
            });
        }
    }
    Ok(true)
}

/// The box of the control points of `net` over `uv`, which holds the net there; `None` where a weight is
/// not above zero or the piece cannot be cut out.
fn hull(
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent3d>, OffsetError> {
    pay(budget, stop, net.points().points().len())?;
    if net
        .weights()
        .is_some_and(|w| w.points().iter().any(|w| w.is_nan() || *w <= 0.0))
    {
        return Ok(None);
    }
    Ok(crate::thin::net_hull(net, *uv, 1).and_then(Extent3d::hull))
}

/// `e`, a refusal of the move on from `first`, with the distance at which a face collapses told from the
/// body as given.
fn from_the_start(mut e: OffsetError, first: f64) -> OffsetError {
    if let OffsetError::Faces(OffsetFacesError::Face {
        cause: OffsetSurfaceError::Collapses { at, .. },
        ..
    }) = &mut e
    {
        *at += first.copysign(*at);
    }
    e
}

/// Whether the two faces a round lies between are bars that have parted, moved in by `-by`: there
/// is no edge between them for the ball to roll along, and the round moves as it stands.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
pub(crate) fn rolls_on_nothing(
    body: &Brep,
    supports: [FaceId; 2],
    by: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    if by >= 0.0 {
        return Ok(false);
    }
    let zone = body.resolution().zone_accuracy();
    cx.own_budget(|budget, cx| {
        let mut bars = [None; 2];
        for (bar, f) in bars.iter_mut().zip(supports) {
            pay(budget, cx.stop, 1)?;
            let Some(face) = body.face(f) else {
                return Ok(false);
            };
            *bar = Bar::of(face, zone, budget, cx.stop)?;
            if bar.is_none() {
                break;
            }
        }
        let apart = match bars {
            [Some(a), Some(b)] => a.apart(&b, -by, &mut Least::of(body), budget, cx.stop)?,
            _ => false,
        };
        cx.scratch.note_charged(budget.used());
        Ok(apart)
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;
    use crate::terms::payments;

    /// Bars of radius 5 along x and along y, 8 apart, the second given first where `turned`.
    fn bars(turned: bool) -> Brep {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let mut bar = |o: [f64; 3], z: Vec3, x: Vec3| {
            let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
            let long = Length::from_mm(40.0);
            scx_make::cylinder(&f, Length::from_mm(5.0), long, &mut cx)
                .unwrap()
                .body
        };
        let a = bar([-20.0, 0.0, 0.0], Vec3::X, Vec3::Y);
        let b = bar([0.0, -20.0, 8.0], Vec3::Y, Vec3::X);
        let (a, b) = if turned { (b, a) } else { (a, b) };
        boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap().body
    }

    /// The moved sides part where they overlap by less than the resolution, at a wall of 1 here. An overlap
    /// of just the resolution stays.
    #[test]
    fn bars_part_where_less_than_the_resolution_is_left() {
        for body in [bars(false), bars(true)] {
            let read = |wall: f64, open: &BTreeSet<FaceId>| {
                let mut budget = Budget::unlimited();
                parting(&body, open, wall, &mut budget, &Stop::new()).unwrap()
            };
            let none = BTreeSet::new();
            for (left, parts) in [
                (2e-5, false),
                (1e-5, false),
                (9e-6, true),
                (0.0, true),
                (-3.0, true),
            ] {
                assert_eq!(read(1.0 - 0.5 * left, &none).is_some(), parts, "{left}");
            }
            let (edges, overlap) = read(1.5, &none).unwrap();
            assert!((overlap - 2.0).abs() < 1e-12 && !edges.is_empty());
            let side = (body.faces())
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            assert!(read(1.5, &BTreeSet::from([side.id()])).is_none());
            // the wall takes both bars whole
            assert!(read(5.0, &none).is_none());
        }
    }

    /// On just what it needs the reading is made, with one unit less it is `Exhausted`, and a stop is seen at
    /// each of its payments.
    #[test]
    fn the_reading_is_paid_to_the_unit_and_stops_on_the_way() {
        let (body, none) = (bars(false), BTreeSet::new());
        let run = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let made = parting(&body, &none, 1.5, &mut budget, stop);
            (made, budget.used())
        };
        let (made, need) = run(u64::MAX, &Stop::new());
        assert!(made.unwrap().is_some());
        assert!(run(need, &Stop::new()).0.unwrap().is_some());
        for grant in [need - 1, need / 2, 0] {
            let short = run(grant, &Stop::new()).0;
            assert!(
                matches!(short, Err(OffsetError::Exhausted)),
                "{grant} of {need}: {short:?}"
            );
        }
        for left in [0, 1, 5] {
            let halted = payments::stopped_after(left, |stop| run(u64::MAX, stop).0);
            assert!(
                matches!(halted, Err(OffsetError::Stopped)),
                "{left}: {halted:?}"
            );
        }
    }

    /// The proof that the whole tube does not fold is on the budget of the operation: on just what it takes the
    /// fold is found, with one unit less, or stopped, it is not.
    #[test]
    fn the_proof_of_the_tube_is_paid_to_the_unit() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let (body, none, doc) = (bars(false), BTreeSet::new(), Document::default());
        let asks: Vec<(FaceId, Length)> = (body.faces())
            .map(|f| (f.id(), Length::from_mm(-3.5)))
            .collect();
        let run = |grant: u64, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let made = hollow(&body, &none, &asks, -3.5, &mut 0, &mut cx).map(|d| d.is_some());
            (made, scratch.unreported())
        };
        let (made, need) = run(u64::MAX, &Stop::new());
        assert!(
            matches!(made, Err(OffsetError::TubeFolds { .. })),
            "{made:?}"
        );
        let mut looked = Budget::unlimited();
        parting(&body, &none, 3.5, &mut looked, &Stop::new()).unwrap();
        assert!(need > looked.used() + 1000, "{need}");
        let made = run(need, &Stop::new()).0;
        assert!(
            matches!(made, Err(OffsetError::TubeFolds { .. })),
            "{made:?}"
        );
        // the last but one and the last but 1000 run out within the proof
        for grant in [need - 1, need - 1000, need / 2, looked.used(), 0] {
            let short = run(grant, &Stop::new()).0;
            assert!(
                matches!(short, Err(OffsetError::Exhausted)),
                "{grant} of {need}: {short:?}"
            );
        }
        let edges = body.edges().len();
        for left in [0, 1, edges] {
            let halted =
                payments::stopped_after(left.try_into().unwrap(), |stop| run(u64::MAX, stop).0);
            assert!(
                matches!(halted, Err(OffsetError::Stopped)),
                "{left}: {halted:?}"
            );
        }
    }

    /// A block 16 x 1 x 1 whose top is a net of 300 rows with weights that ends 1e-7 short of the block, and
    /// that top; its low corner at `o`.
    fn past_its_net(o: [f64; 3]) -> (Brep, FaceId) {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let (doc, mut p) = (Document::default(), PlainCx::new());
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        let size = [16.0, 1.0, 1.0].map(Length::from_mm);
        let made = scx_make::block(&f, size, &mut p.cx(&doc)).unwrap();
        let up = |f: &Face<'_>| outward_plane(*f).is_some_and(|(_, n)| n.z > 0.99);
        let top = made.body.faces().find(up).unwrap().id();
        let (rows, end) = (300_u32, 16.0 - 1e-7);
        let at = |k: u32| end * (f64::from(k) / f64::from(rows - 1));
        let knots = [vec![0.0], (0..rows).map(at).collect(), vec![end]].concat();
        let points = (0..rows)
            .flat_map(|k| [-1.0, 2.0].map(|y| [o[0] + at(k), o[1] + y, o[2] + 1.0]))
            .collect();
        // all alike, so that the rows stay evenly spaced between knots
        let weights = vec![1.5; 2 * rows as usize];
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap(),
            Net::new(rows as usize, 2, points).unwrap(),
            Some(Net::new(rows as usize, 2, weights).unwrap()),
        )
        .unwrap();
        assert!(net.weights().is_some());
        let mut d = made.body.edit();
        d.face_mut(top).unwrap().surface = net.into();
        let (body, _) = d.finish(&doc).unwrap();
        assert!(body.face(top).unwrap().net_cover_past().unwrap().1 > 0.0);
        (body, top)
    }

    /// A round that runs on past its net: a face whose box stands off costs the one unit and reads nothing of it. Its
    /// 600 weights and the 1200 numbers of its hull are paid for before they are read, once for all the faces
    /// near it, and so are those of a face beside it that runs on past its own.
    #[test]
    fn a_round_past_its_net_is_read_only_for_a_face_near_it_and_paid() {
        let (a, f) = past_its_net([0.0; 3]);
        let (b, near) = past_its_net([0.0, 0.5, 0.0]);
        let (c, far) = past_its_net([0.0, 0.0, 9.0]);
        let [f, near, far] = [(&a, f), (&b, near), (&c, far)].map(|(b, f)| b.face(f).unwrap());
        let Surface::Nurbs(net) = f.surface() else {
            panic!("a net");
        };
        let side = b
            .faces()
            .find(|g| outward_plane(*g).is_some_and(|(_, n)| n.y < -0.99));
        let side = side.unwrap();
        // whether each face is clear and the work after it
        let run = |faces: &[Face<'_>], grant: u64, stop: &Stop| {
            let round = Round {
                face: f,
                net,
                bx: f.bounding_box(),
                part: OnceCell::new(),
            };
            let (mut budget, mut told) = (Budget::new(grant), Vec::new());
            for &g in faces {
                match clear(&round, (g, g.bounding_box()), 1e-5, &mut budget, stop) {
                    Ok(clear) => told.push((clear, budget.used())),
                    Err(e) => return (told, budget.used(), Some(e)),
                }
            }
            (told, budget.used(), None)
        };
        let all = |faces: &[Face<'_>]| {
            let (told, used, e) = run(faces, u64::MAX, &Stop::new());
            assert!(e.is_none(), "{e:?}");
            (told, used)
        };
        assert_eq!(all(&[far; 50]).0.last(), Some(&(true, 50)));
        let one = all(&[side]).1;
        let two = all(&[side, side]).1;
        assert!(one > 1800 && two - one < one - 1800, "{one}, {two}");
        let netted = all(&[near]).1;
        assert!(netted > 2 * 1800, "{netted}");
        for (g, need) in [(side, one), (near, netted)] {
            assert!(run(&[g], need, &Stop::new()).2.is_none());
            // within the weights, within the hull, and the last unit; where `g` is the net, in its own too
            for grant in [need - 1, 1700, 1000, 300, 1, 0] {
                let short = run(&[g], grant, &Stop::new()).2;
                assert!(
                    matches!(short, Some(OffsetError::Exhausted)),
                    "{grant} of {need}: {short:?}"
                );
            }
        }
        // a stop at each payment of the two covers
        for (face, name) in [(f, "the round"), (near, "the face beside it")] {
            let Surface::Nurbs(net) = face.surface() else {
                panic!("a net");
            };
            let (mut free, mut last, mut within) = (Budget::unlimited(), 0, 0);
            part(face, net, &mut free, &Stop::new()).unwrap();
            for left in 0..10_000 {
                let (made, used) = payments::stopped_after(left, |stop| {
                    let mut budget = Budget::unlimited();
                    (part(face, net, &mut budget, stop), budget.used())
                });
                if made.is_ok() {
                    assert_eq!(used, free.used());
                    break;
                }
                assert!(
                    matches!(made, Err(OffsetError::Stopped)),
                    "{name}: {made:?}"
                );
                within += u32::from(used - last == 256);
                last = used;
            }
            // the blocks of 256 of the 600 weights, and the hull of 1200 numbers after them
            assert_eq!((within, free.used() - last), (2, 1200), "{name}");
        }
    }

    /// The look at the moved rounds of a hollow: paid to the unit, and stopped at each of its first payments.
    #[test]
    fn the_look_at_the_rounds_is_paid_to_the_unit_and_stops_on_the_way() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let (body, none, doc) = (bars(false), BTreeSet::new(), Document::default());
        let asks: Vec<(FaceId, Length)> = (body.faces())
            .map(|f| (f.id(), Length::from_mm(-1.5)))
            .collect();
        let mut p = PlainCx::new();
        let made = hollow(&body, &none, &asks, -1.5, &mut 0, &mut p.cx(&doc));
        let made = made.unwrap().unwrap().body;
        let run = |grant: u64, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            rounds_clear(&body, &made, &mut cx)
        };
        let need = run(u64::MAX, &Stop::new()).unwrap();
        println!("{need} for {} faces", made.faces().len());
        assert!(need > 2 * u64::try_from(made.faces().len()).unwrap());
        assert_eq!(run(need, &Stop::new()).unwrap(), need);
        for grant in [need - 1, need / 2, 0] {
            let short = run(grant, &Stop::new());
            assert!(
                matches!(short, Err(OffsetError::Exhausted)),
                "{grant} of {need}: {short:?}"
            );
        }
        for left in [0, 1, 5, 9] {
            let halted = payments::stopped_after(left, |stop| run(u64::MAX, stop));
            assert!(
                matches!(halted, Err(OffsetError::Stopped)),
                "{left}: {halted:?}"
            );
        }
    }

    /// The boxes of a body no one has read yet are built once their whole price is paid, and not for a body with
    /// no two bars that part: a stop, or a grant that runs out, at any payment before leaves them unbuilt.
    #[test]
    fn a_cold_body_is_paid_for_before_its_boxes_are_built() {
        type Walk<'a> = &'a dyn Fn(&Brep, &mut Budget, &Stop) -> Result<(), OffsetError>;
        let doc = Document::default();
        // a finished body without boxes, and whether it has them
        let cold = |body: &Brep| body.edit().finish(&doc).unwrap().0;
        let built = |body: &Brep| {
            let told = format!("{body:?}");
            assert_ne!(told.contains("boxes: true"), told.contains("boxes: false"));
            told.contains("boxes: true")
        };
        let (two, none) = (bars(false), BTreeSet::new());
        let asks: Vec<(FaceId, Length)> = (two.faces())
            .map(|f| (f.id(), Length::from_mm(-1.5)))
            .collect();
        let mut p = PlainCx::new();
        let made = hollow(&two, &none, &asks, -1.5, &mut 0, &mut p.cx(&doc));
        let made = made.unwrap().unwrap().body;
        let parts = |body: &Brep, wall: f64, budget: &mut Budget, stop: &Stop| {
            parting(body, &none, wall, budget, stop).map(|_| ())
        };
        let rounds: Walk<'_> = &|body, budget, stop| clear_rounds(&two, body, budget, stop);
        let parted: Walk<'_> = &|body, budget, stop| parts(body, 1.5, budget, stop);
        let held: Walk<'_> = &|body, budget, stop| parts(body, 0.5, budget, stop);
        // (walk, body, whether it has two bars that part)
        let net = past_its_net([0.0; 3]).0;
        for (name, walk, body, asked) in [
            ("rounds", rounds, &made, true),
            ("parting", parted, &two, true),
            ("rounds, none moved", rounds, &net, false),
            ("parting, none parts", held, &two, false),
        ] {
            let mut price = 0;
            cold(body)
                .read_boxes_by(|n| {
                    price += u64::try_from(n).unwrap();
                    Ok::<(), OffsetError>(())
                })
                .unwrap();
            let run = |grant: u64, stop: &Stop| {
                let body = cold(body);
                assert!(!built(&body), "{name}: read before the walk");
                let mut budget = Budget::new(grant);
                let end = walk(&body, &mut budget, stop);
                (end, budget.used(), built(&body))
            };
            let (end, need, has) = run(u64::MAX, &Stop::new());
            end.unwrap();
            assert_eq!(has, asked, "{name}");
            let (body, mut budget) = (cold(body), Budget::unlimited());
            let (mut least, stop) = (Least::of(&body), Stop::new());
            for _ in 0..2 {
                least.read(&mut budget, &stop).unwrap();
                assert_eq!(budget.used(), price, "{name}: paid for once");
            }
            for grant in [0, 1, need / 2, need - 1] {
                let (end, used, has) = run(grant, &Stop::new());
                assert!(
                    matches!(end, Err(OffsetError::Exhausted)),
                    "{name}: {end:?}"
                );
                assert!(!has || used >= price, "{name}: {used} of {price}");
            }
            let (mut stops, mut left) = (0, 0);
            loop {
                let (end, used, has) = payments::stopped_after(left, |stop| run(u64::MAX, stop));
                if end.is_ok() {
                    break;
                }
                assert!(matches!(end, Err(OffsetError::Stopped)), "{name}: {end:?}");
                assert!(left > 0 || (used == 0 && !has), "{name}: {used}");
                assert!(!has || used >= price, "{name}: {used} of {price}");
                stops += 1;
                left += 1 + left / 8;
            }
            assert!(stops > 0, "{name}");
        }
    }
}
