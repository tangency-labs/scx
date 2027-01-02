// Written for solidcorex. Apache-2.0.
//! What sunk text takes past the wall's edge (PF6779).
//!
//! The slab's sides stand square to the wall. Where the face beside the wall falls away from it, as a
//! chamfer does, or closes on it, as a slot's side in a round wall does, the body has material between
//! that face and the slab's side: cutting the slab alone would leave it standing as a ridge. Sinking
//! the text takes it too, down to its depth and no further than the neighbour's own foot.
//!
//! On a flat wall the slab is made over the wall and the faces that fall away from it ([`falling`]),
//! while the way goes on down. On any other wall it is joined by what the body loses
//! when the wall alone is moved in by the depth, its neighbours carried on to it ([`Moved`]).

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Descent, descent_along, face_range_along};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, Warning};
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, RegionId};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, PastEnd, offset_faces_with};
use scx_surface::{Plane, Surface};

use super::clip::{From, Labels, solids, traced};
use super::slab::{self, Slab};
use super::{EmbossCause, EmbossError, fail};
use crate::error::Stage;

/// The faces beside the wall that `piece`, a profile's part of `slab`, runs out to and that do not
/// stand square to the wall there, `flat` its plane where it is flat. Read over the stretch the profile covers, the slab's side it cuts
/// out, for the slab's whole `depth`: a face within `tol` of that side is square.
pub(super) fn leaning(
    body: &Brep,
    flat: Option<&Frame>,
    slab: &Slab,
    (piece, faces): (&Brep, &Labels),
    depth: f64,
    tol: f64,
) -> Result<BTreeSet<FaceId>, BodyqError> {
    let mut out = BTreeSet::new();
    for side in piece.faces() {
        let Some(From::Beside(edges)) = faces.get(&side.id()) else {
            continue;
        };
        for by in slab.along(edges) {
            let Some(beside) = body.face(by) else {
                continue;
            };
            let square = match (beside.surface(), flat) {
                (Surface::Plane(p), _) => {
                    let n = Vec3::from(p.frame().z());
                    let height = p.frame().origin().to_vec().dot(n);
                    let h = face_range_along(side, n)?;
                    h.lo >= height - tol && h.hi <= height + tol
                }
                // Its lines go off from the wall's normal by this much over the depth.
                (Surface::Cylinder(c), Some(on)) => {
                    let (a, n) = (Vec3::from(c.frame().z()), Vec3::from(on.z()));
                    depth * a.cross(n).length() <= tol * a.dot(n).abs()
                }
                _ => false,
            };
            if !square {
                out.insert(by);
            }
        }
    }
    Ok(out)
}

/// How a face beside a flat wall leans, by its normal out of the material against the wall's.
#[derive(Clone, Copy, PartialEq)]
enum Lean {
    /// Towards the wall's all over: seen square to the wall it hides nothing of the body.
    Up,
    /// Square to it, or away from it, all over: the body has nothing under the wall's level beyond it.
    Down,
    /// Both, or not told; or it may go down to a lowest point and up again.
    Turns,
}

fn lean(face: Face<'_>, n: Vec3, slack: f64) -> Lean {
    let cosines = || -> Option<(f64, f64)> {
        let out = slab::outward(face)?;
        let round = |centre: Point3, radius: f64, sense: f64| {
            // The normal is the way from the centre: its share along `n` is the point's height over it.
            let h = heights(face, n).ok()?;
            let at = centre.to_vec().dot(n);
            let (a, b) = (
                out * sense * (h.lo - at) / radius,
                out * sense * (h.hi - at) / radius,
            );
            Some((a.min(b), a.max(b)))
        };
        let across = |a: Vec3| a.dot(n).abs() <= slack;
        let along = |a: Vec3| a.cross(n).length() <= slack;
        let uv = face.uv_box()?;
        match face.surface() {
            Surface::Plane(p) => {
                let c = out * Vec3::from(p.frame().z()).dot(n);
                Some((c, c))
            }
            Surface::Cylinder(c) if across(c.frame().z().into()) => {
                round(c.frame().origin(), c.radius().mm(), c.sense().sign())
            }
            Surface::Cylinder(c) => {
                // No normal of it leans further than its axis does from `n`.
                let turn = Vec3::from(c.frame().z()).cross(n).length();
                Some((-turn, turn))
            }
            Surface::Sphere(s) => round(s.frame().origin(), s.radius().mm(), s.sense().sign()),
            Surface::Torus(t) if along(t.frame().z().into()) => {
                round(t.frame().origin(), t.minor().mm(), t.sense().sign())
            }
            Surface::Cone(c) => {
                // Its normal keeps one angle with its axis.
                let a = Vec3::from(c.frame().z());
                let q = Vec3::from(c.normal(uv.mid())?).dot(a);
                let (mid, turn) = (
                    q * a.dot(n),
                    (1.0 - q * q).max(0.0).sqrt() * a.cross(n).length(),
                );
                Some((out * mid - turn, out * mid + turn))
            }
            other => {
                let (axis, half) = other.normal_cone_over(uv)?;
                let at =
                    fmath::acos((out * Vec3::from(axis.normalized()?).dot(n)).clamp(-1.0, 1.0));
                Some((
                    fmath::cos((at + half).min(PI)),
                    fmath::cos((at - half).max(0.0)),
                ))
            }
        }
    };
    // A face with material inside its curve has its level points on top. Any other with one may go down to
    // it and up again; a cylinder has been parted there.
    let tops = match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) => true,
        Surface::Sphere(s) => slab::outward(face).is_some_and(|out| out * s.sense().sign() > 0.0),
        Surface::Torus(t) => slab::outward(face).is_some_and(|out| out * t.sense().sign() > 0.0),
        _ => false,
    };
    match cosines() {
        Some((_, hi)) if hi <= slack => Lean::Down,
        Some((lo, hi)) if lo >= -slack && (tops || hi < fmath::cos(slack)) => Lean::Up,
        _ => Lean::Turns,
    }
}

/// The heights `face` spans along `n`. A cylinder's are its arc's and its length's, each to rounding: the
/// box of a short arc turned from its frame's axes reaches well past the arc.
fn heights(face: Face<'_>, n: Vec3) -> Result<Ivl, EmbossError> {
    if let (Surface::Cylinder(c), Some(uv)) = (face.surface(), face.uv_box()) {
        let turn = c.arcs();
        let arc = scx_curve::Circle::new(*c.frame(), c.radius(), Sense::Forward)
            .ok()
            .and_then(|c| {
                scx_curve::Curve::Circle(c).ends_along(
                    turn.angle(uv.min().x),
                    turn.angle(uv.max().x),
                    n,
                )
            });
        if let Some([least, farthest]) = arc {
            let along = Vec3::from(c.frame().z()).dot(n) * c.sense().sign();
            let long = [along * uv.min().y, along * uv.max().y];
            return Ok(Ivl::new(
                least.to_vec().dot(n) + long[0].min(long[1]),
                farthest.to_vec().dot(n) + long[0].max(long[1]),
            ));
        }
    }
    face_range_along(face, n).map_err(|e| fail(Stage::Params, EmbossCause::Fit(e)))
}

/// The least and greatest height of an edge along `n`, each at a point proved extreme to rounding
/// ([`scx_curve::Curve::ends_along`]). `None` where that is not proved, or for a collapsed edge.
fn edge_heights(edge: Edge<'_>, n: Vec3) -> Option<(f64, f64)> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let [least, farthest] = curve.ends_along(interval.min(), interval.max(), n)?;
    Some((least.to_vec().dot(n), farthest.to_vec().dot(n)))
}

/// The body with each of its round faces near the profile parted where it turns: along its lowest and
/// highest lines over the wall, and where its side stands square to the wall. Each part then only falls,
/// only rises or only turns under. With it, the parts of each face of `leaning`.
fn parted(
    body: &Brep,
    n: Vec3,
    leaning: &BTreeSet<FaceId>,
    near: &BTreeSet<FaceId>,
    (slack, tol): (f64, f64),
    cx: &mut Cx<'_>,
) -> Result<(Falling, BTreeSet<FaceId>), EmbossError> {
    let mut cut: BTreeMap<FaceId, Vec<Surface>> = BTreeMap::new();
    for f in near.iter().filter_map(|&f| body.face(f)) {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let (o, a) = (c.frame().origin(), Vec3::from(c.frame().z()));
        let Some(across) = a.cross(n).normalized().filter(|_| a.dot(n).abs() <= slack) else {
            continue;
        };
        for m in [Vec3::from(across), n] {
            let at = o.to_vec().dot(m);
            let h = heights(f, m)?;
            if h.lo < at - tol && h.hi > at + tol {
                let frame =
                    Frame::new(o, m, a).ok_or_else(|| fail(Stage::Params, EmbossCause::Frame))?;
                cut.entry(f.id())
                    .or_default()
                    .push(Surface::Plane(Plane::new(frame)));
            }
        }
    }
    let mut out = body.clone();
    let mut parts = leaning.clone();
    let mut of = BTreeMap::new();
    for (face, by) in cut {
        // perf: one split a round face near the profile that turns.
        let tools: Vec<Tool<'_>> = by.iter().map(Tool::Surface).collect();
        let done = split_faces(&out, &[face], &tools, cx)
            .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
        let kept = done.changes.faces.kept(face);
        if parts.contains(&face) {
            parts.extend(&kept);
        }
        of.extend(kept.into_iter().map(|part| (part, face)));
        out = done.body;
    }
    let out = Falling {
        body: out,
        faces: BTreeSet::new(),
        of,
    };
    Ok((out, parts))
}

/// A body and the faces of it the text sinks through past a flat wall.
pub(super) struct Falling {
    pub(super) body: Brep,
    pub(super) faces: BTreeSet<FaceId>,
    /// The face each part of a parted one is of.
    of: BTreeMap<FaceId, FaceId>,
}

impl Falling {
    /// The face of the body as it was given that `face` is, or is a part of.
    pub(super) fn of(&self, face: FaceId) -> FaceId {
        self.of.get(&face).copied().unwrap_or(face)
    }
}

/// Whether `face`, its heights along `n` in `h`, goes further down from `edge` in the box `reach`, going
/// straight away from the edge. One that goes less than `tol` down so, from any point of it, is a ledge.
/// `None` where neither is proved.
fn further_down(
    body: &Brep,
    (edge, face): (Edge<'_>, Face<'_>),
    h: Ivl,
    (n, slack, tol): (Vec3, f64, f64),
    reach: Option<&Extent3d>,
    cx: &mut Cx<'_>,
) -> Result<Option<bool>, BodyqError> {
    let plane = matches!(face.surface(), Surface::Plane(_));
    let ends = if plane { None } else { edge_heights(edge, n) };
    // From a level edge the heights of a curved face can say it, whatever its slope at the edge.
    if let Some((_, hi)) = ends.filter(|(lo, hi)| hi - lo <= tol) {
        if h.lo >= hi - tol {
            return Ok(Some(false));
        }
        if h.hi <= hi + tol {
            return Ok(Some(true));
        }
    }
    // The heights of a sloping edge and of the face beyond it do not say so. A slope is level only where it
    // takes the face less than `tol` down over all of it in reach.
    let within = match (reach, face.bounding_box()) {
        (Some(a), Some(b)) => a.intersect(b),
        (a, b) => a.copied().or(b),
    };
    let level = within.map_or(slack, |b| (tol / b.size().length()).min(slack));
    let across = descent_along(
        body,
        edge.id(),
        face.id(),
        (n, level),
        reach,
        &mut cx.budget(),
        cx.stop,
    );
    match across {
        Ok(Descent::Down) => Ok(Some(true)),
        Ok(Descent::Up | Descent::Clear) => Ok(Some(false)),
        // A plane goes no further down. Any other face may yet.
        Ok(Descent::Level) if plane || ends.is_some_and(|(_, hi)| h.lo >= hi - tol) => {
            Ok(Some(false))
        }
        Ok(_) | Err(BodyqError::Unsupported(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The faces the text sinks through past a flat wall: from the wall over each face of `leaning`, and on
/// over the next, while the way goes down, as far as `reach`, the profile's prism, goes. It stops where a
/// face is level or rises from the edge it is met at (a ledge, a foot, the far side of a groove), where
/// it turns under, and at an opening. A face that goes down and then up is parted at its lowest line.
/// `wall` is the whole top, every face of it in one plane ([`slab::flat_wall`]), so none of it is a ledge.
///
/// # Errors
///
/// [`EmbossCause::Turns`] for a face that is not told to fall or to rise and cannot be parted, and for one
/// not proved to go down, or not to, from the whole part of the edge the profile reaches.
pub(super) fn falling(
    body: &Brep,
    (wall, on): (&[FaceId], &Frame),
    leaning: &BTreeSet<FaceId>,
    reach: &Brep,
    (profile, depth, tol): (usize, f64, f64),
    cx: &mut Cx<'_>,
) -> Result<Falling, EmbossError> {
    let n = Vec3::from(on.z());
    let top = on.origin().to_vec().dot(n);
    // Two faces this near one another in direction part by less than `tol` over the depth.
    let slack = (tol / depth).min(0.5);
    let reach = reach.bounding_box();
    let is_near = |f: Face<'_>| {
        reach
            .zip(f.bounding_box())
            .is_none_or(|(a, b)| a.intersect(b).is_some())
    };
    let near: BTreeSet<FaceId> = body.faces().filter(|f| is_near(*f)).map(Face::id).collect();
    let (mut out, leaning) = if leaning.is_empty() {
        let body = body.clone();
        let (faces, of) = (BTreeSet::new(), BTreeMap::new());
        (Falling { body, faces, of }, BTreeSet::new())
    } else {
        parted(body, n, leaning, &near, (slack, tol), cx)?
    };
    let body = &out.body;
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut next: Vec<FaceId> = wall.to_vec();
    while let Some(at) = next.pop() {
        let on_wall = wall.contains(&at);
        for u in body.face(at).into_iter().flat_map(Face::uses) {
            let edge = u.edge();
            let Some(face) = edge
                .fins()
                .map(|f| f.face)
                .find(|&f| f != at)
                .and_then(|f| body.face(f))
            else {
                continue;
            };
            let by = face.id();
            if wall.contains(&by)
                || faces.contains(&by)
                || !is_near(face)
                || (on_wall && !leaning.contains(&by))
            {
                continue;
            }
            let turns = || {
                let at = face.inner_point();
                fail(
                    Stage::Params,
                    EmbossCause::Turns {
                        profile,
                        face: by,
                        at,
                    },
                )
            };
            let lean = lean(face, n, slack);
            if lean == Lean::Down {
                continue;
            }
            let h = heights(face, n)?;
            let falls = if on_wall {
                h.hi <= top + tol
            } else {
                further_down(body, (edge, face), h, (n, slack, tol), reach.as_ref(), cx)
                    .map_err(|e| fail(Stage::Params, EmbossCause::Fit(e)))?
                    .ok_or_else(turns)?
            };
            if !falls && on_wall && h.lo < top - tol {
                return Err(turns());
            }
            if falls {
                if lean == Lean::Turns {
                    return Err(turns());
                }
                faces.insert(by);
                next.push(by);
            }
        }
    }
    out.faces = faces;
    Ok(out)
}

/// `piece`, the profile's prism met with the slab under `top`, the faces the text is sunk into, less what
/// it would take from another layer of the body under or over them: each part of the body in it has to
/// have a patch of `top` on it. `said` is what was said of the piece, given back on what is left of it.
pub(super) fn on_top(
    piece: Brep,
    said: Vec<Warning>,
    body: &Brep,
    top: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Vec<Warning>), EmbossError> {
    // Another layer has a face there that does not meet the top along an edge.
    let reach = piece.bounding_box();
    let beside: BTreeSet<FaceId> = top
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
        .flat_map(|u| u.edge().fins())
        .map(|f| f.face)
        .collect();
    let layered = body.faces().any(|f| {
        !top.contains(&f.id())
            && !beside.contains(&f.id())
            && reach
                .zip(f.bounding_box())
                .is_none_or(|(a, b)| a.intersect(b).is_some())
    });
    if !layered {
        return Ok((piece, said));
    }
    // perf: one more Boolean for each profile sunk where another face of the body is as near as its depth.
    // Of two faces that lie on one another the first body's stands: the body goes first, so that its top
    // is still known.
    let met = boolean(body, &piece, BooleanOp::Intersect, cx)
        .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    let label = |f: Face<'_>| {
        let of = if top.contains(&f.id()) {
            From::Wall
        } else {
            From::Beside(BTreeSet::new())
        };
        (f.id(), of)
    };
    let own: Labels = piece.faces().map(|f| (f.id(), From::Sketch)).collect();
    let faces = traced(&met.changes, &body.faces().map(label).collect(), &[&own]);
    let kept: BTreeSet<RegionId> = faces
        .iter()
        .filter(|(_, from)| **from == From::Wall)
        .filter_map(|(&f, _)| met.body.face(f))
        .flat_map(solids)
        .collect();
    if met.body.lumps().all(|r| kept.contains(&r)) {
        return Ok((piece, said));
    }
    let mut said = super::followed(&said, Some(super::TOOL), &met);
    said.extend(super::opened(&met.report.warnings));
    let kept: Vec<RegionId> = kept.into_iter().collect();
    met.body
        .part(&kept, cx.doc)
        .map(|(b, _)| {
            said.retain(|w| super::holds(&b, w.entity));
            (b, said)
        })
        .map_err(|_| fail(Stage::Boolean, EmbossCause::Misses))
}

/// What the body loses when a wall that is not flat is moved in by the text's depth, its neighbours
/// carried on to it: made once, for the first profile that needs it.
#[derive(Default)]
pub(super) struct Moved(Option<Brep>);

impl Moved {
    /// The part of it under `prism`.
    pub(super) fn under(
        &mut self,
        prism: &Brep,
        body: &Brep,
        wall: &[FaceId],
        depth: f64,
        cx: &mut Cx<'_>,
    ) -> Result<Brep, EmbossError> {
        let refused = |e| fail(Stage::Boolean, EmbossCause::Boolean(e));
        let lost = if let Some(lost) = self.0.take() {
            lost
        } else {
            // perf: an offset of the whole body and a Boolean with it, where a face beside the wall
            // is not square to it.
            let asks: Vec<(FaceId, Length)> =
                wall.iter().map(|&f| (f, Length::from_mm(-depth))).collect();
            let inner = offset_faces_with(body, &asks, Join::Extend, PastEnd::AsBefore, cx)
                .map_err(|e| fail(Stage::Make, EmbossCause::Offset(e)))?
                .body;
            boolean(body, &inner, BooleanOp::Subtract, cx)
                .map_err(refused)?
                .body
        };
        let part = boolean(prism, &lost, BooleanOp::Intersect, cx)
            .map_err(refused)?
            .body;
        self.0 = Some(lost);
        Ok(part)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::op::PlainCx;

    #[test]
    fn an_edge_is_read_to_its_highest_point_wherever_that_lies() {
        let doc = scx_brep::Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let made = scx_make::cylinder(
            &Frame::WORLD,
            Length::from_mm(2.0),
            Length::from_mm(5.0),
            &mut cx,
        )
        .unwrap();
        // Its rims reach 2 along any direction across the axis; none of their quarter points does along
        // this one.
        let (s, c) = fmath::sin_cos(0.4);
        let mut rims = 0;
        for e in made.body.edges() {
            let round = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            );
            if round {
                let (lo, hi) = edge_heights(e, Vec3::new(c, s, 0.0)).unwrap();
                assert!(
                    (lo + 2.0).abs() < 1e-12 && (hi - 2.0).abs() < 1e-12,
                    "{lo} {hi}"
                );
                rims += 1;
            }
        }
        assert!(rims >= 2, "{rims}");
    }
}
