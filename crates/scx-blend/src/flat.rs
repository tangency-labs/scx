// Written for solidcorex. Apache-2.0.
//! Lines and planes written as NURBS (research 80, row `BL16n`): the crease trim takes a line
//! edge between two planes, and a body made by a loft or a Boolean with a loft writes its flat
//! walls as NURBS surfaces and their edges as NURBS curves. Each is read as the line or plane
//! it lies on only where that is proved, never sampled:
//!
//! - **A curve** lies on the line through its ends where every control point does: with
//!   positive weights the curve is a convex combination of its control points (Piegl and
//!   Tiller, *The NURBS Book*, §4.2, the strong convex hull property), so its distance from
//!   the line is no more than theirs. Their projections along the line must also run one way,
//!   so the curve covers the segment between its ends once and no more.
//! - **A surface** is a plane where [`scx_surface::recognize`]'s certificate proves it over the
//!   face's uv box within the approximation tolerance. The Booleans cannot meet a NURBS face
//!   with a plane on it (the pair is not resolved), so before them the trim puts each face so
//!   read on its plane ([`scx_local::replace_faces`]: the edges between planes become their
//!   exact lines, every vertex moves by no more than the tolerance).
//!
//! Anything else is not read: the caller refuses it by name, as before.
//!
//! **Corners (row `BL60`).** A corner refused `NotPlanar` only because its rounds' edges are
//! NURBS lines between NURBS planes ([`corner_flats`]) is not curved: the blend puts those
//! faces on their planes first ([`flatten`], the same [`scx_local::replace_faces`] and the
//! same vertex-move bound) and blends the body so made, whose corner the closed forms take.
//!
//! **The walls at an edge's ends (row `PF835`).** With the faces of the blended edges go the
//! NURBS planes at those edges' ends ([`Flats::at_ends`]), each proved as above, and no face
//! farther off. Beside a wall left a net, a line edge still on both stays as it is
//! ([`kept_lines`]); any other edge of a replaced face is met again, between two planes as
//! their line. A round that runs
//! out at a NURBS end face ([`crate::GeomError::RunOut`]), or whose cut by its net is not
//! traced ([`crate::GeomError::RibTrace`]), is blended again on the body so flattened
//! ([`run_out_flats`]): the pin continues the end face past its edge there, which a plane
//! does with no net. Every vertex and edge of a flattened face stays within the body's
//! resolution of where it was ([`flatten`]), and the result's [`Changes`] name each.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Recognized, Surface, SurfaceError, recognize};

use crate::{CornerRoute, InsertError, Plan, SetbackWhy};

/// The start and unit direction of the line `curve` lies on over `interval`, within `tol`
/// ([`Curve::line_within`]).
pub(crate) fn line_of(curve: &Curve, interval: Extent1d, tol: f64) -> Option<(Point3, Vec3)> {
    curve.line_within(interval, tol)
}

/// Why [`proved_plane`] stopped short.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Halt {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The call was stopped.
    Stopped,
}

/// The plane `face`'s surface is: a plane as it is, or a NURBS surface proved within `acc`
/// of one over the face's uv box (clipped to the surface's own domain) by
/// [`scx_surface::recognize`]'s certificate. `None` where none is proved, or for another
/// surface.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn proved_plane(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Plane>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if let Surface::Plane(p) = s {
        return Ok(Some(*p));
    }
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(None);
    }
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = f.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    let Some(over) = over else {
        return Ok(None);
    };
    match recognize(s, &over, acc, budget, stop) {
        Ok(Some(Recognized {
            surface: Surface::Plane(p),
            deviation,
            ..
        })) if deviation <= acc.length() => Ok(Some(p)),
        Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// Faces to put on planes, each with its plane.
type OnPlanes = Vec<(FaceId, Surface)>;

/// The planes the crease trim stands on, by face: a plane face's own, and a NURBS face's
/// where one is proved ([`Flats::plane`]). Each NURBS face is read once.
#[derive(Default)]
pub(crate) struct Flats {
    /// Each NURBS face read so far and the chain that asked first, with its plane where one
    /// was proved.
    read: BTreeMap<FaceId, (usize, Option<Plane>)>,
}

impl Flats {
    /// The plane `face`'s surface is, for `chain`: a plane as it is, or a NURBS surface
    /// proved within the approximation tolerance of one over the face's uv box (clipped to
    /// the surface's own domain). `None` where none is proved.
    ///
    /// # Errors
    ///
    /// [`InsertError`] where the budget runs out or the call is stopped.
    pub(crate) fn plane(
        &mut self,
        body: &Brep,
        face: FaceId,
        chain: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Plane>, InsertError> {
        let Some(f) = body.face(face) else {
            return Ok(None);
        };
        let s = f.surface();
        if let Surface::Plane(p) = s {
            return Ok(Some(*p));
        }
        if !matches!(s, Surface::Nurbs(_)) {
            return Ok(None);
        }
        if let Some((_, p)) = self.read.get(&face) {
            return Ok(*p);
        }
        let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
            return Ok(None);
        };
        let p = match proved_plane(body, face, acc, budget, cx.stop) {
            Ok(p) => p,
            Err(Halt::Exhausted(e)) => return Err(e.into()),
            Err(Halt::Stopped) => {
                cx.stop.check()?;
                None
            }
        };
        self.read.insert(face, (chain, p));
        Ok(p)
    }

    /// Adds to `with` the NURBS planes at the ends of `edges`, each with its plane. A face
    /// not proved a plane is left as it is.
    fn at_ends(
        &mut self,
        body: &Brep,
        edges: &BTreeSet<EdgeId>,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let beside: BTreeSet<FaceId> = edges
            .iter()
            .filter_map(|e| body.edge(*e))
            .flat_map(|e| [e.start(), e.end()])
            .flat_map(|v| v.edges().collect::<Vec<_>>())
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        self.planes_of(body, beside, with, budget, cx)
    }

    /// Adds to `with` the NURBS planes at `vertex`, each with its plane, as [`Self::at_ends`].
    fn at_vertex(
        &mut self,
        body: &Brep,
        vertex: VertexId,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        let Some(v) = body.vertex(vertex) else {
            return Ok(());
        };
        let at: BTreeSet<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        self.planes_of(body, at, with, budget, cx)
    }

    /// Adds to `with` each face of `faces` read and proved a NURBS plane, with its plane.
    fn planes_of(
        &mut self,
        body: &Brep,
        faces: BTreeSet<FaceId>,
        with: &mut BTreeMap<FaceId, Plane>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), InsertError> {
        for face in faces {
            budget.charge(1)?;
            if let Some(p) = self.plane(body, face, 0, budget, cx)?
                && self.tried(face)
            {
                with.insert(face, p);
            }
        }
        Ok(())
    }

    /// Whether `face` has been read, as a NURBS face.
    pub(crate) fn tried(&self, face: FaceId) -> bool {
        self.read.contains_key(&face)
    }

    /// The plane of `face`, a NURBS face read and proved one.
    pub(crate) fn get(&self, face: FaceId) -> Option<&Plane> {
        self.read.get(&face).and_then(|(_, p)| p.as_ref())
    }

    /// The NURBS faces proved planes, each with its plane, and the first chain that stood
    /// on one: the faces the trim puts on their planes before its Booleans.
    pub(crate) fn proved(&self) -> (Vec<(FaceId, Surface)>, Option<usize>) {
        let mut first = None;
        let mut with = Vec::new();
        for (f, (chain, p)) in &self.read {
            if let Some(p) = p {
                with.push((*f, Surface::Plane(*p)));
                first = Some(first.map_or(*chain, |c: usize| c.min(*chain)));
            }
        }
        (with, first)
    }
}

/// Whether a corner so routed is one the flattened body may build: sent to the setback as
/// `NotPlanar` (row `BL60`), or a turn no builder takes on its nets (row `PT8`: chamfers on
/// NURBS planes whose side rails reach the sharp edge apart, which the plane side-face turn
/// takes once the faces are on their planes), or a cliff join no shape takes (row `PT17`: a
/// cliff written as a NURBS plane, which the pin's `plane_of` reads as its plane).
pub(crate) fn flattens(route: &CornerRoute) -> bool {
    matches!(
        route,
        CornerRoute::ViaSetback {
            why: SetbackWhy::NotPlanar,
            ..
        } | CornerRoute::Unsupported {
            event: crate::CornerEvent::Turn(_) | crate::CornerEvent::Join(crate::JoinKind::Cliff),
            ..
        }
    )
}

/// Whether a corner so routed is a cliff join no shape takes ([`flattens`]).
fn cliff_refused(route: &CornerRoute) -> bool {
    matches!(
        route,
        CornerRoute::Unsupported {
            event: crate::CornerEvent::Join(crate::JoinKind::Cliff),
            ..
        }
    )
}

/// The NURBS faces, each with its plane, at the corners of `plan` that `routes` send to the
/// setback as `NotPlanar` or refuse as a turn ([`flattens`]) where every round at the corner is a line edge between planes once
/// its NURBS curve is read as a line ([`line_of`]) and its NURBS faces as planes
/// ([`Flats::plane`]). A corner with a face or edge that is not so proved adds nothing, so
/// its refusal stands; a corner with no NURBS face adds nothing (it is refused for another
/// reason). With them come the NURBS planes at those rounds' ends ([`Flats::at_ends`]). At a
/// cliff join refused (row `PT17`) the NURBS planes at its vertex are put on their planes,
/// whatever its edges ([`Flats::at_vertex`]): the pin reads a planar B-spline face there as
/// its plane (`plane_of`, WR-635), and the cliff shapes take planes.
/// Sorted by face, each once.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn corner_flats<R>(
    body: &Brep,
    plan: &Plan,
    routes: &[(R, CornerRoute)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(FaceId, Surface)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    let mut with: BTreeMap<FaceId, Plane> = BTreeMap::new();
    let mut edges = BTreeSet::new();
    for (corner, (_, route)) in plan.corners().iter().zip(routes) {
        if !flattens(route) {
            continue;
        }
        if cliff_refused(route) {
            flats.at_vertex(body, corner.vertex(), &mut with, budget, cx)?;
            continue;
        }
        let mut found: Vec<(FaceId, Plane)> = Vec::new();
        let mut all = true;
        'edges: for &e in corner.blended() {
            let Some(edge) = body.edge(e) else {
                all = false;
                break;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                all = false;
                break;
            };
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            if faces.len() != 2 || line_of(curve, *interval, tol).is_none() {
                all = false;
                break;
            }
            for face in faces {
                budget.charge(1)?;
                let Some(p) = flats.plane(body, face, 0, budget, cx)? else {
                    all = false;
                    break 'edges;
                };
                if flats.tried(face) {
                    found.push((face, p));
                }
            }
        }
        if all {
            with.extend(found);
            edges.extend(corner.blended());
        }
    }
    if !with.is_empty() {
        flats.at_ends(body, &edges, &mut with, budget, cx)?;
    }
    Ok(surfaces(with))
}

/// The NURBS faces, each with its plane, to put on their planes where the round of `edge`
/// has no end on `face` ([`crate::GeomError::RunOut`], [`crate::GeomError::RibTrace`], row
/// `PF835`): the edge's own and those at its ends ([`Flats::at_ends`]), the end face among
/// them; and the edge's end on `face`.
/// `None` where `face` is no NURBS plane, or the edge is not a line between planes: the
/// refusal stands.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn run_out_flats(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(VertexId, OnPlanes)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let net = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
    let Some(e) = body.edge(edge).filter(|_| net) else {
        return Ok(None);
    };
    let straight = matches!(e.shape(), EdgeShape::Curve { curve, interval }
        if line_of(curve, *interval, tol).is_some());
    let end = [e.start(), e.end()]
        .into_iter()
        .find(|v| v.edges().any(|x| x.fins().any(|f| f.face == face)));
    let Some(end) = end.filter(|_| straight) else {
        return Ok(None);
    };
    let mut flats = Flats::default();
    for f in std::iter::once(face).chain(e.fins().map(|f| f.face)) {
        budget.charge(1)?;
        if flats.plane(body, f, 0, budget, cx)?.is_none() {
            return Ok(None);
        }
    }
    let mut with = BTreeMap::new();
    flats.at_ends(body, &[edge].into(), &mut with, budget, cx)?;
    Ok(Some((end.id(), surfaces(with))))
}

/// The NURBS planes about `edges` for their run-out (row `PF1926`, the pin's
/// `straight_wedge` and `run_out::fits`, which read a face as a plane where it is planar
/// within the tolerance, `carried_face::plane_normal`): each face of the edges and each face
/// at their ends ([`Flats::at_ends`]), where one is proved. Empty where none is a NURBS
/// plane.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn run_on_flats(
    body: &Brep,
    edges: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<OnPlanes, InsertError> {
    let mut with = BTreeMap::new();
    Flats::default().at_ends(body, edges, &mut with, budget, cx)?;
    Ok(surfaces(with))
}

fn surfaces(with: BTreeMap<FaceId, Plane>) -> OnPlanes {
    with.into_iter()
        .map(|(f, p)| (f, Surface::Plane(p)))
        .collect()
}

/// `body` with each face of `with` (from [`corner_flats`]) put on its plane, and the edit's
/// changes; `None` where a vertex of such a face would move past `tol` (two near-parallel
/// planes), or an edge of it past twice that (the resolution: [`edge_stays`]), so the corner
/// keeps its refusal.
///
/// # Errors
///
/// The [`scx_local::LocalError`] of a replacement that does not finish.
pub(crate) fn flatten(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes)>, scx_local::LocalError> {
    let given = kept_lines(body, with, tol);
    let done = scx_local::replace_faces_given(body, with, given, cx)?;
    if with.iter().any(|(face, _)| {
        crate::crease::moved(body, &done.body, *face, tol)
            || body.face(*face).is_none_or(|f| {
                f.uses()
                    .any(|u| !edge_stays(body, &done.body, u.record().edge, tol))
            })
    }) {
        return Ok(None);
    }
    Ok(Some((done.body, done.changes)))
}

/// The lines of the edges between a face of `with` and a face left a net, where the line is
/// still on both: taken as they are instead of traced again ([`flatten`], and the crease trim's
/// own replacement). A trace of such a line has thousands of control points, and every later
/// step reads them all. Where the line is the net's own side, the plane is off it by rounding:
/// the two may cross partway along it, and a trace ends there, short of the edge's end.
///
/// Every distance is proved over the whole edge, none is read at samples. The curve is in the
/// hull of its control points, which are all within `tol / 2` of the line through its ends
/// ([`line_of`]); a line's own curve is kept. Both the line's ends are within `tol / 2` of the
/// plane, so all of it between them is. The edge records no accuracy, so its old curve was
/// within the body's resolution of the net, and the pcurve writer bounds the line's own
/// distance to the net when it fits it there, as for any edge.
pub(crate) fn kept_lines(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
) -> BTreeMap<EdgeId, Curve> {
    let on: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let mut given = BTreeMap::new();
    for (&face, s) in &on {
        let (Some(f), Surface::Plane(p)) = (body.face(face), s) else {
            continue;
        };
        for u in f.uses() {
            let id = u.record().edge;
            let Some(e) = body.edge(id).filter(|e| e.accuracy().is_none()) else {
                continue;
            };
            let beside_net = e.fins().any(|x| {
                !on.contains_key(&x.face)
                    && body
                        .face(x.face)
                        .is_some_and(|g| matches!(g.surface(), Surface::Nurbs(_)))
            });
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if !beside_net {
                continue;
            }
            let Some((a, dir)) = line_of(curve, *interval, 0.5 * tol) else {
                continue;
            };
            let z: Vec3 = p.frame().z().into();
            let near = |q: Point3| (q - p.frame().origin()).dot(z).abs() <= 0.5 * tol;
            if !near(a) || !near(curve.point(interval.max())) {
                continue;
            }
            let line = match curve {
                Curve::Line(l) => Some(*l),
                _ => Line::new(a, dir).ok(),
            };
            if let Some(l) = line {
                given.insert(id, Curve::Line(l));
            }
        }
    }
    given
}

/// Whether `edge`, its ends within `tol` of where they were, is within `2 tol` of its old
/// curve all along: the same curve, or both proved within `tol / 2` of the lines through
/// their ends ([`line_of`]), which are within `tol` of each other as their ends are.
fn edge_stays(before: &Brep, after: &Brep, edge: EdgeId, tol: f64) -> bool {
    let shape = |b: &Brep| b.edge(edge).map(|e| e.shape().clone());
    let line = |s: &EdgeShape| {
        matches!(s, EdgeShape::Curve { curve, interval }
            if line_of(curve, *interval, 0.5 * tol).is_some())
    };
    match (shape(before), shape(after)) {
        (Some(a), Some(b)) => a == b || (line(&a) && line(&b)),
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    const TOL: f64 = 5e-6;

    /// A block of 10, its front (y = 0) a bilinear net, and the edge of its top and front,
    /// a quadratic whose middle control point is `lift` off the chord and which records
    /// `accuracy`: what [`kept_lines`] keeps of it, its top put on the plane through
    /// z = 10 + `drop[0]` at x = 0 and z = 10 + `drop[1]` at x = 10.
    fn kept(lift: Option<f64>, accuracy: Option<f64>, drop: [f64; 2]) -> Option<Curve> {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let (top, front) = (made.faces.top, made.faces.sides[0]);
        let edge = made
            .body
            .edges()
            .find(|e| e.fins().all(|f| f.face == top || f.face == front))
            .unwrap()
            .id();
        let mut d = made.body.into_draft();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 10.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
        ];
        let net = NurbsSurface::new(knots(), knots(), Net::new(2, 2, net).unwrap(), None).unwrap();
        d.face_mut(front).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let g = d.edge_mut(edge).unwrap();
        if let Some(lift) = lift {
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                panic!("the block's edge has a curve");
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            let pts = vec![[a.x, a.y, a.z], [5.0, 0.0, 10.0 + lift], [b.x, b.y, b.z]];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            g.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap())),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
        }
        g.accuracy = accuracy.map(|a| {
            Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(a)).unwrap(),
                basis: Basis::Measured,
            })
        });
        for f in [top, front] {
            d.write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let x = Vec3::new(10.0, 0.0, drop[1] - drop[0]);
        let z = x.cross(Vec3::new(0.0, 1.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 10.0 + drop[0]), z, x).unwrap();
        let mut given = kept_lines(&body, &[(top, Surface::Plane(Plane::new(frame)))], TOL);
        let got = given.remove(&edge);
        assert!(given.is_empty(), "only the edge beside the net is given");
        got
    }

    const IN: f64 = 0.5 * TOL * 0.999;
    const OUT: f64 = 0.5 * TOL * 1.001;

    #[test]
    fn a_line_beside_a_net_is_kept_to_half_the_tolerance_of_its_old_curve() {
        for lift in [None, Some(0.0), Some(IN), Some(-IN)] {
            assert!(matches!(kept(lift, None, [0.0; 2]), Some(Curve::Line(_))));
        }
        for lift in [OUT, -OUT] {
            assert!(kept(Some(lift), None, [0.0; 2]).is_none());
        }
    }

    /// Either end alone decides: the plane tilts about the other.
    #[test]
    fn a_line_beside_a_net_is_kept_to_half_the_tolerance_of_the_new_plane() {
        for lift in [None, Some(0.0)] {
            for s in [1.0, -1.0] {
                for drop in [[IN, IN], [IN, 0.0], [0.0, IN], [IN, -IN]] {
                    assert!(kept(lift, None, drop.map(|d| s * d)).is_some(), "{drop:?}");
                }
                for drop in [[OUT, OUT], [OUT, 0.0], [0.0, OUT], [IN, -OUT]] {
                    assert!(kept(lift, None, drop.map(|d| s * d)).is_none(), "{drop:?}");
                }
            }
        }
    }

    #[test]
    fn an_edge_that_records_an_accuracy_is_met_again() {
        for lift in [None, Some(0.0)] {
            assert!(kept(lift, None, [0.0; 2]).is_some());
            assert!(kept(lift, Some(1e-5), [0.0; 2]).is_none());
        }
    }
}
