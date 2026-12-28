// Written for solidcorex. Apache-2.0.
//! Isolated circular windows between a plane and an inward sphere.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Request, Surface};
use scx_brep::{EdgeGeom, EdgeShape, FaceSide, Origin, Origins, VertexRecord, op::Report};
use scx_num::error::ErrorKind;
use scx_num::{
    budget::Budget,
    cert::{Basis, Cert, Claim, Method, Reads, Recorded},
    extent3d::Extent3d,
    frame::Sense,
    predicates::dot_sign,
    units::Accuracy,
    vector3d::{Point3, Vec3},
};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::Closed;
use std::collections::{BTreeMap, BTreeSet};

struct Window {
    plane: FaceId,
    other: FaceId,
    flat: usize,
    rim: Mouth,
    must_reopen: bool,
}

enum Mouth {
    Inner(usize, Rim),
    Cap(BTreeSet<scx_brep::EdgeId>),
}

/// A sphere with a single oblique rim can need that rim as a
/// parallel so the local solver can bound the new loop.
fn skew_cap(
    b: &Brep,
    sphere: scx_brep::Face<'_>,
    plane: FaceId,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let Surface::Sphere(s) = sphere.surface() else {
        return Some(false);
    };
    let mut wall = None;
    for u in sphere.uses() {
        pay()?;
        for w in u.edge().fins() {
            pay()?;
            if w.face != plane && w.face != sphere.id() && *wall.get_or_insert(w.face) != w.face {
                return Some(false);
            }
        }
    }
    let Some(Surface::Plane(p)) = wall.and_then(|id| b.face(id)).map(scx_brep::Face::surface)
    else {
        return Some(false);
    };
    Some(
        p.frame()
            .z()
            .as_vec()
            .cross(s.frame().z().as_vec())
            .length()
            > f64::EPSILON.sqrt(),
    )
}

/// A meridian attached to the vertex needs a new cap instead.
fn single_edge(
    sphere: scx_brep::Face<'_>,
    edge: scx_brep::Edge<'_>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Mouth> {
    let cap = || Some(Mouth::Cap(BTreeSet::from([edge.id()])));
    if edge.start().id() != edge.end().id() {
        return cap();
    }
    for e in edge.start().edges() {
        pay()?;
        if e.id() != edge.id() {
            return cap();
        }
    }
    for (j, l) in sphere.loops().enumerate() {
        pay()?;
        if l.len() == 1
            && l.uses().any(|u| u.edge().id() == edge.id())
            && (j != 0 || l.record().is_outer(sphere.surface()) == Some(false))
        {
            return Some(Mouth::Inner(j, (edge.id(), edge.start().id())));
        }
    }
    cap()
}

/// Retrim on approach to, and departure from, material-side contact.
/// A near window represents contact within tolerance. Reconstruct
/// its intersection from the new supports when the gap changes.
fn closing(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    pay: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Window>> {
    let zone = b.resolution().zone().mm();
    let mut holes = Vec::new();
    let mut lookup = None;
    // A window can be part of the outer loop of a periodic face.
    // Read its full circle on the plane, including arcs split by the seam.
    let mut planes = BTreeSet::new();
    for &id in ids {
        pay()?;
        let f = b.face(id)?;
        match f.surface() {
            Surface::Plane(_) if f.loops().len() > 1 => {
                planes.insert(id);
            }
            Surface::Sphere(_) => {
                for u in f.uses() {
                    pay()?;
                    for w in u.edge().fins() {
                        pay()?;
                        if w.face != id && matches!(b.face(w.face)?.surface(), Surface::Plane(_)) {
                            planes.insert(w.face);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    for id in planes {
        pay()?;
        let face = b.face(id)?;
        'holes: for (i, lp) in face.loops().enumerate().skip(1) {
            pay()?;
            let edge = lp.uses().next()?.edge();
            if edge.fins().len() != 2 {
                continue;
            }
            let Some(fin) = edge.fins().find(|u| u.face != id) else {
                continue;
            };
            let other = b.face(fin.face)?;
            let Surface::Sphere(s) = other.surface() else {
                continue;
            };
            if other.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
                continue;
            }
            for u in lp.uses() {
                pay()?;
                let e = u.edge();
                if !matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                ) || e.fins().len() != 2
                    || !e.fins().any(|x| x.face == other.id())
                {
                    continue 'holes;
                }
            }
            let (p, n) = crate::thin::outward_plane(face)?;
            let centre = s.frame().origin();
            let radius = s.radius().mm();
            let before = (p - centre).dot(n);
            if before <= zone {
                continue;
            }
            let (mut q, mut m, mut c, mut r) = (p, n, centre, radius);
            let picked = lookup.get_or_insert_with(|| {
                ids.iter()
                    .enumerate()
                    .map(|(i, &id)| (id, i))
                    .collect::<BTreeMap<_, _>>()
            });
            let plane_moves = picked.contains_key(&id);
            let sphere_moves = picked.contains_key(&fin.face);
            if !plane_moves && !sphere_moves {
                continue;
            }
            match request {
                Request::Supports(with) => {
                    if let Some(&i) = picked.get(&face.id()) {
                        let (key, Surface::Plane(a)) = with.get(i)? else {
                            return None;
                        };
                        if *key != face.id() {
                            return None;
                        }
                        q = a.frame().origin();
                        m = a.frame().z().as_vec();
                        if m.dot(n) < 0. {
                            m = -m;
                        }
                    }
                    if let Some(&i) = picked.get(&other.id()) {
                        let (key, Surface::Sphere(a)) = with.get(i)? else {
                            return None;
                        };
                        if *key != other.id() {
                            return None;
                        }
                        c = a.frame().origin();
                        r = a.radius().mm();
                    }
                }
                Request::Motion(Motion::Offset(d)) => {
                    if plane_moves {
                        q = p + n * d.mm();
                    }
                    if sphere_moves {
                        r -= d.mm();
                    }
                }
                Request::Motion(by) => {
                    if plane_moves && sphere_moves {
                        continue;
                    }
                    let a = by.rigid()?;
                    if plane_moves {
                        (q, m) = a.apply_line(p, n);
                    } else {
                        c = a.apply(centre);
                    }
                }
            }
            let h = (q - c).dot(m);
            if !h.is_finite()
                || !r.is_finite()
                || r <= zone
                || m.dot(n) <= f64::EPSILON.sqrt()
                || h <= zone
            {
                continue;
            }
            // As a plane moves away from the centre, its circle
            // can pass the chart pole or leave the meridian before
            // it disappears. Reframe an oblique cap on its fixed
            // rim and retrim the shrinking circle there.
            let open = h < r - zone && before < radius - zone;
            if open
                && !(ids.len() == 1
                    && plane_moves
                    && h > before
                    && (m - n).length() <= 64. * f64::EPSILON
                    && skew_cap(b, other, id, pay)?)
            {
                continue;
            }
            let rim = if !open && lp.len() == 1 && !(sphere_moves && skew_cap(b, other, id, pay)?) {
                single_edge(other, edge, pay)?
            } else {
                Mouth::Cap(lp.uses().map(|u| u.edge().id()).collect())
            };
            holes.push(Window {
                plane: id,
                other: other.id(),
                flat: i,
                rim,
                must_reopen: open,
            });
        }
    }
    (!holes.is_empty()).then_some(holes)
}

fn tick(cx: &mut Cx<'_>, budget: &mut Budget) -> Result<(), OffsetError> {
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    cx.scratch.note_charged(1);
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

type Pair = (FaceId, FaceId);
type Rim = (scx_brep::EdgeId, scx_brep::VertexId);

fn ring(
    body: &Brep,
    draft: &mut scx_brep::Draft,
    by_face: &mut BTreeMap<FaceId, Vec<scx_brep::LoopRecord>>,
    (flat, round): Pair,
    taken: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Rim>, OffsetError> {
    let invalid = || super::topology(&[flat, round]);
    let a = body.face(flat).ok_or_else(invalid)?;
    let b = body.face(round).ok_or_else(invalid)?;
    let (Surface::Plane(p), Surface::Sphere(s)) = (a.surface(), b.surface()) else {
        return Err(invalid());
    };
    let (q, n) = crate::thin::outward_plane(a).ok_or_else(invalid)?;
    let res = body.resolution();
    let zone = res.zone().mm();
    let h = (q - s.frame().origin()).dot(n);
    let r = s.radius().mm();
    if h >= r + zone {
        return Ok(None);
    }
    if h <= zone {
        return Err(invalid());
    }
    let pole = s.frame().origin() + n * r;
    if a.contains_uv(p.invert(pole, None).foot().at) != Some(scx_brep::UvSide::Inside) {
        return Ok(None);
    }
    match super::end::holds(b, s, pole, zone) {
        Some(true) => {}
        Some(false) => return Ok(None),
        // Within the resolution of contact the wall may stay as it is.
        None if h >= r - zone => return Ok(None),
        None => return Err(invalid()),
    }
    // The new loop is a hole clear of every other edge of the sphere's face. An edge past the
    // plane (a seam, a pole, another opening) would be crossed by it.
    for u in b.uses() {
        tick(cx, budget)?;
        if super::end::edge_top(u.edge(), q, n).is_none_or(|top| top > -zone) {
            // A new opening there is not isolated: the caller's reading of what the edit runs
            // through decides it. One taken off for the edit must come back, except where the
            // wall is within the resolution of contact and may stay as it is.
            return if !taken || h >= r - zone {
                Ok(None)
            } else {
                Err(invalid())
            };
        }
    }
    tick(cx, budget)?;
    let u = a.uv_extent().ok_or_else(invalid)?;
    let v = b.uv_extent().ok_or_else(invalid)?;
    let acc = [res.zone_accuracy(); 2];
    // A wall thinner than the resolution gives the manifold mouth
    // of the Boolean operation (PF2786). Let the same intersector
    // decide where the opening runs, including its certified gap.
    let section = if h >= r - zone {
        analytic::opened(a.surface(), &u, b.surface(), &v, acc, res).ok_or_else(invalid)?
    } else {
        analytic::intersect(a.surface(), &u, b.surface(), &v, acc, res)
    };
    let Closed::Solved(Intersection::Pieces { curves, points }) = section else {
        return Err(invalid());
    };
    let [cut] = curves.as_slice() else {
        return Err(invalid());
    };
    let scx_curve::Curve::Circle(c) = &cut.curve else {
        return Err(invalid());
    };
    if !points.is_empty() || (cut.span.max() - cut.span.min() - std::f64::consts::TAU).abs() > 1e-12
    {
        return Err(invalid());
    }
    let vertex = draft
        .add_vertex(VertexRecord::new(c.point(cut.span.min())))
        .map_err(|_| invalid())?;
    let shape = EdgeShape::Curve {
        curve: cut.curve.clone(),
        interval: cut.span,
    };
    let mut geom = EdgeGeom::new(shape, [vertex, vertex]);
    if cut.near.mm() > 0. {
        let cert = Cert {
            claim: Claim::CurveToIntersection,
            bound: cut.near,
            method: Method::Interval,
            reads: Reads::NONE,
        };
        geom.accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(cut.near).ok_or_else(invalid)?,
            basis: Basis::Certified(cert),
        }));
    }
    let edge = draft.add_edge(geom).map_err(|_| invalid())?;
    for (f, normal) in [(a, p.frame().z().as_vec()), (b, n * s.sense().sign())] {
        let side = c.frame().z().as_vec().dot(normal) * c.sense().sign();
        let sense = if side > 0. {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let before = budget.used();
        let wrote = draft.fitted_loops(
            f.surface(),
            &[vec![(edge, sense)]],
            &[],
            cx.doc,
            cx.settings.proofs,
            budget,
            cx.stop,
        );
        cx.scratch.note_charged(budget.used() - before);
        let (mut loops, fits) = wrote.map_err(|e| match e.kind() {
            ErrorKind::Cancelled => OffsetError::Stopped,
            ErrorKind::Exhausted => OffsetError::Exhausted,
            _ => invalid(),
        })?;
        // Only the exact projection is admissible on the displaced
        // plane. Its interval proof is recorded on the new use.
        if fits
            .iter()
            .any(|f| f.raise.is_some() || !f.proved || f.fits != 0)
        {
            return Err(invalid());
        }
        let lp = loops.pop().ok_or_else(invalid)?;
        // The inverse chart preserves the chosen clockwise winding
        // over a spherical cap clear of both poles. A full turn then
        // lifts to a closed hole even when it straddles the seam.
        let cap = f.id() == round
            && cut.near.mm() == 0.
            && c.radius().mm() > zone
            && s.poles().iter().all(|pole| (q - pole.point).dot(n) > zone)
            && matches!(lp.uses.as_slice(), [u] if matches!(&u.geom,
                scx_brep::UseGeom::Pcurve { curve: scx_curve::Curve2::OnChart(path), .. }
                if path.curve() == &cut.curve));
        if !cap && lp.is_outer(f.surface()) != Some(false) {
            return Err(invalid());
        }
        by_face.entry(f.id()).or_default().push(lp);
        draft
            .derive(vertex, Origin::Face(f.id()))
            .map_err(|_| invalid())?;
        draft
            .derive(edge, Origin::Face(f.id()))
            .map_err(|_| invalid())?;
    }
    Ok(Some((edge, vertex)))
}

// The caller deduplicates pairs in a set, so it can consume hits
// directly in tree order. Charge before descending and before
// inspecting each leaf entry, without materializing all hits.
fn visit(
    node: scx_brep::FaceNode<'_>,
    bx: Extent3d,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    hit: &mut impl FnMut(FaceId),
) -> Result<(), OffsetError> {
    tick(cx, budget)?;
    if node.bounding_box().intersect(bx).is_none() {
        return Ok(());
    }
    if let Some(children) = node.children() {
        for child in children {
            visit(child, bx, cx, budget, hit)?;
        }
    } else {
        for &(id, bounds) in node.faces() {
            tick(cx, budget)?;
            if bounds.intersect(bx).is_some() {
                hit(id);
            }
        }
    }
    Ok(())
}

/// Query the original face tree for stationary neighbours. A sphere
/// and a plane can also both move into a previously empty region. In
/// that case their new boxes must be compared with each other.
fn opened(
    before: &Brep,
    after: &Brep,
    ids: &[FaceId],
    check: &mut BTreeSet<Pair>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    let zone = before.resolution().zone().mm();
    let mut consider = |plane: FaceId, sphere: FaceId| {
        let Some((p, n)) = before.face(plane).and_then(crate::thin::outward_plane) else {
            return;
        };
        let Some(Surface::Sphere(prev)) = before.face(sphere).map(scx_brep::Face::surface) else {
            return;
        };
        if (p - prev.frame().origin()).dot(n) < prev.radius().mm() + zone {
            return;
        }
        let Some((q, m)) = after.face(plane).and_then(crate::thin::outward_plane) else {
            return;
        };
        let Some(g) = after.face(sphere) else { return };
        let Surface::Sphere(s) = g.surface() else {
            return;
        };
        if g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.) {
            return;
        }
        let h = (q - s.frame().origin()).dot(m);
        if h < s.radius().mm() + zone && h > zone {
            check.insert((plane, sphere));
        }
    };
    let mut moved_sphere = false;
    for &id in ids {
        tick(cx, budget)?;
        if matches!(
            after.face(id).map(scx_brep::Face::surface),
            Some(Surface::Sphere(_))
        ) {
            moved_sphere = true;
            break;
        }
    }
    // With a moving sphere, the new tree accounts for simultaneous
    // motions without a quadratic pass through all selected pairs.
    let tree = if moved_sphere { after } else { before };
    for &id in ids {
        tick(cx, budget)?;
        let Some(f) = after.face(id) else { continue };
        if !matches!(f.surface(), Surface::Plane(_) | Surface::Sphere(_)) {
            continue;
        }
        super::end::scan(cx, budget, |pay| super::end::charge_trim(f, pay))?;
        let Some(bx) = f.bounding_box() else { continue };
        let mut hit = |other| {
            if let Some(g) = tree.face(other) {
                match (f.surface(), g.surface()) {
                    (Surface::Plane(_), Surface::Sphere(_)) => consider(id, other),
                    (Surface::Sphere(_), Surface::Plane(_)) => consider(other, id),
                    _ => {}
                }
            }
        };
        let index = tree.face_tree();
        for &other in index.unboxed() {
            tick(cx, budget)?;
            hit(other);
        }
        if let Some(root) = index.root() {
            visit(root, bx, cx, budget, &mut hit)?;
        }
    }
    Ok(())
}

/// A picked plane face on its way: the plane it leaves and the one it goes to, each a point and
/// the outward normal. `room` is a box that holds all that the face passes, where one is known.
struct Way {
    id: FaceId,
    from: (Point3, Vec3),
    to: (Point3, Vec3),
    room: Option<Extent3d>,
}

/// The ways of the plane faces of `ids` over `base`, `body` with its closing windows taken off;
/// other faces have none.
///
/// A face goes straight along its normal only where every face beside it stays and holds that
/// normal ([`holds_way`]): its room is then its own box and that box's shadow on the plane it goes
/// to. A leaning wall runs on, and the face with it, past any such box: no room is known.
fn ways(
    [body, base]: [&Brep; 2],
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Way>, OffsetError> {
    let mut out = Vec::new();
    for &id in ids {
        tick(cx, budget)?;
        let Some(face) = body.face(id) else { continue };
        let (Some((p, n)), Some(room)) = (crate::thin::outward_plane(face), face.bounding_box())
        else {
            continue;
        };
        let (q, m) = match request {
            Request::Motion(Motion::Offset(d)) => (p + n * d.mm(), n),
            Request::Motion(by) => match by.rigid() {
                Some(map) => map.apply_line(p, n),
                None => continue,
            },
            Request::Supports(with) => {
                let Some((_, Surface::Plane(to))) = with.iter().find(|w| w.0 == id) else {
                    continue;
                };
                let m = to.frame().z().as_vec();
                (to.frame().origin(), if m.dot(n) < 0. { -m } else { m })
            }
        };
        let up = n.dot(m);
        if up <= f64::EPSILON.sqrt() {
            continue;
        }
        let mut straight = base.face(id).is_some();
        for u in base.face(id).into_iter().flat_map(scx_brep::Face::uses) {
            for x in u.edge().fins().filter(|x| x.face != id) {
                tick(cx, budget)?;
                straight &= !ids.contains(&x.face)
                    && base.face(x.face).is_some_and(|g| holds_way(g.surface(), n));
            }
        }
        // Each corner of the box goes along the normal as far as the face does over it.
        let room = straight.then(|| {
            room.corners()
                .iter()
                .filter_map(|&c| {
                    let at = c - n * (c - p).dot(n);
                    let to = at + n * ((q - at).dot(m) / up);
                    Extent3d::from_corners(to, to)
                })
                .fold(room, Extent3d::union)
        });
        out.push(Way {
            id,
            from: (p, n),
            to: (q, m),
            room,
        });
    }
    Ok(out)
}

impl Way {
    /// Whether `at` lies more than `zone` on one side of both planes, off all that the face passes.
    fn leaves(&self, at: Point3, zone: f64) -> bool {
        let a = (at - self.from.0).dot(self.from.1);
        let b = (at - self.to.0).dot(self.to.1);
        (a < -zone && b < -zone) || (a > zone && b > zone)
    }
}

/// Whether a wall runs on along `n` as it stands: a plane or a cylinder that holds it exactly, by
/// the sign of the numbers as stored. One a rounding off it drifts, over a long enough way past
/// any length.
fn holds_way(wall: &Surface, n: Vec3) -> bool {
    let square = |a: Vec3, b: Vec3| {
        dot_sign(Point3::ORIGIN + a, Point3::ORIGIN, b) == core::cmp::Ordering::Equal
    };
    match wall {
        Surface::Plane(w) => square(w.frame().z().as_vec(), n),
        Surface::Cylinder(w) => {
            // Each component of the cross product.
            let z = w.frame().z().as_vec();
            square(Vec3::new(z.y, -z.z, 0.), Vec3::new(n.z, n.y, 0.))
                && square(Vec3::new(z.z, -z.x, 0.), Vec3::new(n.x, n.z, 0.))
                && square(Vec3::new(z.x, -z.y, 0.), Vec3::new(n.y, n.x, 0.))
        }
        _ => false,
    }
}

/// The hollow balls that stand still and that a face on its way opens, clear of them so far:
/// those [`ring`] finds an isolated window on, by its own tests, read before the edit. The
/// ball's top on the way lies over the face, on the ball's own face, and no edge of that is
/// past the plane.
fn windows_ahead(
    body: &Brep,
    ids: &[FaceId],
    ways: &[Way],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut out = BTreeSet::new();
    for w in ways {
        let ((p, n), (q, m)) = (w.from, w.to);
        let Some(face) = body.face(w.id) else {
            continue;
        };
        let Surface::Plane(flat) = face.surface() else {
            continue;
        };
        'balls: for g in body.faces() {
            tick(cx, budget)?;
            let Surface::Sphere(s) = g.surface() else {
                continue;
            };
            let (c, r) = (s.frame().origin(), s.radius().mm());
            let hollow = g.shell(FaceSide::Front).region().is_solid() == (s.sense().sign() > 0.);
            let h = (q - c).dot(m);
            let top = c + m * r;
            if !hollow
                || ids.contains(&g.id())
                || (p - c).dot(n) < r + zone
                || h >= r + zone
                || h <= zone
                || face.contains_uv(flat.invert(top, None).foot().at)
                    != Some(scx_brep::UvSide::Inside)
                || super::end::holds(g, s, top, zone) != Some(true)
            {
                continue;
            }
            for u in g.uses() {
                tick(cx, budget)?;
                if super::end::edge_top(u.edge(), q, m).is_none_or(|top| top > -zone) {
                    continue 'balls;
                }
            }
            out.insert(g.id());
        }
    }
    Ok(out)
}

/// What holds all that a picked sphere face passes: two balls, each a centre and a radius, or the
/// box about the two.
#[derive(Clone, Copy)]
enum Reach {
    Balls([(Point3, f64); 2]),
    Box(Extent3d),
}

impl Reach {
    /// Whether it comes within `zone` of the box `b`.
    fn near(&self, b: &Extent3d, zone: f64) -> bool {
        match self {
            Self::Balls(balls) => balls.iter().any(|&(c, r)| {
                Extent3d::from_corners(c, c).is_none_or(|at| !b.are_disjoint(&at, r + zone))
            }),
            Self::Box(room) => !b.are_disjoint(room, zone),
        }
    }

    /// Whether `at` lies more than `zone` outside it.
    fn leaves(&self, at: Point3, zone: f64) -> bool {
        match self {
            Self::Balls(balls) => balls.iter().all(|&(c, r)| (at - c).length() > r + zone),
            Self::Box(room) => {
                Extent3d::from_corners(at, at).is_some_and(|at| at.are_disjoint(room, zone))
            }
        }
    }
}

/// The [`Reach`] of a picked sphere face; `None` where that is not known. The face stays on its two
/// balls, and what an offset changes lies in the larger. One moved to another centre changes
/// nothing outside the two where it is a whole ball in `base`. A picked plane beside it changes that
/// only between the two planes it moves from and to, which its own turn in [`passed_whole`] reads:
/// the lip they share stays on the ball. Where every other face beside it is an unpicked plane,
/// those planes and the straight edges between them run on from the one ball to the other, inside
/// any box about both. Any other wall may run on farther.
fn reach(base: &Brep, ids: &[FaceId], id: FaceId, request: Request<'_>) -> Option<Reach> {
    let face = base.face(id)?;
    let Surface::Sphere(s) = face.surface() else {
        return None;
    };
    let (c, r) = (s.frame().origin(), s.radius().mm());
    let to = match request {
        Request::Motion(Motion::Offset(d)) => {
            return Some(Reach::Balls([(c, r + d.mm().abs()); 2]));
        }
        Request::Motion(by) => (by.rigid()?.apply(c), r),
        Request::Supports(with) => match &with.iter().find(|w| w.0 == id)?.1 {
            Surface::Sphere(t) => (t.frame().origin(), t.radius().mm()),
            _ => return None,
        },
    };
    let balls = [(c, r), to];
    let plane = |f| {
        base.face(f)
            .is_some_and(|g| matches!(g.surface(), Surface::Plane(_)))
    };
    let mut beside = face
        .uses()
        .flat_map(|u| u.edge().fins())
        .map(|x| x.face)
        .filter(|&f| f != id && !(ids.contains(&f) && plane(f)))
        .peekable();
    if beside.peek().is_none() {
        return Some(Reach::Balls(balls));
    }
    if !beside.all(|f| !ids.contains(&f) && plane(f)) {
        return None;
    }
    let mut room: Option<Extent3d> = None;
    for (c, r) in balls {
        let d = Vec3::new(r, r, r);
        let about = Extent3d::from_corners(c - d, c + d)?;
        room = Some(room.map_or(about, |a| a.union(about)));
    }
    room.map(Reach::Box)
}

/// A face that a moved face may pass whole, with the moved one: neither beside it nor moved
/// itself, between the two planes and in the way's room where one is known, and with no corner shown
/// past the plane it goes to. One with a corner there crosses that plane and is met in the result; one passed whole
/// leaves nothing to be met: a void under a floor, once the floor is below it, hangs in the air.
/// `windows` are the balls the move opens or closes, met by their windows. What a moved face
/// without a [`Way`] passes is what may lie in its [`Reach`]; where it has none that is not known,
/// and any other face will do.
///
/// Faces moved together may take between them what none takes alone: a corner outside what one of
/// them passes shows something only where it is outside what every other passes too.
fn passed_whole(
    [body, base]: [&Brep; 2],
    ids: &[FaceId],
    request: Request<'_>,
    ways: &[Way],
    windows: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Pair>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut reaches = BTreeMap::new();
    for &id in ids {
        tick(cx, budget)?;
        reaches.extend(reach(base, ids, id, request).map(|r| (id, r)));
    }
    let clear = |at: Point3, cx: &mut Cx<'_>, budget: &mut Budget| {
        for w in ways {
            tick(cx, budget)?;
            if !w.leaves(at, zone) {
                return Ok(false);
            }
        }
        for r in reaches.values() {
            tick(cx, budget)?;
            if !r.leaves(at, zone) {
                return Ok(false);
            }
        }
        Ok::<_, OffsetError>(true)
    };
    for &id in ids {
        let Some(face) = body.face(id) else {
            continue;
        };
        let way = ways.iter().find(|w| w.id == id);
        let reach = reaches.get(&id);
        // A plane that stays where it is passes nothing.
        if way
            .is_some_and(|w| w.from.1 == w.to.1 && (w.to.0 - w.from.0).dot(w.from.1).abs() <= zone)
        {
            continue;
        }
        let mut beside = BTreeSet::new();
        for u in face.uses() {
            for x in u.edge().fins() {
                tick(cx, budget)?;
                beside.insert(x.face);
            }
        }
        for g in body.faces() {
            tick(cx, budget)?;
            if beside.contains(&g.id()) || ids.contains(&g.id()) || windows.contains(&g.id()) {
                continue;
            }
            if let (Some(reach), Some(b)) = (reach, g.bounding_box()) {
                // Clear of it, or with a corner outside it: not taken whole.
                let mut outside = !reach.near(&b, zone);
                for u in g.uses() {
                    tick(cx, budget)?;
                    outside = outside || clear(u.start().point(), cx, budget)?;
                }
                if !outside {
                    return Ok(Some((id, g.id())));
                }
                continue;
            }
            let (Some(w), Some(b)) = (way, g.bounding_box()) else {
                return Ok(Some((id, g.id())));
            };
            if w.room.is_some_and(|room| b.are_disjoint(&room, zone)) {
                continue;
            }
            let ((p, n), (q, m)) = (w.from, w.to);
            let ([a0, a1], [b0, b1]) = (b.span_along(p, n), b.span_along(q, m));
            // Wholly on one side of both planes: not on the way.
            if (a0 >= -zone && b0 >= -zone) || (a1 <= zone && b1 <= zone) {
                continue;
            }
            let (mut inward, mut outward) = (false, false);
            for u in g.uses() {
                tick(cx, budget)?;
                let at = u.start().point();
                // Clear of its own way too, so on the same side of both its planes.
                if (at - p).dot(n) < -zone {
                    inward = inward || clear(at, cx, budget)?;
                } else {
                    outward = outward || clear(at, cx, budget)?;
                }
            }
            let goes_in = a0 < -zone && b1 > zone;
            let goes_out = a1 > zone && b0 < -zone;
            if (goes_in && !inward) || (goes_out && !outward) {
                return Ok(Some((id, g.id())));
            }
        }
    }
    Ok(None)
}

/// The refusal of a window's edit where the first face may pass the second whole.
fn may_pass((face, passed): Pair) -> OffsetError {
    let mut faces = vec![face, passed];
    faces.sort_unstable();
    OffsetError::Unsupported(crate::OffsetUnsupported::TopologyChanges {
        faces,
        cause: Some(crate::TopologyCause::MayPass { face, passed }),
    })
}

/// What becomes of the space a flat face sweeps through other faces.
#[derive(Clone, Copy)]
enum Sweep {
    /// Taken where it is made.
    Taken,
    /// Not read, nor a hollow put right: nothing is passed whole, and the windows are cut here.
    Alone,
    /// Taken, or shown to pass nothing; else refused naming the two faces, before the edit.
    Known(Pair),
}

/// The local edit of the supports alone.
fn supports(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    sweep: Sweep,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    super::stage(
        cx,
        budget,
        |cx| {
            match request {
                Request::Motion(by) => match sweep {
                    Sweep::Taken => scx_local::move_faces_unread(body, ids, by, cx),
                    Sweep::Alone => scx_local::move_faces_alone(body, ids, by, cx),
                    Sweep::Known((f, g)) => {
                        return scx_local::move_faces_through(body, ids, by, cx)
                            .map_err(OffsetError::of_move)?
                            .ok_or_else(|| may_pass((f, g)));
                    }
                },
                Request::Supports(with) => match sweep {
                    Sweep::Taken => scx_local::replace_faces_unread(body, with, cx),
                    Sweep::Alone | Sweep::Known(_) => scx_local::replace_faces(body, with, cx)
                        .and_then(|d| scx_local::without_cut_open(body, ids, d, cx))
                        .and_then(|d| scx_local::without_web_tips(body, d, cx))
                        .and_then(|d| match sweep {
                            // The ball is cut here: put right as a hollow too it would open twice.
                            Sweep::Alone => Ok(d),
                            _ => scx_local::without_engulfed(body, d, cx),
                        })
                        .map(Done::kind),
                },
            }
            .map_err(OffsetError::of_move)
        },
        |out| Some(&out.report),
    )
}

/// The local edit, the windows it closes and opens cut anew. A window is cut here from the moved
/// surfaces, so where the move opens one the space the face sweeps is not taken as well, which
/// would open the ball twice; and a body whose windows are taken off is no solid to take it from.
/// `windows` where the caller has read that the move opens windows alone at the plane it goes to.
///
/// A face moved alone names nothing that it passes whole. Where it may pass something
/// ([`passed_whole`]) a move that only opens windows takes the space after all, the balls' part of
/// it with the rest. Where that space is not made, and for any other window edit, it is refused,
/// naming the two faces.
///
/// perf: each picked plane is read against the balls once, and against every face where there is
/// a window.
pub(super) fn sheet_supports(
    base: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    super::stage(
        cx,
        budget,
        |cx| {
            match request {
                Request::Motion(by) => scx_local::move_faces(base, ids, by, cx),
                Request::Supports(with) => scx_local::replace_faces(base, with, cx).map(Done::kind),
            }
            .map_err(OffsetError::Local)
        },
        |out| Some(&out.report),
    )
}

pub(super) fn local(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    windows: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    local_clipped(
        body,
        ids,
        request,
        windows,
        &mut BTreeMap::new(),
        cx,
        budget,
    )
}

/// A window that is filled then opened again is not a restriction
/// of the original faces. Retain clips only for a direct motion.
pub(super) fn local_clipped(
    body: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    windows: bool,
    clips: &mut BTreeMap<FaceId, FaceId>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, OffsetError> {
    // perf: a body with no sphere has no window. Most have none, and the search for one
    // builds a face tree the local edit does not need.
    let mut ball = false;
    for f in body.faces() {
        tick(cx, budget)?;
        if matches!(f.surface(), Surface::Sphere(_)) {
            ball = true;
            break;
        }
    }
    if !ball {
        if let Request::Motion(by) = request {
            return super::stage(
                cx,
                budget,
                |cx| {
                    scx_local::move_faces_with_clips(body, ids, by, clips, cx)
                        .map_err(OffsetError::of_move)
                },
                |done| Some(&done.report),
            );
        }
        return supports(body, ids, request, Sweep::Taken, cx, budget);
    }
    if let Some(done) = super::feature::ridge::recut(body, ids, request, cx, budget)? {
        return Ok(done);
    }
    let invalid = || super::topology(ids);
    let mut old = BTreeMap::new();
    // A draft without the circles is only an intermediate carrier.
    // The local edit reintersects every other rail once. Only the
    // retrimmed result is checked and returned.
    let closing = super::end::scan(cx, budget, |pay| closing(body, ids, request, pay))?;
    let pre = if let Some(holes) = closing {
        let mut draft = body.edit();
        let mut retired = BTreeMap::<FaceId, BTreeSet<usize>>::new();
        let mut caps = BTreeMap::<FaceId, BTreeSet<scx_brep::EdgeId>>::new();
        for w in &holes {
            tick(cx, budget)?;
            retired.entry(w.plane).or_default().insert(w.flat);
            if let Mouth::Cap(edges) = &w.rim {
                caps.entry(w.other).or_default().extend(edges);
            }
        }
        for w in &holes {
            tick(cx, budget)?;
            if let Mouth::Inner(j, rim) = w.rim {
                if let Some(edges) = caps.get_mut(&w.other) {
                    edges.insert(rim.0);
                } else {
                    retired.entry(w.other).or_default().insert(j);
                }
            }
        }
        // Keep the enclosures of surviving loops and update fins once
        // per face, even when many openings close in one move.
        for (f, removed) in retired {
            // edit_face reads the old fins, the surviving fins and
            // their loop positions. Reserve both lists before mutation.
            let face = body.face(f).ok_or_else(invalid)?;
            for (i, lp) in face.loops().enumerate() {
                tick(cx, budget)?;
                let kept = !removed.contains(&i);
                for _ in 0..lp.len() {
                    tick(cx, budget)?;
                    if kept {
                        tick(cx, budget)?;
                    }
                }
            }
            draft
                .edit_face(f, |rec| {
                    let mut i = 0;
                    rec.loops.retain(|_| {
                        let keep = !removed.contains(&i);
                        i += 1;
                        keep
                    });
                    (!rec.loops.is_empty()).then_some(())
                })
                .flatten()
                .ok_or_else(invalid)?;
        }
        for w in holes {
            tick(cx, budget)?;
            if let Mouth::Inner(_, (edge, vertex)) = w.rim
                && !caps.contains_key(&w.other)
            {
                draft.remove_edge(edge).ok_or_else(invalid)?;
                draft.remove_vertex(vertex).ok_or_else(invalid)?;
            }
            old.insert((w.plane, w.other), (w.rim, w.must_reopen));
        }
        for (id, removed) in caps {
            let doc = cx.doc;
            super::end::scan(cx, budget, |pay| {
                scx_local::restore_sphere_cap(body, &mut draft, id, &removed, doc, pay)
            })?
            .ok_or_else(invalid)?;
        }
        let (base, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
        Some(Done::<Moved>::new(base, changes, Report::empty(0)))
    } else {
        None
    };
    let base = pre.as_ref().map_or(body, |a| &a.body);
    let ways = ways([body, base], ids, request, cx, budget)?;
    let ahead = windows_ahead(body, ids, &ways, cx, budget)?;
    let sweep = if pre.is_none() && !windows && ahead.is_empty() {
        Sweep::Taken
    } else {
        let mut met = ahead;
        met.extend(old.keys().map(|w| w.1));
        match passed_whole([body, base], ids, request, &ways, &met, cx, budget)? {
            None => Sweep::Alone,
            Some(pair) if pre.is_none() && matches!(request, Request::Motion(_)) => {
                Sweep::Known(pair)
            }
            Some(pair) => return Err(may_pass(pair)),
        }
    };
    let moved = supports(base, ids, request, sweep, cx, budget)?;
    let mut made = if let Some(pre) = pre {
        pre.then(moved)
    } else {
        moved
    };
    let mut check: BTreeSet<Pair> = old.keys().copied().collect();
    opened(body, &made.body, ids, &mut check, cx, budget)?;
    if check.is_empty() {
        return Ok(made);
    }
    let mut draft = made.body.edit();
    let mut added = BTreeMap::new();
    let mut by_face = BTreeMap::new();
    for pair in check {
        if let Some(r) = ring(
            &made.body,
            &mut draft,
            &mut by_face,
            pair,
            old.contains_key(&pair),
            cx,
            budget,
        )? {
            added.insert(pair, r);
        } else if matches!(old.get(&pair), Some((_, true))) {
            // Losing a still-open loop would silently fill the recess.
            return Err(invalid());
        }
    }
    if !added.is_empty() {
        for (face, loops) in by_face {
            draft
                .edit_face(face, |rec| rec.loops.extend(loops))
                .ok_or_else(invalid)?;
        }
        let (out, changes) = draft.finish(cx.doc).map_err(|_| invalid())?;
        made = made.then(Done::new(out, changes, Report::empty(0)));
        // Preserve the selectable rim when a near window persists.
        for (key, (e, v)) in added {
            if let Some((rim, _)) = old.get(&key) {
                let (from_edges, from_vertices) = match rim {
                    Mouth::Inner(_, (oe, ov)) => {
                        (vec![Origin::Edge(*oe)], vec![Origin::Vertex(*ov)])
                    }
                    Mouth::Cap(arcs) => {
                        let mut vertices = Vec::new();
                        for &arc in arcs {
                            let edge = body.edge(arc).ok_or_else(invalid)?;
                            vertices.extend(edge.geometry().ends.map(Origin::Vertex));
                        }
                        (arcs.iter().copied().map(Origin::Edge).collect(), vertices)
                    }
                };
                let edges = &mut made.changes.edges.created;
                let i = edges
                    .binary_search_by_key(&e, |x| x.0)
                    .map_err(|_| invalid())?;
                edges.get_mut(i).ok_or_else(invalid)?.1 = Origins::new(from_edges);
                let vertices = &mut made.changes.vertices.created;
                let i = vertices
                    .binary_search_by_key(&v, |x| x.0)
                    .map_err(|_| invalid())?;
                vertices.get_mut(i).ok_or_else(invalid)?.1 = Origins::new(from_vertices);
            }
        }
    }
    Ok(super::own(made))
}

#[test]
#[allow(clippy::unwrap_used)]
fn discovery_obeys_the_callers_stop_and_allowance_even_without_a_window() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, units::Length};

    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let block = scx_make::block(&Frame::WORLD, [Length::from_mm(10.); 3], cx)
        .unwrap()
        .body;
    let ids = [block.faces().next().unwrap().id()];
    let request = Request::Motion(Motion::Offset(Length::from_mm(1.)));
    let mut check = BTreeSet::new();
    let root = block.face_tree().root().unwrap();
    let bounds = root.bounding_box();
    let mut hits = Vec::new();
    // A root and its first leaf fit. The first entry does not.
    visit(root, bounds, cx, &mut Budget::new(2), &mut |id| {
        hits.push(id);
    })
    .unwrap_err();
    assert!(hits.is_empty());
    for face in block.faces() {
        let bx = face.bounding_box().unwrap();
        hits.clear();
        visit(root, bx, cx, &mut Budget::unlimited(), &mut |id| {
            hits.push(id);
        })
        .unwrap();
        hits.sort_unstable();
        assert_eq!(
            hits,
            block
                .faces_meeting(bx)
                .map(scx_brep::Face::id)
                .collect::<Vec<_>>()
        );
    }
    // Both passes over the pick fit, but no boundary scan.
    assert!(matches!(
        opened(&block, &block, &ids, &mut check, cx, &mut Budget::new(2)),
        Err(OffsetError::Exhausted)
    ));
    assert!(check.is_empty());
    assert!(matches!(
        local(&block, &ids, request, false, cx, &mut Budget::new(0)),
        Err(OffsetError::Exhausted)
    ));
    cx.stop.set();
    let mut work = Budget::unlimited();
    assert!(matches!(
        local(&block, &ids, request, false, cx, &mut work),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        opened(&block, &block, &ids, &mut check, cx, &mut work),
        Err(OffsetError::Stopped)
    ));
    assert_eq!(work.used(), 0);
}

#[test]
fn restoring_a_split_window_can_stop_before_the_last_write() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };

    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mm = Length::from_mm;
    let block = scx_make::block(
        &Frame::new(Point3::new(-20., -10., -10.), Vec3::Z, Vec3::X).unwrap(),
        [mm(40.), mm(20.), mm(20.)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(
        &Frame::new(Point3::new(-8., 5.12, 8.), Vec3::Z, Vec3::Y).unwrap(),
        mm(5.),
        cx,
    )
    .unwrap()
    .body;
    let body = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let plane = body
        .faces()
        .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.y > 0.99))
        .unwrap()
        .id();
    let request = Request::Motion(Motion::Offset(mm(0.25)));
    let holes = closing(&body, &[plane], request, &mut || Some(())).unwrap();
    let [
        Window {
            flat,
            other,
            rim: Mouth::Cap(removed),
            ..
        },
    ] = holes.as_slice()
    else {
        panic!()
    };
    let restore = |budget: &mut Budget, cx: &mut Cx<'_>| {
        let mut draft = body.edit();
        draft
            .edit_face(plane, |f| {
                f.loops.remove(*flat);
            })
            .unwrap();
        super::end::scan(cx, budget, |pay| {
            scx_local::restore_sphere_cap(&body, &mut draft, *other, removed, &doc, pay)
        })
    };
    let mut work = Budget::unlimited();
    assert!(matches!(restore(&mut work, cx), Ok(Some(()))));
    assert!(work.used() > removed.len() as u64);
    let mut short = Budget::new(work.used() - 1);
    assert!(matches!(
        restore(&mut short, cx),
        Err(OffsetError::Exhausted)
    ));
    assert_eq!(short.used(), work.used());
    cx.stop.set();
    let mut none = Budget::unlimited();
    assert!(matches!(restore(&mut none, cx), Err(OffsetError::Stopped)));
    assert_eq!(none.used(), 0);
}

#[test]
#[allow(clippy::unwrap_used)]
fn a_wall_holds_the_way_only_exactly() {
    use scx_num::{frame::Frame, units::Length};
    use scx_surface::{Cylinder, Plane};

    let plane = |z: Vec3| {
        let frame = Frame::new(Point3::new(10., 0., 0.), z, Vec3::Y).unwrap();
        Surface::Plane(Plane::new(frame))
    };
    let rod = |z: Vec3| {
        let frame = Frame::new(Point3::new(10., 0., 0.), z, Vec3::Y).unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.), Sense::Forward).unwrap())
    };
    for way in [Vec3::Z, -Vec3::Z] {
        assert!(holds_way(&plane(Vec3::X), way));
        assert!(holds_way(&rod(Vec3::Z), way));
        // x = 10 - 9e-13 z: 1.8e-9 off over 2000.
        assert!(!holds_way(&plane(Vec3::new(1., 0., 9e-13)), way));
        assert!(!holds_way(&rod(Vec3::new(-9e-13, 0., 1.)), way));
        assert!(!holds_way(&rod(Vec3::new(0., 9e-13, 1.)), way));
    }
    // A turned pair, square by its numbers.
    assert!(holds_way(
        &plane(Vec3::new(1., 0., -1.)),
        Vec3::new(1., 0., 1.)
    ));
}
