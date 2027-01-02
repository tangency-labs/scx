// Written for solidcorex. Apache-2.0.
//! Branches that an inward offset erodes away whole, taken off before the offset (the pin's
//! `offset_executive::extinct_branches`, offset port slice 10).
//!
//! A branch is the connected set of faces cut off by one inner loop of a planar support face,
//! its attachment: a rib or a pad standing on a plate. Its faces are planes bounded by straight
//! edges. Offset inward by `d` with the faces extended to meet (the mitred offset), the branch
//! is the part of the offset inside the offset planes of its faces. Where two of its faces
//! face opposite ways and their offset planes have crossed over the branch, their material
//! halfspaces have no common interior there: nothing of the branch is left, neither its faces
//! nor its attachment. The offset is then that of the body with the branch taken off, the
//! support whole over the attachment. The pin removes the branch's offset faces and the
//! attachment loop from the offset body. scx deletes the branch from the body before the
//! offset ([`scx_local::delete_faces`]: the support, the only face across the attachment,
//! covers it), so the join never meets the walls that cross.
//!
//! The crossing is a certificate, not a winding or area test (reversing two dimensions keeps a
//! loop's orientation). For a convex branch the cell is rebuilt from its planes exactly, each
//! vertex the meeting of its three planes ([`convex`]), and the crossing is a Farkas
//! certificate with unit multipliers on the cell's vertices, decided exactly from the offset
//! planes as the join makes them ([`Cell::separates`]). A branch that is not convex but is
//! made of columns along one direction (a stepped pad) is decided the same way on the hull of
//! its vertices ([`columns_are_empty`]). Any other branch, or a certificate not proved, takes
//! no branch off. The arithmetic is exact ([`scx_num::expansion`]); opposite normals pair
//! within the angular zero ([`EFF_ZERO_RAD`]), and a crossing short by no more than the
//! body's tolerance still separates (the pin's #25011: a turned pad's sheets miss by a
//! rounding step one way or the other).
//!
//! Read only where the offset is the pin's solid offset: every face of a body that is solid on
//! one side of each face, asked inward at one distance, with [`Join::Extend`](crate::Join).
//! An all-plane body takes the winding route ([`crate::planar`]), which builds the same body
//! without this.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_local::{GapCause, LocalError, delete_picks_alone};
use scx_num::expansion::Expansion as E;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Alignment, Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::Offset;

/// `body` with the branches that the inward offset of `asks` erodes away whole deleted, or
/// `None` where none does or the offset is not the solid offset (module docs). The face ids of
/// the rest stand.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the branch's faces where the deletion is
/// refused; its defect as [`OffsetError::Local`]; [`OffsetError::Stopped`].
pub(crate) fn without_branches(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    let distance = d.mm();
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    if distance >= 0.0
        || distance.is_nan()
        || asks.iter().any(|&(_, x)| x.mm() != distance)
        || asked.len() != asks.len()
        || body.faces().any(|f| !asked.contains(&f.id()))
        || !body.faces().all(|f| one_sided(body, f.id()))
        || crate::planar::takes(body, asks)
    {
        return Ok(None);
    }
    let tolerance = body.resolution().zone().mm();
    let mut gone: BTreeSet<FaceId> = BTreeSet::new();
    for support in body.faces() {
        let Some(base) = plane_of(body, support.id()) else {
            continue;
        };
        for attachment in 1..support.loops().len() {
            cx.stop.check().map_err(|_| OffsetError::Stopped)?;
            let faces = component(body, support.id(), attachment);
            if branch_is_empty(body, (support.id(), attachment), base, &faces, d, tolerance) {
                gone.extend(faces);
            }
        }
    }
    if gone.is_empty() {
        return Ok(None);
    }
    let gone: Vec<FaceId> = gone.into_iter().collect();
    let cut = delete_picks_alone(body, &gone, cx).map_err(|e| match e {
        LocalError::Refused(_) | LocalError::Unsupported(_) => {
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: gone.clone(),
                cause: gone
                    .first()
                    .map(|&face| TopologyCause::Gap(GapCause::FaceCloses { face })),
            })
        }
        LocalError::Stopped => OffsetError::Stopped,
        e => OffsetError::Local(e),
    })?;
    Ok(Some(cut.kind()))
}

/// A face's plane with its normal turned out of the solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Halfspace {
    pub(crate) origin: Point3,
    pub(crate) outward: Vec3,
}

/// Whether face `f` has solid on one side and the outside on the other: a face of the
/// exterior shell of a solid (the pin's manifold solid, branches on the exterior shell only).
pub(crate) fn one_sided(body: &Brep, f: FaceId) -> bool {
    body.face(f).is_some_and(|face| {
        let region = |side| face.shell(side).region();
        let (front, back) = (region(FaceSide::Front), region(FaceSide::Back));
        (front.is_solid() && back.is_outside()) || (back.is_solid() && front.is_outside())
    })
}

/// Face `f`'s plane, its normal turned out of the solid; `None` for a face that is not a
/// plane, is not [`one_sided`], or has a coordinate that is not finite.
pub(crate) fn plane_of(body: &Brep, f: FaceId) -> Option<Halfspace> {
    let face = body.face(f)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    if !one_sided(body, f) {
        return None;
    }
    let z = p.frame().z().as_vec();
    let outward = if face.shell(FaceSide::Back).region().is_solid() {
        z
    } else {
        -z
    };
    let origin = p.frame().origin();
    let finite = [origin.x, origin.y, origin.z, z.x, z.y, z.z]
        .into_iter()
        .all(f64::is_finite);
    finite.then_some(Halfspace { origin, outward })
}

/// The faces on the far side of the loop `attachment` of `support`, cut at `support`: empty
/// unless the edges where they meet `support` are exactly that loop's (reaching the outer
/// loop, another hole or an opening is no branch attached through this one loop).
fn component(body: &Brep, support: FaceId, attachment: usize) -> BTreeSet<FaceId> {
    let Some(lp) = body.face(support).and_then(|f| f.loops().nth(attachment)) else {
        return BTreeSet::new();
    };
    let mut boundary = BTreeSet::new();
    let mut pending = Vec::new();
    for u in lp.uses() {
        let e = u.edge();
        boundary.insert(e.id());
        pending.extend(e.fins().map(|x| x.face).filter(|&f| f != support));
    }
    let mut faces = BTreeSet::new();
    let mut found: BTreeSet<EdgeId> = BTreeSet::new();
    while let Some(f) = pending.pop() {
        if !faces.insert(f) {
            continue;
        }
        let Some(face) = body.face(f) else {
            return BTreeSet::new();
        };
        for u in face.uses() {
            let e = u.edge();
            for g in e.fins().map(|x| x.face) {
                if g == support {
                    found.insert(e.id());
                } else if !faces.contains(&g) {
                    pending.push(g);
                }
            }
        }
    }
    if boundary != found {
        faces.clear();
    }
    faces
}

/// Whether every edge of face `f` is straight: a line, or a NURBS curve of degree one with two
/// points and no weights. A curve of higher degree or with weights is outside the polyhedral
/// certificate, even where it looks straight.
fn straight(body: &Brep, f: FaceId) -> bool {
    body.face(f).is_some_and(|face| {
        face.uses().all(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, .. } => match curve {
                Curve::Line(_) => true,
                Curve::Nurbs(n) => {
                    n.degree() == 1 && n.points().len() == 2 && n.weights().is_none()
                }
                _ => false,
            },
            EdgeShape::Collapsed => false,
        })
    })
}

/// The vertices of loop `index` of face `f` in its order.
fn cycle(body: &Brep, f: FaceId, index: usize) -> Option<Vec<VertexId>> {
    let lp = body.face(f)?.loops().nth(index)?;
    Some(lp.uses().map(|u| u.start().id()).collect())
}

/// The offset plane of a branch face with source halfspace `h`, moved `d` along its outward
/// normal as the join moves it ([`scx_surface::Plane::offset`] along the frame's z), when it
/// is finite and parallel to the source.
fn offset_sheet(body: &Brep, f: FaceId, h: Halfspace, d: Length) -> Option<Sheet> {
    let Surface::Plane(p) = body.face(f)?.surface() else {
        return None;
    };
    let z = p.frame().z().as_vec();
    let along = if z.dot(h.outward) > 0.0 {
        d
    } else {
        Length::from_mm(-d.mm())
    };
    let (moved, _) = p.offset(along).ok()?;
    let frame = moved.frame();
    let (origin, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let finite = [origin.x, origin.y, origin.z, x.x, x.y, x.z, y.x, y.y, y.z]
        .into_iter()
        .all(f64::is_finite);
    (finite && frame.z().as_vec().is_parallel_to(h.outward, EFF_ZERO_RAD)).then_some(Sheet {
        origin,
        x,
        y,
        outward: h.outward,
    })
}

/// Whether the branch `faces`, attached by loop `attachment.1` of the support
/// `attachment.0` whose halfspace is `base`, is eroded away whole by the offset `d`: its
/// faces planes of one loop each with straight edges, and two of them facing opposite ways
/// whose offset planes have crossed over the branch's cell ([`convex`] and
/// [`Cell::separates`]), or over its hull where it is made of columns
/// ([`columns_are_empty`]).
fn branch_is_empty(
    body: &Brep,
    attachment: (FaceId, usize),
    base: Halfspace,
    faces: &BTreeSet<FaceId>,
    d: Length,
    tolerance: f64,
) -> bool {
    if faces.is_empty() {
        return false;
    }
    let mut planes = Vec::with_capacity(faces.len());
    let mut facets = Vec::with_capacity(faces.len());
    for &f in faces {
        let Some(face) = body.face(f) else {
            return false;
        };
        if face.loops().len() != 1 || !straight(body, f) {
            return false;
        }
        let (Some(h), Some(c)) = (plane_of(body, f), cycle(body, f, 0)) else {
            return false;
        };
        planes.push((f, h));
        facets.push((c, h));
    }
    let Some(attached) = cycle(body, attachment.0, attachment.1) else {
        return false;
    };
    let Some(cell) = convex(&attached, base, facets) else {
        return columns_are_empty(body, &attached, base, &planes, d, tolerance);
    };
    for (i, &(a, pa)) in planes.iter().enumerate() {
        for &(b, pb) in planes.iter().skip(i + 1) {
            if pa.outward.alignment(pb.outward, EFF_ZERO_RAD) != Alignment::Opposite {
                continue;
            }
            let (Some(sa), Some(sb)) = (offset_sheet(body, a, pa, d), offset_sheet(body, b, pb, d))
            else {
                continue;
            };
            if cell.separates(&sa, &sb, tolerance) {
                return true;
            }
        }
    }
    false
}

/// The empty-cell event for a branch that is not convex but is made of columns along one
/// direction `n`, standing on its support (a protrusion, not a recess): every face of the
/// branch, and the support, faces along `±n` or runs along `n`, within the angular zero (the
/// pin's #25010). A stepped pad, two pads side by side and one taller, is one. The line along
/// `n` through any point of the branch leaves it through a face facing `+n` and one facing
/// `-n`, and a point of the mitred inset lies at least the distance from every face, so in
/// both their material halfspaces. Where every pair of a face facing `+n` and one facing `-n`
/// is separated on the hull of the branch's vertices ([`Cell::separates`]), no point of the
/// branch with volume around it is in the inset.
fn columns_are_empty(
    body: &Brep,
    attached: &[VertexId],
    base: Halfspace,
    planes: &[(FaceId, Halfspace)],
    d: Length,
    tolerance: f64,
) -> bool {
    let mut vertices: BTreeSet<VertexId> = attached.iter().copied().collect();
    for &(f, _) in planes {
        let Some(c) = cycle(body, f, 0) else {
            return false;
        };
        vertices.extend(c);
    }
    let Some(points) = vertices
        .into_iter()
        .map(|v| body.vertex(v).map(scx_brep::Vertex::point))
        .collect::<Option<Vec<Point3>>>()
    else {
        return false;
    };
    // A protrusion: every vertex on or above the support's plane within the tolerance. A
    // recess cut into the support bounds void, not material.
    let above = |p: &Point3| (*p - base.origin).dot(base.outward) >= -tolerance;
    if !points.iter().all(above) {
        return false;
    }
    let Some(hull) = Cell::hull_of(&points) else {
        return false;
    };
    for &(_, axis) in planes {
        let n = axis.outward;
        if !base.outward.is_perpendicular_to(n, EFF_ZERO_RAD) {
            continue;
        }
        let (mut plus, mut minus) = (Vec::new(), Vec::new());
        let mut columns = true;
        for &(f, p) in planes {
            match p.outward.alignment(n, EFF_ZERO_RAD) {
                Alignment::Same => plus.push((f, p)),
                Alignment::Opposite => minus.push((f, p)),
                Alignment::Neither if p.outward.is_perpendicular_to(n, EFF_ZERO_RAD) => {}
                Alignment::Neither => {
                    columns = false;
                    break;
                }
            }
        }
        if !columns || plus.is_empty() || minus.is_empty() {
            continue;
        }
        let separated = plus.iter().all(|&(a, pa)| {
            minus.iter().all(|&(b, pb)| {
                match (offset_sheet(body, a, pa, d), offset_sheet(body, b, pb, d)) {
                    (Some(sa), Some(sb)) => hull.separates(&sa, &sb, tolerance),
                    _ => false,
                }
            })
        });
        if separated {
            return true;
        }
    }
    false
}

// ---------------------------------------------------------------- exact cell certificate

type V = [E; 3];

fn ex(x: f64) -> E {
    E::of(x)
}

/// `p · n`, exactly.
fn dot(p: &V, n: Vec3) -> E {
    p[0].mul(&ex(n.x))
        .add(&p[1].mul(&ex(n.y)))
        .add(&p[2].mul(&ex(n.z)))
}

/// `a × b`, exactly.
fn cross(a: Vec3, b: Vec3) -> V {
    let m = |x: f64, y: f64| ex(x).mul(&ex(y));
    [
        m(a.y, b.z).sub(&m(a.z, b.y)),
        m(a.z, b.x).sub(&m(a.x, b.z)),
        m(a.x, b.y).sub(&m(a.y, b.x)),
    ]
}

/// The plane's constant `n · o`, exactly.
fn constant(h: Halfspace) -> E {
    dot(&[ex(h.origin.x), ex(h.origin.y), ex(h.origin.z)], h.outward)
}

/// The double nearest an exact value.
fn value(e: &E) -> f64 {
    e.quotient(&ex(1.0))
}

/// A point in homogeneous exact coordinates, its denominator positive.
struct Point {
    numerator: V,
    denominator: E,
}

impl Point {
    /// The meeting of three planes by Cramer's rule, with no division; `None` where they do
    /// not meet in one point.
    fn intersection([a, b, c]: [Halfspace; 3]) -> Option<Self> {
        let bc = cross(b.outward, c.outward);
        let denominator = dot(&bc, a.outward);
        let sign = denominator.sign();
        if sign == 0 {
            return None;
        }
        let s = ex(f64::from(sign));
        let (ka, kb, kc) = (constant(a), constant(b), constant(c));
        let ca = cross(c.outward, a.outward);
        let ab = cross(a.outward, b.outward);
        let at = |(x, (y, z)): (&E, (&E, &E))| x.mul(&ka).add(&y.mul(&kb)).add(&z.mul(&kc)).mul(&s);
        let mut numerator: V = Default::default();
        for (slot, parts) in numerator
            .iter_mut()
            .zip(bc.iter().zip(ca.iter().zip(ab.iter())))
        {
            *slot = at(parts);
        }
        Some(Self {
            numerator,
            denominator: denominator.mul(&s),
        })
    }

    /// The side of `plane` the point is on: `1` outside (along the outward normal), `0` on
    /// it, `-1` inside.
    fn side(&self, plane: Halfspace) -> i32 {
        dot(&self.numerator, plane.outward)
            .sub(&self.denominator.mul(&constant(plane)))
            .sign()
    }

    /// Whether the two points are the same point.
    fn same_as(&self, other: &Self) -> bool {
        self.numerator.iter().zip(&other.numerator).all(|(a, b)| {
            a.mul(&other.denominator)
                .sub(&b.mul(&self.denominator))
                .sign()
                == 0
        })
    }
}

/// The convex cell of a branch whose faces are `facets` (each loop's vertices and plane) and
/// whose attachment's vertices are `attached` on the support `base`, closed by the support's
/// plane facing into the branch: certified when every vertex is the meeting of exactly three
/// of the planes, inside or on every one, some vertex strictly above the support, no two
/// vertices the same, every edge on exactly two planes that are not parallel, and every other
/// vertex of each facet strictly inside the plane across each of its edges (a simple convex
/// polygon). `None` when the certificate is not proved.
fn convex(
    attached: &[VertexId],
    base: Halfspace,
    mut facets: Vec<(Vec<VertexId>, Halfspace)>,
) -> Option<Cell> {
    let cap = Halfspace {
        origin: base.origin,
        outward: -base.outward,
    };
    facets.push((attached.to_vec(), cap));
    let mut incident = BTreeMap::<VertexId, Vec<Halfspace>>::new();
    let mut edges = BTreeMap::<(VertexId, VertexId), Vec<Halfspace>>::new();
    let key = |a: VertexId, c: VertexId| if a < c { (a, c) } else { (c, a) };
    for (cycle, plane) in &facets {
        if cycle.len() < 3 {
            return None;
        }
        for &v in cycle {
            incident.entry(v).or_default().push(*plane);
        }
        for (&a, &c) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
            edges.entry(key(a, c)).or_default().push(*plane);
        }
    }
    let mut points = BTreeMap::new();
    let mut raised = false;
    for (v, planes) in incident {
        let three: [Halfspace; 3] = planes.try_into().ok()?;
        let p = Point::intersection(three)?;
        if facets.iter().any(|&(_, plane)| p.side(plane) > 0) {
            return None;
        }
        raised |= p.side(cap) < 0;
        points.insert(v, p);
    }
    if !raised {
        return None;
    }
    let all: Vec<&Point> = points.values().collect();
    for (i, a) in all.iter().enumerate() {
        if all.iter().skip(i + 1).any(|c| a.same_as(c)) {
            return None;
        }
    }
    for planes in edges.values() {
        let [a, c] = planes.as_slice() else {
            return None;
        };
        if cross(a.outward, c.outward).iter().all(|e| e.sign() == 0) {
            return None;
        }
    }
    for (cycle, plane) in &facets {
        for (&a, &c) in cycle.iter().zip(cycle.iter().cycle().skip(1)) {
            let others = edges.get(&key(a, c))?;
            let mut beside = others.iter().filter(|e| *e != plane);
            let (Some(other), None) = (beside.next(), beside.next()) else {
                return None;
            };
            for v in cycle.iter().filter(|&&v| v != a && v != c) {
                if points.get(v)?.side(*other) >= 0 {
                    return None;
                }
            }
        }
    }
    Some(Cell {
        points: points.into_values().collect(),
    })
}

/// A certified convex cell, or a hull holding a branch: its exact vertices.
struct Cell {
    points: Vec<Point>,
}

impl Cell {
    /// The hull of a branch's own vertices as the body stores them: a branch that is not
    /// convex lies inside it, so a crossing [`Cell::separates`] certifies on it holds on the
    /// branch too. `None` when a coordinate is not finite.
    fn hull_of(points: &[Point3]) -> Option<Self> {
        let finite = points
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite());
        finite.then(|| Self {
            points: points
                .iter()
                .map(|p| Point {
                    numerator: [ex(p.x), ex(p.y), ex(p.z)],
                    denominator: ex(1.0),
                })
                .collect(),
        })
    }

    /// Whether the material halfspaces of the offset planes `a` and `b` have no common
    /// interior point in this cell: a Farkas certificate with unit multipliers. Each material
    /// halfspace is `f <= 0` for the affine `f` of [`Sheet::excess`]; where `f_a + f_b >= 0` at
    /// every vertex it holds on the cell, their hull, so no point of the cell has both
    /// negative. Where the sum is zero the planes coincide (a pad inset by exactly half its
    /// width): what lies in both is part of one plane, of no volume. A sum below zero by no
    /// more than `tolerance` in length still separates (the pin's #25011); the sign is exact
    /// wherever it is not negative.
    fn separates(&self, a: &Sheet, b: &Sheet, tolerance: f64) -> bool {
        let length = |(n, _): &(V, f64)| {
            let [x, y, z] = [value(&n[0]), value(&n[1]), value(&n[2])];
            (x * x + y * y + z * z).sqrt()
        };
        let (Some(na), Some(nb)) = (a.normal(), b.normal()) else {
            return false;
        };
        let (la, lb) = (length(&na), length(&nb));
        if self.points.is_empty() || !(la > 0.0 && lb > 0.0 && tolerance >= 0.0) {
            return false;
        }
        self.points.iter().all(|p| {
            let (fa, fb) = (a.excess(&na, p), b.excess(&nb, p));
            if fa.add(&fb).sign() >= 0 {
                return true;
            }
            let den = value(&p.denominator);
            let short = (value(&fa) / la + value(&fb) / lb) / den;
            den > 0.0 && short >= -tolerance
        })
    }
}

/// An offset plane as the join defines it: through `origin`, spanned by its frame's axes.
/// Its exact normal is `x × y`, so the halfspace is the plane's own whatever its tilt.
struct Sheet {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The source face's outward normal: it fixes which side is material.
    outward: Vec3,
}

impl Sheet {
    /// `(N, s)`: the exact normal `x × y` and the sign `s` that turns it along `outward`;
    /// `None` when that sign is an exact zero.
    fn normal(&self) -> Option<(V, f64)> {
        let n = cross(self.x, self.y);
        match dot(&n, self.outward).sign() {
            1 => Some((n, 1.0)),
            -1 => Some((n, -1.0)),
            _ => None,
        }
    }

    /// `s N · (p - origin)` at a homogeneous point, times its positive denominator: positive
    /// strictly outside the material halfspace.
    fn excess(&self, (n, s): &(V, f64), p: &Point) -> E {
        let at = p.numerator[0]
            .mul(&n[0])
            .add(&p.numerator[1].mul(&n[1]))
            .add(&p.numerator[2].mul(&n[2]));
        let offset = n[0]
            .mul(&ex(self.origin.x))
            .add(&n[1].mul(&ex(self.origin.y)))
            .add(&n[2].mul(&ex(self.origin.z)));
        at.sub(&p.denominator.mul(&offset)).mul(&ex(*s))
    }
}
