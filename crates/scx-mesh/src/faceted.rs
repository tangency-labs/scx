// Written for solidcorex. Apache-2.0.
//! The faceted body (research 78 §3.6, task ME2): a closed mesh as a body of planar faces
//! through the mesh's own vertices, accepted by the two-sided proof (ME11, R13).
//!
//! **Faces.** Triangles are taken in order; each one no face holds yet seeds a face, whose
//! plane is the seed's own (its first corner, its normal, its first side) and stays fixed.
//! The face grows through shared sides. A neighbour joins when
//! - each of its three corners lies within the resolution of **that one plane** (a
//!   rigorous upper bound on the distance, in interval arithmetic). Neighbours are never
//!   compared with each other, so a fine tessellation of a gentle curve cannot drift into
//!   one face. The test is coincidence; the caller's [`Fit`] never widens it (04, 78 Q5);
//! - its corners, placed in the plane's `(u, v)`, turn counter-clockwise (exact
//!   `orient2d` on the very `(u, v)` the pcurves are made from), so the face's loops bound
//!   the triangles they came from and no triangle folds back over another.
//!
//! A face is so the run of triangles reached through shared sides that lie in its seed's
//! plane and turn as it does: the pin's grouping (`faceted::build`), here at the resolution
//! and by exact turn. A face may meet itself at a vertex (two of its wedges there, each
//! between other faces); its loops are chained as the pin's `faceted::face_loops` does,
//! by turning round each boundary vertex through the face's own triangles to the side that
//! leaves it, so each wedge's two sides stay together, and a loop ends at its first vertex.
//!
//! **Needles.** A triangle no higher than the resolution over its longest side is taken out
//! first, the triangle across that side split at its third corner, and recorded as left out
//! where it had a width (`needles`, row `PF7346`).
//!
//! The triangles turned for it are seeds after all others, the largest first: one of them leans
//! by a needle's height over its own size, and a plane grown from it would lean over a whole
//! side of the body. The faces are numbered by their least triangles all the same.
//!
//! **Folds.** A face of one triangle that lies exactly in the plane of a neighbour's face
//! (exact `orient3d`) and overlaps it across their shared side, facing the other way, is
//! the far side of a fold in that plane: where its far corner lies strictly inside the
//! neighbour (exact `orient2d` on the mesh's own coordinates, one coordinate dropped), the
//! two cancel and the neighbour's face bounds its triangle less the fold (the pin's #24237
//! keeps both as faces that overlap). Any other fold, and any within the resolution of one
//! plane but not exactly in it, is refused [`MeshCause::FoldedFace`]. The proof of fit
//! reads the mesh with each cancelled pair replaced by the region left.
//!
//! **The body.** A vertex for each mesh vertex on a face's boundary, at its own position;
//! a line for each mesh side between two faces; per use, the line between the two ends'
//! `(u, v)`. Interior vertices and sides are dropped.
//!
//! **Accuracy (04 §1, 11-26).** Each vertex records its largest distance to the planes of
//! the faces it bounds, and each edge the largest distance of its two ends to its two
//! faces' planes, measured; each use the larger of its ends' distances to its face's plane
//! plus the rounding of `(u, v)`, certified (the distance to a plane is affine along a
//! line, so the ends bound the whole use). A vertex's and an edge's is kept only where it
//! exceeds the resolution (`None` means within it); a use's wherever it exceeds rounding, as
//! its contract says, since the volume is read closed over the gaps the uses record. That
//! rounding is the distance's own ([`Facet::gap`]): none on a plane square to an axis,
//! where every gap is kept, and on a slanted one some units of its ends' last places.
//!
//! **Shells and cavities.** The mesh's components (through shared sides) are the shells.
//! Each one's exact signed volume (`det` sums, [`TripleProducts`]) says which way it faces:
//! positive bounds a solid, negative a cavity, zero is refused. A mesh with a cavity that touches
//! another shell is first taken apart ([`crate::joined`]): the solids and that cavity are made on
//! their own, and the Boolean takes it out, so that what the two shells have in common is gone and
//! their rims are one. One that crosses a solid and lies whole in no other is refused there. Else
//! nesting is by exact winding: a ray along `+x` from one
//! vertex of the shell clear of the other, crossings counted with exact
//! `orient2d` across the ray (simulation of simplicity for a ray through a side or corner)
//! and exact `orient3d` for which side of the start a crossing lies. A shell's parent is the
//! container nested deepest; depth even must face out and depth odd in. A solid's faces
//! have its own region behind them and its parent cavity's void (or the outside) in front;
//! a cavity's have its own void in front and its parent's solid behind.
//!
//! **Acceptance.** [`prove_fit`] at the caller's [`Fit`], on the same budget. The body lies
//! within the resolution of the mesh by construction, so [`Proof::Exceeds`] is the
//! operation's own fault ([`MeshDefect::FitExceeded`]); [`Proof::Unproven`] is returned as
//! found, stating no deviation (R13).
//!
//! **Cost.** Each triangle is tested against a plane at most once per side added to a
//! face (three closed forms and an `orient2d` each); loops are a sort of the boundary
//! sides; nesting is, for each shell whose box holds another, one ray against its triangles and
//! one distance pass over them per vertex of the other up to the first clear of it, the first
//! but for solids that touch; and for cavities the pairs of triangles whose boxes meet. One unit of budget per triangle tested or counted, the stop flag polled per face
//! and per shell; then the proof's own.

use core::cmp::Ordering;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId, ShellId,
    ShellRecord, UseGeom, VertexId as BodyVertex, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{Defect, Made, MakeError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::exact_sum::TripleProducts;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::predicates::{orient2d, orient3d};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::closed::to_plane;
use crate::distance::{Fit, Proof, Short, prove_fit};
use crate::error::{MeshCause, MeshDefect, MeshError, MeshRefusal};
use crate::joined::{apart, put_together};
use crate::mesh::{TriMesh, TriangleId, VertexId};
use crate::needles::threaded;
use crate::nesting::{Slack, speaker};
use crate::sources::sources;

/// The rounding of a vertex's `(u, v)` and its lift back onto the plane, as a share of the
/// mesh's largest coordinate: `2^-48`, sixteen units of the last place, where the two
/// subtractions, two dot products and the lift take a few.
pub(crate) const PAD_SHARE: f64 = 1.0 / 281_474_976_710_656.0;

/// No triangle, face or shell.
pub(crate) const NONE: u32 = u32::MAX;

/// A faceted body and its proof.
#[derive(Debug, Clone)]
pub struct Faceted {
    /// The body and the triangles behind each face.
    pub made: Made<FacetedFaces>,
    /// The two-sided proof against the mesh: [`Proof::Proven`] within the fit, or
    /// [`Proof::Unproven`], stating no deviation: always so ([`Short::Joined`]) for a body made
    /// from more than one part (see the module).
    pub proof: Proof,
}

/// The faces of a faceted body, each with the mesh triangles it was made from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FacetedFaces {
    /// One per face, in face id order.
    pub faces: Vec<FaceSource>,
}

/// Roles only: nothing to say ([`scx_make::Record`]).
impl scx_make::Record for FacetedFaces {}

/// A face and the mesh triangles it stands for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaceSource {
    /// The face.
    pub face: FaceId,
    /// Its triangles, in mesh order. From [`faceted`] the first is the seed whose plane the
    /// face takes, the rest in mesh order, a fold cancelled into the face among them; from
    /// [`crate::reconstruct`]'s other forms, and a body made from more than one part, they are the triangles whose nearest face, by normal
    /// and distance, this is.
    ///
    /// The numbers are the input mesh's, and a number names the input's triangle unless a needle
    /// was taken out there. A needle `A B M` and the triangle `B A C` across its long side leave
    /// their two numbers to `M A C` (the needle's) and `B M C` (the other's): each stands over a
    /// part of `B A C` and of the needle, its plane need be neither's, and the two may be of two
    /// faces. Where needles share sides the same number can pass through several such steps, and
    /// then stands for a part of all the triangles they joined. So after a needle these say which
    /// region of the mesh a face covers, and not the plane an input triangle had.
    pub triangles: Vec<TriangleId>,
}

/// The faceted body of a closed `mesh`: planar faces through its own vertices, a face per
/// run of triangles within the resolution of their seed's plane, cavities placed by exact
/// winding, accepted by [`prove_fit`] at `fit` (see the module).
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a fit below the resolution or not
///   finite; [`MeshRefusal::OpenEdge`] for a mesh that is not closed;
///   [`MeshRefusal::Empty`] for no triangles.
/// - [`MeshRefusal::ShortEdge`] for a side between two faces no longer than its recorded
///   accuracy or the resolution.
/// - [`MeshRefusal::NoVolume`], [`MeshRefusal::ShellsMeet`], [`MeshRefusal::ShellsCross`] and
///   [`MeshRefusal::InsideOut`] for shells that bound no volume, lie on another so that no point
///   tells the side, cross a solid's outside, or face the wrong way for their nesting.
/// - [`MeshError::Boolean`] for a cavity that touches another shell and cannot be taken out.
/// - [`MeshRefusal::OnlyNeedles`] for a mesh of needles no thicker than the resolution.
/// - [`MeshError::Unsupported`]: [`MeshCause::FlatTriangle`] for a triangle with no area in
///   its own plane, [`MeshCause::FoldedFace`] for a face whose loops do not enclose it once.
/// - [`MeshError::Make`] with a [`Defect`] when the body does not finish, or a full table.
/// - [`MeshDefect::FitExceeded`] when the proof finds the body farther than `fit`.
/// - [`MeshError::Stopped`] and [`MeshError::Exhausted`]; otherwise as [`prove_fit`].
pub fn faceted(mesh: &TriMesh, fit: Fit, cx: &mut Cx<'_>) -> Result<Faceted, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    if mesh.triangles().is_empty() {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    let mut budget = cx.budget();
    let Some(clean) = threaded(mesh, zone, &mut budget, cx.stop)? else {
        return whole(mesh, &[], fit, cx, &mut budget);
    };
    let mut made = whole(
        &clean.mesh,
        &clean.turned,
        clean.fit(fit, zone),
        cx,
        &mut budget,
    )?;
    made.proof = clean.proof(made.proof, fit);
    made.made.body = clean.noted(made.made.body, *cx.doc)?.0;
    Ok(made)
}

/// [`faceted`] of a closed, non-empty mesh and a checked fit, charged to `budget`, taken apart
/// where a cavity touches another shell ([`crate::joined`]).
fn whole(
    mesh: &TriMesh,
    turned: &[u32],
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Faceted, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(solids) = apart(mesh, turned, zone, budget, cx.stop)? else {
        return faceted_on(mesh, turned, fit, cx, budget);
    };
    let joined = put_together(&solids, cx, budget, |mesh, turned, cx, budget| {
        let f = faceted_on(mesh, turned, fit, cx, budget)?;
        Ok((f.made.body, ()))
    })?;
    let faces = sources(mesh, &joined.body, fit.deviation.mm(), budget, cx.stop)?;
    Ok(Faceted {
        made: Made {
            body: joined.body,
            faces: FacetedFaces { faces },
        },
        proof: Proof::Unproven { why: Short::Joined },
    })
}

/// [`faceted`] of one part, no cavity of it touching another shell, charged to `budget`
/// ([`crate::reconstruct`] shares one budget over every form). The triangles `turned` for a
/// needle ([`crate::needles`]) are seeds last, in their order.
pub(crate) fn faceted_on(
    mesh: &TriMesh,
    turned: &[u32],
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Faceted, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let near = neighbours(mesh);
    let grown = grow(mesh, &near, turned, zone, budget, cx.stop)?;
    let (faces, folds) = cancel_folds(mesh, &near, zone, grown)?;
    let shells = shells(mesh, &near, zone, budget, cx.stop)?;
    let made = build(mesh, &near, &faces, &shells, zone, cx)?;
    // A cancelled fold and the part of its host it covers are no part of the body: the
    // proof reads the mesh with the host cut round the fold and the fold left out.
    let proof = if folds.is_empty() {
        prove_fit(mesh, &made.body, fit, cx.doc, budget, cx.stop)?
    } else {
        prove_fit(
            &unfolded(mesh, &folds)?,
            &made.body,
            fit,
            cx.doc,
            budget,
            cx.stop,
        )?
    };
    if let Proof::Exceeds { at_least } = proof {
        return Err(MeshError::Defect(MeshDefect::FitExceeded { at_least }));
    }
    Ok(Faceted { made, proof })
}

pub(crate) fn charge(budget: &mut Budget, work: usize) -> Result<(), MeshError> {
    budget.charge(work as u64).map_err(MeshError::Exhausted)
}

pub(crate) fn poll(stop: &Stop) -> Result<(), MeshError> {
    stop.check().map_err(|_| MeshError::Stopped)
}

fn make<T, E: Into<MakeError>>(r: Result<T, E>) -> Result<T, MeshError> {
    r.map_err(|e| MeshError::Make(Box::new(e.into())))
}

/// A triangle's sides, side `k` from corner `k` to corner `k + 1`.
pub(crate) const fn sides(t: &[VertexId; 3]) -> [(VertexId, VertexId); 3] {
    [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]
}

pub(crate) fn point(mesh: &TriMesh, v: VertexId) -> Point3 {
    mesh.positions()
        .get(v.index())
        .copied()
        .unwrap_or(Point3::ORIGIN)
}

pub(crate) fn triangle(mesh: &TriMesh, t: u32) -> [VertexId; 3] {
    mesh.triangles()
        .get(t as usize)
        .copied()
        .unwrap_or([VertexId(0); 3])
}

pub(crate) fn corners(mesh: &TriMesh, t: u32) -> [Point3; 3] {
    triangle(mesh, t).map(|v| point(mesh, v))
}

fn at(list: &[u32], i: u32) -> u32 {
    list.get(i as usize).copied().unwrap_or(NONE)
}

/// Each triangle's neighbour across each side (side `k` as in [`sides`]); [`NONE`] where
/// there is none (never, in a closed mesh).
pub(crate) fn neighbours(mesh: &TriMesh) -> Vec<[u32; 3]> {
    let tris = mesh.triangles();
    let mut directed: Vec<(u32, u32, u32)> = Vec::with_capacity(tris.len() * 3);
    for (t, tri) in (0_u32..).zip(tris) {
        for (a, b) in sides(tri) {
            directed.push((a.0, b.0, t));
        }
    }
    directed.sort_unstable();
    tris.iter()
        .map(|tri| {
            sides(tri).map(|(a, b)| {
                directed
                    .binary_search_by(|e| (e.0, e.1).cmp(&(b.0, a.0)))
                    .ok()
                    .and_then(|i| directed.get(i))
                    .map_or(NONE, |e| e.2)
            })
        })
        .collect()
}

/// A face's plane: its frame and the frame's axes as vectors.
#[derive(Clone, Copy)]
struct Facet {
    frame: Frame,
    x: Vec3,
    y: Vec3,
}

impl Facet {
    /// The plane of a triangle: its first corner, its normal, its first side; `None` when
    /// the triangle has no normal.
    fn of(c: &[Point3; 3]) -> Option<Self> {
        let [a, b, k] = *c;
        let frame = Frame::new(a, (b - a).cross(k - a), b - a)?;
        Some(Self {
            frame,
            x: frame.x().as_vec(),
            y: frame.y().as_vec(),
        })
    }

    /// A rigorous upper bound on `p`'s distance from the plane.
    fn distance(&self, p: Point3) -> f64 {
        to_plane(p, self.frame.origin(), self.x, self.y).0.hi
    }

    /// [`Facet::distance`], and whether `p` is off the plane by more than the rounding of the axes and of its distance's
    /// own steps: `2^-48` of the sum of the sizes of the products in `w . (x cross y)`. A
    /// coordinate the normal has no part in adds nothing, so on a plane square to an axis a gap is
    /// not lost under the point's distance along it, and a point exactly on it has none.
    fn gap(&self, p: Point3) -> (f64, bool) {
        let o = self.frame.origin();
        let w = (p - o).to_array().map(f64::abs);
        let (x, y) = (
            self.x.to_array().map(f64::abs),
            self.y.to_array().map(f64::abs),
        );
        let sizes = w[0] * (x[1] * y[2] + x[2] * y[1])
            + w[1] * (x[2] * y[0] + x[0] * y[2])
            + w[2] * (x[0] * y[1] + x[1] * y[0]);
        let d = to_plane(p, o, self.x, self.y).0;
        (d.hi, d.lo > PAD_SHARE * sizes)
    }

    /// `p` in the plane's `(u, v)`.
    fn uv(&self, p: Point3) -> Point2 {
        let f = p - self.frame.origin();
        Point2::new(f.dot(self.x), f.dot(self.y))
    }

    /// Whether the triangle `c` lies within `zone` of the plane and turns counter-clockwise
    /// in its `(u, v)`.
    fn holds(&self, c: &[Point3; 3], zone: f64) -> bool {
        c.iter().all(|&p| self.distance(p) <= zone)
            && orient2d(self.uv(c[0]), self.uv(c[1]), self.uv(c[2])) == Ordering::Greater
    }
}

/// The faces: each triangle's face, each face's plane and triangles.
struct Faces {
    of: Vec<u32>,
    planes: Vec<Facet>,
    members: Vec<Vec<u32>>,
}

impl Faces {
    /// The faces by their least triangle, as they come where every seed is the least of its own.
    // perf: the proof looks for each face's nearest triangle from where the last face was, so
    // faces that follow the order of the turned seeds, by size, would each search the whole mesh.
    fn in_mesh_order(self) -> Faces {
        let Faces {
            mut of,
            planes,
            members,
        } = self;
        let mut list: Vec<(Facet, Vec<u32>)> = planes.into_iter().zip(members).collect();
        list.sort_by_key(|(_, m)| m.iter().min().copied());
        for (g, (_, m)) in (0_u32..).zip(&list) {
            for &t in m {
                if let Some(slot) = of.get_mut(t as usize) {
                    *slot = g;
                }
            }
        }
        let (planes, members) = list.into_iter().unzip();
        Faces {
            of,
            planes,
            members,
        }
    }
}

/// Grows the faces, the triangles `turned` as seeds last (see the module).
fn grow(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    turned: &[u32],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Faces, MeshError> {
    let n = mesh.triangles().len();
    let mut of = vec![NONE; n];
    let mut planes = Vec::new();
    let mut members: Vec<Vec<u32>> = Vec::new();
    let mut stack = Vec::new();
    let mut late = vec![false; if turned.is_empty() { 0 } else { n }];
    for &t in turned {
        if let Some(l) = late.get_mut(t as usize) {
            *l = true;
        }
    }
    let first = (0..n as u32).filter(|&t| !late.get(t as usize).copied().unwrap_or(false));
    for seed in first.chain(turned.iter().copied()) {
        if at(&of, seed) != NONE {
            continue;
        }
        poll(stop)?;
        let c = corners(mesh, seed);
        let flat = MeshError::Unsupported(MeshCause::FlatTriangle {
            triangle: TriangleId(seed),
        });
        let Some(plane) = Facet::of(&c).filter(|p| p.holds(&c, zone)) else {
            return Err(flat);
        };
        let g = planes.len() as u32;
        planes.push(plane);
        let mut list = Vec::new();
        join(seed, g, &mut of, &mut list);
        stack.push(seed);
        while let Some(t) = stack.pop() {
            let around = near.get(t as usize).copied().unwrap_or([NONE; 3]);
            charge(budget, 3)?;
            for u in around {
                if u == NONE || at(&of, u) != NONE {
                    continue;
                }
                if plane.holds(&corners(mesh, u), zone) {
                    join(u, g, &mut of, &mut list);
                    stack.push(u);
                }
            }
        }
        if let Some(rest) = list.get_mut(1..) {
            rest.sort_unstable();
        }
        members.push(list);
    }
    let faces = Faces {
        of,
        planes,
        members,
    };
    Ok(if turned.is_empty() {
        faces
    } else {
        faces.in_mesh_order()
    })
}

/// Cancels folds (see the module): a face of one triangle `t` whose neighbour `u` across
/// a side lies in another face, exactly in one plane with it and on the same side of their
/// shared side, so the two overlap facing opposite ways. `t` joins `u`'s face when `t`'s far
/// corner lies strictly inside `u` and `u` holds no other fold; that face then bounds `u`
/// less `t` (the shared side drops out of its loops). Or the same with `t` and `u` swapped.
///
/// # Errors
///
/// [`MeshCause::FoldedFace`] for any other pair of faces that overlap so across a side,
/// and for a pair that does so within the resolution of one plane without being exactly in
/// one (a fold is cancelled only when proved exact).
fn cancel_folds(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    zone: f64,
    faces: Faces,
) -> Result<(Faces, Vec<Fold>), MeshError> {
    let Faces {
        mut of,
        planes,
        mut members,
    } = faces;
    let mut hosts = vec![false; of.len()];
    let mut folds = Vec::new();
    for (t, around) in (0_u32..).zip(near) {
        for (k, &u) in around.iter().enumerate() {
            if u == NONE || u < t || at(&of, t) == at(&of, u) {
                continue;
            }
            let tri = triangle(mesh, t);
            let (Some(&a), Some(&b), Some(&far_t)) =
                (tri.get(k), tri.get((k + 1) % 3), tri.get((k + 2) % 3))
            else {
                continue;
            };
            let Some(&far_u) = triangle(mesh, u).iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            let [pa, pb, pt, pu] = [a, b, far_t, far_u].map(|v| point(mesh, v));
            let exact = orient3d(pa, pb, pt, pu) == Ordering::Equal;
            let ct = corners(mesh, t);
            if !exact && !Facet::of(&ct).is_some_and(|f| f.distance(pu) <= zone) {
                continue;
            }
            let flat = Flat::of(&ct);
            let side = orient2d(flat.at(pa), flat.at(pb), flat.at(pt));
            if side == Ordering::Equal || side != orient2d(flat.at(pa), flat.at(pb), flat.at(pu)) {
                continue;
            }
            let folded = MeshError::Unsupported(MeshCause::FoldedFace {
                triangle: TriangleId(t),
            });
            if !exact {
                return Err(folded);
            }
            // A fold: `t` into `u`'s face, or `u` into `t`'s.
            let lone = |x: u32| {
                members
                    .get(at(&of, x) as usize)
                    .is_some_and(|m| m.len() == 1)
            };
            let free = |x: u32| !hosts.get(x as usize).copied().unwrap_or(true);
            let (guest, host) = if lone(t) && free(u) && flat.strictly_in(&corners(mesh, u), pt) {
                (t, u)
            } else if lone(u) && free(t) && flat.strictly_in(&corners(mesh, t), pu) {
                (u, t)
            } else {
                return Err(folded);
            };
            let (from, to) = (at(&of, guest) as usize, at(&of, host));
            if let Some(m) = members.get_mut(from) {
                m.clear();
            }
            if let Some(m) = members.get_mut(to as usize) {
                m.push(guest);
                if let Some(rest) = m.get_mut(1..) {
                    rest.sort_unstable();
                }
            }
            if let Some(x) = of.get_mut(guest as usize) {
                *x = to;
            }
            if let Some(h) = hosts.get_mut(host as usize) {
                *h = true;
            }
            folds.push(Fold::new(
                mesh,
                guest,
                host,
                if guest == t { far_t } else { far_u },
            ));
        }
    }
    // The faces left empty go; the others keep their order.
    let mut renumber = vec![NONE; members.len()];
    let (mut kept_planes, mut kept_members) = (Vec::new(), Vec::new());
    for (g, (plane, list)) in planes.into_iter().zip(members).enumerate() {
        if list.is_empty() {
            continue;
        }
        if let Some(r) = renumber.get_mut(g) {
            *r = kept_members.len() as u32;
        }
        kept_planes.push(plane);
        kept_members.push(list);
    }
    for g in &mut of {
        *g = at(&renumber, *g);
    }
    Ok((
        Faces {
            of,
            planes: kept_planes,
            members: kept_members,
        },
        folds,
    ))
}

/// A fold cancelled into its host (see [`cancel_folds`]).
struct Fold {
    /// The fold's triangle.
    guest: u32,
    /// The triangle it lies in.
    host: u32,
    /// The host less the fold: two triangles turning as the host does, through the
    /// fold's far corner.
    rest: [[VertexId; 3]; 2],
}

impl Fold {
    fn new(mesh: &TriMesh, guest: u32, host: u32, far: VertexId) -> Self {
        let h = triangle(mesh, host);
        let g = triangle(mesh, guest);
        // The host as (x, y, c): its side x -> y is the one it shares with the fold.
        let i = (0..3)
            .find(|&i| h.get(i).is_some_and(|v| !g.contains(v)))
            .unwrap_or(0);
        let [x, y, c] = [(i + 1) % 3, (i + 2) % 3, i].map(|k| h.get(k).copied().unwrap_or(far));
        Self {
            guest,
            host,
            rest: [[y, c, far], [c, x, far]],
        }
    }
}

/// The mesh with each fold left out and its host cut round it.
fn unfolded(mesh: &TriMesh, folds: &[Fold]) -> Result<TriMesh, MeshError> {
    let mut triangles: Vec<[VertexId; 3]> = mesh.triangles().to_vec();
    let mut gone = vec![false; triangles.len()];
    for f in folds {
        if let Some(g) = gone.get_mut(f.guest as usize) {
            *g = true;
        }
        if let Some(h) = triangles.get_mut(f.host as usize) {
            *h = f.rest[0];
        }
        triangles.push(f.rest[1]);
    }
    gone.resize(triangles.len(), false);
    let kept = triangles
        .into_iter()
        .zip(gone)
        .filter_map(|(t, g)| (!g).then_some(t))
        .collect();
    TriMesh::checked(mesh.positions().to_vec(), kept, mesh.accuracy())
}

/// A plane's points with the coordinate along its largest normal axis dropped: an exact
/// map, so `orient2d` on it is exact on the mesh's own coordinates.
struct Flat {
    drop: usize,
}

impl Flat {
    /// The map for the plane of the triangle `c`. The axis is chosen in floating point; any
    /// axis the plane is not parallel to keeps the predicates exact.
    fn of(c: &[Point3; 3]) -> Self {
        let n = (c[1] - c[0]).cross(c[2] - c[0]);
        let (x, y, z) = (n.x.abs(), n.y.abs(), n.z.abs());
        let drop = if x >= y && x >= z {
            0
        } else if y >= z {
            1
        } else {
            2
        };
        Self { drop }
    }

    fn at(&self, p: Point3) -> Point2 {
        match self.drop {
            0 => Point2::new(p.y, p.z),
            1 => Point2::new(p.z, p.x),
            _ => Point2::new(p.x, p.y),
        }
    }

    /// Whether `p` lies strictly inside the triangle `c`, in its plane.
    fn strictly_in(&self, c: &[Point3; 3], p: Point3) -> bool {
        let [a, b, k] = c.map(|q| self.at(q));
        let q = self.at(p);
        let s = orient2d(a, b, k);
        s != Ordering::Equal
            && orient2d(a, b, q) == s
            && orient2d(b, k, q) == s
            && orient2d(k, a, q) == s
    }
}

fn join(t: u32, g: u32, of: &mut [u32], list: &mut Vec<u32>) {
    if let Some(s) = of.get_mut(t as usize) {
        *s = g;
    }
    list.push(t);
}

/// A shell: a component of the mesh through shared sides.
pub(crate) struct Shell {
    /// Whether it faces out (positive volume).
    out: bool,
    /// The shell it lies directly inside.
    parent: Option<usize>,
}

/// The shells and each triangle's.
struct Shells {
    of: Vec<u32>,
    list: Vec<Shell>,
}

/// The mesh's components through shared sides.
pub(crate) struct Components {
    /// Each triangle's component.
    of: Vec<u32>,
    /// Each component's triangles, ascending; the components by their least triangle.
    pub(crate) members: Vec<Vec<u32>>,
    /// The exact sign of each one's volume: `Greater` faces out, `Less` in.
    pub(crate) facing: Vec<Ordering>,
    /// Each one's box, `[min, max]`.
    pub(crate) boxes: Vec<[f64; 6]>,
}

/// Finds the mesh's [`Components`].
pub(crate) fn components(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Components, MeshError> {
    let n = mesh.triangles().len();
    let mut of = vec![NONE; n];
    let mut members: Vec<Vec<u32>> = Vec::new();
    let mut stack = Vec::new();
    for first in 0..n as u32 {
        if at(&of, first) != NONE {
            continue;
        }
        poll(stop)?;
        let s = members.len() as u32;
        let mut list = vec![first];
        if let Some(x) = of.get_mut(first as usize) {
            *x = s;
        }
        stack.push(first);
        while let Some(t) = stack.pop() {
            for u in near.get(t as usize).copied().unwrap_or([NONE; 3]) {
                if let Some(x) = of.get_mut(u as usize).filter(|x| **x == NONE) {
                    *x = s;
                    list.push(u);
                    stack.push(u);
                }
            }
        }
        charge(budget, list.len())?;
        list.sort_unstable();
        members.push(list);
    }
    // Facing, by the exact sign of the summed determinants (six times the volume).
    let mut facing = Vec::with_capacity(members.len());
    let mut boxes = Vec::with_capacity(members.len());
    for list in &members {
        let mut sum = TripleProducts::new();
        let mut b = [
            f64::INFINITY,
            f64::INFINITY,
            f64::INFINITY,
            -f64::INFINITY,
            -f64::INFINITY,
            -f64::INFINITY,
        ];
        for &t in list {
            let [p, q, r] = corners(mesh, t);
            sum.add(p, q, r);
            for c in [p, q, r] {
                b = [
                    b[0].min(c.x),
                    b[1].min(c.y),
                    b[2].min(c.z),
                    b[3].max(c.x),
                    b[4].max(c.y),
                    b[5].max(c.z),
                ];
            }
        }
        facing.push(sum.sign().cmp(&0));
        boxes.push(b);
    }
    Ok(Components {
        of,
        members,
        facing,
        boxes,
    })
}

/// Finds the shells, their facing and nesting (see the module).
fn shells(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Shells, MeshError> {
    let parts = components(mesh, near, budget, stop)?;
    let list = nested(mesh, &parts, zone, budget, stop)?;
    Ok(Shells { of: parts.of, list })
}

/// The shells `parts` of `mesh`, each facing out or in as it is nested.
pub(crate) fn nested(
    mesh: &TriMesh,
    parts: &Components,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Shell>, MeshError> {
    let Components {
        members,
        facing,
        boxes,
        ..
    } = parts;
    if let Some((_, list)) = facing.iter().zip(members).find(|(f, _)| f.is_eq()) {
        return Err(MeshError::Refused(MeshRefusal::NoVolume {
            triangle: TriangleId(list.first().copied().unwrap_or(0)),
        }));
    }
    let slack = Slack::of(mesh, zone).deep;
    let holders = holders(mesh, members, boxes, slack, budget, stop)?;
    let count = members.len();
    let mut list = Vec::with_capacity(count);
    for (j, held) in holders.iter().enumerate() {
        let depth = held.len();
        let parent = match depth.checked_sub(1) {
            None => None,
            Some(up) => held
                .iter()
                .copied()
                .find(|&i| holders.get(i).map(Vec::len) == Some(up)),
        };
        let out = facing.get(j).is_none_or(|f| f.is_gt());
        let first = members.get(j).and_then(|m| m.first()).copied().unwrap_or(0);
        if out != (depth % 2 == 0) || (depth > 0 && parent.is_none()) {
            return Err(MeshError::Refused(MeshRefusal::InsideOut {
                triangle: TriangleId(first),
            }));
        }
        list.push(Shell { out, parent });
    }
    Ok(list)
}

/// The shells that hold each shell. No cavity touches another shell here ([`crate::joined`] makes
/// those apart), and solids may touch: a shell lies whole on one side of another, and one vertex
/// clear of it tells which.
fn holders(
    mesh: &TriMesh,
    members: &[Vec<u32>],
    boxes: &[[f64; 6]],
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Vec<usize>>, MeshError> {
    let mut holders = Vec::with_capacity(members.len());
    for (j, (inner, bj)) in members.iter().zip(boxes).enumerate() {
        let mut held = Vec::new();
        for (i, (outer, bi)) in members.iter().zip(boxes).enumerate() {
            if i == j || !box_holds(bi, bj, slack) {
                continue;
            }
            poll(stop)?;
            let v = speaker(mesh, inner, outer, slack, budget, stop)?
                .map_err(|vertex| MeshError::Refused(MeshRefusal::ShellsMeet { vertex }))?;
            charge(budget, outer.len())?;
            match winding(mesh, outer, point(mesh, v)) {
                None => {
                    return Err(MeshError::Refused(MeshRefusal::ShellsMeet { vertex: v }));
                }
                Some(0) => {}
                Some(_) => held.push(i),
            }
        }
        holders.push(held);
    }
    Ok(holders)
}

/// Whether the box `outer` holds `inner` (`[min, max]`), which may pass it by `slack`.
pub(crate) fn box_holds(outer: &[f64; 6], inner: &[f64; 6], slack: f64) -> bool {
    let [a, b, c, d, e, f] = *outer;
    let [x, y, z, u, v, w] = *inner;
    a - slack <= x
        && b - slack <= y
        && c - slack <= z
        && u <= d + slack
        && v <= e + slack
        && w <= f + slack
}

/// The winding number about `q` of the triangles `list`, by a ray along `+x`; `None` when
/// `q` lies on one of them.
pub(crate) fn winding(mesh: &TriMesh, list: &[u32], q: Point3) -> Option<i32> {
    use scx_algo::geom::triangle::{Crossing, crossing_x};
    let mut w = 0;
    for &t in list {
        match crossing_x(q, corners(mesh, t)) {
            Crossing::Boundary => return None,
            Crossing::Hit(turn) => w += if turn == Ordering::Greater { 1 } else { -1 },
            Crossing::Miss => (),
        }
    }
    Some(w)
}

/// A face's loops by mesh vertex, the outer first.
type Loops = Vec<Vec<VertexId>>;

/// The loops of every face: each face's boundary sides chained, a loop ending where it
/// began (see the module).
fn loops(mesh: &TriMesh, near: &[[u32; 3]], faces: &Faces) -> Result<Vec<Loops>, MeshError> {
    // Each boundary side as (face, from, to, triangle, side), sorted.
    let mut rim: Vec<(u32, u32, u32, u32, usize)> = Vec::new();
    for (t, around) in (0_u32..).zip(near) {
        let g = at(&faces.of, t);
        for (k, (a, b)) in sides(&triangle(mesh, t)).into_iter().enumerate() {
            if at(&faces.of, around.get(k).copied().unwrap_or(NONE)) != g {
                rim.push((g, a.0, b.0, t, k));
            }
        }
    }
    rim.sort_unstable();
    let mut used = vec![false; rim.len()];
    let mut out: Vec<Loops> = vec![Vec::new(); faces.planes.len()];
    let mut start = 0;
    while start < rim.len() {
        if used.get(start).copied().unwrap_or(true) {
            start += 1;
            continue;
        }
        let Some(&(g, first, ..)) = rim.get(start) else {
            break;
        };
        let mut chain = Vec::new();
        let mut i = start;
        while let Some(&(_, a, b, t, k)) = rim.get(i) {
            if let Some(u) = used.get_mut(i) {
                *u = true;
            }
            chain.push(VertexId(a));
            if b == first || chain.len() > rim.len() {
                break;
            }
            let Some(c) = leaving(mesh, near, &faces.of, t, k) else {
                break;
            };
            match rim.binary_search_by(|e| (e.0, e.1, e.2).cmp(&(g, b, c))) {
                Ok(next) if !used.get(next).copied().unwrap_or(true) => i = next,
                _ => break,
            }
        }
        if let Some(face) = out.get_mut(g as usize) {
            face.push(chain);
        }
        start += 1;
    }
    for (g, face) in out.iter_mut().enumerate() {
        let (Some(plane), Some(members)) = (faces.planes.get(g), faces.members.get(g)) else {
            continue;
        };
        let seed = members.first().copied().unwrap_or(0);
        let folded = MeshError::Unsupported(MeshCause::FoldedFace {
            triangle: TriangleId(seed),
        });
        let area = |l: &Vec<VertexId>| {
            let uv: Vec<Point2> = l.iter().map(|&v| plane.uv(point(mesh, v))).collect();
            uv.iter()
                .zip(uv.iter().cycle().skip(1))
                .map(|(p, q)| p.x * q.y - p.y * q.x)
                .sum::<f64>()
        };
        let mut positive = face.iter().enumerate().filter(|(_, l)| area(l) > 0.0);
        let (Some((outer, _)), None) = (positive.next(), positive.next()) else {
            return Err(folded);
        };
        if face.iter().any(|l| l.len() < 3) {
            return Err(folded);
        }
        face.swap(0, outer);
    }
    Ok(out)
}

/// The far end of the boundary side that leaves the end of side `k` of triangle `t`, a
/// boundary side of `t`'s face: the next boundary side round that vertex, turning through
/// the face's own triangles (the pin's `faceted::face_loops`). `None` when the turn does
/// not come to one within the triangles (never, in a closed mesh).
fn leaving(mesh: &TriMesh, near: &[[u32; 3]], of: &[u32], t: u32, k: usize) -> Option<u32> {
    let g = at(of, t);
    let b = *triangle(mesh, t).get((k + 1) % 3)?;
    // The side of `t` that leaves `b`.
    let (mut t, mut k) = (t, (k + 1) % 3);
    for _ in 0..=near.len() {
        let tri = triangle(mesh, t);
        let c = *tri.get((k + 1) % 3)?;
        let u = near.get(t as usize)?.get(k).copied()?;
        if at(of, u) != g {
            return Some(c.0);
        }
        // `u` holds the side from `c` to `b`; the side after it leaves `b`.
        let next = triangle(mesh, u);
        let j = (0..3).find(|&j| next.get(j) == Some(&c) && next.get((j + 1) % 3) == Some(&b))?;
        (t, k) = (u, (j + 1) % 3);
    }
    None
}

fn measured(mm: f64, zone: f64) -> Option<Arc<Recorded>> {
    if mm <= zone {
        return None;
    }
    Accuracy::new(Length::from_mm(mm)).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })
    })
}

/// A use's gap from its edge, at most `mm` to the plane, recorded inside the resolution too ([`scx_brep::Use::bound`]): the volume is read closed over every gap a use
/// records and only there, so an unrecorded one is volume missing from the reading. A corner
/// 3e-7 off a face, on a side of 10 mm, is 9e-6 mm3 at a lever of 6 mm (PF7346).
///
/// Left out only where neither end is `off` the plane past the rounding of its distance
/// ([`Facet::gap`]), which an exact corner of a slanted plane reads; that does not grow with the
/// mesh's place or its other parts. So a gap of up to `2^-47` of the sum of the end's coordinates
/// from the plane's origin can go unrecorded on a slanted plane, and none on one square to an
/// axis. `pad`, the rounding of the lift back to the ends' own coordinates, only widens what is
/// stated.
fn certified(mm: f64, off: bool, pad: f64) -> Option<Arc<Recorded>> {
    if !off {
        return None;
    }
    let bound = Length::from_mm(mm + pad);
    Accuracy::new(bound).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Certified(Cert {
                claim: Claim::PcurveOnSurface,
                bound,
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        })
    })
}

/// The largest of `p`'s coordinates.
fn largest_of(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// Builds and finishes the body.
fn build(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    faces: &Faces,
    shells: &Shells,
    zone: f64,
    cx: &mut Cx<'_>,
) -> Result<Made<FacetedFaces>, MeshError> {
    let loops = loops(mesh, near, faces)?;
    let largest = mesh
        .positions()
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let pad = PAD_SHARE * largest;
    // Each boundary vertex's and side's largest distance to the planes they bound.
    let mut vertex_acc = vec![0.0_f64; mesh.positions().len()];
    let mut side_acc: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for (face, plane) in loops.iter().zip(&faces.planes) {
        poll(cx.stop)?;
        for l in face {
            let d: Vec<f64> = l.iter().map(|&v| plane.distance(point(mesh, v))).collect();
            for (k, &v) in l.iter().enumerate() {
                let w = l.get((k + 1) % l.len()).copied().unwrap_or(v);
                let (dv, dw) = (
                    d.get(k).copied().unwrap_or(0.0),
                    d.get((k + 1) % l.len()).copied().unwrap_or(0.0),
                );
                if let Some(a) = vertex_acc.get_mut(v.index()) {
                    *a = a.max(dv);
                }
                let e = side_acc.entry((v.0.min(w.0), v.0.max(w.0))).or_insert(0.0);
                *e = e.max(dv.max(dw) + pad);
            }
        }
    }
    for (&(a, b), &acc) in &side_acc {
        let length = (point(mesh, VertexId(b)) - point(mesh, VertexId(a))).length();
        if length.is_nan() || length <= acc.max(zone) {
            return Err(MeshError::Refused(MeshRefusal::ShortEdge {
                a: VertexId(a),
                b: VertexId(b),
            }));
        }
    }
    let mut draft = Draft::new();
    // Regions, then two shells per mesh shell: in front of its faces and behind them.
    let mut regions = Vec::with_capacity(shells.list.len());
    for s in &shells.list {
        regions.push(make(draft.add_region(s.out))?);
    }
    let mut sides_of: Vec<[ShellId; 2]> = Vec::with_capacity(shells.list.len());
    for s in &shells.list {
        let own = regions
            .get(sides_of.len())
            .copied()
            .unwrap_or(RegionId::OUTSIDE);
        let parent = s
            .parent
            .and_then(|p| regions.get(p).copied())
            .unwrap_or(RegionId::OUTSIDE);
        let (front, back) = if s.out { (parent, own) } else { (own, parent) };
        let front = make(draft.add_shell(ShellRecord::new(front)))?;
        let back = make(draft.add_shell(ShellRecord::new(back)))?;
        sides_of.push([front, back]);
    }
    let mut vertices: Vec<Option<BodyVertex>> = vec![None; mesh.positions().len()];
    let mut edges: BTreeMap<(u32, u32), EdgeId> = BTreeMap::new();
    let mut sources = Vec::with_capacity(loops.len());
    for (g, face) in loops.iter().enumerate() {
        poll(cx.stop)?;
        let (Some(plane), Some(members)) = (faces.planes.get(g), faces.members.get(g)) else {
            continue;
        };
        let seed = members.first().copied().unwrap_or(0);
        let shell = at(&shells.of, seed) as usize;
        let Some(sides) = sides_of.get(shell).copied() else {
            continue;
        };
        let mut records = Vec::with_capacity(face.len());
        for l in face {
            let mut uses = Vec::with_capacity(l.len());
            for (k, &a) in l.iter().enumerate() {
                let b = l.get((k + 1) % l.len()).copied().unwrap_or(a);
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                let mut vertex = |v: VertexId| -> Result<BodyVertex, MeshError> {
                    if let Some(Some(id)) = vertices.get(v.index()) {
                        return Ok(*id);
                    }
                    let mut rec = VertexRecord::new(point(mesh, v));
                    rec.accuracy =
                        measured(vertex_acc.get(v.index()).copied().unwrap_or(0.0), zone);
                    let id = make(draft.add_vertex(rec))?;
                    if let Some(slot) = vertices.get_mut(v.index()) {
                        *slot = Some(id);
                    }
                    Ok(id)
                };
                let (vl, vh) = (vertex(lo)?, vertex(hi)?);
                let (pl, ph) = (point(mesh, lo), point(mesh, hi));
                let interval =
                    make(Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval)))?;
                let edge = if let Some(&e) = edges.get(&(lo.0, hi.0)) {
                    e
                } else {
                    let line = make(Line::new(pl, ph - pl))?;
                    let mut geom = EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(line),
                            interval,
                        },
                        [vl, vh],
                    );
                    geom.accuracy =
                        measured(side_acc.get(&(lo.0, hi.0)).copied().unwrap_or(0.0), zone);
                    let e = make(draft.add_edge(geom))?;
                    edges.insert((lo.0, hi.0), e);
                    e
                };
                let (ul, uh) = (plane.uv(pl), plane.uv(ph));
                let line = make(Line2::new(ul, uh - ul))?;
                let mut u = EdgeUse::new(
                    edge,
                    if a == lo {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval,
                    },
                );
                let o = plane.frame.origin();
                let ((dl, off_l), (dh, off_h)) = (plane.gap(pl), plane.gap(ph));
                u.bound = certified(
                    dl.max(dh),
                    off_l || off_h,
                    PAD_SHARE * [o, pl, ph].into_iter().map(largest_of).fold(0.0, f64::max),
                );
                uses.push(u);
            }
            records.push(LoopRecord::new(uses));
        }
        let surface = Surface::Plane(Plane::new(plane.frame));
        let id = make(draft.add_face(FaceRecord::new(surface, sides, records)))?;
        sources.push(FaceSource {
            face: id,
            triangles: members.iter().map(|&t| TriangleId(t)).collect(),
        });
    }
    let (body, _) = draft
        .finish(cx.doc)
        .map_err(|u| MeshError::Make(Box::new(MakeError::Defect(Defect::Finish(u.cause)))))?;
    Ok(Made {
        body,
        faces: FacetedFaces { faces: sources },
    })
}
