// Written for solidcorex. Apache-2.0.
//! The two-sided distance proof (research 78 R13, task ME11): how far a mesh lies from a
//! body, and from another mesh, as certified bounds.
//!
//! - **Vertex to body** ([`vertex_distances`]): each mesh vertex's distance to the body,
//!   in closed form per kind: to a plane, a cylinder, a cone, a sphere or a torus where the
//!   foot lies inside the face,
//!   else to the face's boundary edges, lines and circular arcs. Each is a [`Distance`], a
//!   certified lower and upper bound.
//! - **Face to mesh** ([`face_to_mesh`]): the one-sided Hausdorff distance from the body's
//!   faces to the mesh, the supremum over each face of the distance to the nearest
//!   triangle. It has no closed form; a certified branch and bound finds it (below).
//! - **Mesh to body** ([`mesh_to_body`]): the one-sided Hausdorff distance from the mesh
//!   to the body, the supremum over every point of each triangle, not only its corners (a
//!   chord across a concave part can lie farther from the body than any corner, and than
//!   any face point from the mesh), by the same branch and bound with the bounds below.
//! - **Mesh to mesh** ([`mesh_to_mesh`] one way, [`mesh_hausdorff`] both): the same branch
//!   and bound over one mesh's triangles against the other's, for reduction's
//!   `Report::Deviation` (ME7, ruling J: a certified upper bound only).
//! - **The fit** ([`prove_fit`]): both sides against a stated [`Fit`], a request at least
//!   the document's resolution.
//!
//! **The branch and bound.** A piece is part of a face (a uv cell) or of a source triangle.
//! Each piece is a convex planar polygon `Q` and an offset `sigma`: every point of the
//! piece lies within `sigma` of `Q`. A plane cell is the parallelogram of its corners
//! (`sigma = 0`), or, where the face's boundary crosses it, the hull of the part of the
//! face inside it (its corners not outside the face, the rims' crossings, and each rim's
//! run, an arc's held by its tangents), so that a cell on a curved rim is not bounded by
//! the corners past the face; a cylinder cell, inside one quarter turn, is the rectangle of its four
//! corners, and the arc between two corners `c` apart rises at most `c² / 4r` off its
//! chord; a triangle is itself. A piece's upper bound is the least of three:
//!
//! - **The Lipschitz bound** `d(probe) + R + sigma`: the distance to the mesh moves by at
//!   most the distance moved, and every point of the piece lies within `R + sigma` of the
//!   probe (its centre point).
//! - **The clip bound.** The distance to one triangle is convex, so its maximum over a
//!   convex polygon is at a vertex. `Q` is cut by the side planes of the prisms over the
//!   triangles the box tree returns near it, nearest first, and each part is bounded by its
//!   vertices' distances to its best single triangle (the one whose prism took it is
//!   nearest on its plane, but a sliver along a prism's side may be far from it). The parts
//!   cover `Q`, so the largest part bound holds for `Q`. A piece lying over one triangle (a face on the mesh) is then bounded by
//!   the rounding alone, not by its size.
//! - **The shadow bound.** The triangles near `Q` whose corners all lie within a
//!   height `H` of `Q`'s plane are cast onto it; where their shadows cover a point of `Q`,
//!   a triangle point lies straight above or below it, no farther than their highest
//!   corner (a triangle's height is linear over it). Coverage is the winding number of
//!   the cast triangles' boundary chain (their sides less those a neighbour runs the other
//!   way, by vertex number), the signed count of shadows holding a point, taken with exact
//!   orientation and a simulated perturbation on a side (Edelsbrunner and Mucke); the
//!   spill below, with the chain as the rims and nonzero winding as inside, bounds how far
//!   a point of `Q` lies from a covered one, so the bound is `Q`'s own height off the plane
//!   plus the spill plus the highest corner. A face lying over a whole grid of triangles
//!   (a faceted body's face, a fine mesh's flat side) is then one piece bounded by the
//!   rounding, where the clip needs pieces small enough to lie over [`CLIP_TRIANGLES`]
//!   triangles; a hole or a fold back (a winding of zero) leaves a chain edge deep in `Q`
//!   and the test fails. `H` is the aim's `d` under `Below(d)` (a triangle farther cannot
//!   bring a point under it), else the Lipschitz bound. The clip is skipped when the shadow
//!   bound retires the piece, and the shadow is abandoned as soon as a cast triangle's
//!   height alone would keep it from retiring the piece.
//!
//! **The mesh side's bounds.** A triangle piece against the body has the Lipschitz bound
//! (the distance to the body's nearest face from the probe) and a cover bound per face near
//! it, the least taken (the probe's nearest face first, then only the faces whose boxes lie
//! within the best so far of the piece's box, until one retires the piece): the largest corner distance to one of the face's line rims (the
//! distance to a segment is convex), or the surface's own. Every point `x` of the piece has
//! a foot on the surface, the plane's below it or the cylinder's straight out from the
//! axis, at most `h` from `x` (the plane's: the largest corner height; the cylinder's: the
//! larger of the farthest corner's distance from the axis less the radius and the radius
//! less the axis's distance from the polygon, refused when the polygon reaches the axis).
//! The feet lie in a convex shadow in the face's flat coordinates (the plane's own; the
//! cylinder's unrolled by arc length, a box of the corners' angles and heights), and the
//! spill bounds how far the shadow strays from the face: every rim (lines, and circles on a
//! plane; on a cylinder its axial lines and its circles round the axis, lifted a turn
//! either way) lies at most `e` inside the shadow, and the shadow's centroid, at depth
//! `r > e`, is inside the face. The shadow's points deeper than `e` are then one convex set
//! no rim crosses, so inside the face, and shrinking the shadow toward the centroid by the
//! share `e / r` reaches them: the spill is `e R / r`, `R` the farthest corner from the
//! centroid, and the bound `h + e R / r`. Without the deep centroid the bound is false (a
//! face with a hole a little smaller than the shadow has every rim shallow), and `e` alone
//! is false too (a rim cutting off a sharp corner is shallow, the corner long). A face of
//! another kind, or a rim the closed forms do not take, has no surface bound. A triangle flat on a face and inside it is bounded by
//! the rounding; a facet's chord across a cylinder, by its sagitta.
//!
//! **Cones, spheres and tori** (research 78 `ME6q`, the `revolved` module) are surfaces of
//! revolution: the distance is `closest`, a cell's offset from its corner polygon is the sum of
//! two sagittas, and the mesh side's bound is the distance to the meridian curve over the hull
//! of the polygon's meridian image, with the feet's `(u, v)` box proved inside the face by
//! `side_of_cell` (no spill: a box that may meet a rim or the seam is split instead). A pole
//! or apex (a collapsed edge) is a point rim.
//!
//! **Seams.** An edge a face uses twice is a seam inside it, not a boundary, and is left out
//! of its rims.
//!
//! **Rim trees.** A face with more than [`RIM_TREE`] rims (a faceted cap fanned from
//! thousands of corners, a plate's many holes) keeps a box tree over them: a point's
//! distance to the face measures only the rims nearest it (none when its foot lies inside
//! the face), and a cover bound only the rims within reach of the piece.
//!
//! The lower bound is the probe's own distance, when the probe is a point of the face
//! (inside its region) or of the source triangle. Pieces sit in a heap by upper bound; the
//! top one is split (a cell across its longer side, or across `u` on a cylinder when the
//! arc's rise is most of its gap; a triangle at its longest edge's midpoint) until the [`Aim`] is met. Every bound is rigorous: point-to-triangle distances
//! in interval arithmetic, plus a pad for the rounding of the polygon cuts and the kinds'
//! own evaluation (below).
//!
//! **Ending.** One unit of [`Budget`] per piece evaluated, and the stop flag polled per
//! piece. When the budget runs out, or [`MAX_PIECES`] pieces have been evaluated, or the
//! top piece cannot be split in floating point, the result is [`Proof::Unproven`]: no
//! deviation is stated (R13, ruling J).
//!
//! **The pad.** The kinds' closed forms and the clip polygon's cut points are evaluated in
//! floating point. Every bound is widened by `2^-44` (256 units of the last place) of the
//! largest coordinate of the body's box and the mesh, which holds those few roundings with
//! a wide margin. The face's recorded accuracy is added too.
//!
//! **Cost.** Vertex to body: a box-tree query over the body's faces per vertex, warm-started
//! from the previous vertex's distance, and a closed form per face it returns. Mesh to body:
//! per piece, two box-tree queries over the body's faces and a cover bound per face near.
//! Face to mesh and mesh to mesh: per piece, two or three box-tree queries over the mesh's
//! triangles, the near triangles' heights for the shadow bound (and, when it retires the
//! piece, a sort of their sides), and at most [`CLIP_TRIANGLES`] triangles clipped against
//! when it does not; the piece count is what the budget meters. A nearest-face or
//! nearest-triangle query starts at a sixteenth of its hint (a root's hint comes from the
//! previous piece, which need not be a neighbour) and widens fourfold.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{Brep, Document, EdgeShape, Face, UvSide};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::{acos, atan2, cos, hypot, sin};
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use crate::closed::{Reach, to_arc, to_cylinder, to_plane, to_segment, to_triangle};
use crate::error::{MeshCause, MeshError, MeshRefusal};
use crate::mesh::TriMesh;
use crate::revolved::{Dir, Rev};

/// The most pieces one branch and bound evaluates: a fixed limit (01 §5.2) under the
/// budget, which ends the search as [`Short::PieceLimit`].
pub const MAX_PIECES: u64 = 1 << 20;

/// The most triangles a piece is clipped against: the nearest to its probe. Dropping a
/// triangle only loosens the bound (the distance to fewer triangles is no less), so a
/// piece near more, such as one at a fan's hub, is clipped against these and split
/// smaller where that is not tight enough.
pub const CLIP_TRIANGLES: usize = 48;

/// How many of the nearest triangles a part's bound is taken over.
const BEST_OF: usize = 8;

/// The most parts a clip keeps before it gives up on the piece.
const MAX_PARTS: usize = 64;

/// The pad's share of the largest coordinate, `2^-44`.
const PAD_SHARE: f64 = 1.0 / 17_592_186_044_416.0;

/// What a branch and bound must reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Aim {
    /// Prove the distance at most this, or that it exceeds it; stop at whichever comes
    /// first.
    Below(Length),
    /// Enclose the distance with an upper bound at most this above the lower.
    Within(Length),
}

/// A certified enclosure of a distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Distance {
    /// The distance is at least this.
    pub lower: Length,
    /// The distance is at most this.
    pub upper: Length,
}

/// What a distance proof reached.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Proof {
    /// The aim was met: the distance is at most `deviation` and at least `lower`.
    Proven {
        /// The certified upper bound.
        deviation: Length,
        /// The best lower bound found.
        lower: Length,
    },
    /// The distance exceeds the [`Aim::Below`] bound: it is at least `at_least`.
    Exceeds {
        /// A certified lower bound above the aim.
        at_least: Length,
    },
    /// The search ended before the aim was met; no deviation is stated.
    Unproven {
        /// Why it ended.
        why: Short,
    },
}

/// Why a distance proof ended unproven.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Short {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// [`MAX_PIECES`] pieces were evaluated.
    PieceLimit,
    /// The piece that keeps the aim open cannot be split finer in floating point.
    Precision,
    /// No distance proof was attempted: the form is accepted by its own certificates and the
    /// agreement of its volume with the mesh's ([`crate::crossed`]), as its body has edges
    /// the proof has no closed form for (the curves where bores meet).
    Certified,
    /// The body was made from parts of the mesh by Booleans ([`crate::Form::Joined`], and
    /// [`crate::faceted`] where a cavity touches another shell). Each part is proven against its
    /// own triangles. That bounds nothing of the whole: the mesh runs on where the parts have
    /// something in common and the body does not, and where two surfaces cross at a small angle
    /// their crossing moves by more than either surface does.
    Joined,
}

/// A stated fit: how far a body may lie from a mesh, both ways. A request, at least the
/// document's resolution (R13).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fit {
    /// The largest distance allowed.
    pub deviation: Length,
}

/// Each vertex's distance to `body`, by [`crate::VertexId::index`]: in closed form per face
/// kind (see the module). Polls `stop` every 1024 vertices; the work is one box-tree query
/// and a closed form per face near each vertex, so it takes no budget.
///
/// # Errors
///
/// [`MeshError::Unsupported`] for a face that is not a plane or a cylinder
/// ([`MeshCause::FaceKind`]), an edge that is not a line or a circle
/// ([`MeshCause::EdgeKind`]) or a face with no bounded uv box ([`MeshCause::Unbounded`]);
/// [`MeshRefusal::Empty`] for a body with no faces; [`MeshError::Stopped`].
pub fn vertex_distances(
    mesh: &TriMesh,
    body: &Brep,
    stop: &Stop,
) -> Result<Vec<Distance>, MeshError> {
    let faces = Faces::new(body)?;
    let pad = pad(body, mesh.positions());
    let mut out = Vec::with_capacity(mesh.positions().len());
    let mut last: Option<(Point3, f64)> = None;
    for (i, &p) in mesh.positions().iter().enumerate() {
        if i % 1024 == 0 {
            stop.check().map_err(|_| MeshError::Stopped)?;
        }
        let hint = match last {
            Some((q, d)) => d + p.distance(q),
            None => faces.reach_from(p),
        };
        let r = faces.nearest(p, hint, pad);
        last = Some((p, r.hi));
        out.push(Distance {
            lower: Length::from_mm(r.lo.min(r.hi)),
            upper: Length::from_mm(r.hi),
        });
    }
    Ok(out)
}

/// The one-sided Hausdorff distance from `body`'s faces to `mesh`: the supremum over every
/// face of the distance to the nearest triangle, by the branch and bound of the module.
///
/// # Errors
///
/// As [`vertex_distances`] for the body; [`MeshRefusal::Empty`] for a mesh with no
/// triangles; [`MeshError::Stopped`]. A spent budget or the piece limit is
/// [`Proof::Unproven`], not an error.
pub fn face_to_mesh(
    body: &Brep,
    mesh: &TriMesh,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, MeshError> {
    let faces = Faces::new(body)?;
    let target = Target::new(mesh)?;
    let pad = pad(body, mesh.positions());
    let mut search = Search::new(To::Mesh(Box::new(target)), Some(&faces), pad, aim);
    let mut last = None;
    for (index, f) in faces.list.iter().enumerate() {
        for uv in f.first_cells() {
            let shape = Shape::Cell { face: index, uv };
            if let Some(short) = search.root(shape, &mut last, budget, stop)? {
                return Ok(Proof::Unproven { why: short });
            }
        }
    }
    search.run(budget, stop)
}

/// The one-sided Hausdorff distance from `mesh` to `body`'s faces: the supremum over every
/// triangle's points, not only its corners, of the distance to the nearest face, by the
/// branch and bound of the module (the mesh side's bounds).
///
/// # Errors
///
/// As [`vertex_distances`] for the body; [`MeshRefusal::Empty`] for a mesh with no
/// triangles; [`MeshError::Stopped`]. A spent budget or the piece limit is
/// [`Proof::Unproven`].
pub fn mesh_to_body(
    mesh: &TriMesh,
    body: &Brep,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, MeshError> {
    if mesh.triangles().is_empty() {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    let faces = Faces::new(body)?;
    let pad = pad(body, mesh.positions());
    let mut search = Search::new(To::Body(&faces), None, pad, aim);
    let mut last = None;
    for t in mesh.triangles() {
        let shape = Shape::Triangle(corners(mesh.positions(), t));
        if let Some(short) = search.root(shape, &mut last, budget, stop)? {
            return Ok(Proof::Unproven { why: short });
        }
    }
    search.run(budget, stop)
}

/// The one-sided Hausdorff distance from `from` to `to`: the supremum over `from`'s
/// triangles of the distance to `to`'s nearest, by the branch and bound of the module.
///
/// # Errors
///
/// [`MeshRefusal::Empty`] for a `to` with no triangles; [`MeshError::Stopped`]. A spent
/// budget or the piece limit is [`Proof::Unproven`].
pub fn mesh_to_mesh(
    from: &TriMesh,
    to: &TriMesh,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, MeshError> {
    let target = Target::new(to)?;
    let scale = largest(from.positions()).max(largest(to.positions()));
    let mut search = Search::new(To::Mesh(Box::new(target)), None, scale * PAD_SHARE, aim);
    let mut last = None;
    for t in from.triangles() {
        let shape = Shape::Triangle(corners(from.positions(), t));
        if let Some(short) = search.root(shape, &mut last, budget, stop)? {
            return Ok(Proof::Unproven { why: short });
        }
    }
    search.run(budget, stop)
}

/// The Hausdorff distance between `a` and `b`, both ways: [`mesh_to_mesh`] from `a` to `b`
/// and from `b` to `a` on one budget, the larger bounds kept. Proven when both are;
/// exceeding when either is.
///
/// # Errors
///
/// As [`mesh_to_mesh`].
pub fn mesh_hausdorff(
    a: &TriMesh,
    b: &TriMesh,
    aim: Aim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, MeshError> {
    let one = mesh_to_mesh(a, b, aim, budget, stop)?;
    if !matches!(one, Proof::Proven { .. }) {
        return Ok(one);
    }
    let two = mesh_to_mesh(b, a, aim, budget, stop)?;
    Ok(both(one, two))
}

/// Whether `body` fits `mesh` within `fit`, both ways (R13): every point of every triangle
/// within the deviation of the body ([`mesh_to_body`]) and every face within it of the mesh
/// ([`face_to_mesh`]), both with [`Aim::Below`] on one budget. [`Proof::Proven`] states the
/// larger of the two sides' bounds.
///
/// # Errors
///
/// [`MeshRefusal::DeviationBelowResolution`] for a deviation below `doc`'s resolution or
/// not finite; otherwise as [`mesh_to_body`] and [`face_to_mesh`].
pub fn prove_fit(
    mesh: &TriMesh,
    body: &Brep,
    fit: Fit,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, MeshError> {
    let d = fit.deviation.mm();
    if !(d.is_finite() && d >= doc.resolution().zone().mm()) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    let triangles = mesh_to_body(mesh, body, Aim::Below(fit.deviation), budget, stop)?;
    if !matches!(triangles, Proof::Proven { .. }) {
        return Ok(triangles);
    }
    let faces = face_to_mesh(body, mesh, Aim::Below(fit.deviation), budget, stop)?;
    Ok(both(triangles, faces))
}

/// Two one-sided proofs as one: exceeding when either exceeds, unproven when either is,
/// else proven with the larger bounds.
fn both(a: Proof, b: Proof) -> Proof {
    match (a, b) {
        (Proof::Exceeds { at_least: x }, Proof::Exceeds { at_least: y }) => {
            Proof::Exceeds { at_least: x.max(y) }
        }
        (e @ Proof::Exceeds { .. }, _) | (_, e @ Proof::Exceeds { .. }) => e,
        (u @ Proof::Unproven { .. }, _) | (_, u @ Proof::Unproven { .. }) => u,
        (
            Proof::Proven {
                deviation: d1,
                lower: l1,
            },
            Proof::Proven {
                deviation: d2,
                lower: l2,
            },
        ) => Proof::Proven {
            deviation: d1.max(d2),
            lower: l1.max(l2),
        },
    }
}

/// The largest coordinate magnitude of `points`.
fn largest(points: &[Point3]) -> f64 {
    points
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max)
}

/// The pad for `body` and `points` (see the module).
fn pad(body: &Brep, points: &[Point3]) -> f64 {
    let b = body
        .bounding_box()
        .map_or(0.0, |b| largest(&[b.min(), b.max()]));
    b.max(largest(points)) * PAD_SHARE
}

fn corners(positions: &[Point3], t: &[crate::VertexId; 3]) -> [Point3; 3] {
    t.map(|v| positions.get(v.index()).copied().unwrap_or_default())
}

// ---- The body's faces --------------------------------------------------------------------

/// A piece of a face's boundary the closed forms take.
enum Rim {
    /// A collapsed edge's vertex: a pole, an apex.
    Point(Point3),
    Segment(Point3, Point3),
    Arc(Circle, f64, f64),
}

impl Rim {
    fn reach(&self, p: Point3, pad: f64) -> Reach {
        match self {
            Self::Point(a) => {
                let d = p.distance(*a);
                Reach { lo: d, hi: d }.padded(pad)
            }
            Self::Segment(a, b) => to_segment(p, *a, *b).padded(pad),
            Self::Arc(c, t0, t1) => to_arc(p, c, *t0, *t1, pad),
        }
    }

    /// A box holding the rim: a segment's ends', an arc's whole circle's.
    fn bounds(&self) -> Option<Extent3d> {
        match self {
            Self::Point(a) => Extent3d::from_point(*a),
            Self::Segment(a, b) => Extent3d::hull([*a, *b]),
            Self::Arc(c, _, _) => {
                Extent3d::from_point(c.frame().origin()).and_then(|b| b.expanded(c.radius().mm()))
            }
        }
        .and_then(|b| b.expanded(1e-14 * (largest(&[b.min(), b.max()]) + b.max_length())))
    }
}

/// Faces with more rims than this index them in a box tree.
const RIM_TREE: usize = 16;

/// A face, checked to be a kind the closed forms take.
struct FaceGeom<'b> {
    face: Face<'b>,
    uv: Extent2d,
    rims: Vec<Rim>,
    /// A box tree over the rims' boxes ([`Rim::bounds`]), for a face with more than
    /// [`RIM_TREE`] rims: a query near a part of the face then measures only the rims near
    /// it, not all (a cap fanned from 4096 corners has 4096).
    rim_tree: Option<BoxTree<Extent3d>>,
    acc: f64,
}

impl FaceGeom<'_> {
    /// The face's distance from `p` (see the module).
    fn reach(&self, p: Point3, pad: f64) -> Reach {
        let (surface, foot, on_axis) = match self.face.surface() {
            Surface::Plane(s) => {
                let f = s.frame();
                let (r, uv) = to_plane(p, f.origin(), *f.x(), *f.y());
                (r, Point2::new(uv[0], uv[1]), false)
            }
            Surface::Cylinder(c) => {
                let f = c.frame();
                let (r, rho) = to_cylinder(p, f.origin(), *f.z(), c.radius().mm());
                (r, c.invert(p, Some(&self.uv)).foot().at, rho.lo <= pad)
            }
            Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
                let Some(rev) = Rev::of(self.face.surface()) else {
                    return Reach::NONE;
                };
                let (d, ambiguous, foot) = rev.nearest(p, pad, &self.uv);
                (Reach::new(d, d), foot, ambiguous)
            }
            // Refused when the face was taken.
            _ => return Reach::NONE,
        };
        let r = match (on_axis, self.face.contains_uv(foot)) {
            // The foot is a point of the face: the surface's distance is the face's, and
            // no rim (a part of the face) is nearer. Near the boundary (on a seam, which is a
            // boundary in uv but not in space) it is a point of the face's closure, or within
            // a few roundings of one, which the pad holds.
            (false, Some(UvSide::Inside | UvSide::Near)) => surface,
            // The surface's only interior minimum is the foot (a plane has no other
            // critical point; a cylinder's other is a saddle), so the face's nearest point
            // is on its boundary.
            (false, Some(UvSide::Outside)) => self.nearest_rim(p, surface.hi, pad),
            _ => {
                let rims = self.nearest_rim(p, surface.hi, pad);
                Reach {
                    lo: surface.lo.min(rims.lo),
                    hi: rims.hi,
                }
            }
        };
        r.padded(pad + self.acc)
    }

    /// The rims within `tol` of the box `b` (every rim when the face has no rim tree): a
    /// rim farther from `b` is not among them.
    fn rims_near(&self, b: &Extent3d, tol: f64) -> Vec<&Rim> {
        match &self.rim_tree {
            Some(tree) if tol.is_finite() => tree
                .overlapping(b, tol)
                .into_iter()
                .filter_map(|i| self.rims.get(i))
                .collect(),
            _ => self.rims.iter().collect(),
        }
    }

    /// The distance from `p` to the nearest rim, `from` a start for the search radius: the
    /// rims within a radius are measured, and the radius doubled until the nearest found
    /// lies within it (every rim within it was measured, so it is the nearest).
    fn nearest_rim(&self, p: Point3, from: f64, pad: f64) -> Reach {
        let Some(q) = Extent3d::from_point(p) else {
            return Reach::NONE;
        };
        if self.rim_tree.is_none() {
            return self
                .rims
                .iter()
                .fold(Reach::NONE, |r, e| r.min(e.reach(p, pad)));
        }
        let mut tol = round_up(from.max(pad) * 2.0);
        loop {
            let best = self
                .rims_near(&q, tol)
                .into_iter()
                .fold(Reach::NONE, |r, e| r.min(e.reach(p, pad)));
            if best.hi <= tol || !tol.is_finite() {
                return best;
            }
            tol = if best.hi.is_finite() {
                best.hi
            } else {
                tol * 2.0
            };
        }
    }

    /// The uv polygon holding the part of a plane face in `cell`, for a cell the face's
    /// boundary crosses: the hull of the cell's corners not surely outside, the points
    /// where the rims cross the cell's sides, and each rim's run inside the cell (an arc's
    /// run of under a quarter turn held by its ends and its tangents' meeting point). The
    /// part's boundary is made of cell sides between those corners and crossings and of the
    /// runs, so the hull holds it. Empty when nothing of the face is in the cell; `None` for
    /// a rim the hull cannot take (an arc not in the face's plane), when the whole cell is
    /// kept.
    fn trimmed(&self, cell: Extent2d) -> Option<Vec<Point2>> {
        let Surface::Plane(s) = self.face.surface() else {
            return None;
        };
        let f = s.frame();
        let (o, x, y) = (f.origin(), *f.x(), *f.y());
        let to_uv = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
        let (x0, x1, y0, y1) = (cell.x_min(), cell.x_max(), cell.y_min(), cell.y_max());
        let eps = 1e-12 * (x1 - x0 + y1 - y0);
        let held =
            |q: Point2| q.x >= x0 - eps && q.x <= x1 + eps && q.y >= y0 - eps && q.y <= y1 + eps;
        let mut points: Vec<Point2> = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
            .into_iter()
            .map(|(u, v)| Point2::new(u, v))
            .filter(|&q| self.face.contains_uv(q) != Some(UvSide::Outside))
            .collect();
        for rim in &self.rims {
            match rim {
                // A pole's point is no run of the boundary: the plane has none.
                Rim::Point(_) => {}
                Rim::Segment(a, b) => {
                    points.extend(clip_segment(to_uv(*a), to_uv(*b), [x0, x1, y0, y1]));
                }
                Rim::Arc(c, t0, t1) => {
                    let cf = c.frame();
                    if cf.z().dot(*f.z()).abs() < 1.0 - 1e-9 {
                        return None;
                    }
                    let r = c.radius().mm();
                    let centre = to_uv(cf.origin());
                    let sign = c.sense().sign();
                    let ex = Point2::new(cf.x().dot(x), cf.x().dot(y));
                    let ey = Point2::new(cf.y().dot(x) * sign, cf.y().dot(y) * sign);
                    let at = |t: f64, k: f64| {
                        let (ct, st) = (cos(t), sin(t));
                        Point2::new(
                            centre.x + k * (ct * ex.x + st * ey.x),
                            centre.y + k * (ct * ex.y + st * ey.y),
                        )
                    };
                    let turn = core::f64::consts::TAU;
                    let mut breaks = vec![*t0, *t1];
                    let quarter = core::f64::consts::FRAC_PI_2;
                    let mut q = *t0 + quarter;
                    while q < *t1 {
                        breaks.push(q);
                        q += quarter;
                    }
                    // Where the circle crosses each side's line: a cos t + b sin t = w.
                    for (a, b, w) in [
                        (r * ex.x, r * ey.x, x0 - centre.x),
                        (r * ex.x, r * ey.x, x1 - centre.x),
                        (r * ex.y, r * ey.y, y0 - centre.y),
                        (r * ex.y, r * ey.y, y1 - centre.y),
                    ] {
                        let m = hypot(a, b);
                        if m > 0.0 && w.abs() <= m {
                            let (phi, delta) = (atan2(b, a), acos(w / m));
                            for t in [phi - delta, phi + delta] {
                                let t = *t0 + (t - *t0).rem_euclid(turn);
                                if t < *t1 {
                                    breaks.push(t);
                                }
                            }
                        }
                    }
                    breaks.sort_by(f64::total_cmp);
                    for w in breaks.windows(2) {
                        let &[ta, tb] = w else { continue };
                        let mid = 0.5 * (ta + tb);
                        if tb > ta && held(at(mid, r)) {
                            let h = 0.5 * (tb - ta);
                            points.push(at(ta, r));
                            points.push(at(tb, r));
                            points.push(at(mid, r / cos(h) * (1.0 + 1e-12)));
                        }
                    }
                }
            }
        }
        Some(hull(points))
    }

    /// An upper bound of the distance from every point of the convex `polygon` to the face
    /// (the mesh side, see the module): the least of the surface's bound and each line
    /// rim's (the distance to a segment is convex, so its largest is at a corner); infinite
    /// when neither applies.
    /// A rim's bound is at least its distance from the polygon's box, so only the rims
    /// within the better of the surface's bound and `cap` (a bound the caller has) are
    /// tried.
    fn cover(&self, polygon: &[Point3], cap: f64, pad: f64) -> f64 {
        let surface = match self.face.surface() {
            Surface::Plane(s) => self.cover_plane(s, polygon),
            Surface::Cylinder(c) => self.cover_cylinder(c, polygon),
            Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
                Rev::of(self.face.surface()).and_then(|rev| rev.covered(self.face, polygon))
            }
            _ => None,
        }
        .unwrap_or(f64::INFINITY);
        let reach = round_up(surface.min(cap) * (1.0 + 1e-9) + pad);
        let rims = match Extent3d::hull(polygon.iter().copied()) {
            Some(b) => self.rims_near(&b, reach),
            None => self.rims.iter().collect(),
        };
        let rims = rims
            .into_iter()
            .filter_map(|r| match r {
                Rim::Segment(a, b) => Some(
                    polygon
                        .iter()
                        .map(|&v| to_segment(v, *a, *b).hi)
                        .fold(0.0, f64::max),
                ),
                Rim::Point(_) | Rim::Arc(..) => None,
            })
            .fold(f64::INFINITY, f64::min);
        round_up(surface.min(rims) + pad + self.acc)
    }

    /// The plane's bound: the largest corner height off the plane (the height's size is
    /// convex), plus how far the polygon's shadow on the plane can stray from the face
    /// ([`spill`]). A point at height `h` over a shadow point within `e` of the face is
    /// within `h + e` of it.
    fn cover_plane(&self, s: &scx_surface::Plane, polygon: &[Point3]) -> Option<f64> {
        let f = s.frame();
        let (o, x, y, n) = (f.origin(), *f.x(), *f.y(), *f.z());
        let to_uv = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
        let height = polygon
            .iter()
            .map(|&v| (v - o).dot(n).abs())
            .fold(0.0, f64::max);
        let shadow: Vec<Point2> = polygon.iter().map(|&v| to_uv(v)).collect();
        // A rim lies on the plane, so one that meets the shadow lies within `height` of
        // the polygon; the others miss it and do not count.
        let near = match Extent3d::hull(polygon.iter().copied()) {
            Some(b) => self.rims_near(&b, round_up(height * (1.0 + 1e-9) + 1e-14 * b.max_length())),
            None => self.rims.iter().collect(),
        };
        let mut rims = Vec::with_capacity(near.len());
        for rim in near {
            rims.push(match rim {
                Rim::Point(_) => return None,
                Rim::Segment(a, b) => UvRim::Segment(to_uv(*a), to_uv(*b)),
                Rim::Arc(c, _, _) => {
                    let cf = c.frame();
                    if cf.z().dot(n).abs() < 1.0 - 1e-9 {
                        return None;
                    }
                    UvRim::Circle(to_uv(cf.origin()), c.radius().mm())
                }
            });
        }
        let e = spill(&shadow, &rims, |q| self.face.contains_uv(q))?;
        Some(height + e)
    }

    /// The cylinder's bound. Every point `x` of the polygon has its foot on the surface
    /// straight out from the axis at distance `|rho(x) - r|`: at most `rho_max - r` outside
    /// (`rho` is convex, so its largest is at a corner) and `r - rho_min` inside, `rho_min`
    /// the axis's distance from the polygon. The feet lie in the box of the corners' angles
    /// (the polygon misses the axis, so its angles span less than a half turn and their
    /// extremes are corners) and heights, in arc length and height, where the surface is
    /// unrolled without stretching; [`spill`] bounds how far that box strays from the face.
    fn cover_cylinder(&self, c: &scx_surface::Cylinder, polygon: &[Point3]) -> Option<f64> {
        let f = c.frame();
        let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
        let r = c.radius().mm();
        let local = |p: Point3| {
            let d = p - o;
            (d.dot(x), d.dot(y), d.dot(z))
        };
        let corners: Vec<(f64, f64, f64)> = polygon.iter().map(|&v| local(v)).collect();
        let rho_max = corners
            .iter()
            .map(|&(a, b, _)| hypot(a, b))
            .fold(0.0, f64::max);
        let flat: Vec<Point2> = corners.iter().map(|&(a, b, _)| Point2::new(a, b)).collect();
        let rho_min = distance_to_hull(Point2::new(0.0, 0.0), &flat);
        let &(a0, b0, _) = corners.first()?;
        if rho_min.is_nan() || rho_min <= 1e-9 * r {
            return None;
        }
        let t0 = atan2(b0, a0);
        let turn = core::f64::consts::TAU;
        let half = core::f64::consts::PI;
        let near_t0 = |t: f64| t0 + (t - t0 + half).rem_euclid(turn) - half;
        let (mut u0, mut u1, mut z0, mut z1) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for &(a, b, h) in &corners {
            let u = r * near_t0(atan2(b, a));
            u0 = u0.min(u);
            u1 = u1.max(u);
            z0 = z0.min(h);
            z1 = z1.max(h);
        }
        // Grown past the rounding of the angles, and so that a flat box has an inside.
        let grow = 1e-12 * (r * turn + (z1 - z0).abs() + z0.abs().max(z1.abs()));
        let (u0, u1, z0, z1) = (u0 - grow, u1 + grow, z0 - grow, z1 + grow);
        let shadow = [
            Point2::new(u0, z0),
            Point2::new(u1, z0),
            Point2::new(u1, z1),
            Point2::new(u0, z1),
        ];
        let period = r * turn;
        let mut rims = Vec::with_capacity(5 * self.rims.len());
        for rim in &self.rims {
            let (a, b) = match rim {
                Rim::Point(_) => return None,
                Rim::Segment(p, q) => {
                    let ((pa, pb, pz), (qa, qb, qz)) = (local(*p), local(*q));
                    // Only a line along the axis lies on the cylinder.
                    if hypot(qa - pa, qb - pb) > 1e-9 * (qz - pz).abs().max(r) {
                        return None;
                    }
                    let u = r * atan2(pb, pa);
                    (Point2::new(u, pz), Point2::new(u, qz))
                }
                Rim::Arc(circle, s0, s1) => {
                    let cf = circle.frame();
                    let (ca, cb, cz) = local(cf.origin());
                    let along = cf.z().dot(z);
                    if along.abs() < 1.0 - 1e-9
                        || hypot(ca, cb) > 1e-9 * r
                        || (circle.radius().mm() - r).abs() > 1e-9 * r
                    {
                        return None;
                    }
                    // The circle turns about `sense Z_c`: the cylinder's way when that
                    // agrees with its `Z`.
                    let way = along.signum() * circle.sense().sign();
                    let (pa, pb, _) = local(circle.point(*s0));
                    let u = r * atan2(pb, pa);
                    (Point2::new(u, cz), Point2::new(u + way * r * (s1 - s0), cz))
                }
            };
            for k in -2_i32..=2 {
                let lift = f64::from(k) * period;
                rims.push(UvRim::Segment(
                    Point2::new(a.x + lift, a.y),
                    Point2::new(b.x + lift, b.y),
                ));
            }
        }
        let arcs = scx_curve::arcs::Arcs::turn(period);
        let sign = c.sense().sign();
        let e = spill(&shadow, &rims, |q| {
            let t = q.x / r;
            let u = arcs.of_direction(cos(t), sin(t));
            self.face.contains_uv(Point2::new(u, q.y * sign))
        })?;
        Some((rho_max - r).max(r - rho_min).max(0.0) + e)
    }

    /// The cells the branch and bound starts from: the uv box, a cylinder's cut at its
    /// quarter turns so that each cell's arc is at most a quarter.
    fn first_cells(&self) -> Vec<Extent2d> {
        if let Some(rev) = Rev::of(self.face.surface()) {
            return rev.first_cells(self.uv);
        }
        let Surface::Cylinder(c) = self.face.surface() else {
            return vec![self.uv];
        };
        let quarter = core::f64::consts::FRAC_PI_2 * c.radius().mm();
        let (lo, hi) = (self.uv.x_min(), self.uv.x_max());
        let mut cuts = vec![lo];
        let mut k = (lo / quarter).floor() + 1.0;
        while k * quarter < hi {
            cuts.push(k * quarter);
            k += 1.0;
        }
        cuts.push(hi);
        cuts.windows(2)
            .filter_map(|w| match w {
                [a, b] => Extent2d::from_bounds(*a, self.uv.y_min(), *b, self.uv.y_max()),
                _ => None,
            })
            .collect()
    }
}

/// The body's faces, each checked, and a table from face id to its place.
struct Faces<'b> {
    body: &'b Brep,
    list: Vec<FaceGeom<'b>>,
    place: Vec<Option<usize>>,
}

impl<'b> Faces<'b> {
    fn new(body: &'b Brep) -> Result<Self, MeshError> {
        let mut list = Vec::with_capacity(body.faces().len());
        let mut place = Vec::new();
        for face in body.faces() {
            let id = face.id();
            if !matches!(
                face.surface(),
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            ) {
                return Err(MeshError::Unsupported(MeshCause::FaceKind { face: id }));
            }
            let uv = face
                .uv_box()
                .ok_or(MeshError::Unsupported(MeshCause::Unbounded { face: id }))?;
            let mut rims = Vec::new();
            let edges: Vec<_> = face.uses().map(scx_brep::Use::edge).collect();
            for &edge in &edges {
                // A seam, used twice by the face, lies inside it: not a boundary.
                if edges.iter().filter(|e| e.id() == edge.id()).count() > 1 {
                    continue;
                }
                match edge.shape() {
                    EdgeShape::Collapsed => {
                        rims.push(Rim::Point(edge.start().point()));
                    }
                    EdgeShape::Curve {
                        curve: Curve::Line(l),
                        interval,
                    } => rims.push(Rim::Segment(
                        l.point(interval.min()),
                        l.point(interval.max()),
                    )),
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } => rims.push(Rim::Arc(*c, interval.min(), interval.max())),
                    EdgeShape::Curve { .. } => {
                        return Err(MeshError::Unsupported(MeshCause::EdgeKind {
                            edge: edge.id(),
                        }));
                    }
                }
            }
            // The rims are the edges' curves, standing for the face's boundary: the boundary
            // lies on the surface within each use's pcurve bound of its edge's curve, so every
            // use's bound pads the face, including those its edge's record holds, which
            // `Face::accuracy` skips (PF2329 (a1e), research 98).
            let acc = face
                .uses()
                .filter_map(scx_brep::Use::bound)
                .map(|r| r.acc.length().mm())
                .fold(face.accuracy().map_or(0.0, |a| a.length().mm()), f64::max);
            if place.len() <= id.index() {
                place.resize(id.index() + 1, None);
            }
            if let Some(slot) = place.get_mut(id.index()) {
                *slot = Some(list.len());
            }
            let rim_tree = (rims.len() > RIM_TREE)
                .then(|| rims.iter().map(Rim::bounds).collect::<Option<Vec<_>>>())
                .flatten()
                .map(|boxes| BoxTree::new(&boxes));
            list.push(FaceGeom {
                face,
                uv,
                rims,
                rim_tree,
                acc,
            });
        }
        if list.is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        Ok(Self { body, list, place })
    }

    /// A distance from `p` within which some face surely lies: past the body's box by its
    /// diagonal.
    fn reach_from(&self, p: Point3) -> f64 {
        self.body.bounding_box().map_or(f64::INFINITY, |b| {
            let mid = b.mid();
            round_up(p.distance(mid) + b.min().distance(b.max()))
        })
    }

    /// The distance from `p` to the nearest face, `hint` an upper bound on it if it can be.
    /// As for the mesh ([`Target::nearest`]) the hint is often loose (a root's comes from
    /// the previous triangle, which need not be a neighbour), so a sixteenth of it is tried
    /// first, widened fourfold to it while nothing is found within.
    fn nearest(&self, p: Point3, hint: f64, pad: f64) -> Reach {
        self.nearest_face(p, hint, pad).0
    }

    /// [`Faces::nearest`], with the place in [`Faces::list`] of the face whose upper bound
    /// is the least.
    fn nearest_face(&self, p: Point3, hint: f64, pad: f64) -> (Reach, Option<usize>) {
        let full = round_up(hint * (1.0 + 1e-9) + pad).max(pad);
        let mut tol = (full / 16.0).max(pad);
        loop {
            let near = Extent3d::from_point(p).and_then(|b| b.expanded(tol));
            let mut best = Reach::NONE;
            let mut which = None;
            let mut take = |i: usize, g: &FaceGeom<'_>, best: &mut Reach| {
                let r = g.reach(p, pad);
                if which.is_none() || r.hi < best.hi {
                    which = Some(i);
                }
                *best = best.min(r);
            };
            let Some(q) = near else {
                for (i, g) in self.list.iter().enumerate() {
                    take(i, g, &mut best);
                }
                return (best, which);
            };
            for f in self.body.faces_meeting(q) {
                let at = self.place.get(f.id().index()).copied().flatten();
                if let Some((i, g)) = at.and_then(|i| self.list.get(i).map(|g| (i, g))) {
                    take(i, g, &mut best);
                }
            }
            // Every face within `tol` was met, so a nearest one within it is the nearest.
            if best.hi <= tol || !tol.is_finite() {
                return (best, which);
            }
            tol = if best.hi.is_finite() {
                best.hi
            } else if tol < full {
                (tol * 4.0).min(full)
            } else if tol > 0.0 {
                tol * 2.0
            } else {
                f64::MIN_POSITIVE
            };
        }
    }

    /// An upper bound of the distance from every point of the convex `polygon` to the body,
    /// at most `within`: the least of the faces' [`FaceGeom::cover`] bounds. The face at
    /// `first` (the probe's nearest) is tried first; a face's bound is at least its box's
    /// distance from the polygon's box, so then only the faces within the best so far of
    /// that box are tried, and none once the best is `enough` (it retires the piece).
    fn cover(
        &self,
        polygon: &[Point3],
        first: Option<usize>,
        within: f64,
        enough: impl Fn(f64) -> bool,
        pad: f64,
    ) -> f64 {
        let mut best = within;
        if let Some(g) = first.and_then(|i| self.list.get(i)) {
            best = best.min(g.cover(polygon, best, pad));
        }
        if enough(best) {
            return best;
        }
        let Some(q) = Extent3d::hull(polygon.iter().copied())
            .and_then(|b| b.expanded(round_up(best * (1.0 + 1e-9) + pad)))
        else {
            return best;
        };
        for f in self.body.faces_meeting(q) {
            let at = self.place.get(f.id().index()).copied().flatten();
            if at == first {
                continue;
            }
            if let Some(g) = at.and_then(|i| self.list.get(i)) {
                best = best.min(g.cover(polygon, best, pad));
                if enough(best) {
                    break;
                }
            }
        }
        best
    }
}

// ---- The mesh measured to ----------------------------------------------------------------

/// The triangles distances are measured to, in a box tree.
struct Target {
    triangles: Vec<[Point3; 3]>,
    /// Each triangle's corners' vertex numbers, for [`Target::shadow`]'s boundary.
    ids: Vec<[u32; 3]>,
    tree: BoxTree<Extent3d>,
    /// The triangle each of the tree's boxes covers part of.
    owner: Vec<usize>,
    space: Overlaps,
    /// Per triangle, the query that last returned it, so a query returns each once.
    seen: Vec<u32>,
    query: u32,
    hits: Vec<usize>,
}

/// The most boxes one triangle is covered by.
const STRIPS: usize = 32;

/// Boxes covering the triangle `t`, one per strip: a long thin triangle across the axes has
/// a box far larger than itself, which every query near it returns. The triangle is cut
/// into `k` strips by lines parallel to its shortest side, so many that each strip's box
/// is about as wide as it is long, and each strip's box is its four corners' (the strip is
/// their hull).
fn strip_boxes(t: &[Point3; 3], out: &mut Vec<Extent3d>) -> usize {
    let [a, b, c] = *t;
    let sides = [(b - c).length(), (c - a).length(), (a - b).length()];
    let (apex, (u, w)) = if sides[0] <= sides[1].min(sides[2]) {
        (a, (b, c))
    } else if sides[1] <= sides[2] {
        (b, (c, a))
    } else {
        (c, (a, b))
    };
    let long = sides.iter().copied().fold(0.0, f64::max);
    let short = sides.iter().copied().fold(f64::INFINITY, f64::min);
    let k = if short > 0.0 && long.is_finite() {
        // Truncation is the intent: a strip count, at most `STRIPS`.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = (long / short).min(STRIPS as f64) as usize;
        k.max(1)
    } else {
        1
    };
    let at = |p: Point3, s: f64| apex + (p - apex) * s;
    let grow = 1e-14 * (largest(t) + long);
    let before = out.len();
    #[allow(clippy::cast_precision_loss)]
    let step = |j: usize| j as f64 / k as f64;
    for j in 0..k {
        let (s0, s1) = (step(j), step(j + 1));
        let corners = [at(u, s0), at(w, s0), at(u, s1), at(w, s1)];
        // The corners are rounded: each box is grown past that rounding.
        if let Some(b) = Extent3d::hull(corners.iter().copied()).and_then(|b| b.expanded(grow)) {
            out.push(b);
        }
    }
    out.len() - before
}

impl Target {
    fn new(mesh: &TriMesh) -> Result<Self, MeshError> {
        let triangles: Vec<[Point3; 3]> = mesh
            .triangles()
            .iter()
            .map(|t| corners(mesh.positions(), t))
            .collect();
        let mut boxes = Vec::with_capacity(triangles.len());
        let mut owner = Vec::with_capacity(triangles.len());
        for (i, t) in triangles.iter().enumerate() {
            let n = strip_boxes(t, &mut boxes);
            if n == 0 {
                return Err(MeshError::Refused(MeshRefusal::Empty));
            }
            owner.extend(core::iter::repeat_n(i, n));
        }
        if triangles.is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        let ids = mesh.triangles().iter().map(|t| t.map(|v| v.0)).collect();
        Ok(Self {
            tree: BoxTree::new(&boxes),
            ids,
            owner,
            seen: vec![0; triangles.len()],
            query: 0,
            hits: Vec::new(),
            triangles,
            space: Overlaps::new(),
        })
    }

    /// A distance from `p` within which some triangle surely lies.
    fn reach_from(&self, p: Point3) -> f64 {
        self.triangles
            .first()
            .map_or(f64::INFINITY, |&[a, _, _]| round_up(p.distance(a)))
    }

    /// The distance from `p` to the nearest triangle, `hint` an upper bound on it if it can
    /// be: every triangle within the bound is among the box tree's answer, so the least
    /// lower bound over the answer bounds the nearest from below.
    fn nearest(&mut self, p: Point3, hint: f64, pad: f64) -> Reach {
        let Some(q) = Extent3d::from_point(p) else {
            return Reach::NONE;
        };
        // The hint is often loose (a root's comes from the previous triangle, a child's
        // grows by the step from its parent), and every triangle within it is measured; so
        // a sixteenth of it is tried first, widened fourfold to it while nothing is found.
        let full = round_up(hint * (1.0 + 1e-9) + pad).max(pad);
        let mut tol = (full / 16.0).max(pad);
        loop {
            let mut best = Reach::NONE;
            let hits = self.find(&q, tol);
            for &i in &hits {
                if let Some(t) = self.triangles.get(i) {
                    best = best.min(to_triangle(p, t));
                }
            }
            self.hits = hits;
            if best.hi <= tol || !tol.is_finite() {
                return best;
            }
            tol = if best.hi.is_finite() {
                best.hi
            } else if tol < full {
                (tol * 4.0).min(full)
            } else if tol > 0.0 {
                tol * 2.0
            } else {
                f64::MIN_POSITIVE
            };
        }
    }

    /// The triangles with a box within `tol` of `b`, each once, in a buffer
    /// reused from one query to the next (hand it back to `hits`).
    fn find(&mut self, b: &Extent3d, tol: f64) -> Vec<usize> {
        self.query = self.query.wrapping_add(1);
        if self.query == 0 {
            self.seen.fill(0);
            self.query = 1;
        }
        let mut hits = core::mem::take(&mut self.hits);
        hits.clear();
        for &k in self.tree.overlapping_in(b, tol, &mut self.space) {
            if let Some(&i) = self.owner.get(k)
                && let Some(s) = self.seen.get_mut(i)
                && *s != self.query
            {
                *s = self.query;
                hits.push(i);
            }
        }
        hits
    }

    fn get(&self, i: usize) -> Option<&[Point3; 3]> {
        self.triangles.get(i)
    }

    /// The shadow bound of the module over the convex `polygon` (planar up to its corners'
    /// heights `hq` off the plane fitted to it): the triangles within `g` of the polygon's
    /// box whose corners all lie within `cap` of that plane are cast onto it, and where
    /// their shadows cover the polygon's every point has a triangle point straight above
    /// or below it, no farther than the highest of their corners. Coverage is the winding
    /// number of the cast triangles' boundary chain (the edges not cancelled by a
    /// neighbour run the other way), which is the signed count of shadows holding a point:
    /// not zero, some shadow holds it. [`spill`] takes that chain as the rims and bounds
    /// how far a polygon point can lie from a covered one; the bound is
    /// `hq + spill + highest`. Infinite when no triangle is cast, when the spill test fails
    /// (a chain edge deep in the polygon, its middle uncovered), or when `hq + highest`
    /// already passes `limit` (the bound would not retire the piece, and the clip is left
    /// to bound it, so a piece the shadow cannot retire costs one pass over the near
    /// triangles' heights).
    fn shadow(&mut self, polygon: &[Point3], cap: f64, limit: f64, pad: f64) -> f64 {
        let Some(&o) = polygon.first() else {
            return f64::INFINITY;
        };
        // Newell's normal, then a frame in the plane.
        let mut n = Vec3::new(0.0, 0.0, 0.0);
        for (i, &v) in polygon.iter().enumerate() {
            let w = polygon.get(i + 1).copied().unwrap_or(o);
            n += (v - o).cross(w - o);
        }
        let Some(n) = n.normalized().map(UnitVec3::as_vec) else {
            return f64::INFINITY;
        };
        let Some(x) = polygon
            .iter()
            .map(|&v| v - o)
            .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()))
            .and_then(|d| (d - n * d.dot(n)).normalized())
            .map(UnitVec3::as_vec)
        else {
            return f64::INFINITY;
        };
        let y = n.cross(x);
        let height = |p: Point3| (p - o).dot(n);
        let to_uv = |p: Point3| {
            let d = p - o;
            Point2::new(d.dot(x), d.dot(y))
        };
        let hq = polygon.iter().map(|&v| height(v).abs()).fold(0.0, f64::max);
        let Some(b) = Extent3d::hull(polygon.iter().copied()) else {
            return f64::INFINITY;
        };
        let shadow: Vec<Point2> = polygon.iter().map(|&v| to_uv(v)).collect();
        // The covered point a polygon point is moved to lies in the polygon's shadow, in a
        // cast triangle that meets the shadow's box; only those count for `highest`.
        let Some(sb) = Extent2d::hull(shadow.iter().copied())
            .and_then(|sb| sb.expanded(1e-12 * (largest(polygon) + b.max_length())))
        else {
            return f64::INFINITY;
        };
        let mut highest: f64 = 0.0;
        let g = round_up((cap + hq) * (1.0 + 1e-9) + pad);
        let near = self.find(&b, g);
        // The cast triangles' corners in the plane, and their sides by vertex numbers.
        let mut cast: Vec<[Point2; 3]> = Vec::new();
        let mut edges: Vec<(u32, u32, i32, Point2, Point2)> = Vec::new();
        let mut scale = largest(polygon) + b.max_length();
        for &i in &near {
            let (Some(t), Some(id)) = (self.triangles.get(i), self.ids.get(i)) else {
                continue;
            };
            let h = t.iter().map(|&c| height(c).abs()).fold(0.0, f64::max);
            if h.is_nan() || h > cap {
                continue;
            }
            scale = scale.max(largest(t));
            let uv = t.map(to_uv);
            if Extent2d::hull(uv.iter().copied()).is_some_and(|tb| !tb.are_disjoint(&sb, 0.0)) {
                highest = highest.max(h);
                if (hq + highest).is_nan() || hq + highest > limit {
                    self.hits = near;
                    return f64::INFINITY;
                }
            }
            for k in 0..3 {
                let (ka, kb) = (k, (k + 1) % 3);
                let (Some(&ia), Some(&ib), Some(&pa), Some(&pb)) =
                    (id.get(ka), id.get(kb), uv.get(ka), uv.get(kb))
                else {
                    continue;
                };
                if ia < ib {
                    edges.push((ia, ib, 1, pa, pb));
                } else {
                    edges.push((ib, ia, -1, pb, pa));
                }
            }
            cast.push(uv);
        }
        self.hits = near;
        if cast.is_empty() {
            return f64::INFINITY;
        }
        edges.sort_unstable_by_key(|e| (e.0, e.1));
        let mut chain = Vec::new();
        let mut at = 0;
        while let Some(&(a, b2, _, pa, pb)) = edges.get(at) {
            let mut net = 0;
            while let Some(&(a2, b3, s, _, _)) = edges.get(at) {
                if (a2, b3) != (a, b2) {
                    break;
                }
                net += s;
                at += 1;
            }
            if net != 0 {
                chain.push(UvRim::Segment(pa, pb));
            }
        }
        let Some(e) = spill(&shadow, &chain, |q| {
            Some(if winding(q, &cast) != 0 {
                UvSide::Inside
            } else {
                UvSide::Outside
            })
        }) else {
            return f64::INFINITY;
        };
        // The frame's and the casting's rounding (a few units in the last place of the
        // coordinates), against the coordinates' size.
        round_up(round_up(round_up(hq + e) + highest) + 1e-14 * scale)
    }

    /// The clip bound of the module over `polygon`, against the [`CLIP_TRIANGLES`] nearest
    /// its probe; infinite when it is not tried (no triangle near, or more than
    /// `MAX_PARTS` parts).
    fn clip(
        &mut self,
        polygon: &[Point3],
        probe: Point3,
        within: f64,
        sigma: f64,
        pad: f64,
    ) -> f64 {
        let Some(b) = Extent3d::hull(polygon.iter().copied()).and_then(|b| b.expanded(sigma))
        else {
            return f64::INFINITY;
        };
        let near = self.find(&b, round_up(within + pad));
        if near.is_empty() {
            self.hits = near;
            return f64::INFINITY;
        }
        // Nearest first, in plain floating point: any triangles give a sound bound, so the
        // order needs no rigour, only to be cheap and fixed.
        let mut order: Vec<(f64, usize, [Point3; 3])> = near
            .iter()
            .filter_map(|&i| self.get(i).map(|t| (rough_gap(probe, t), i, *t)))
            .collect();
        self.hits = near;
        let by = |a: &(f64, usize, [Point3; 3]), b: &(f64, usize, [Point3; 3])| {
            a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))
        };
        if order.len() > CLIP_TRIANGLES {
            order.select_nth_unstable_by(CLIP_TRIANGLES, by);
            order.truncate(CLIP_TRIANGLES);
        }
        order.sort_by(by);
        let mut pending = vec![polygon.to_vec()];
        let mut worst: f64 = 0.0;
        for (_, _, t) in &order {
            if pending.is_empty() {
                break;
            }
            let [a, b, c] = *t;
            let n = (b - a).cross(c - a);
            if !(n.length_squared() > 0.0 && n.is_finite()) {
                continue;
            }
            let sides = [
                (a, n.cross(b - a)),
                (b, n.cross(c - b)),
                (c, n.cross(a - c)),
            ];
            let mut next = Vec::new();
            for part in pending.drain(..) {
                let mut inside = part;
                for &(o, m) in &sides {
                    let (keep, out) = cut(&inside, o, m);
                    if !out.is_empty() {
                        next.push(out);
                    }
                    inside = keep;
                    if inside.is_empty() {
                        break;
                    }
                }
                if !inside.is_empty() {
                    // Inside the prism `t` is nearest on its plane, but a part on the
                    // prism's side may lie along it; any triangle bounds a part, so take
                    // the least.
                    // The least is wanted only while it is above the worst so far.
                    let mut best = farthest(&inside, t);
                    for (_, _, u) in order.iter().take(BEST_OF) {
                        if best <= worst {
                            break;
                        }
                        best = best.min(farthest(&inside, u));
                    }
                    worst = worst.max(best);
                }
            }
            if next.len() > MAX_PARTS {
                return f64::INFINITY;
            }
            pending = next;
        }
        for part in &pending {
            let mut best = f64::INFINITY;
            for (_, _, t) in &order {
                if best <= worst {
                    break;
                }
                best = best.min(farthest(part, t));
            }
            worst = worst.max(best);
        }
        worst
    }
}

// ---- The branch and bound ----------------------------------------------------------------

/// What a piece is part of.
#[derive(Debug, Clone, Copy)]
enum Shape {
    /// A uv cell of the face at this place in [`Faces::list`].
    Cell { face: usize, uv: Extent2d },
    /// A part of a source triangle.
    Triangle([Point3; 3]),
}

/// A piece in the heap: its upper bound, its probe and the probe's distance (the hint for
/// its children's nearest-triangle queries).
#[derive(Debug, Clone, Copy)]
struct Piece {
    upper: f64,
    seq: u64,
    shape: Shape,
    probe: Point3,
    near: f64,
    /// The direction to halve a cell in, when the curvature offset is most of the piece's
    /// gap (the curved direction, `u` on a cylinder) or a kind that sizes its sides itself
    /// has a longer one; else the cell's longer side in uv.
    dir: Option<Dir>,
}

impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Piece {
    /// The larger upper bound first, then the earlier piece: deterministic.
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

/// A piece's polygon (at most four corners), offset and probe.
struct Geometry {
    polygon: Vec<Point3>,
    sigma: f64,
    probe: Point3,
    /// Whether the probe is a point of what is measured (inside the face, on the triangle).
    genuine: bool,
    acc: f64,
    /// The direction a cell's curvature offset is largest in, and its longer side's, for
    /// the kinds that size their cells themselves.
    curved: Option<Dir>,
    long: Option<Dir>,
}

/// What a search measures distances to.
enum To<'f, 'b> {
    /// A mesh's triangles.
    Mesh(Box<Target>),
    /// A body's faces.
    Body(&'f Faces<'b>),
}

struct Search<'f, 'b> {
    to: To<'f, 'b>,
    /// The faces whose cells are pieces (the face side).
    faces: Option<&'f Faces<'b>>,
    pad: f64,
    aim: Aim,
    heap: BinaryHeap<Piece>,
    seq: u64,
    lower: f64,
    evaluated: u64,
}

impl<'f, 'b> Search<'f, 'b> {
    fn new(to: To<'f, 'b>, faces: Option<&'f Faces<'b>>, pad: f64, aim: Aim) -> Self {
        Self {
            to,
            faces,
            pad,
            aim,
            heap: BinaryHeap::new(),
            seq: 0,
            lower: 0.0,
            evaluated: 0,
        }
    }

    /// Evaluates a first piece, its hint from the previous one (`last`).
    fn root(
        &mut self,
        shape: Shape,
        last: &mut Option<(Point3, f64)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Short>, MeshError> {
        if let Some(short) = self.charge(budget, stop)? {
            return Ok(Some(short));
        }
        if let Some(p) = self.evaluate(shape, *last) {
            *last = Some((p.probe, p.near));
            self.heap.push(p);
        }
        Ok(None)
    }

    fn charge(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Option<Short>, MeshError> {
        stop.check().map_err(|_| MeshError::Stopped)?;
        if let Err(e) = budget.charge(1) {
            return Ok(Some(Short::Exhausted(e)));
        }
        self.evaluated += 1;
        Ok((self.evaluated > MAX_PIECES).then_some(Short::PieceLimit))
    }

    fn run(mut self, budget: &mut Budget, stop: &Stop) -> Result<Proof, MeshError> {
        let aim = self.aim;
        loop {
            let lower = Length::from_mm(self.lower);
            if let Aim::Below(d) = aim
                && self.lower > d.mm()
            {
                return Ok(Proof::Exceeds { at_least: lower });
            }
            let Some(top) = self.heap.pop() else {
                return Ok(Proof::Proven {
                    deviation: lower,
                    lower,
                });
            };
            let upper = top.upper.max(self.lower);
            let met = match aim {
                Aim::Below(d) => upper <= d.mm(),
                Aim::Within(slack) => upper - self.lower <= slack.mm(),
            };
            if met {
                return Ok(Proof::Proven {
                    deviation: Length::from_mm(upper),
                    lower,
                });
            }
            let Some(children) = Self::split(&top.shape, top.dir) else {
                return Ok(Proof::Unproven {
                    why: Short::Precision,
                });
            };
            for child in children {
                if let Some(short) = self.charge(budget, stop)? {
                    return Ok(Proof::Unproven { why: short });
                }
                if let Some(p) = self.evaluate(child, Some((top.probe, top.near))) {
                    self.heap.push(p);
                }
            }
        }
    }

    /// A piece's two halves, a cell halved in `dir` when given and along its longer
    /// side otherwise; `None` when it cannot be split in floating point.
    fn split(shape: &Shape, dir: Option<Dir>) -> Option<[Shape; 2]> {
        match *shape {
            Shape::Cell { face, uv } => {
                let (x0, x1, y0, y1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
                let halves = if dir == Some(Dir::U) || (dir.is_none() && x1 - x0 >= y1 - y0) {
                    let m = 0.5 * (x0 + x1);
                    (m > x0 && m < x1).then(|| {
                        [
                            Extent2d::from_bounds(x0, y0, m, y1),
                            Extent2d::from_bounds(m, y0, x1, y1),
                        ]
                    })?
                } else {
                    let m = 0.5 * (y0 + y1);
                    (m > y0 && m < y1).then(|| {
                        [
                            Extent2d::from_bounds(x0, y0, x1, m),
                            Extent2d::from_bounds(x0, m, x1, y1),
                        ]
                    })?
                };
                match halves {
                    [Some(a), Some(b)] => {
                        Some([Shape::Cell { face, uv: a }, Shape::Cell { face, uv: b }])
                    }
                    _ => None,
                }
            }
            Shape::Triangle([a, b, c]) => {
                let sides = [(a, b, c), (b, c, a), (c, a, b)];
                let (p, q, r) = sides.into_iter().fold((a, b, c), |best, s| {
                    if s.0.distance_squared(s.1) > best.0.distance_squared(best.1) {
                        s
                    } else {
                        best
                    }
                });
                let m = p.midpoint(q);
                (m != p && m != q)
                    .then_some([Shape::Triangle([p, m, r]), Shape::Triangle([m, q, r])])
            }
        }
    }

    /// The polygon, offset and probe of a piece; `None` for a cell outside its face.
    fn geometry(&self, shape: &Shape) -> Option<Geometry> {
        match shape {
            &Shape::Triangle(t @ [a, b, c]) => Some(Geometry {
                polygon: t.to_vec(),
                sigma: 0.0,
                probe: Point3::affine_combination(&[
                    (a, 1.0 / 3.0),
                    (b, 1.0 / 3.0),
                    (c, 1.0 / 3.0),
                ]),
                genuine: true,
                acc: 0.0,
                curved: None,
                long: None,
            }),
            Shape::Cell { face, uv } => {
                let g = self.faces?.list.get(*face)?;
                let side = g.face.side_of_cell(*uv);
                if side == Some(UvSide::Outside) {
                    return None;
                }
                let s = g.face.surface();
                let at = |x: f64, y: f64| s.point(Point2::new(x, y));
                let (x0, x1, y0, y1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
                let trimmed = match side {
                    Some(UvSide::Inside) => None,
                    _ => g.trimmed(*uv),
                };
                let mut polygon: Vec<Point3> = match trimmed {
                    Some(t) if t.is_empty() => return None,
                    Some(t) => t.into_iter().map(|q| s.point(q)).collect(),
                    None => vec![at(x0, y0), at(x1, y0), at(x1, y1), at(x0, y1)],
                };
                let rev = Rev::of(s);
                let (mut curved, mut long) = (None, None);
                let sigma = if let Some(r) = &rev {
                    // The corners of a pole's cell repeat; the polygon keeps each once.
                    polygon.dedup();
                    if polygon.len() > 1 && polygon.first() == polygon.last() {
                        polygon.pop();
                    }
                    let o = r.offset(uv);
                    curved = Some(o.curved);
                    long = Some(o.long);
                    o.sigma
                } else {
                    match s {
                        Surface::Cylinder(c) => {
                            let chord = polygon
                                .first()
                                .zip(polygon.get(1))
                                .map_or(f64::INFINITY, |(a, b)| a.distance(*b));
                            curved = Some(Dir::U);
                            round_up(chord * chord / (4.0 * c.radius().mm()) * (1.0 + 1e-12))
                        }
                        _ => 0.0,
                    }
                };
                let mid = uv.mid();
                Some(Geometry {
                    polygon,
                    sigma,
                    probe: s.point(mid),
                    genuine: g.face.contains_uv(mid) == Some(UvSide::Inside),
                    acc: g.acc,
                    curved,
                    long,
                })
            }
        }
    }

    /// The piece of `shape` with its bounds, its nearest-triangle hint from `from` (a probe
    /// and its distance); raises the lower bound by a genuine probe. `None` for a cell
    /// outside its face.
    fn evaluate(&mut self, shape: Shape, from: Option<(Point3, f64)>) -> Option<Piece> {
        let g = self.geometry(&shape)?;
        let pad = self.pad;
        let radius = g
            .polygon
            .iter()
            .map(|v| v.distance(g.probe))
            .fold(0.0, f64::max)
            * (1.0 + 4.0 * f64::EPSILON);
        let (near, upper, dir) = match &mut self.to {
            To::Mesh(target) => {
                let hint = match from {
                    Some((q, d)) => d + g.probe.distance(q),
                    None => target.reach_from(g.probe),
                };
                let near = target.nearest(g.probe, hint, pad);
                let lipschitz = near.hi + radius + g.sigma;
                // What retires the piece, and how far a triangle can lie and still help:
                // under `Below(d)` one farther than `d` bounds nothing below `d`.
                let (goal, reach) = match self.aim {
                    Aim::Below(d) => (d.mm(), lipschitz.min(d.mm())),
                    Aim::Within(slack) => (self.lower + slack.mm(), lipschitz),
                };
                let limit = goal - g.sigma - pad - g.acc;
                let shadow = target.shadow(&g.polygon, reach, limit, pad) + g.sigma;
                // The clip is tried only when the shadow bound does not retire the piece.
                let clip = if round_up(shadow + pad + g.acc) <= goal {
                    f64::INFINITY
                } else {
                    target.clip(&g.polygon, g.probe, reach, g.sigma, pad) + g.sigma
                };
                let bound = shadow.min(clip);
                // Under the clip and shadow bounds the polygon's part is exact at its
                // corners, so the offset is what halving along the flat direction cannot
                // remove.
                let across = bound < lipschitz && g.sigma > 0.0 && 2.0 * g.sigma >= bound - near.lo;
                let dir = if across { g.curved } else { g.long };
                (near, lipschitz.min(bound), dir)
            }
            To::Body(faces) => {
                let hint = match from {
                    Some((q, d)) => d + g.probe.distance(q),
                    None => faces.reach_from(g.probe),
                };
                let (near, first) = faces.nearest_face(g.probe, hint, pad);
                let lipschitz = near.hi + radius;
                let goal = match self.aim {
                    Aim::Below(d) => d.mm(),
                    Aim::Within(slack) => self.lower + slack.mm(),
                };
                let acc = g.acc;
                let enough = |b: f64| round_up(b + pad + acc) <= goal;
                let cover = faces.cover(&g.polygon, first, lipschitz, enough, pad);
                (near, lipschitz.min(cover), None)
            }
        };
        let upper = round_up(upper + pad + g.acc);
        if g.genuine {
            self.lower = self.lower.max(near.lo - g.acc - pad);
        }
        self.seq += 1;
        Some(Piece {
            upper,
            seq: self.seq,
            shape,
            probe: g.probe,
            near: near.hi,
            dir,
        })
    }
}

/// The winding number about `q` of the cast triangles' boundary chain: the signed count of
/// the triangles holding `q`, each by the sign of its turn. A point on a side is taken as
/// moved by `(eps, eps^2)` for a vanishing `eps` (simulation of simplicity, Edelsbrunner
/// and Mucke), so two triangles sharing the side agree which one holds it and the count is
/// that of the chain about a point near `q` off every side.
fn winding(q: Point2, cast: &[[Point2; 3]]) -> i64 {
    use scx_num::predicates::{orient2d, orient2d_perturbed};
    let side = |p, r| orient2d_perturbed(p, r, q);
    let mut count = 0;
    for [a, b, c] in cast {
        let turn = orient2d(*a, *b, *c);
        if turn == Ordering::Equal {
            continue;
        }
        if side(*a, *b) == turn && side(*b, *c) == turn && side(*c, *a) == turn {
            count += if turn == Ordering::Greater { 1 } else { -1 };
        }
    }
    count
}

/// The squared distance from `p` to the triangle `t` in plain floating point, by the
/// closest point's region (an ordering key, not a bound).
fn rough_gap(p: Point3, t: &[Point3; 3]) -> f64 {
    let [a, b, c] = *t;
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    let foot = if d1 <= 0.0 && d2 <= 0.0 {
        a
    } else {
        let bp = p - b;
        let (d3, d4) = (ab.dot(bp), ac.dot(bp));
        let cp = p - c;
        let (d5, d6) = (ab.dot(cp), ac.dot(cp));
        let (va, vb, vc) = (d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2);
        if d3 >= 0.0 && d4 <= d3 {
            b
        } else if d6 >= 0.0 && d5 <= d6 {
            c
        } else if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            a + ab * (d1 / (d1 - d3))
        } else if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            a + ac * (d2 / (d2 - d6))
        } else if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
            b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))
        } else {
            let sum = va + vb + vc;
            a + ab * (vb / sum) + ac * (vc / sum)
        }
    };
    let gap = (p - foot).length_squared();
    if gap.is_nan() { f64::INFINITY } else { gap }
}

/// A face's boundary piece in a plane's coordinates, for [`spill`].
enum UvRim {
    Segment(Point2, Point2),
    /// A circle by its centre and radius; an arc is a part of it, so the circle's bound
    /// holds for the arc.
    Circle(Point2, f64),
}

/// A convex polygon by its sides: each side's start and inward unit normal, so that
/// `(q - o) . n` is how far `q` lies inside that side's line.
struct Sides {
    corners: Vec<Point2>,
    sides: Vec<(Point2, Point2)>,
}

impl Sides {
    /// The sides of the hull of `points`; `None` when it has no inside.
    fn new(points: &[Point2]) -> Option<Self> {
        let corners = hull(points.to_vec());
        if corners.len() < 3 {
            return None;
        }
        let mut sides = Vec::with_capacity(corners.len());
        for (i, &a) in corners.iter().enumerate() {
            let b = *corners.get((i + 1) % corners.len())?;
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let l = hypot(dx, dy);
            if !(l > 0.0 && l.is_finite()) {
                return None;
            }
            sides.push((a, Point2::new(-dy / l, dx / l)));
        }
        Some(Self { corners, sides })
    }

    fn inside(&self, q: Point2) -> f64 {
        self.sides
            .iter()
            .map(|&(o, n)| (q.x - o.x) * n.x + (q.y - o.y) * n.y)
            .fold(f64::INFINITY, f64::min)
    }

    /// At least how deep inside any point of the segment `a b` lies: the segment clipped to
    /// the polygon (Cyrus and Beck), then the least over the sides of its ends' larger
    /// depth (each side's depth is linear). Negative infinity when it misses.
    fn segment(&self, a: Point2, b: Point2) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let lin = |q: Point2, (o, n): (Point2, Point2)| (q.x - o.x) * n.x + (q.y - o.y) * n.y;
        for &side in &self.sides {
            let (fa, fb) = (lin(a, side), lin(b, side));
            if fa < 0.0 && fb < 0.0 {
                return f64::NEG_INFINITY;
            }
            if fa < 0.0 {
                lo = lo.max(fa / (fa - fb));
            } else if fb < 0.0 {
                hi = hi.min(fa / (fa - fb));
            }
        }
        if lo > hi {
            return f64::NEG_INFINITY;
        }
        let at = |t: f64| Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y));
        let (p, q) = (at(lo), at(hi));
        self.sides
            .iter()
            .map(|&side| lin(p, side).max(lin(q, side)))
            .fold(f64::INFINITY, f64::min)
    }

    /// At least how deep inside any point of the circle about `c` of radius `r` lies. When
    /// every corner is within `r + eta` of `c`, a point of the circle in the polygon has
    /// nothing of the polygon past `eta` straight out from it, so it lies at most `eta`
    /// inside; when the polygon keeps `r - eta` from `c`, the same inward.
    fn circle(&self, c: Point2, r: f64) -> f64 {
        let out = self
            .corners
            .iter()
            .map(|&v| hypot(v.x - c.x, v.y - c.y))
            .fold(0.0, f64::max)
            - r;
        let inward = r - distance_to_hull(c, &self.corners);
        out.min(inward)
    }
}

/// How far any point of the convex polygon `shadow` can lie from the region `rims` bound.
/// Every rim lies at most `e` inside the polygon (its depth, the distance in from the
/// nearest side), and the centroid `c`, at depth `r > e`, is inside the region (`contains`
/// says so). The polygon's points deeper than `e` form one convex set no rim meets and `c`
/// is in, so all lie in the region. Shrinking the polygon toward `c` by the share `e / r`
/// takes each point `y` to a point that deep (it lies in the hull of `y` and the disc of
/// radius `r` about `c`, which the polygon holds), `e |y - c| / r` away: so every point lies
/// within `e R / r` of the region, `R` the farthest corner from `c`. Moving inward by `e`
/// alone is not enough: at a sharp corner the deep set lies far past `e`. `None` when the
/// test fails.
fn spill(
    shadow: &[Point2],
    rims: &[UvRim],
    contains: impl Fn(Point2) -> Option<UvSide>,
) -> Option<f64> {
    let sides = Sides::new(shadow)?;
    let e = rims
        .iter()
        .map(|rim| match *rim {
            UvRim::Segment(a, b) => sides.segment(a, b),
            UvRim::Circle(c, r) => sides.circle(c, r),
        })
        .fold(0.0, f64::max);
    // The depths' rounding, against the coordinates' size.
    let size = |q: Point2| q.x.abs().max(q.y.abs());
    let scale = rims
        .iter()
        .map(|rim| match *rim {
            UvRim::Segment(a, b) => size(a).max(size(b)),
            UvRim::Circle(c, r) => size(c) + r,
        })
        .chain(sides.corners.iter().map(|&q| size(q)))
        .fold(0.0, f64::max);
    let slack = 1e-14 * scale;
    #[allow(clippy::cast_precision_loss)]
    let n = sides.corners.len() as f64;
    let mid = sides.corners.iter().fold(Point2::new(0.0, 0.0), |m, q| {
        Point2::new(m.x + q.x / n, m.y + q.y / n)
    });
    let (e, r) = (e + slack, sides.inside(mid) - slack);
    if !(r > e && e.is_finite() && contains(mid) == Some(UvSide::Inside)) {
        return None;
    }
    let reach = sides
        .corners
        .iter()
        .map(|&q| hypot(q.x - mid.x, q.y - mid.y))
        .fold(0.0, f64::max)
        + slack;
    Some(round_up(round_up(e * reach) / r) * (1.0 + 1e-15))
}

/// The distance from `p` to the hull of `points` (zero inside).
pub(crate) fn distance_to_hull(p: Point2, points: &[Point2]) -> f64 {
    let corners = hull(points.to_vec());
    let seg = |a: Point2, b: Point2| {
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let l2 = dx * dx + dy * dy;
        let t = if l2 > 0.0 {
            (((p.x - a.x) * dx + (p.y - a.y) * dy) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        hypot(p.x - a.x - t * dx, p.y - a.y - t * dy)
    };
    match corners.as_slice() {
        [] => f64::INFINITY,
        [a] => hypot(p.x - a.x, p.y - a.y),
        [a, b] => seg(*a, *b),
        _ => {
            if Sides::new(&corners).is_some_and(|s| s.inside(p) >= 0.0) {
                return 0.0;
            }
            corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| seg(a, b))
                .fold(f64::INFINITY, f64::min)
        }
    }
}

/// The segment `a b` clipped to the box `[x0, x1] x [y0, y1]` (Liang and Barsky): its ends
/// inside, none when it misses.
fn clip_segment(a: Point2, b: Point2, [x0, x1, y0, y1]: [f64; 4]) -> Vec<Point2> {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for (p, q) in [
        (-dx, a.x - x0),
        (dx, x1 - a.x),
        (-dy, a.y - y0),
        (dy, y1 - a.y),
    ] {
        if p == 0.0 {
            if q < 0.0 {
                return Vec::new();
            }
        } else {
            let r = q / p;
            if p < 0.0 {
                lo = lo.max(r);
            } else {
                hi = hi.min(r);
            }
        }
    }
    if lo > hi {
        return Vec::new();
    }
    let at = |t: f64| Point2::new(a.x + t * dx, a.y + t * dy);
    vec![at(lo), at(hi)]
}

/// The convex hull of `points` counter-clockwise (Andrew's monotone chain), collinear
/// points dropped.
fn hull(mut points: Vec<Point2>) -> Vec<Point2> {
    points.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    points.dedup();
    if points.len() < 3 {
        return points;
    }
    let turn =
        |o: Point2, a: Point2, b: Point2| (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    let mut out: Vec<Point2> = Vec::with_capacity(2 * points.len());
    let back: Vec<Point2> = points.iter().rev().copied().collect();
    for pass in [points.as_slice(), back.as_slice()] {
        let start = out.len();
        for &q in pass {
            while out.len() >= start + 2 {
                let (Some(&b), Some(&a)) = (out.last(), out.get(out.len() - 2)) else {
                    break;
                };
                if turn(a, b, q) <= 0.0 {
                    out.pop();
                } else {
                    break;
                }
            }
            out.push(q);
        }
        out.pop();
    }
    out
}

/// The largest upper bound of the distance from `polygon`'s corners to `t`: by convexity,
/// a bound for the whole polygon.
fn farthest(polygon: &[Point3], t: &[Point3; 3]) -> f64 {
    polygon
        .iter()
        .map(|&v| to_triangle(v, t).hi)
        .fold(0.0, f64::max)
}

/// `polygon` cut by the plane through `o` normal to `m`: the part on `m`'s side (`>= 0`)
/// and the part off it, either empty. Corners on the plane go to both, so the two cover
/// the polygon up to the rounding of the cut points.
fn cut(polygon: &[Point3], o: Point3, m: Vec3) -> (Vec<Point3>, Vec<Point3>) {
    let s: Vec<f64> = polygon.iter().map(|&v| (v - o).dot(m)).collect();
    if !s.iter().any(|&x| x < 0.0) {
        return (polygon.to_vec(), Vec::new());
    }
    if !s.iter().any(|&x| x > 0.0) {
        return (Vec::new(), polygon.to_vec());
    }
    let mut keep = Vec::with_capacity(polygon.len() + 1);
    let mut out = Vec::with_capacity(polygon.len() + 1);
    let corners = polygon.iter().zip(&s);
    let next = polygon.iter().zip(&s).cycle().skip(1);
    for ((&a, &sa), (&b, &sb)) in corners.zip(next) {
        if sa >= 0.0 {
            keep.push(a);
        }
        if sa <= 0.0 {
            out.push(a);
        }
        if (sa > 0.0 && sb < 0.0) || (sa < 0.0 && sb > 0.0) {
            let x = a.lerp(b, sa / (sa - sb));
            keep.push(x);
            out.push(x);
        }
    }
    (keep, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// Six triangles fanned counter-clockwise about the origin.
    fn fan() -> Vec<[Point2; 3]> {
        let ring = [
            q(2.0, 0.0),
            q(1.0, 2.0),
            q(-1.0, 2.0),
            q(-2.0, 0.0),
            q(-1.0, -2.0),
            q(1.0, -2.0),
        ];
        (0..6)
            .map(|i| [q(0.0, 0.0), ring[i], ring[(i + 1) % 6]])
            .collect()
    }

    #[test]
    fn the_winding_count_holds_a_shared_side_or_corner_once() {
        let fan = fan();
        // Inside one triangle, on a side two share, and at the corner all six share.
        for p in [q(1.0, 0.5), q(1.0, 0.0), q(0.5, 1.0), q(0.0, 0.0)] {
            assert_eq!(winding(p, &fan), 1, "{p:?}");
        }
        assert_eq!(winding(q(3.0, 0.0), &fan), 0);
        // Turned the other way, the count is minus one.
        let back: Vec<[Point2; 3]> = fan.iter().map(|&[a, b, c]| [a, c, b]).collect();
        assert_eq!(winding(q(0.0, 0.0), &back), -1);
        assert_eq!(winding(q(1.0, 0.0), &back), -1);
    }

    #[test]
    fn a_rim_tree_finds_what_every_rim_finds() {
        // A 40-sided prism's caps index their rims; a face's distance and cover bounds
        // through the tree must equal those over every rim (a rim the tree leaves out
        // is farther than one it keeps), the cover up to its rounding slack. Neighbouring faces would hide a miss in a whole
        // search, so the faces are compared one by one.
        use scx_brep::Document;
        use scx_num::frame::Frame;
        use scx_num::units::Resolution;
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};
        let doc = Document::with_resolution(Resolution::DEFAULT);
        let n = 40;
        let corners: Vec<Point2> = (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let a = core::f64::consts::TAU * i as f64 / n as f64;
                q(cos(a), sin(a))
            })
            .collect();
        let outer = (0..n)
            .filter_map(|i| corners.get(i).zip(corners.get((i + 1) % n)))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        let region = Region::new(outer, vec![], doc.resolution()).expect("region");
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let body = extrude(&region, &Frame::WORLD, span, &doc)
            .expect("prism")
            .body;
        let indexed = Faces::new(&body).expect("faces");
        let mut plain = Faces::new(&body).expect("faces");
        for g in &mut plain.list {
            g.rim_tree = None;
        }
        assert_eq!(
            indexed.list.iter().filter(|g| g.rim_tree.is_some()).count(),
            2
        );
        let pad = 1e-15;
        let mut seed = 0x2545_f491_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            #[allow(clippy::cast_precision_loss)]
            let r = (seed >> 11) as f64 / (1_u64 << 53) as f64;
            r * 3.0 - 1.5
        };
        for _ in 0..300 {
            let p = Point3::new(next(), next(), next());
            let t = [
                p,
                p + Vec3::new(0.1 * next(), 0.1 * next(), 0.0),
                p + Vec3::new(0.1 * next(), 0.0, 0.1 * next()),
            ];
            for (a, b) in indexed.list.iter().zip(&plain.list) {
                let (ra, rb) = (a.reach(p, pad), b.reach(p, pad));
                assert!(ra.lo == rb.lo && ra.hi == rb.hi, "{p:?}: {ra:?} {rb:?}");
                let (ca, cb) = (
                    a.cover(&t, f64::INFINITY, pad),
                    b.cover(&t, f64::INFINITY, pad),
                );
                // Equal but for the rounding slack, which counts only the rims tried.
                assert!(
                    (ca - cb).abs() <= 1e-10 || (ca.is_infinite() && cb.is_infinite()),
                    "{t:?}: {ca} {cb}"
                );
            }
        }
    }

    #[test]
    fn a_fold_back_over_a_shadow_cancels_its_count() {
        // A triangle covered twice, once each way, counts as uncovered: the shadow bound
        // then treats it as a hole (the clip still bounds it).
        let mut cast = fan();
        let [a, b, c] = cast[0];
        cast.push([a, c, b]);
        assert_eq!(winding(q(1.0, 0.5), &cast), 0);
        assert_eq!(winding(q(-1.0, 0.5), &cast), 1);
    }

    #[test]
    fn hull_drops_inner_and_collinear_points() {
        let h = hull(vec![
            q(0.0, 0.0),
            q(1.0, 0.0),
            q(2.0, 0.0),
            q(2.0, 2.0),
            q(1.0, 1.0),
            q(0.0, 2.0),
            q(0.0, 0.0),
        ]);
        assert_eq!(h, vec![q(0.0, 0.0), q(2.0, 0.0), q(2.0, 2.0), q(0.0, 2.0)]);
    }

    #[test]
    fn segments_clip_to_the_box() {
        let b = [0.0, 1.0, 0.0, 1.0];
        assert_eq!(
            clip_segment(q(-1.0, 0.5), q(2.0, 0.5), b),
            vec![q(0.0, 0.5), q(1.0, 0.5)]
        );
        assert!(clip_segment(q(-1.0, 2.0), q(2.0, 2.0), b).is_empty());
        assert!(clip_segment(q(2.0, -1.0), q(3.0, 0.5), b).is_empty());
        assert_eq!(
            clip_segment(q(0.25, 0.25), q(0.5, 0.75), b),
            vec![q(0.25, 0.25), q(0.5, 0.75)]
        );
    }

    #[test]
    fn a_cut_covers_the_polygon() {
        let square = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ];
        let (keep, out) = cut(
            &square,
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        assert_eq!(keep.len(), 4);
        assert_eq!(out.len(), 4);
        assert!(keep.iter().all(|p| p.x >= 1.0) && out.iter().all(|p| p.x <= 1.0));
    }
}
