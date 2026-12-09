// Written for solidcorex. Apache-2.0.
//! Mixed bodies (research 78 ME-mix, R13, R14): a closed mesh that is no one prism, no
//! shoulder parts and no one solid of revolution, cut along the rims of its planar faces'
//! holes into pieces that each are one (a cone boss off its plate, a spherical dimple out
//! of its block), the pieces' exact bodies joined by Booleans and the whole accepted by the
//! two-sided distance proof.
//!
//! - **Segmentation.** Triangles are grown into planar regions across shared sides, each
//!   region's plane fixed by its seed triangle (its first corner and normal) and a
//!   neighbour joining when its three corners lie within the resolution of that plane, as
//!   the faceted body grows its faces (ME2): the test is coincidence, never the fit. What
//!   no region of two triangles or more holds is curved surface; its kinds (cylinder,
//!   cone, sphere, torus) are fitted per piece by the extrusion and revolution recognisers,
//!   whose fits are exact on a tessellation (ME4, `ME6q`).
//! - **Holes.** A region's boundary sides are chained into loops (a region whose boundary
//!   passes one vertex twice is passed over). A loop turning clockwise about the region's
//!   normal is a hole: a rim where curved or other surface leaves the plane, a feature's
//!   foot. Holes are tried largest enclosed area first (ties in triangle order).
//! - **The cut** along a hole: the triangles reached from the region without crossing the
//!   rim are the base's side, the rest the feature's; a rim that does not separate them (a
//!   handle through it) is passed over. The rim is capped by one constrained Delaunay
//!   triangulation in the region's plane (no point added), counter-clockwise about its
//!   normal for the base, turned over for the feature, so the two closed halves share their
//!   cap exactly. A feature enclosing positive volume is added to the base (a boss); one
//!   enclosing negative volume is turned inside out and removed (a dimple, a pocket).
//! - **Pieces** are tried as an extrusion, then as a solid of revolution, with no proof
//!   each, and otherwise cut again, to [`MAX_DEPTH`] levels and at most [`MAX_ATTEMPTS`]
//!   cuts over the search; the first hole whose two sides both become pieces is kept. The
//!   whole mesh is not tried as either: R14's order tried it first.
//! - **The body** is the assembly evaluated bottom up, each join one Boolean
//!   ([`scx_boolean::boolean`]: union or difference), then [`prove_fit`] against the whole
//!   mesh: the one proof, and the result's. Every step before it can only decline; the
//!   proof alone accepts.
//! - **"Not this form" is typed** ([`NotMixed`], R14); a Boolean that refuses or fails on
//!   an assembly declines it ([`NotMixed::Join`]), since the cut, not the mesh, proposed
//!   it. The budget and stop end the operation.
//!
//! Units of work charged: one per triangle tested while growing regions, per boundary
//! side chained, per triangle flooded and cut, the triangulation's own, and those of the
//! pieces' recognisers, the Booleans and the proof.

use scx_brep::{Brep, Changes};
use std::borrow::Cow;
use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Outcome};
use scx_make::Span;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::cdt::{CdtError, triangulate};

use crate::distance::{Fit, Proof, prove_fit};
use crate::error::{MeshError, MeshRefusal};
use crate::extrusion::{NotExtrusion, Recognised, extrusion_unproven, hint};
use crate::faceted::{NONE, neighbours, sides};
use crate::mesh::TriMesh;
use crate::parts::{Cut, MAX_ATTEMPTS, MAX_DEPTH, MAX_TRIANGLES, pieces};
use crate::revolution::{NotRevolution, revolution_unproven};

/// A mesh recognised as a mixed body.
#[derive(Debug, Clone)]
pub struct Mixed {
    /// The assembly's body.
    pub body: Brep,
    /// The pieces and how they were joined.
    pub assembly: Assembly,
    /// The two-sided proof of [`Mixed::body`] against the whole mesh: [`Proof::Proven`]
    /// within the fit, or [`Proof::Unproven`], stating no deviation.
    pub proof: Proof,
}

impl Outcome for Mixed {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// How a mixed body is put together: a piece, or a feature joined to a base.
#[derive(Debug, Clone)]
pub enum Assembly {
    /// One piece of the mesh, recognised.
    Piece(MixedPiece),
    /// A feature joined to a base: cut apart along a hole of one of the base's planar faces.
    Joined {
        /// The side holding the planar face.
        base: Box<Assembly>,
        /// The side beyond the hole's rim.
        feature: Box<Assembly>,
        /// Whether the feature is added to the base or removed from it.
        join: Join,
        /// The plane of the rim (the planar face's): the base lies on its negative side
        /// where the feature is added, on its positive side where it is removed.
        cut: Cut,
    },
}

/// How a feature is joined to its base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Join {
    /// Added (a union): a boss.
    Add,
    /// Removed (a difference): a dimple or pocket.
    Remove,
}

/// One piece of a mixed body.
#[derive(Debug, Clone)]
pub struct MixedPiece {
    /// The piece's exact body: a prism or a solid of revolution.
    pub body: Brep,
    /// What it was recognised as.
    pub form: PieceForm,
}

/// What a piece of a mixed body was recognised as.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PieceForm {
    /// A prism of lines and arcs (ME4).
    Extrusion {
        /// The profile's plane: the regions lie in its `x, y` plane, the prism along z.
        frame: Frame,
        /// The cap heights along the frame's z axis.
        span: Span,
    },
    /// A solid of revolution (`ME6q`).
    Revolution {
        /// The profile's frame: the axis is its y axis through its origin.
        frame: Frame,
    },
}

/// Why a mesh is not a mixed body: the first reason met in the search's order (R14).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotMixed {
    /// No planar region has a hole whose rim separates the mesh.
    NoHole,
    /// A piece is neither an extrusion nor a solid of revolution, and is not cut further.
    Piece {
        /// Why it is not an extrusion (for its axis of largest area).
        extrusion: NotExtrusion,
        /// Why it is not a solid of revolution (for its first axis).
        revolution: NotRevolution,
    },
    /// A rim could not be capped (the triangulation refused it).
    Cap(CdtError),
    /// A side, once capped, is not one closed manifold mesh.
    Half(MeshRefusal),
    /// A side encloses no volume, or the base's side encloses negative volume.
    Inside,
    /// A piece is still not recognised after [`MAX_DEPTH`] cuts.
    Depth,
    /// [`MAX_ATTEMPTS`] cuts were tried.
    Attempts,
    /// A Boolean joining two pieces refused or failed.
    Join(BooleanError),
    /// The assembly lies farther than the fit from the mesh (ME11).
    Exceeds {
        /// A certified lower bound above the deviation.
        at_least: Length,
    },
}

/// The mesh as pieces cut along its planar faces' holes, each an extrusion or a solid of
/// revolution, joined by Booleans and accepted by the two-sided proof (research 78
/// ME-mix). The whole is not tried as one piece (see the module).
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a deviation below the resolution or not
///   finite; the mesh's own refusals when it is not closed;
///   [`MeshRefusal::TooManyTriangles`] for more than [`MAX_TRIANGLES`].
/// - [`MeshError::Exhausted`] when the budget runs out before the form is decided, and
///   [`MeshError::Stopped`] for a stop; those of the recognisers and of [`prove_fit`].
pub fn mixed(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<Recognised<Mixed, NotMixed>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let triangles = mesh.triangles().len();
    if triangles > MAX_TRIANGLES {
        return Err(MeshError::Refused(MeshRefusal::TooManyTriangles {
            triangles,
        }));
    }
    let mut budget = cx.budget();
    mixed_on(mesh, fit, cx, &mut budget)
}

/// [`mixed`] of a closed mesh within [`MAX_TRIANGLES`] and a checked fit, charged to
/// `budget`.
pub(crate) fn mixed_on(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Mixed, NotMixed>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut search = Search {
        fit,
        zone,
        budget,
        attempts: 0,
        first: None,
    };
    let Some(assembly) = search.split(mesh, 0, cx)? else {
        let why = search.first.unwrap_or(NotMixed::NoHole);
        return Ok(Recognised::NotRecognised { why });
    };
    let body = match evaluate(&assembly, cx, budget)? {
        Ok(b) => b,
        Err(why) => return Ok(Recognised::NotRecognised { why }),
    };
    let proof = prove_fit(mesh, &body, fit, cx.doc, budget, cx.stop)?;
    if let Proof::Exceeds { at_least } = proof {
        return Ok(Recognised::NotRecognised {
            why: NotMixed::Exceeds { at_least },
        });
    }
    Ok(Recognised::Found(Mixed {
        body,
        assembly,
        proof,
    }))
}

/// The search's state: the fit, the resolution, the one budget, the cuts tried and the
/// first reason met.
struct Search<'b> {
    fit: Fit,
    zone: f64,
    budget: &'b mut Budget,
    attempts: usize,
    first: Option<NotMixed>,
}

impl Search<'_> {
    fn note(&mut self, why: NotMixed) {
        self.first.get_or_insert(why);
    }

    /// `mesh`, made by `depth` cuts, as an assembly: itself when `depth > 0` and it is one
    /// piece, else cut along a hole. `None` when no cut within the limits gives pieces.
    fn split(
        &mut self,
        mesh: &TriMesh,
        depth: usize,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Assembly>, MeshError> {
        poll(cx.stop)?;
        if depth > 0 {
            let extrusion = match extrusion_unproven(mesh, self.fit, cx, self.budget)? {
                Recognised::Found(s) => {
                    return Ok(Some(Assembly::Piece(MixedPiece {
                        body: s.made.body,
                        form: PieceForm::Extrusion {
                            frame: s.frame,
                            span: s.span,
                        },
                    })));
                }
                Recognised::NotRecognised { why } => why,
            };
            let revolution = match revolution_unproven(mesh, self.fit, cx, self.budget)? {
                Recognised::Found(t) => {
                    return Ok(Some(Assembly::Piece(MixedPiece {
                        body: t.made.body,
                        form: PieceForm::Revolution { frame: t.frame },
                    })));
                }
                Recognised::NotRecognised { why } => why,
            };
            self.note(NotMixed::Piece {
                extrusion,
                revolution,
            });
        }
        if depth >= MAX_DEPTH {
            self.note(NotMixed::Depth);
            return Ok(None);
        }
        let near = neighbours(mesh);
        let holes = holes(mesh, &near, self.zone, self.budget, cx.stop)?;
        if holes.is_empty() {
            self.note(NotMixed::NoHole);
            return Ok(None);
        }
        // Whether a cut along an earlier hole failed: a cut kept after one owes ScxRetry.
        let mut passed_over = false;
        for hole in &holes {
            if self.attempts >= MAX_ATTEMPTS {
                self.note(NotMixed::Attempts);
                return Ok(None);
            }
            self.attempts += 1;
            let (base, feature, join) = match sever(mesh, &near, hole, self.budget, cx.stop)? {
                Ok(s) => s,
                Err(why) => {
                    self.note(why);
                    passed_over = true;
                    continue;
                }
            };
            let Some(base) = self.split(&base, depth + 1, cx)? else {
                passed_over = true;
                continue;
            };
            let Some(feature) = self.split(&feature, depth + 1, cx)? else {
                passed_over = true;
                continue;
            };
            if passed_over {
                // Owed::ScxRetry (PF1227, G10): scx's own search, which the pin does not have
                // (native::difference takes no cut search): the cut along an earlier hole was
                // refused or its halves not recognised, and this hole's cut is kept instead.
                // Kept: which hole cuts is not known before cutting; the fit proof alone
                // accepts the assembly.
                cx.scratch.owe(Owed::ScxRetry, None);
            }
            return Ok(Some(Assembly::Joined {
                base: Box::new(base),
                feature: Box::new(feature),
                join,
                cut: Cut {
                    normal: hole.normal,
                    height: Length::from_mm(hole.height),
                },
            }));
        }
        Ok(None)
    }
}

fn charge(budget: &mut Budget, work: usize) -> Result<(), MeshError> {
    budget.charge(work as u64).map_err(MeshError::Exhausted)
}

fn poll(stop: &Stop) -> Result<(), MeshError> {
    stop.check().map_err(|_| MeshError::Stopped)
}

fn point(mesh: &TriMesh, v: u32) -> Point3 {
    mesh.positions()
        .get(v as usize)
        .copied()
        .unwrap_or(Point3::ORIGIN)
}

fn corners(mesh: &TriMesh, t: u32) -> Option<[u32; 3]> {
    mesh.triangles().get(t as usize).map(|c| c.map(|v| v.0))
}

/// A hole of a planar region: its plane, its rim (the region's boundary sides, in the
/// region triangles' direction), a triangle of the region and the area it encloses.
struct Hole {
    normal: Vec3,
    height: f64,
    origin: Point3,
    rim: Vec<(u32, u32)>,
    seed: u32,
    area: f64,
}

/// The holes of the planar regions of `mesh`, largest enclosed area first (ties in region
/// then loop order).
fn holes(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Hole>, MeshError> {
    poll(stop)?;
    let n_tris = mesh.triangles().len();
    let mut region = vec![NONE; n_tris];
    let mut out = Vec::new();
    let mut stack = Vec::new();
    let mut members = Vec::new();
    for seed in 0..u32::try_from(n_tris).unwrap_or(u32::MAX) {
        if region.get(seed as usize) != Some(&NONE) {
            continue;
        }
        let Some([a, b, c]) = corners(mesh, seed).map(|t| t.map(|v| point(mesh, v))) else {
            continue;
        };
        let Some((_, unit)) = (b - a).cross(c - a).length_and_unit() else {
            if let Some(slot) = region.get_mut(seed as usize) {
                *slot = seed;
            }
            continue;
        };
        let normal = unit.as_vec();
        let on = |p: Point3| (p - a).dot(normal).abs() <= zone;
        members.clear();
        stack.clear();
        stack.push(seed);
        if let Some(slot) = region.get_mut(seed as usize) {
            *slot = seed;
        }
        while let Some(t) = stack.pop() {
            members.push(t);
            for &u in near.get(t as usize).into_iter().flatten() {
                if region.get(u as usize) != Some(&NONE) {
                    continue;
                }
                charge(budget, 1)?;
                let Some(c) = corners(mesh, u) else { continue };
                if c.iter().all(|&v| on(point(mesh, v))) {
                    if let Some(slot) = region.get_mut(u as usize) {
                        *slot = seed;
                    }
                    stack.push(u);
                }
            }
        }
        if members.len() < 2 {
            continue;
        }
        region_holes(
            mesh, near, &region, seed, &members, a, normal, budget, &mut out,
        )?;
    }
    // Stable: equal areas keep region and loop order.
    out.sort_by(|x, y| y.area.total_cmp(&x.area));
    Ok(out)
}

/// The holes of the region `id` (its triangles `members`, its plane through `origin`
/// along `normal`), pushed to `out`. A region whose boundary passes a vertex twice gives
/// none.
#[allow(clippy::too_many_arguments)]
fn region_holes(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    region: &[u32],
    id: u32,
    members: &[u32],
    origin: Point3,
    normal: Vec3,
    budget: &mut Budget,
    out: &mut Vec<Hole>,
) -> Result<(), MeshError> {
    let mut boundary: Vec<(u32, u32)> = Vec::new();
    for &t in members {
        let Some(tri) = mesh.triangles().get(t as usize) else {
            continue;
        };
        for (k, (a, b)) in sides(tri).into_iter().enumerate() {
            let other = near
                .get(t as usize)
                .and_then(|n| n.get(k))
                .copied()
                .unwrap_or(NONE);
            if region.get(other as usize) != Some(&id) {
                boundary.push((a.0, b.0));
            }
        }
    }
    charge(budget, boundary.len())?;
    boundary.sort_unstable();
    if boundary
        .windows(2)
        .any(|w| matches!(w, [x, y] if x.0 == y.0))
    {
        return Ok(());
    }
    let Some(frame) = Frame::new(origin, normal, hint(normal)) else {
        return Ok(());
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let flat = |v: u32| {
        let d = point(mesh, v) - origin;
        Point2::new(d.dot(x), d.dot(y))
    };
    let seed = members.first().copied().unwrap_or(id);
    let mut used = vec![false; boundary.len()];
    for start in 0..boundary.len() {
        if used.get(start) != Some(&false) {
            continue;
        }
        let mut rim = Vec::new();
        let mut i = start;
        let mut closed = false;
        while let (Some(&(a, b)), Some(false)) = (boundary.get(i), used.get(i).copied()) {
            if let Some(u) = used.get_mut(i) {
                *u = true;
            }
            rim.push((a, b));
            match boundary.binary_search_by(|e| e.0.cmp(&b)) {
                Ok(j) if j == start => {
                    closed = true;
                    break;
                }
                Ok(j) => i = j,
                Err(_) => break,
            }
        }
        if !closed {
            continue;
        }
        // Twice the signed area about the normal: a hole turns clockwise.
        let twice: f64 = rim
            .iter()
            .map(|&(a, b)| {
                let (p, q) = (flat(a), flat(b));
                p.x * q.y - q.x * p.y
            })
            .sum();
        if twice < 0.0 {
            out.push(Hole {
                normal,
                height: origin.to_vec().dot(normal),
                origin,
                rim,
                seed,
                area: -0.5 * twice,
            });
        }
    }
    Ok(())
}

/// `mesh` cut along `hole`'s rim, both sides capped: the base's side (holding the planar
/// region), the feature's side as a solid, and whether the feature is added or removed.
/// Or why the cut gives no pieces.
fn sever(
    mesh: &TriMesh,
    near: &[[u32; 3]],
    hole: &Hole,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(TriMesh, TriMesh, Join), NotMixed>, MeshError> {
    poll(stop)?;
    let tris = mesh.triangles();
    charge(budget, tris.len())?;
    let rim: BTreeSet<(u32, u32)> = hole
        .rim
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();
    let mut base = vec![false; tris.len()];
    let mut stack = vec![hole.seed];
    if let Some(s) = base.get_mut(hole.seed as usize) {
        *s = true;
    }
    while let Some(t) = stack.pop() {
        let Some(tri) = tris.get(t as usize) else {
            continue;
        };
        for (k, (a, b)) in sides(tri).into_iter().enumerate() {
            if rim.contains(&(a.0.min(b.0), a.0.max(b.0))) {
                continue;
            }
            let u = near
                .get(t as usize)
                .and_then(|n| n.get(k))
                .copied()
                .unwrap_or(NONE);
            if let Some(s) = base.get_mut(u as usize)
                && !*s
            {
                *s = true;
                stack.push(u);
            }
        }
    }
    if base.iter().all(|&b| b) {
        return Ok(Err(NotMixed::NoHole));
    }
    // The cap: the rim's vertices in the plane's frame, triangulated once.
    let Some(frame) = Frame::new(hole.origin, hole.normal, hint(hole.normal)) else {
        return Ok(Err(NotMixed::NoHole));
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let ends: Vec<u32> = hole.rim.iter().map(|&(a, _)| a).collect();
    let flat: Vec<Point2> = ends
        .iter()
        .map(|&v| {
            let d = point(mesh, v) - hole.origin;
            Point2::new(d.dot(x), d.dot(y))
        })
        .collect();
    let count = u32::try_from(ends.len()).unwrap_or(u32::MAX);
    let segments: Vec<[u32; 2]> = (0..count).map(|i| [i, (i + 1) % count]).collect();
    let cap = match triangulate(&flat, &segments, budget) {
        Ok(t) => t,
        Err(CdtError::Exhausted(e)) => return Err(MeshError::Exhausted(e)),
        Err(e) => return Ok(Err(NotMixed::Cap(e))),
    };
    let (mut lower, mut upper): (Vec<[u32; 3]>, Vec<[u32; 3]>) = (Vec::new(), Vec::new());
    for (t, &on_base) in tris.iter().zip(&base) {
        let v = t.map(|c| c.0);
        if on_base {
            lower.push(v);
        } else {
            upper.push(v);
        }
    }
    for t in cap {
        let [a, b, c] = t.map(|i| ends.get(i as usize).copied().unwrap_or(0));
        // Counter-clockwise about the normal: the region's own way, closing the base.
        lower.push([a, b, c]);
        upper.push([a, c, b]);
    }
    let base_volume = volume(mesh.positions(), &lower);
    let feature_volume = volume(mesh.positions(), &upper);
    if !(base_volume > 0.0 && feature_volume != 0.0 && feature_volume.is_finite()) {
        return Ok(Err(NotMixed::Inside));
    }
    let join = if feature_volume > 0.0 {
        Join::Add
    } else {
        for t in &mut upper {
            t.swap(1, 2);
        }
        Join::Remove
    };
    let one = |half: &[[u32; 3]]| match pieces(mesh.positions(), half, mesh.accuracy()) {
        Ok(mut p) if p.len() == 1 => Ok(p.pop().map(Ok)),
        Ok(_) => Ok(None),
        Err(MeshError::Refused(r)) => Ok(Some(Err(r))),
        Err(e) => Err(e),
    };
    let (Some(b), Some(f)) = (one(&lower)?, one(&upper)?) else {
        return Ok(Err(NotMixed::Inside));
    };
    match (b, f) {
        (Ok(b), Ok(f)) => Ok(Ok((b, f, join))),
        (Err(r), _) | (_, Err(r)) => Ok(Err(NotMixed::Half(r))),
    }
}

/// The signed volume `triangles` enclose (over `positions`), from the first corner of the
/// first triangle.
fn volume(positions: &[Point3], triangles: &[[u32; 3]]) -> f64 {
    let at = |v: u32| positions.get(v as usize).copied().unwrap_or(Point3::ORIGIN);
    let Some(base) = triangles.first().map(|t| at(t[0])) else {
        return 0.0;
    };
    triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| at(v) - base);
            a.dot(b.cross(c))
        })
        .sum::<f64>()
        / 6.0
}

/// The assembly's body, each join one Boolean charged to `budget`; a Boolean that refuses
/// or fails declines the assembly.
fn evaluate(
    assembly: &Assembly,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Result<Brep, NotMixed>, MeshError> {
    match assembly {
        Assembly::Piece(p) => Ok(Ok(p.body.clone())),
        Assembly::Joined {
            base,
            feature,
            join,
            ..
        } => {
            let a = match evaluate(base, cx, budget)? {
                Ok(b) => b,
                Err(why) => return Ok(Err(why)),
            };
            let b = match evaluate(feature, cx, budget)? {
                Ok(b) => b,
                Err(why) => return Ok(Err(why)),
            };
            let op = match join {
                Join::Add => BooleanOp::Union,
                Join::Remove => BooleanOp::Subtract,
            };
            poll(cx.stop)?;
            let settings = cx.settings.with_budget(budget.remaining());
            let done = {
                let mut step = Cx::new(cx.doc, &settings, cx.scratch, cx.stop, cx.trace);
                boolean(&a, &b, op, &mut step)
            };
            match done {
                Ok(d) => {
                    charge(budget, usize::try_from(d.report.work).unwrap_or(usize::MAX))?;
                    Ok(Ok(d.body))
                }
                Err(BooleanError::Exhausted { .. }) => Err(MeshError::Exhausted(Exhausted {
                    limit: budget.limit(),
                })),
                Err(BooleanError::Cancelled) => Err(MeshError::Stopped),
                Err(e) => Ok(Err(NotMixed::Join(e))),
            }
        }
    }
}
