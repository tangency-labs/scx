// Written for solidcorex. Apache-2.0.
//! [`is_seam`]: whether an edge is a seam of a curved surface, the pin's `topo::is_seam`
//! (SolidCraft-at-pin `kernel-solidcore/src/topo.rs`, with `cad_geom::surf::Surf::same`), one
//! half of the blend visibility rule ([`hidden_join`](crate::hidden_join), row PF5574).
//!
//! **The pin's rule.** An edge is a seam when one curved face meets itself across it (a whole
//! turn of a cylinder, its seam used twice), or when its two faces are not planes and lie on
//! one surface with one outward side ([`Outward::same`]) within the body's surface tolerance
//! ([`surface_tol`]). A seam is decided apart from smoothness and from authored splits: a Split
//! Face line across a cylinder is still a seam of it.
//!
//! **One surface.** Two analytic faces are one surface when their kinds match and their axes,
//! centres and sizes agree within the tolerance, the outward side alike (the pin's
//! `Surf::same`, ported constant for constant). Two faces neither analytic (NURBS, procedural)
//! are one surface when their surfaces are equal. The pin also compares two surfaces of
//! revolution or rational splines by their profiles (`face_surface::same_revolution`); that
//! comparison is not ported, so two such faces on equal profiles but stored apart read as two
//! surfaces here.

use scx_brep::{Brep, Face, FaceId};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::datum::{Analytic, analytic_of};

use crate::face_pair::material_sense;

/// The pin's `Surf::same` parallel test: two unit axes or normals are one line when their dot
/// is over `1 - 1e-9` (`cad_geom` `surf.rs`).
const PARALLEL: f64 = 1.0 - 1e-9;

/// The pin's cone half-angle agreement, radians (`cad_geom` `surf.rs`, `Surf::same`).
const HALF_ANGLE: f64 = 1e-9;

/// How far apart two faces' surfaces may be and still be one surface: ten times the larger of
/// 1e-4 of the body's size and 1e-6 (the pin's `topo::surface_tol`), the size being the
/// diagonal of the box of its vertices (the pin's `Body::size`; 1 for a body with none).
fn surface_tol(body: &Brep) -> f64 {
    let size = Extent3d::hull(body.vertices().map(scx_brep::Vertex::point))
        .map(|b| b.max().distance(b.min()))
        .filter(|d| d.is_finite() && *d > 0.0)
        .unwrap_or(1.0);
    (size * 1e-4).max(1e-6) * 10.0
}

/// Whether the edge between faces `a` and `b` (the same face for one that meets itself) is a
/// seam of a curved surface (the module docs), within [`surface_tol`] (measured only for two
/// analytic faces).
pub(crate) fn is_seam(body: &Brep, [a, b]: [FaceId; 2]) -> bool {
    let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
        return false;
    };
    if matches!(fa.surface(), Surface::Plane(_)) {
        return false;
    }
    if a == b {
        return true;
    }
    match (Outward::of(fa), Outward::of(fb)) {
        (Some(x), Some(y)) => x.same(&y, surface_tol(body)),
        (None, None) => fa.surface() == fb.surface(),
        _ => false,
    }
}

/// Whether two analytic surfaces, each with the sign that turns its natural normal out of the
/// material ([`material_sense`]), are one with one outward side within [`surface_tol`].
pub(crate) fn one_side_out(body: &Brep, [a, b]: [(&Surface, f64); 2]) -> bool {
    match (Outward::on(a.0, a.1), Outward::on(b.0, b.1)) {
        (Some(x), Some(y)) => x.same(&y, surface_tol(body)),
        _ => false,
    }
}

/// The analytic surface a face lies on with its outward side (the pin's `cad_geom::surf::Surf`):
/// a plane by its outward normal and offset, a cylinder, cone or torus by its axis, a sphere by
/// its centre, each `convex` when the outward normal points away from the axis or centre.
#[derive(Debug, Clone, Copy)]
enum Outward {
    Plane {
        n: Vec3,
        d: f64,
    },
    Cylinder {
        o: Point3,
        a: Vec3,
        r: f64,
        convex: bool,
    },
    Sphere {
        c: Point3,
        r: f64,
        convex: bool,
    },
    /// Apex, unit axis into the cone, half-angle (positive).
    Cone {
        v: Point3,
        a: Vec3,
        half: f64,
        convex: bool,
    },
    /// The tube's centre circle about `o` along `a` (height 0: scx's torus is centred on its
    /// frame's origin), radius `big`; tube radius `r`.
    Torus {
        o: Point3,
        a: Vec3,
        big: f64,
        r: f64,
        convex: bool,
    },
}

impl Outward {
    /// Face `f`'s surface with its outward side; `None` for a NURBS or procedural face, or one
    /// with material on both sides or neither (no outward side).
    fn of(f: Face<'_>) -> Option<Self> {
        Self::on(f.surface(), material_sense(f)?)
    }

    /// `surface` with the side out that `out`, the sign that turns its natural normal out of the
    /// material, says; `None` for a NURBS or procedural one.
    fn on(surface: &Surface, out: f64) -> Option<Self> {
        // the curved kinds' natural normal is away from their axis or centre for a forward
        // sense (scx-surface's `normal`s)
        let convex = |sign: f64| sign * out > 0.0;
        let axis = |frame: &Frame| (frame.origin(), frame.z().as_vec());
        Some(match surface {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec() * out;
                Self::Plane {
                    n,
                    d: n.dot(p.frame().origin().to_vec()),
                }
            }
            Surface::Cylinder(c) => {
                let (o, a) = axis(c.frame());
                Self::Cylinder {
                    o,
                    a,
                    r: c.radius().mm(),
                    convex: convex(c.sense().sign()),
                }
            }
            Surface::Sphere(s) => Self::Sphere {
                c: s.frame().origin(),
                r: s.radius().mm(),
                convex: convex(s.sense().sign()),
            },
            Surface::Cone(k) => {
                // the pin's `Surf::cone`: the apex where the radius runs out, the axis into
                // the cone, both read along the kind's axis (frame z times its sense: a
                // reflected cone keeps its frame z and reverses its sense)
                let Ok(Analytic::Cone {
                    apex,
                    axis: into,
                    half_angle,
                }) = analytic_of(surface)
                else {
                    return None;
                };
                Self::Cone {
                    v: apex,
                    a: into.as_vec(),
                    half: half_angle,
                    convex: convex(k.sense().sign()),
                }
            }
            Surface::Torus(t) => {
                let (o, a) = axis(t.frame());
                Self::Torus {
                    o,
                    a,
                    big: t.major().mm(),
                    r: t.minor().mm(),
                    convex: convex(t.sense().sign()),
                }
            }
            // NURBS and procedural: free-form, no analytic surface
            _ => return None,
        })
    }

    /// Whether `other` is this surface with the same outward side within `tol` (the pin's
    /// `Surf::same`, test for test).
    fn same(&self, other: &Self, tol: f64) -> bool {
        match (*self, *other) {
            (Self::Plane { n, d }, Self::Plane { n: m, d: e }) => {
                n.dot(m) > PARALLEL && (d - e).abs() < tol
            }
            (
                Self::Cylinder { o, a, r, convex },
                Self::Cylinder {
                    o: o2,
                    a: a2,
                    r: r2,
                    convex: c2,
                },
            ) => {
                let off = o2 - o;
                a.dot(a2).abs() > PARALLEL
                    && (r - r2).abs() < tol
                    && convex == c2
                    && (off - a * off.dot(a)).length() < tol
            }
            (
                Self::Sphere { c, r, convex },
                Self::Sphere {
                    c: c2,
                    r: r2,
                    convex: k2,
                },
            ) => c.distance(c2) < tol && (r - r2).abs() < tol && convex == k2,
            (
                Self::Cone { v, a, half, convex },
                Self::Cone {
                    v: v2,
                    a: a2,
                    half: h2,
                    convex: k2,
                },
            ) => {
                v.distance(v2) < tol
                    && a.dot(a2) > PARALLEL
                    && (half - h2).abs() < HALF_ANGLE
                    && convex == k2
            }
            (
                Self::Torus {
                    o,
                    a,
                    big,
                    r,
                    convex,
                },
                Self::Torus {
                    o: o2,
                    a: a2,
                    big: b2,
                    r: r2,
                    convex: k2,
                },
            ) => {
                o.distance(o2) < tol
                    && a.dot(a2).abs() > PARALLEL
                    && (big - b2).abs() < tol
                    && (r - r2).abs() < tol
                    && convex == k2
            }
            _ => false,
        }
    }
}
