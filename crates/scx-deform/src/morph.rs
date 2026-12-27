// Written for solidcorex. Apache-2.0.
//! A body moved by a surface-to-surface morph (the pin's #22231 `deform::surface_map` and
//! `deform::brep`): space is carried from a base surface onto a control surface, and the
//! body's faces and edges are fitted again to the moved points.
//!
//! **The map** ([`SurfaceMorph`]). A point `P` goes to its base parameter `uv_b`, by the
//! base surface's nearest point ([`Projection::Normal`], the certified global inversion,
//! clamped into the base domain) or along a direction ([`Projection::Along`], the pin's grid
//! seed and Newton steps, refused where the line misses). `uv_b`, normalised over the base
//! domain, is swapped and flipped by the [`UvMatch`] and read on the control domain as
//! `uv_c`. With `B = S_b(uv_b)`, `C = S_c(uv_c)` and the reference faces' outward normals
//! `n_b`, `n_c`, [`Carry::NormalToNormal`] sends `P` to `C + n_c h + r`, where `w` is `n_b`
//! (or the direction), `h = (P - B) . w` and `r = (P - B) - w h` (the part a clamp leaves);
//! [`Carry::Translate`] sends it to `C + (P - B)`. The result is `P + scale (M - P)`.
//!
//! **The body** ([`morph`]). The topology and ids are kept. A zero scale is the body itself.
//! Where the map is one rigid motion over the body's box (an identical base and control,
//! under a direction only for [`Carry::Translate`] and where the map over the whole box is
//! enclosed, or plane to plane inside the domain with matching frames) the body moves by that
//! [`Affine`] and keeps its exact kinds, as the pin's `exact_rigid_matrix`. Otherwise, as
//! the pin's `deform_brep`:
//!
//! - **Vertices** are mapped.
//! - **Faces.** Each chosen face's surface is the cubic interpolant of the moved points of
//!   a uniform grid over the face's uv box, `5 x 5` refined `n -> 2n - 1` to 65 in the
//!   directions whose midpoints miss, until every cell's midpoints lie within a quarter of
//!   the aim. The uv is kept, so `S'(p(t))` stays on `M(S(p(t))) = M(C(t))`: the pcurves
//!   are kept.
//! - **Edges.** Each moved edge's curve is the cubic interpolant at the same parameter of
//!   9 to 65 moved points, its ends the moved vertices, checked at every span's midpoint
//!   the same way.
//! - **Partial selection.** Only the chosen faces move. An edge they share with a face not
//!   chosen must stay within the aim at samples (else [`MorphRefusal::Tears`]) and is
//!   kept, as is every vertex on an edge of a face not chosen.
//! - **Certificates.** Once a grid passes at its midpoints, the fit is proved as the pin's
//!   `certify_surface_fit` and `certify_curve_fit`: over each cell (span) the map's
//!   Jacobian is enclosed and the mean-value form `|M(m) - S'(m)| + |(S'_u - J S_u) du| +
//!   |(S'_v - J S_v) dv|` bounds the miss; a cell that fails is cut in four (two), at most
//!   10 deep and 65 536 cells (4 096 spans), breadth first. A cell whose midpoint misses
//!   grows the grid; a fit the caps cannot prove keeps its sampled miss. The map's foot is
//!   proved by Krawczyk over the base (or by interval frame dots along a direction) and
//!   proved the only one: every other piece of the base domain is ruled out by distance,
//!   by the sign of the gradient where no minimum can lie, or by a Krawczyk step whose
//!   zeros lie in the proved box. A foot on or past the rim of a curved base is not proved.
//!   A kept edge is proved within the aim the same way, its tear refused where proved.
//! - **Accuracy.** Each kept pcurve's gap on the new surface is bracketed by
//!   [`pcurve_edge_gap`] against the larger of its sampled gap and the sum of the face's
//!   and edge's fit misses and the use's old bound, then against the aim; the use's bound
//!   is the first allowance it is proved within (past the first, the bracket's upper end),
//!   the edge's accuracy the largest over its uses. Where the fits, the edge and the gap are all
//!   proved the bound is [`Basis::Certified`] (an interval [`Claim::PcurveOnSurface`],
//!   joined with the old bound's basis); otherwise it is the sampled gap,
//!   [`Basis::Sampled`] owing [`Owed::MorphFit`]. A gap proved past the aim, or sampled
//!   past it, is refused, as the pin's.
//! - **Orientation.** A closed shell that turns inside out or collapses is refused by
//!   [`Draft::finish`](scx_brep::Draft)'s orientation check ([`MorphRefusal::Inverted`]),
//!   the pin's volume sign.

use core::fmt;
use std::collections::VecDeque;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId, FaceSide, FinishCause, ShellId, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::End;
use scx_nurbs_surface::Net;
use scx_surface::{Aim, GapError, Inversion, Short, Surface, SurfaceError, pcurve_edge_gap};

use crate::NoItems;

mod enclose;

use enclose::{Jacobian, Lack, Sole, jet1_at, lift};

/// The largest grid side and curve sample count (the pin's `MAX_SAMPLES`).
const MAX_SAMPLES: usize = 65;
/// Samples per use when reading a pcurve's gap, and per edge when checking it stays.
const GAP_SAMPLES: usize = 17;
/// The grid side of the directional projection's seed (the pin's `N + 1`).
const ALONG_SEED: usize = 10;
/// The directional projection's Newton steps.
const ALONG_STEPS: usize = 24;
/// The most cells a surface fit's certificate inspects (the pin's 65 536).
const CERT_CELLS: usize = 65_536;
/// The most spans a curve's certificate inspects (the pin's 4 096).
const CERT_SPANS: usize = 4_096;
/// How many times a certificate's cell or span is cut in two (the pin's 10).
const CERT_DEPTH: usize = 10;

/// How a point finds its parameter on the base surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Projection {
    /// The base surface's nearest point, clamped into the base domain.
    Normal,
    /// Along `direction`: the point of the base surface on the line through the point,
    /// found within `within` of the line, else refused ([`MorphRefusal::Miss`]).
    Along {
        /// The direction.
        direction: UnitVec3,
        /// How near the line the found point must be.
        within: Length,
    },
}

/// How the offset from the base surface is carried to the control surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Carry {
    /// The signed distance along the base normal (or the direction) goes along the control
    /// surface's normal.
    NormalToNormal,
    /// The offset `P - B` is kept as a vector.
    Translate,
}

/// How the normalised base parameter is read on the control: swapped first, then each
/// coordinate flipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UvMatch {
    /// Swap `u` and `v`.
    pub swap: bool,
    /// Reverse `u`.
    pub flip_u: bool,
    /// Reverse `v`.
    pub flip_v: bool,
}

impl UvMatch {
    /// The parameters as they are.
    pub const SAME: Self = Self {
        swap: false,
        flip_u: false,
        flip_v: false,
    };
}

/// The unit vector along `d`, scaled first so that a tiny or huge finite vector has one
/// (the pin's `normalize_direction`); `None` for a zero or not finite vector.
#[must_use]
pub fn direction(d: Vec3) -> Option<UnitVec3> {
    if !(d.x.is_finite() && d.y.is_finite() && d.z.is_finite()) {
        return None;
    }
    let m = d.x.abs().max(d.y.abs()).max(d.z.abs());
    if m == 0.0 {
        return None;
    }
    Vec3::new(d.x / m, d.y / m, d.z / m).normalized()
}

/// A reference surface: the surface, the uv domain the morph normalises over, and whether
/// its outward side is its natural normal's.
#[derive(Debug, Clone, PartialEq)]
pub struct Reference {
    surface: Surface,
    domain: Extent2d,
    forward: bool,
}

impl Reference {
    /// `surface` over `domain`, its outward normal the natural one when `forward`.
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::DegenerateDomain`] for a domain not finite or thinner than `1e-12`.
    pub fn new(surface: Surface, domain: Extent2d, forward: bool) -> Result<Self, MorphRefusal> {
        let s = domain.size();
        if !(s.x.is_finite() && s.y.is_finite() && s.x > 1e-12 && s.y > 1e-12) {
            return Err(MorphRefusal::DegenerateDomain);
        }
        Ok(Self {
            surface,
            domain,
            forward,
        })
    }

    /// The face `face` of `body`: its surface over its uv box, forward unless its front is
    /// material and its back is not (the pin's face use orientation).
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::NoFace`], [`MorphRefusal::NoDomain`] where the uv box is unbounded
    /// or cannot be enclosed, and as [`Reference::new`].
    pub fn of_face(body: &Brep, face: FaceId) -> Result<Self, MorphRefusal> {
        let f = body.face(face).ok_or(MorphRefusal::NoFace { face })?;
        let domain = f.uv_box().ok_or(MorphRefusal::NoDomain { face })?;
        let solid = |side| f.shell(side).region().is_solid();
        let forward = !solid(FaceSide::Front) || solid(FaceSide::Back);
        Self::new(f.surface().clone(), domain, forward)
    }

    /// The surface.
    #[must_use]
    pub const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The uv domain.
    #[must_use]
    pub const fn domain(&self) -> Extent2d {
        self.domain
    }

    /// The outward unit normal at `uv`.
    fn normal(&self, uv: Point2) -> Result<Vec3, MorphError> {
        let n = self
            .surface
            .normal(uv, [Approach::Above; 2])
            .ok_or(MorphError::Refused(MorphRefusal::NoNormal))?
            .as_vec();
        Ok(if self.forward { n } else { -n })
    }
}

/// The surface-to-surface map (module docs).
#[derive(Debug, Clone)]
pub struct SurfaceMorph {
    base: Reference,
    control: Reference,
    projection: Projection,
    carry: Carry,
    uv: UvMatch,
    scale: f64,
}

impl SurfaceMorph {
    /// The map from `base` to `control`, at `scale` (`1` the whole way, `0` the identity).
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::Scale`] for a scale not finite, [`MorphRefusal::Within`] for a
    /// directional projection's `within` not positive and finite.
    pub fn new(
        base: Reference,
        control: Reference,
        projection: Projection,
        carry: Carry,
        uv: UvMatch,
        scale: f64,
    ) -> Result<Self, MorphRefusal> {
        if !scale.is_finite() {
            return Err(MorphRefusal::Scale);
        }
        if let Projection::Along { within, .. } = projection
            && !(within.mm() > 0.0 && within.mm().is_finite())
        {
            return Err(MorphRefusal::Within);
        }
        Ok(Self {
            base,
            control,
            projection,
            carry,
            uv,
            scale,
        })
    }

    /// The scale.
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// The image of `p`.
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::NotFinite`] for a point or image not finite, [`MorphRefusal::Miss`],
    /// [`MorphRefusal::NoNormal`] where a reference has no normal at the parameter, and the
    /// base inversion's budget, stop and defect.
    pub fn map(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Point3, MorphError> {
        self.map_near(p, &mut None, budget, stop)
    }

    /// [`Self::map`], the base inversion warm-started at `near` and `near` left at its foot.
    fn map_near(
        &self,
        p: Point3,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, MorphError> {
        if !finite(p) {
            return Err(MorphError::Refused(MorphRefusal::NotFinite));
        }
        if self.scale == 0.0 {
            return Ok(p);
        }
        budget.charge(1)?;
        let ub = self.base_uv(p, near, budget, stop)?;
        let uc = self.control_uv(ub);
        let b = self.base.surface.point(ub);
        let c = self.control.surface.point(uc);
        let mapped = match self.carry {
            Carry::Translate => c + (p - b),
            Carry::NormalToNormal => {
                let nb = self.base.normal(ub)?;
                let nc = self.control.normal(uc)?;
                let w = match self.projection {
                    Projection::Normal => nb,
                    Projection::Along { direction, .. } => direction.as_vec(),
                };
                let r = p - b;
                let h = r.dot(w);
                c + nc * h + (r - w * h)
            }
        };
        let out = p + (mapped - p) * self.scale;
        if finite(out) {
            Ok(out)
        } else {
            Err(MorphError::Refused(MorphRefusal::NotFinite))
        }
    }

    fn base_uv(
        &self,
        p: Point3,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2, MorphError> {
        match self.projection {
            Projection::Normal => {
                let dom = &self.base.domain;
                let inv = self
                    .base
                    .surface
                    .invert(p, *near, Some(dom), budget, stop)
                    .map_err(searched)?;
                let (Inversion::Inside(f) | Inversion::Outside(f)) = inv;
                *near = Some(f.at);
                Ok(into_domain(f.at, &self.base.surface, dom))
            }
            Projection::Along { direction, within } => self.along(p, direction, within),
        }
    }

    /// The pin's `project_direction`: the best of a `10 x 10` grid over the base domain by
    /// distance from the line, then Newton steps on the two across-line components, clamped
    /// to the domain; refused unless the end is proved within `within` of the line (an
    /// interval enclosure of its point; the pin's reads it in floating point).
    fn along(&self, p: Point3, d: UnitVec3, within: Length) -> Result<Point2, MorphError> {
        let (e1, e2) = across(d.as_vec());
        let s = &self.base.surface;
        let dom = &self.base.domain;
        let (lo, size) = (dom.min(), dom.size());
        let off = |q: Point3| {
            let r = q - p;
            (r.dot(e1), r.dot(e2))
        };
        let steps = (ALONG_SEED - 1) as f64;
        let mut best = dom.mid();
        let mut best_e = f64::INFINITY;
        for iu in 0..ALONG_SEED {
            let u = lo.x + size.x * (iu as f64 / steps);
            for iv in 0..ALONG_SEED {
                let v = lo.y + size.y * (iv as f64 / steps);
                let (a, b) = off(s.point(Point2::new(u, v)));
                let e = a * a + b * b;
                if e < best_e {
                    best_e = e;
                    best = Point2::new(u, v);
                }
            }
        }
        let mut uv = best;
        for _ in 0..ALONG_STEPS {
            let j = s.jet::<1>(uv, [Approach::Above; 2]);
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                break;
            };
            let (f1, f2) = off(s.point(uv));
            if hypot(f1, f2) <= within.mm() * 1e-3 {
                break;
            }
            let (j11, j12, j21, j22) = (su.dot(e1), sv.dot(e1), su.dot(e2), sv.dot(e2));
            let det = j11 * j22 - j12 * j21;
            if !det.is_finite() || det.abs() <= 1e-24 {
                break;
            }
            let du = -(j22 * f1 - j12 * f2) / det;
            let dv = -(-j21 * f1 + j11 * f2) / det;
            let next = dom.clamp_point(Point2::new(uv.x + du, uv.y + dv));
            let moved = (next.x - uv.x).abs() + (next.y - uv.y).abs();
            uv = next;
            if moved <= 1e-12 * (size.x.abs() + size.y.abs() + 1.0) {
                break;
            }
        }
        // The end, certified: the enclosed point's distance from the line `|(S - P) x d|`.
        let dl = d.as_vec().map(Ivl::from);
        let miss = jet1_at(s, uv.x, uv.y).map(|j| (j.p - lift(p)).cross(dl).norm() / dl.norm());
        if miss.is_some_and(|m| m.is_finite() && m.hi <= within.mm()) {
            Ok(uv)
        } else {
            Err(MorphError::Refused(MorphRefusal::Miss))
        }
    }

    /// The pin's `map_uv`: normalise over the base domain (clamped to `[0, 1]`), swap,
    /// flip, and read on the control domain.
    fn control_uv(&self, uv: Point2) -> Point2 {
        let (b0, bs) = (self.base.domain.min(), self.base.domain.size());
        let mut nu = ((uv.x - b0.x) / bs.x).clamp(0.0, 1.0);
        let mut nv = ((uv.y - b0.y) / bs.y).clamp(0.0, 1.0);
        if self.uv.swap {
            core::mem::swap(&mut nu, &mut nv);
        }
        if self.uv.flip_u {
            nu = 1.0 - nu;
        }
        if self.uv.flip_v {
            nv = 1.0 - nv;
        }
        let (c0, cs) = (self.control.domain.min(), self.control.domain.size());
        Point2::new(c0.x + nu * cs.x, c0.y + nv * cs.y)
    }

    /// The rigid motion the map is over `body` (the pin's `exact_rigid_matrix`): the
    /// identity at zero scale, or for an identical base and control read the same way,
    /// under the nearest-point projection or under a direction whose projection of every
    /// point of `body` is proved (an enclosure of the map over the whole box, the pin's
    /// `enclose_box`); and for two planes whose projection of `body` stays inside the base
    /// domain, a translation where the frames' tangents and the carried normal agree, or at
    /// full scale with the nearest point and the normal carry a rotation taking the base's
    /// frame to the control's where their sizes agree. `None` otherwise.
    ///
    /// Under the nearest point the identity needs no proof of the base's normal over its
    /// domain (the pin asks for one): with the base and control the same, every image is
    /// the point itself wherever the map is defined.
    ///
    /// # Errors
    ///
    /// The directional enclosure's budget and stop.
    pub fn rigid(
        &self,
        body: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Affine>, MorphError> {
        if self.scale == 0.0 {
            return Ok(Some(Affine::IDENTITY));
        }
        let normal = self.projection == Projection::Normal;
        let same_uv = self.base.domain.min() == self.control.domain.min()
            && self.base.domain.max() == self.control.domain.max()
            && self.uv == UvMatch::SAME
            && self.base.forward == self.control.forward;
        if same_uv && self.base.surface == self.control.surface {
            // Along a direction only Translate is the identity on one surface: NormalToNormal
            // turns the height along the direction onto the normal (`P + (n - d) h`), the
            // pin's #27527.
            let proved = normal
                || (self.carry == Carry::Translate && {
                    let (lo, hi) = (body.min(), body.max());
                    let x = Vec3::new(
                        Ivl::new(lo.x, hi.x),
                        Ivl::new(lo.y, hi.y),
                        Ivl::new(lo.z, hi.z),
                    );
                    self.enclose_point(x, None, budget, stop)?.is_some()
                });
            if proved {
                return Ok(Some(Affine::IDENTITY));
            }
        }
        Ok(self.plane_motion(body))
    }

    /// [`Self::rigid`] between two planes.
    fn plane_motion(&self, body: &Extent3d) -> Option<Affine> {
        let normal = self.projection == Projection::Normal;
        let (Surface::Plane(pb), Surface::Plane(pc)) = (&self.base.surface, &self.control.surface)
        else {
            return None;
        };
        let fb = pb.frame();
        let (o, x, y, z) = (
            fb.origin(),
            fb.x().as_vec(),
            fb.y().as_vec(),
            fb.z().as_vec(),
        );
        let dom = &self.base.domain;
        let (lo, hi) = (dom.min(), dom.max());
        for corner in body.corners() {
            let q = match self.projection {
                Projection::Normal => corner,
                Projection::Along { direction, .. } => {
                    let d = direction.as_vec();
                    let dn = d.dot(z);
                    if dn == 0.0 {
                        return None;
                    }
                    corner - d * ((corner - o).dot(z) / dn)
                }
            };
            let r = q - o;
            let (u, v) = (r.dot(x), r.dot(y));
            if !(u >= lo.x && u <= hi.x && v >= lo.y && v <= hi.y) {
                return None;
            }
        }
        let at = |s: &Surface, uv: Point2| s.point(uv);
        let (b00, b10, b01) = (
            at(&self.base.surface, lo),
            at(&self.base.surface, Point2::new(hi.x, lo.y)),
            at(&self.base.surface, Point2::new(lo.x, hi.y)),
        );
        let ctl = |uv: Point2| at(&self.control.surface, self.control_uv(uv));
        let (c00, c10, c01) = (
            ctl(lo),
            ctl(Point2::new(hi.x, lo.y)),
            ctl(Point2::new(lo.x, hi.y)),
        );
        let (du_b, dv_b, du_c, dv_c) = (b10 - b00, b01 - b00, c10 - c00, c01 - c00);
        let sign = |f: bool| if f { 1.0 } else { -1.0 };
        let nb = z * sign(self.base.forward);
        let nc = pc.frame().z().as_vec() * sign(self.control.forward);
        let w = match self.projection {
            Projection::Normal => nb,
            Projection::Along { direction, .. } => direction.as_vec(),
        };
        let size = 1.0 + du_b.length() + dv_b.length();
        let same_tangents =
            (du_c - du_b).length() <= 1e-13 * size && (dv_c - dv_b).length() <= 1e-13 * size;
        let same_normal = match self.carry {
            Carry::Translate => true,
            Carry::NormalToNormal => (nc - w).length() <= 1e-13,
        };
        if same_tangents && same_normal {
            let t = (c00 - b00) * self.scale;
            return t.is_finite().then(|| Affine::translation(t));
        }
        let congruent = (du_c.length() - du_b.length()).abs() <= 1e-13 * size
            && (dv_c.length() - dv_b.length()).abs() <= 1e-13 * size
            && (du_c.dot(dv_c) - du_b.dot(dv_b)).abs() <= 1e-13 * size * size;
        if (self.scale - 1.0).abs() > 1e-15
            || !normal
            || self.carry != Carry::NormalToNormal
            || !congruent
        {
            return None;
        }
        let (eu_b, eu_c) = (du_b.normalized()?.as_vec(), du_c.normalized()?.as_vec());
        let (ev_b, ev_c) = (nb.cross(eu_b), nc.cross(eu_c));
        if (dv_b.dot(ev_b) - dv_c.dot(ev_c)).abs() > 1e-13 * size {
            return None;
        }
        // The axes' images: X = eu_c eu_b.x + ev_c ev_b.x + nc nb.x, and so on.
        let image = |a: f64, b: f64, c: f64| eu_c * a + ev_c * b + nc * c;
        let ax = image(eu_b.x, ev_b.x, nb.x);
        let ay = image(eu_b.y, ev_b.y, nb.y);
        let az = image(eu_b.z, ev_b.z, nb.z);
        let moved = ax * b00.x + ay * b00.y + az * b00.z;
        let t = c00 - moved.to_point();
        let a = Affine::from_axes(ax, ay, az, t.to_point());
        a.is_finite().then_some(a)
    }
}

/// Which faces of the body move.
#[derive(Debug, Clone, Copy)]
pub enum Faces<'a> {
    /// All of them.
    All,
    /// These (an empty list is all of them, as the pin's).
    Only(&'a [FaceId]),
}

/// Why [`morph`] or [`SurfaceMorph::map`] did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MorphError {
    /// The input or the result is refused.
    Refused(MorphRefusal),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on a valid input: a bug.
    Defect(MorphDefect),
}

/// What the morph refuses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MorphRefusal {
    /// A reference domain is not finite or has no width.
    DegenerateDomain,
    /// A reference face is not in its body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// A face's uv box is unbounded or cannot be enclosed.
    NoDomain {
        /// The face.
        face: FaceId,
    },
    /// The scale is not finite.
    Scale,
    /// The directional projection's `within` is not positive and finite.
    Within,
    /// The aim is not positive and finite.
    Aim,
    /// The body has no faces.
    NoFaces,
    /// A chosen face is not in the body.
    NotOnBody {
        /// The face.
        face: FaceId,
    },
    /// A point or its image is not finite.
    NotFinite,
    /// A reference surface has no normal at the parameter a point reads.
    NoNormal,
    /// A directional projection misses the base surface.
    Miss,
    /// An edge between a chosen face and one not chosen moves more than the aim.
    Tears {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface fit does not come within a quarter of the aim on a `65 x 65` grid.
    FaceFit {
        /// The face.
        face: FaceId,
    },
    /// An edge's curve fit does not come within a quarter of the aim at 65 samples.
    EdgeFit {
        /// The edge.
        edge: EdgeId,
    },
    /// A kept pcurve stands farther than the aim from its edge on the new surface.
    Gap {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A closed shell turned inside out or collapsed.
    Inverted {
        /// The shell.
        shell: ShellId,
    },
}

impl fmt::Display for MorphRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::DegenerateDomain => "a reference domain is not finite or has no width",
            Self::NoFace { .. } => "a reference face is not in its body",
            Self::NoDomain { .. } => "a face's uv box is unbounded or cannot be enclosed",
            Self::Scale => "the scale is not finite",
            Self::Within => "the directional projection's reach is not positive and finite",
            Self::Aim => "the aim is not positive and finite",
            Self::NoFaces => "the body has no faces",
            Self::NotOnBody { .. } => "a chosen face is not in the body",
            Self::NotFinite => "a point or its image is not finite",
            Self::NoNormal => "a reference surface has no normal where a point reads it",
            Self::Miss => "a directional projection misses the base surface",
            Self::Tears { .. } => {
                "an edge between a chosen face and one not chosen moves more than the aim"
            }
            Self::FaceFit { .. } => {
                "a face's surface fit does not come within a quarter of the aim"
            }
            Self::EdgeFit { .. } => "an edge's curve fit does not come within a quarter of the aim",
            Self::Gap { .. } => {
                "a kept pcurve stands farther than the aim from its edge on the new surface"
            }
            Self::Inverted { .. } => "a closed shell turned inside out or collapsed",
        })
    }
}

/// A failure inside the method.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MorphDefect {
    /// The base inversion failed inside.
    Search {
        /// What went wrong.
        reason: &'static str,
    },
    /// An interpolation of finite points failed.
    Fit,
    /// The rigid motion was refused by the draft.
    Transform,
    /// The draft did not finish.
    Finish(Box<FinishCause>),
}

impl fmt::Display for MorphDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Search { reason } => write!(f, "the base inversion failed inside: {reason}"),
            Self::Fit => f.write_str("an interpolation of finite points failed"),
            Self::Transform => f.write_str("the draft refused the rigid motion"),
            Self::Finish(cause) => write!(f, "the draft did not finish: {cause}"),
        }
    }
}

impl MorphError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }
}

impl From<Exhausted> for MorphError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Stopped> for MorphError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for MorphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "morph refused: {r}"),
            Self::Exhausted { limit } => write!(f, "morph ran out of budget ({limit})"),
            Self::Cancelled => f.write_str("morph cancelled"),
            Self::Defect(d) => write!(f, "morph defect: {d}"),
        }
    }
}

impl std::error::Error for MorphError {}

fn searched(e: SurfaceError) -> MorphError {
    match e {
        SurfaceError::Exhausted(x) => x.into(),
        SurfaceError::Stopped => MorphError::Cancelled,
        SurfaceError::Defect { reason } => MorphError::Defect(MorphDefect::Search { reason }),
        _ => MorphError::Defect(MorphDefect::Search {
            reason: "inversion failed",
        }),
    }
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// `uv` moved by whole periods of `surface` toward `d` (into it where it fits), then
/// clamped into it: a periodic surface's foot may be read in another period than the
/// domain's.
fn into_domain(uv: Point2, surface: &Surface, d: &Extent2d) -> Point2 {
    let sd = surface.domain();
    let (lo, hi) = (d.min(), d.max());
    let shift = |x: f64, period: Option<f64>, lo: f64, hi: f64| {
        let Some(t) = period.filter(|t| *t > 0.0) else {
            return x;
        };
        let up = x + ((lo - x) / t).ceil() * t;
        if up <= hi {
            return up;
        }
        let (a, b) = (up - t, up);
        if (lo - a).abs() <= (b - hi).abs() {
            a
        } else {
            b
        }
    };
    d.clamp_point(Point2::new(
        shift(uv.x, sd.u.period(), lo.x, hi.x),
        shift(uv.y, sd.v.period(), lo.y, hi.y),
    ))
}

/// Two unit vectors across `d` (the pin's `orthonormal_basis`).
fn across(d: Vec3) -> (Vec3, Vec3) {
    let helper = if d.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let e1 = d.cross(helper);
    let e1 = e1 * (1.0 / e1.length());
    (e1, d.cross(e1))
}

/// `count` parameters evenly over `[a, b]`, the ends exact.
fn uniform(a: f64, b: f64, count: usize) -> Vec<f64> {
    let steps = count.saturating_sub(1).max(1);
    (0..=steps)
        .map(|i| match i {
            0 => a,
            _ if i == steps => b,
            _ => a + (b - a) * (i as f64 / steps as f64),
        })
        .collect()
}

/// The midpoints of consecutive parameters.
fn mids(t: &[f64]) -> Vec<f64> {
    t.windows(2)
        .filter_map(|w| Some((*w.first()? + *w.get(1)?) / 2.0))
        .collect()
}

/// A fit, its largest miss at the checks, and whether it is proved within the aim
/// everywhere ([`Fit::Proved`]).
struct Refit<T> {
    fit: T,
    miss: f64,
    proved: bool,
}

/// A fit certificate's answer (the pin's `CertOutcome`).
enum Fit {
    /// Within the aim over every cell or span.
    Proved,
    /// A midpoint is proved past the aim, or a cell is not proved within it at the most
    /// cuts: a finer fit is asked for.
    Refine,
    /// The map or a piece cannot be enclosed.
    Unknown,
}

/// The pin's `refit_surface`, checked at the grid's midpoints, then certified
/// ([`certify_surface`], refined both ways while it asks and the grid can grow): the
/// surface, or `None` where 65 samples a side do not come within `aim` at the checks. A
/// fit the certificate cannot prove is the last one the checks passed, unproved.
fn refit_surface(
    src: &Surface,
    dom: Extent2d,
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Refit<Surface>>, MorphError> {
    let (lo, hi) = (dom.min(), dom.max());
    let (mut nu, mut nv) = (5, 5);
    let mut near = None;
    let mut passed = None;
    let grow = |n: usize, r: bool| {
        if r {
            ((n - 1) * 2 + 1).min(MAX_SAMPLES)
        } else {
            n
        }
    };
    loop {
        stop.check()?;
        let (us, vs) = (uniform(lo.x, hi.x, nu), uniform(lo.y, hi.y, nv));
        let mut pts = Vec::with_capacity(nu * nv);
        for &u in &us {
            for &v in &vs {
                let p = src.point(Point2::new(u, v));
                pts.push(
                    map.map_near(p, &mut near, budget, stop)?
                        .to_vec()
                        .to_array(),
                );
            }
        }
        let net = Net::new(nu, nv, pts).map_err(|_| MorphError::Defect(MorphDefect::Fit))?;
        let fit = scx_nurbs_surface::fit::interpolate(&net, &us, &vs, (3, 3))
            .map_err(|_| MorphError::Defect(MorphDefect::Fit))?;
        let fit = Surface::Nurbs(Arc::new(fit));
        let mut miss = |u: f64, v: f64, worst: &mut f64| -> Result<bool, MorphError> {
            let uv = Point2::new(u, v);
            let want = map.map_near(src.point(uv), &mut near, budget, stop)?;
            let e = fit.point(uv).distance(want);
            *worst = worst.max(e);
            Ok(e > aim)
        };
        let (mu, mv) = (mids(&us), mids(&vs));
        let (mut ru, mut rv, mut worst) = (false, false, 0.0f64);
        for &u in &mu {
            for &v in &vs {
                ru |= miss(u, v, &mut worst)?;
            }
            for &v in &mv {
                if miss(u, v, &mut worst)? {
                    ru = true;
                    rv = true;
                }
            }
        }
        for &u in &us {
            for &v in &mv {
                rv |= miss(u, v, &mut worst)?;
            }
        }
        if !ru && !rv {
            let (gu, gv) = (grow(nu, true), grow(nv, true));
            match certify_surface(src, &fit, (&us, &vs), map, aim, budget, stop)? {
                Fit::Proved => {
                    return Ok(Some(Refit {
                        fit,
                        miss: worst,
                        proved: true,
                    }));
                }
                Fit::Refine if (gu, gv) != (nu, nv) => {
                    passed = Some((fit, worst));
                    (nu, nv) = (gu, gv);
                    continue;
                }
                Fit::Refine | Fit::Unknown => {
                    return Ok(Some(Refit {
                        fit,
                        miss: worst,
                        proved: false,
                    }));
                }
            }
        }
        let (gu, gv) = (grow(nu, ru), grow(nv, rv));
        if (gu, gv) == (nu, nv) {
            return Ok(passed.map(|(fit, miss)| Refit {
                fit,
                miss,
                proved: false,
            }));
        }
        (nu, nv) = (gu, gv);
    }
}

/// The pin's `certify_surface_fit`: `|fit(u, v) - M(src(u, v))|` within `aim` over every
/// cell of the grid `us x vs`, in mean-value form about each cell's middle,
///
/// `fit - M(src) ∈ e_m + (fit_u - J src_u) du + (fit_v - J src_v) dv + slack`,
///
/// `e_m` the error at the middle (the map enclosed there), `J` and the slack the map's
/// Jacobian over the cell's box of points; a cell not proved is cut in four, at most
/// [`CERT_DEPTH`] times and [`CERT_CELLS`] cells. Where the map cannot be enclosed at a
/// middle the fit is [`Fit::Unknown`] at once (the pin cuts the cell and tries its
/// quarters' middles, whose feet then lie on the same unproved boundary). A cell whose
/// Jacobian is still not proved at the depth cap is [`Fit::Unknown`] too, where the pin
/// refines the grid: the grids double, so that cell is a cell of every finer grid at one
/// depth less, and its box and enclosure are the same.
fn certify_surface(
    src: &Surface,
    fit: &Surface,
    (us, vs): (&[f64], &[f64]),
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fit, MorphError> {
    let mut work = VecDeque::new();
    for u in us.windows(2) {
        for v in vs.windows(2) {
            if let ([a, b], [c, d]) = (u, v) {
                work.push_back(([*a, *b, *c, *d], 0, None::<Sole>));
            }
        }
    }
    let mut seen = 0;
    while let Some(([ua, ub, va, vb], depth, mut sole)) = work.pop_front() {
        seen += 1;
        if seen > CERT_CELLS {
            return Ok(Fit::Refine);
        }
        let (um, vm) = ((ua + ub) / 2.0, (va + vb) / 2.0);
        let (Some(o), Some(f)) = (jet1_at(src, um, vm), jet1_at(fit, um, vm)) else {
            return Ok(Fit::Unknown);
        };
        let Some(m) = map.enclose_point(o.p, sole, budget, stop)? else {
            return Ok(Fit::Unknown);
        };
        let err = f.p - m;
        if err.norm().lo > aim {
            return Ok(Fit::Refine);
        }
        let cell = Extent2d::from_corners(Point2::new(ua, va), Point2::new(ub, vb));
        let (Some(oc), Some(fc)) = (
            cell.and_then(|c| src.jet1_over(c)),
            cell.and_then(|c| fit.jet1_over(c)),
        ) else {
            return Ok(Fit::Unknown);
        };
        let Some(bound) = mean_value(map.enclose_jet(oc.p, &mut sole, budget, stop)?, |j| {
            let du = Ivl::new(ua, ub) - Ivl::from(um);
            let dv = Ivl::new(va, vb) - Ivl::from(vm);
            let e = err + (fc.su - j.times(oc.su)) * du + (fc.sv - j.times(oc.sv)) * dv + j.slack;
            e.norm().hi
        }) else {
            return Ok(Fit::Unknown);
        };
        if bound <= aim {
            continue;
        }
        let unproved = bound == f64::INFINITY;
        if depth >= CERT_DEPTH {
            return Ok(if unproved { Fit::Unknown } else { Fit::Refine });
        }
        for (a, b) in [(ua, um), (um, ub)] {
            for (c, d) in [(va, vm), (vm, vb)] {
                cut(&mut work, ([a, b, c, d], depth + 1, sole), unproved);
            }
        }
    }
    Ok(Fit::Proved)
}

/// The pin's `certify_curve_fit`: [`certify_surface`] over the spans of `ts`, each cut in
/// two where not proved, at most [`CERT_SPANS`] spans.
fn certify_curve(
    src: &Curve,
    fit: &Curve,
    ts: &[f64],
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fit, MorphError> {
    let mut work: VecDeque<_> = ts
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some((*a, *b, 0, None::<Sole>)),
            _ => None,
        })
        .collect();
    let mut seen = 0;
    while let Some((a, b, depth, mut sole)) = work.pop_front() {
        seen += 1;
        if seen > CERT_SPANS {
            return Ok(Fit::Refine);
        }
        let m = (a + b) / 2.0;
        let at = |c: &Curve| c.point_over(Ivl::from(m)).to_vec();
        let Some(phi) = map.enclose_point(at(src), sole, budget, stop)? else {
            return Ok(Fit::Unknown);
        };
        let err = at(fit) - phi;
        if err.norm().lo > aim {
            return Ok(Fit::Refine);
        }
        let (o, f) = (src.enclose_jet_over(a, b), fit.enclose_jet_over(a, b));
        let Some(bound) = mean_value(
            map.enclose_jet(o.point.to_vec(), &mut sole, budget, stop)?,
            |j| {
                let [od] = o.d;
                let [fd] = f.d;
                let e = err + (fd - j.times(od)) * (Ivl::new(a, b) - Ivl::from(m)) + j.slack;
                e.norm().hi
            },
        ) else {
            return Ok(Fit::Unknown);
        };
        if bound <= aim {
            continue;
        }
        let unproved = bound == f64::INFINITY;
        if depth >= CERT_DEPTH {
            return Ok(if unproved { Fit::Unknown } else { Fit::Refine });
        }
        cut(&mut work, (a, m, depth + 1, sole), unproved);
        cut(&mut work, (m, b, depth + 1, sole), unproved);
    }
    Ok(Fit::Proved)
}

/// Queues a piece of a cell or span not proved: breadth first where its bound was finite (a
/// midpoint that misses, which refines the grid, is met early), depth first where the map's
/// Jacobian was not proved over it, so a box that no cut proves reaches the depth cap after
/// a few pieces instead of after every shallower one.
fn cut<T>(work: &mut VecDeque<T>, piece: T, unproved: bool) {
    if unproved {
        work.push_front(piece);
    } else {
        work.push_back(piece);
    }
}

/// A mean-value bound from the map's Jacobian over a box, by `bound`: infinite where the
/// Jacobian is not proved over the box (a smaller one may be), `None` where no cut will
/// prove it ([`Lack::Rim`]).
fn mean_value(j: Result<Jacobian, Lack>, bound: impl FnOnce(&Jacobian) -> f64) -> Option<f64> {
    match j {
        Ok(j) => Some(bound(&j)),
        Err(Lack::Unproved) => Some(f64::INFINITY),
        Err(Lack::Rim) => None,
    }
}

/// The pin's `check_boundary_edge_fixed`: whether `|M(C(t)) - C(t)|` is proved within
/// `aim` over `over` (the same mean-value form, `J - I` for `J`), `Some(false)` where it is
/// proved past it at a span's middle, `None` where it is not decided.
fn certify_kept(
    curve: &Curve,
    over: Extent1d,
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, MorphError> {
    let mut work = VecDeque::from([(over.min(), over.max(), 0, None::<Sole>)]);
    let mut seen = 0;
    while let Some((a, b, depth, mut sole)) = work.pop_front() {
        seen += 1;
        if seen > CERT_SPANS {
            return Ok(None);
        }
        let m = (a + b) / 2.0;
        let pm = curve.point_over(Ivl::from(m)).to_vec();
        let Some(q) = map.enclose_point(pm, sole, budget, stop)? else {
            return Ok(None);
        };
        let moved = q - pm;
        if moved.norm().lo > aim {
            return Ok(Some(false));
        }
        let c = curve.enclose_jet_over(a, b);
        let Some(bound) = mean_value(
            map.enclose_jet(c.point.to_vec(), &mut sole, budget, stop)?,
            |j| {
                let [cd] = c.d;
                let e = moved + (j.times(cd) - cd) * (Ivl::new(a, b) - Ivl::from(m)) + j.slack;
                e.norm().hi
            },
        ) else {
            return Ok(None);
        };
        if bound <= aim {
            continue;
        }
        if depth >= CERT_DEPTH {
            return Ok(None);
        }
        let unproved = bound == f64::INFINITY;
        cut(&mut work, (a, m, depth + 1, sole), unproved);
        cut(&mut work, (m, b, depth + 1, sole), unproved);
    }
    Ok(Some(true))
}

/// The pin's `refit_curve`, its ends `ends`, checked at the spans' midpoints, then
/// certified ([`certify_curve`]) as [`refit_surface`]: the curve, or `None` where 65
/// samples do not come within `aim` at the checks.
fn refit_curve(
    src: &Curve,
    over: Extent1d,
    ends: [Point3; 2],
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Refit<Curve>>, MorphError> {
    let mut n = 9;
    let mut near = None;
    let mut passed = None;
    loop {
        stop.check()?;
        let ts = uniform(over.min(), over.max(), n);
        let mut pts = Vec::with_capacity(n);
        for (i, &t) in ts.iter().enumerate() {
            let p = match i {
                0 => ends[0],
                _ if i + 1 == n => ends[1],
                _ => map.map_near(src.point(t), &mut near, budget, stop)?,
            };
            pts.push(p.to_vec().to_array());
        }
        let fit = scx_nurbs::fit::interpolate(&pts, &ts, 3, &End::Point, &End::Point)
            .ok()
            .and_then(|s| s.into_curve().ok())
            .ok_or(MorphError::Defect(MorphDefect::Fit))?;
        let fit = Curve::Nurbs(Arc::new(fit));
        let mut worst = 0.0f64;
        let mut refine = false;
        for t in mids(&ts) {
            let want = map.map_near(src.point(t), &mut near, budget, stop)?;
            let e = fit.point(t).distance(want);
            worst = worst.max(e);
            refine |= e > aim;
        }
        if !refine {
            match certify_curve(src, &fit, &ts, map, aim, budget, stop)? {
                Fit::Proved => {
                    return Ok(Some(Refit {
                        fit,
                        miss: worst,
                        proved: true,
                    }));
                }
                Fit::Refine if n < MAX_SAMPLES => passed = Some((fit, worst)),
                Fit::Refine | Fit::Unknown => {
                    return Ok(Some(Refit {
                        fit,
                        miss: worst,
                        proved: false,
                    }));
                }
            }
        } else if n >= MAX_SAMPLES {
            return Ok(passed.map(|(fit, miss)| Refit {
                fit,
                miss,
                proved: false,
            }));
        }
        n = ((n - 1) * 2 + 1).min(MAX_SAMPLES);
    }
}

/// A record of `mm` certified by interval enclosure (the pcurve gap proved within it on a
/// fit proved within its aim), joined with the basis of the bound it grew from.
fn certified(mm: f64, from: Option<Basis>) -> Result<Arc<Recorded>, MorphError> {
    let bound = Length::from_mm(mm);
    let acc = Accuracy::new(bound).ok_or(MorphError::Refused(MorphRefusal::NotFinite))?;
    let basis = Basis::Certified(Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    });
    Ok(Arc::new(Recorded {
        acc,
        basis: from.map_or(basis, |b| basis.join(b)),
    }))
}

/// What [`gap_within`] proved of a pcurve's gap.
enum Gap {
    /// Within this many millimetres.
    Within(f64),
    /// Past the last allowance.
    Past,
    /// Neither.
    Undecided,
}

/// The gap of `pc` lifted onto `s` from `c` over `over`, proved by [`pcurve_edge_gap`]
/// against each allowance in turn: [`Gap::Within`] where proved within one (the first
/// allowance itself, else the bracket's upper end).
fn gap_within(
    s: &Surface,
    pc: &Curve2,
    c: &Curve,
    over: Extent1d,
    allowances: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Gap, MorphError> {
    let mut past = false;
    for (k, &allowance) in allowances.iter().enumerate() {
        match pcurve_edge_gap(s, pc, c, &over, Aim::Against(allowance), budget, stop) {
            Ok(b) => match b.exceeds(allowance) {
                Some(false) => return Ok(Gap::Within(if k == 0 { allowance } else { b.upper() })),
                Some(true) => past = true,
                None => past = false,
            },
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(e.into()),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(MorphError::Cancelled),
            Err(_) => past = false,
        }
    }
    Ok(if past { Gap::Past } else { Gap::Undecided })
}

/// A Sampled record of `mm` owing [`Owed::MorphFit`].
fn sampled(mm: f64) -> Result<Arc<Recorded>, MorphError> {
    let acc =
        Accuracy::new(Length::from_mm(mm)).ok_or(MorphError::Refused(MorphRefusal::NotFinite))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MorphFit,
        },
    }))
}

fn finished(draft: scx_brep::Draft, cx: &Cx<'_>, used: u64) -> Result<Done<NoItems>, MorphError> {
    let (out, changes) = draft.finish(cx.doc).map_err(|u| match u.cause {
        FinishCause::Orientation(c) => {
            MorphError::Refused(MorphRefusal::Inverted { shell: c.shell() })
        }
        cause => MorphError::Defect(MorphDefect::Finish(Box::new(cause))),
    })?;
    Ok(Done::new(out, changes, Report::empty(used)))
}

/// `body` moved by `map` (module docs), only `faces` where not all, each fit within a
/// quarter of `aim` at its checks, in `body.edit()`; the topology and ids are kept.
///
/// One unit of `cx`'s budget per mapped point, beside the base inversion's own; the stop
/// flag is polled per fit round.
///
/// # Errors
///
/// [`MorphError::Refused`] for an aim not positive and finite, a body with no faces, a
/// chosen face not in the body, a point the map refuses, a shared edge that tears, a fit
/// not within the aim, a pcurve gap past the aim, or a closed shell turned inside out;
/// [`MorphError::Exhausted`], [`MorphError::Cancelled`]; [`MorphError::Defect`].
pub fn morph(
    body: &Brep,
    map: &SurfaceMorph,
    faces: Faces<'_>,
    aim: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, MorphError> {
    let refused = MorphError::Refused;
    let aim = aim.mm();
    if !(aim > 0.0 && aim.is_finite()) {
        return Err(refused(MorphRefusal::Aim));
    }
    let mut budget = cx.budget();
    if body.faces().len() == 0 {
        return Err(refused(MorphRefusal::NoFaces));
    }
    let mut chosen = vec![false; body.face_slots()];
    let list = match faces {
        Faces::Only(list) if !list.is_empty() => list,
        _ => &[][..],
    };
    for &face in list {
        if body.face(face).is_none() {
            return Err(refused(MorphRefusal::NotOnBody { face }));
        }
        if let Some(c) = chosen.get_mut(face.index()) {
            *c = true;
        }
    }
    if list.is_empty() {
        for f in body.faces() {
            if let Some(c) = chosen.get_mut(f.id().index()) {
                *c = true;
            }
        }
    }
    let is_chosen = |f: FaceId| chosen.get(f.index()).copied().unwrap_or(false);
    let partial = body.faces().any(|f| !is_chosen(f.id()));

    if map.scale() == 0.0 {
        return finished(body.edit(), cx, budget.used());
    }
    if let Some(b) = body.bounding_box().and_then(|b| unpadded(body, b))
        && let Some(a) = map.rigid(&b, &mut budget, cx.stop)?
        && (!partial || a == Affine::IDENTITY)
    {
        let mut draft = body.edit();
        draft
            .transform(&a, cx.doc)
            .map_err(|_| MorphError::Defect(MorphDefect::Transform))?;
        return finished(draft, cx, budget.used());
    }

    // Edges of chosen faces and of the others; vertices on the others' edges stay.
    let (ne, nv) = (body.edge_slots(), body.vertex_slots());
    let (mut on_chosen, mut on_other) = (vec![false; ne], vec![false; ne]);
    for f in body.faces() {
        let mark = if is_chosen(f.id()) {
            &mut on_chosen
        } else {
            &mut on_other
        };
        for u in f.uses() {
            if let Some(m) = mark.get_mut(u.edge().id().index()) {
                *m = true;
            }
        }
    }
    let at = |v: &[bool], i: usize| v.get(i).copied().unwrap_or(false);
    let mut pinned = vec![false; nv];
    for e in body.edges() {
        if at(&on_other, e.id().index()) {
            for v in e.geometry().ends {
                if let Some(p) = pinned.get_mut(v.index()) {
                    *p = true;
                }
            }
        }
    }

    // A shared edge must stay within the aim; its motion is its miss, proved within the aim
    // where `proved` says so.
    let mut miss = vec![0.0f64; ne];
    let mut proved = vec![false; ne];
    if partial {
        for e in body.edges() {
            let i = e.id().index();
            if !(at(&on_chosen, i) && at(&on_other, i)) {
                continue;
            }
            cx.stop.check()?;
            if let EdgeShape::Curve { curve, interval } = &e.geometry().shape {
                let mut near = None;
                for t in uniform(interval.min(), interval.max(), GAP_SAMPLES) {
                    let p = curve.point(t);
                    let d = map
                        .map_near(p, &mut near, &mut budget, cx.stop)?
                        .distance(p);
                    if d > aim {
                        return Err(refused(MorphRefusal::Tears { edge: e.id() }));
                    }
                    if let Some(m) = miss.get_mut(i) {
                        *m = m.max(d);
                    }
                }
                match certify_kept(curve, *interval, map, aim, &mut budget, cx.stop)? {
                    Some(false) => return Err(refused(MorphRefusal::Tears { edge: e.id() })),
                    Some(true) => {
                        if let Some(p) = proved.get_mut(i) {
                            *p = true;
                        }
                    }
                    None => {}
                }
            }
        }
    }
    let moves = |i: usize| !partial || (at(&on_chosen, i) && !at(&on_other, i));
    let fit_aim = aim / 4.0;

    let mut points: Vec<Option<Point3>> = vec![None; nv];
    for v in body.vertices() {
        let i = v.id().index();
        if partial && at(&pinned, i) {
            continue;
        }
        let on_moved = !partial
            || body
                .edges()
                .any(|e| moves(e.id().index()) && e.geometry().ends.contains(&v.id()));
        if !on_moved {
            continue;
        }
        let p = map.map(v.point(), &mut budget, cx.stop)?;
        if let Some(slot) = points.get_mut(i) {
            *slot = Some(p);
        }
    }
    let point_of = |v: VertexId| {
        points
            .get(v.index())
            .copied()
            .flatten()
            .or_else(|| body.vertex(v).map(scx_brep::Vertex::point))
    };

    let mut surfaces: Vec<(FaceId, Refit<Surface>)> = Vec::new();
    for f in body.faces() {
        let id = f.id();
        if !is_chosen(id) {
            continue;
        }
        let dom = f
            .uv_box()
            .ok_or_else(|| refused(MorphRefusal::NoDomain { face: id }))?;
        let s = refit_surface(f.surface(), dom, map, fit_aim, &mut budget, cx.stop)?
            .ok_or_else(|| refused(MorphRefusal::FaceFit { face: id }))?;
        surfaces.push((id, s));
    }
    let mut curves: Vec<Option<Curve>> = vec![None; ne];
    for e in body.edges() {
        let i = e.id().index();
        if !moves(i) {
            continue;
        }
        let g = e.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            continue;
        };
        let [a, b] = g.ends;
        let ends = [point_of(a), point_of(b)];
        let [Some(a), Some(b)] = ends else {
            return Err(MorphError::Defect(MorphDefect::Fit));
        };
        let c = refit_curve(curve, *interval, [a, b], map, fit_aim, &mut budget, cx.stop)?
            .ok_or_else(|| refused(MorphRefusal::EdgeFit { edge: e.id() }))?;
        if let (Some(slot), Some(mm), Some(p)) =
            (curves.get_mut(i), miss.get_mut(i), proved.get_mut(i))
        {
            *slot = Some(c.fit);
            *mm = c.miss;
            *p = c.proved;
        }
    }

    // The gaps of the chosen faces' kept pcurves on the new surfaces.
    let zone = cx.doc.resolution().zone().mm();
    let mut bounds: Vec<(FaceId, Vec<Option<Arc<Recorded>>>)> = Vec::new();
    let mut reach = vec![0.0f64; ne];
    // Whether every use of an edge is certified.
    let mut sure = vec![true; ne];
    for (id, fit) in &surfaces {
        let (s, sm) = (&fit.fit, fit.miss);
        let Some(f) = body.face(*id) else { continue };
        let mut b = Vec::new();
        for u in f.uses() {
            let edge = u.edge();
            let i = edge.id().index();
            let old = u
                .record()
                .bound
                .as_ref()
                .map_or(zone, |r| r.acc.length().mm().max(zone));
            let em = miss.get(i).copied().unwrap_or(0.0);
            let curve = curves.get(i).and_then(Option::as_ref);
            let gap_refused = || {
                refused(MorphRefusal::Gap {
                    face: *id,
                    edge: edge.id(),
                })
            };
            let (gap, pcurve) = match (&u.record().geom, &edge.geometry().shape) {
                (
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                    EdgeShape::Curve { curve: c0, .. },
                ) => {
                    let c = curve.unwrap_or(c0);
                    (gap(s, pc, c, *interval), Some((pc, c, *interval)))
                }
                (UseGeom::Point(uv), _) => (
                    point_of(u.start().id()).map_or(f64::INFINITY, |p| s.point(*uv).distance(p)),
                    None,
                ),
                _ => (0.0, None),
            };
            if gap.is_nan() || gap > aim {
                return Err(gap_refused());
            }
            let cur = gap.max(sm + em + old);
            let edge_sure = proved.get(i).copied().unwrap_or(false);
            // A bound that is not certified needs only the aim's verdict (a gap proved past
            // the aim is refused); `cur` is tried first only where the bound can be.
            let allowances = [cur, aim];
            let allowances = if fit.proved && edge_sure {
                &allowances[..]
            } else {
                &allowances[1..]
            };
            // The bound proved: `cur`, or past it within the aim; `None` where undecided.
            let shown = match (&u.record().geom, pcurve) {
                (_, Some((pc, c, over))) => {
                    match gap_within(s, pc, c, over, allowances, &mut budget, cx.stop)? {
                        Gap::Within(mm) => Some(mm),
                        Gap::Past => return Err(gap_refused()),
                        Gap::Undecided => None,
                    }
                }
                (UseGeom::Point(uv), None) => point_of(u.start().id()).and_then(|p| {
                    let d = jet1_at(s, uv.x, uv.y)?.p - lift(p);
                    let d = d.norm();
                    (d.is_finite() && d.hi <= cur).then_some(cur)
                }),
                _ => Some(cur),
            };
            let bound = match shown {
                Some(mm) if fit.proved && edge_sure => {
                    if let Some(r) = reach.get_mut(i) {
                        *r = r.max(mm);
                    }
                    certified(mm, u.record().bound.as_ref().map(|r| r.basis))?
                }
                _ => {
                    if let Some(r) = reach.get_mut(i) {
                        *r = r.max(cur);
                    }
                    if let Some(c) = sure.get_mut(i) {
                        *c = false;
                    }
                    sampled(cur)?
                }
            };
            b.push(Some(bound));
        }
        bounds.push((*id, b));
    }

    let mut draft = body.edit();
    for v in body.vertices() {
        if let Some(Some(p)) = points.get(v.id().index())
            && let Some(rec) = draft.vertex_mut(v.id())
        {
            rec.point = *p;
        }
    }
    for e in body.edges() {
        let i = e.id().index();
        let r = reach.get(i).copied().unwrap_or(0.0);
        let curve = curves.get_mut(i).and_then(Option::take);
        if curve.is_none() && r == 0.0 {
            continue;
        }
        let old = e.accuracy();
        let mm = r.max(old.map_or(0.0, |a| a.acc.length().mm())).max(zone);
        let acc = if at(&sure, i) && r > 0.0 {
            certified(mm, old.map(|a| a.basis))?
        } else {
            sampled(mm)?
        };
        if let Some(g) = draft.edge_mut(e.id()) {
            if let Some(c) = curve
                && let EdgeShape::Curve { curve, .. } = &mut g.shape
            {
                *curve = c;
            }
            scx_brep::op::rewrite(&mut g.accuracy, Some(acc));
        }
    }
    for ((id, s), (_, b)) in surfaces.into_iter().zip(bounds) {
        if let Some(rec) = draft.face_mut(id) {
            rec.surface = s.fit;
            let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            for (u, b) in uses.zip(b) {
                scx_brep::op::rewrite(&mut u.bound, b);
            }
        }
    }
    finished(draft, cx, budget.used())
}

/// A box the body's points stay within: the union of its faces' boxes, each less the margin
/// [`Face::bounding_box`](scx_brep::Face::bounding_box) grows it by (its rim's largest record,
/// [`scx_brep::Face::rim_accuracy`], and the resolution zone), so a body flush with a
/// reference domain's edge reads as inside it. Each face is taken back by its own margin: one
/// body-wide margin left a recorded rim edge's growth in the box where it was the faces'
/// accuracy (PF2329, research 98), and cut a face short where it was larger than that face's.
/// `bx`, the body's box, where a face has no box; a face's own box where its margin would
/// empty it.
fn unpadded(body: &Brep, bx: Extent3d) -> Option<Extent3d> {
    let zone = body.resolution().zone().mm();
    let mut out: Option<Extent3d> = None;
    for f in body.faces() {
        let Some(b) = f.bounding_box() else {
            return Some(bx);
        };
        let m = f.rim_accuracy().map_or(0.0, |a| a.length().mm()) + zone;
        let own = less(b, m);
        out = Some(match out {
            Some(o) => o.union(own),
            None => own,
        });
    }
    out.or(Some(bx))
}

/// `b` less `m` on each side, and the few ulps its growth rounded by; `b` itself where that
/// would empty it.
fn less(b: Extent3d, m: f64) -> Extent3d {
    let (lo, hi) = (b.min(), b.max());
    let shrink = |a: f64, b: f64| {
        let m = m + 8.0 * f64::EPSILON * a.abs().max(b.abs());
        if b - a > 2.0 * m {
            (a + m, b - m)
        } else {
            let c = (a + b) / 2.0;
            (c, c)
        }
    };
    let (x0, x1) = shrink(lo.x, hi.x);
    let (y0, y1) = shrink(lo.y, hi.y);
    let (z0, z1) = shrink(lo.z, hi.z);
    Extent3d::from_corners(Point3::new(x0, y0, z0), Point3::new(x1, y1, z1)).unwrap_or(b)
}

/// The largest distance at samples between `pc` lifted onto `s` and `c`, over `over`.
fn gap(s: &Surface, pc: &Curve2, c: &Curve, over: Extent1d) -> f64 {
    uniform(over.min(), over.max(), GAP_SAMPLES)
        .into_iter()
        .map(|t| s.point(pc.point(t)).distance(c.point(t)))
        .fold(0.0, f64::max)
}

impl scx_brep::Located for MorphDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::Search { .. } | Self::Fit | Self::Transform => Vec::new(),
        }
    }
}

impl scx_brep::Located for MorphError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for MorphRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace { face }
            | Self::NoDomain { face }
            | Self::NotOnBody { face }
            | Self::FaceFit { face } => face.loci(),
            Self::Tears { edge } | Self::EdgeFit { edge } => edge.loci(),
            Self::Gap { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::DegenerateDomain
            | Self::Scale
            | Self::Within
            | Self::Aim
            | Self::NoFaces
            | Self::NotFinite
            | Self::NoNormal
            | Self::Miss
            | Self::Inverted { .. } => Vec::new(),
        }
    }
}
