// Written for solidcorex. Apache-2.0.
//! Walls between two faces of a body, read on the body (pin row PF4587, #32295, slice 2):
//! the ball inside a wall that touches both faces ([`medial_ball`]), whether two analytic
//! faces are offsets of one another in closed form ([`analytic_thickness`],
//! [`offset_relation`]), which faces may face each other across material
//! ([`wall_candidates`]), the evidence that two of them bound one wall and how thick it is
//! ([`read_wall`]), whether points lie in such a wall ([`offset_wall_holds`]), and the
//! reading over a body's candidate pairs ([`offset_walls`]).
//!
//! **The ball.** Read over face `A`, the ball that touches `A` at `p = A(u, v)` from the
//! material side has its centre at `c(r) = p - r n` (`n` the outward unit normal) and its
//! radius is the root of `g(r) = d(c(r), B) - r`. `g(0) = d(p, B) > 0` and `g` falls as `r`
//! grows (its slope is `e . (-n) - 1 <= 0`), so the root is unique and a bracketed Newton
//! search finds it from no guess. The wall is `2 r` thick there; the centre is a point of the
//! mid-surface.
//!
//! **The reading.** Each face is read at the centres of a [`GRID`] × [`GRID`] grid over its
//! uv box that lie on the face, and at points along its edges ([`face_edge_points`]), each
//! against the other face's surface: a point inside the face *meets* the other face when its
//! ball touches that face square at a point of the face (or of its surface within one wall's
//! thickness past its edge), the outward normals lean apart by no more than the largest draft
//! and the thickness is within the limits; an edge point meets it when its ball's contact lies
//! within one wall of the other face's boundary (an opening across from an opening). A pair is
//! first read on a [`COARSE`] grid: one that meets nowhere there is not read further. A face
//! that shares no edge with either face and has a point inside the wall blocks it.
//!
//! **Sampled.** The grid and edge reading is evidence, not a bound: [`WallReading::basis`] is
//! [`Basis::Sampled`], owed [`Owed::WallReading`] (the pin samples here too; site `pending`, no
//! Prove arm). The thickness of an analytic wall ([`offset_relation`]) is closed form, proved.
//!
//! | pin (`surface::offset_wall`, `query::offset_wall`, ops `offset_wall`) | here |
//! |---|---|
//! | `fe::nearest`: Newton from a guess, clamped to the face's uv box | the same search, ported (`Side::nearest_in_box`, [`MAX_NEAREST_STEPS`]): a local nearest point within the box, a foot held on a side of it giving a ball that is not square |
//! | `Ball::square`: false where the clamped search is held on a side of the box | the same test ([`touches_square`]); a point whose ball is held at the other face's edge meets without a thickness where it lies within one wall of its own face's edge (a rim crossed at a slant) |
//! | `ball_at`: a ball not square, or none, searched again from the box's middle and from the global nearest point (a re-seed) | the same re-seed, the pin's retry ([`Owed::PinRetry`], counted in [`SideReading::reseeded`], [`WallReading::retried`]); the global nearest point is [`Surface::invert`]'s (closed form on the analytic kinds, certified on NURBS, a net's foot polished on the definition on the procedural kinds) |
//! | a refused search or evaluation is no ball (`Err(_) => None`) | a search that does not settle ([`BodyqUnsupported::NotSettled`]) is no ball at that point, as is a point with no normal (a pole); any other refusal is the pair's ([`offset_walls`] lists it); the budget running out and cancelling stop the whole reading |
//! | `NotConverged` past [`MAX_BALL_STEPS`] | [`BodyqUnsupported::NotSettled`]: the point's, never the budget's |
//! | `analytic_wall`: parallel within the kernel's angle, on one line within the zone | one line within the body's coincidence over the wall's span ([`Near`]), as [`crate::face_pair`] reads walls |
//! | `offset_relation`: closed form, by definition, or by proof (`certified_offset`) | the closed form, its thickness and bound read over the two patches, not at the frames' origins (docs/12 `offset-bound-at-origins`); cones along their physical axes (frame z times sense) and only where every point of both patches has its foot on the other's nappe, else [`Relation::Unproved`] (docs/12 `offset-bound-past-the-apex`); by definition as the pin (an offset sheet of the other face's surface, or two of one base, the sense from the bases' proved coincidence map), its bound the nets' kept bounds; a sheet must be proved free of folds and not placed ([`definition`]); a deferred net's bound is not proved and no `prove_kept_bound` is ported (Defer is being removed): [`Relation::Unproved`]; by proof ([`offset_bound`]: `G` the certified offset of the first face's own surface over its box, [`Offset::new`] in place of `certified_offset`, a fit past its aim or an undecided fold proving nothing, proved within the rest of the budget of the second's form over its box, [`coincide::within_tolerance_over`]): [`Relation::Certified`], the first face always the source (the pin swaps to offset a face without a definition: not ported, review 1218zzDH) |
//! | `offset_bound`'s `patch`, `aligned`, `knots_to_add`, `with_knots_of`, `MAX_REFINED_POINTS`: the source and the target converted, restricted, turned and refined to each other's knots before the proof | not ported (review 1218zzDH: each step rounds the nets, and the pin's bound leaves that out): the source is offset on its own surface, the target read as its form over its box with that form's bound ([`target_form`]: a NURBS surface itself, a procedural surface's net, a plane's image with its corners' rounding bounded; other analytic kinds none), and the proximity proof reads both over their boxes as they are ([`coincide::within_tolerance_over`]), which tries the eight turns and splits at the other's knot lines itself |
//! | `sheet_offset_bound` (`prove_kept_bound` on a copy first), ops `offset_sheet_bound` (record indices) | [`sheet_offset_bound`] on face ids, a deferred kept bound not proved ([`kept_bound_proved`]); ops [`offset_sheet_bound`] with the caller's [`Cx`] |
//! | `point_on_face(.., tolerance)`: the drop within `tolerance`, classified face, edge or vertex within `tolerance` | [`on_face_within`]: the foot within it, inside the face's loops or within it of one of the face's edges, a collapsed edge read as its vertex |
//! | `wall_holds`, `offset_wall_holds` (ops: record indices) | [`offset_wall_holds`] on face ids |
//! | `offset_walls`: record indices, a refusal as its words | [`offset_walls`]: indices into the caller's faces, a refusal as its typed error |
//!
//! Not upstream: no counterpart in SMLib. No recursion.

use std::borrow::Cow;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::invert::Foot;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, coincide};
use scx_surface::{
    ApproximateError, Definition, Fold, NetProof, Offset, ProceduralError, Surface, WholeBox,
};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_pair::material_sense;
use crate::geom::{ABOVE, coincidence};
use crate::reach::{Near, finite_point};
use crate::reads::{edge_distance, face_uv};
use crate::tight::tight_box_charged;

/// The most steps [`medial_ball`] takes (the pin's `MAX_BALL_STEPS`): each a Newton step
/// inside the bracket or a bisection of it.
pub const MAX_BALL_STEPS: u32 = 60;

/// The most steps of a ball's nearest-point search on the other face (the pin's
/// `face_evaluation::MAX_NEAREST_STEPS`).
pub const MAX_NEAREST_STEPS: u32 = 64;

/// The sine of the largest angle between a ball's radius at its contact and the surface's
/// normal there for the ball to touch the surface square (the pin's `SQUARE_SINE`).
pub const SQUARE_SINE: f64 = 1e-6;

/// Cells along each side of a face's uv box that [`read_wall`] reads it at (the pin's).
pub const GRID: usize = 17;

/// Cells along each side of a face's uv box of the first, coarse reading (the pin's).
pub const COARSE: usize = 3;

/// The most balls of a pair [`read_wall`] proves clear of the face across (the pin's).
pub const CLEAR_BALLS: usize = 25;

/// The most points of a face's edges [`read_wall`] takes (the pin's).
pub const MAX_EDGE_POINTS: usize = 4096;

/// The points [`face_edge_points`] reads inside each edge (the pin's).
pub const EDGE_POINTS: u32 = 8;

/// The most samples of a wall's thickness [`WallReading::field`] keeps (the pin's).
pub const MAX_FIELD: usize = 256;

/// The least reach of the rim test of a ball held at the other face's edge (the pin's `1e-5`
/// floor under the slack in `read_points`).
const RIM_FLOOR: f64 = 1e-5;

/// One side of a wall: a face's surface over its uv box, and which way its outward normal
/// runs.
#[derive(Debug, Clone, Copy)]
pub struct Side<'a> {
    /// The face.
    pub face: FaceId,
    /// Its surface.
    pub surface: &'a Surface,
    /// Its uv box.
    pub domain: Extent2d,
    /// `1.0` where the outward normal is the surface's natural one, `-1.0` where it runs the
    /// other way.
    pub outward: f64,
}

impl Side<'_> {
    /// The outward unit normal at `uv`; `None` at a pole or an apex.
    fn normal(&self, uv: Point2) -> Option<Vec3> {
        self.surface
            .normal(uv, ABOVE)
            .map(|n| n.as_vec() * self.outward)
    }

    /// The nearest point of the whole surface to `p` ([`Surface::invert`]: closed form on the
    /// analytic kinds, certified on NURBS, a net's foot polished on the definition on the
    /// procedural kinds), one unit of work.
    fn foot(
        &self,
        p: Point3,
        near: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Foot<Point2>, BodyqError> {
        budget.charge(1)?;
        Ok(self
            .surface
            .invert(p, Some(near), Some(&self.domain), budget, stop)
            .map_err(|e| BodyqError::of_surface(e, self.face))?
            .into_foot())
    }

    /// The point of the surface nearest `p` within the face's uv box, searched from `guess`
    /// (the pin's `face_evaluation::nearest`): Newton on the squared distance where its
    /// Hessian is positive, else Gauss-Newton (the first fundamental form), the guess and
    /// every step clamped to the box, at most [`MAX_NEAREST_STEPS`] steps; settled when a
    /// step moves `(u, v)` by no more than `4 eps` of `1 + |u|` (or `|v|`), or by no more
    /// than `sqrt(eps)` of it and at least half the step before. A local search: a foot held
    /// on a side of the box is that side's nearest point found, not the surface's, and the
    /// ball it gives is not square (module docs). One unit of work.
    ///
    /// # Errors
    ///
    /// [`BodyqUnsupported::NotSettled`] past the steps, where the metric is singular or the
    /// partials are not finite; Exhausted; Cancelled.
    fn nearest_in_box(
        &self,
        p: Point3,
        guess: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Foot<Point2>, BodyqError> {
        budget.charge(1)?;
        stop.check()?;
        let unsettled = BodyqError::Unsupported(BodyqUnsupported::NotSettled { face: self.face });
        let d = self.domain;
        let mut uv = d.clamp_point(guess);
        let mut last = f64::INFINITY;
        for _ in 0..MAX_NEAREST_STEPS {
            let j = self.surface.jet::<2>(uv, ABOVE);
            let s = j.point();
            let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                j.get(1, 0),
                j.get(0, 1),
                j.get(2, 0),
                j.get(1, 1),
                j.get(0, 2),
            ) else {
                return Err(unsettled);
            };
            let r = s - p.to_vec();
            let (fu, fv) = (r.dot(su), r.dot(sv));
            let (guu, guv, gvv) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (a, b, c) = (guu + r.dot(suu), guv + r.dot(suv), gvv + r.dot(svv));
            let det = a * c - b * b;
            // Newton where the Hessian is positive, else Gauss-Newton
            let (a, b, c, det) = if det > 0.0 && a > 0.0 && det.is_finite() {
                (a, b, c, det)
            } else {
                (guu, guv, gvv, guu * gvv - guv * guv)
            };
            if !(det > 0.0 && det.is_finite()) {
                return Err(unsettled);
            }
            let du = -(c * fu - b * fv) / det;
            let dv = -(a * fv - b * fu) / det;
            let next = d.clamp_point(Point2::new(uv.x + du, uv.y + dv));
            let size = ((next.x - uv.x).abs() / (1.0 + uv.x.abs()))
                .max((next.y - uv.y).abs() / (1.0 + uv.y.abs()));
            let settled =
                size <= 4.0 * f64::EPSILON || (size <= f64::EPSILON.sqrt() && size >= 0.5 * last);
            last = size;
            uv = next;
            if settled {
                let point = self.surface.point(uv);
                let distance = (point - p).length();
                if !distance.is_finite() {
                    return Err(unsettled);
                }
                return Ok(Foot {
                    at: uv,
                    point,
                    distance,
                });
            }
        }
        Err(unsettled)
    }
}

/// Face `face` of `body` as a side of a wall (the pin's `wall_face`): `None` for a face with
/// material on both sides or neither.
///
/// # Errors
///
/// Refused for a face the body does not have; a defect for one whose uv region has no box.
pub fn wall_side(body: &Brep, face: FaceId) -> Result<Option<Side<'_>>, BodyqError> {
    let f = face_of(body, face)?;
    let Some(outward) = material_sense(f) else {
        return Ok(None);
    };
    let domain = f
        .uv_box()
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face }))?;
    Ok(Some(Side {
        face,
        surface: f.surface(),
        domain,
        outward,
    }))
}

fn face_of(body: &Brep, face: FaceId) -> Result<Face<'_>, BodyqError> {
    body.face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))
}

/// The ball inside a wall that touches its first face at a point and its second face
/// ([`medial_ball`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ball {
    /// Its radius: half the wall's thickness there.
    pub radius: f64,
    /// Its centre: a point of the mid-surface.
    pub centre: Point3,
    /// Where it touches the first face.
    pub on_first: Point3,
    /// Where it touches the second face's surface: the centre's nearest point on it.
    pub contact: Point3,
    /// The contact's uv on the second face's surface.
    pub contact_uv: Point2,
    /// The dot product of the two outward unit normals at the two points: `-1` where they
    /// point straight apart, larger as they lean toward each other.
    pub opposed: f64,
    /// Whether the line from the contact to the centre runs along the surface's normal there
    /// (within [`SQUARE_SINE`]).
    pub square: bool,
}

/// Whether the ball of centre `c` touches the surface at `contact`, unit normal `n`, square.
fn touches_square(c: Point3, contact: Point3, n: Vec3) -> bool {
    let e = c - contact;
    let len = e.length();
    len <= f64::EPSILON || e.cross(n).length() <= SQUARE_SINE * len
}

/// The ball inside the wall that touches `a` at `uv` from the material side and touches `b`
/// (module docs): the root of `g(r) = d(p - r n, b) - r` in `(0, reach]` by Newton steps kept
/// inside a bracket that each step narrows (a bisection where Newton would leave it), the
/// distance to `b` the nearest point of its surface within its uv box, searched from `guess`
/// and then from the last foot (the pin's local search: a foot held on a side of the box
/// gives a ball that is not square).
///
/// `Ok(None)` is an answer: `p` lies on `b` within `slack` (no wall), no ball of radius up to
/// `reach` touches `b`, or a normal is missing at `p` or at the contact (a pole or an apex).
///
/// # Errors
///
/// Refused for a `reach` or `slack` that is not finite and positive, a side whose `outward` is
/// not `1` or `-1`, or a `uv` not finite; [`BodyqUnsupported::NotSettled`] past
/// [`MAX_BALL_STEPS`] or where a nearest-point search on `b` does not settle; Exhausted;
/// Cancelled.
#[allow(clippy::too_many_arguments)]
pub fn medial_ball(
    a: &Side<'_>,
    uv: Point2,
    b: &Side<'_>,
    guess: Point2,
    reach: f64,
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ball>, BodyqError> {
    if !(reach.is_finite() && reach > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "reach",
        }));
    }
    if !(slack.is_finite() && slack > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "slack",
        }));
    }
    for s in [a, b] {
        if s.outward != 1.0 && s.outward != -1.0 {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "outward",
            }));
        }
    }
    if !(uv.x.is_finite() && uv.y.is_finite() && guess.x.is_finite() && guess.y.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let p = a.surface.point(uv);
    let Some(n) = a.normal(uv) else {
        return Ok(None);
    };
    let inward = n * -1.0;
    let mut foot = b.nearest_in_box(p, guess, budget, stop)?;
    if foot.distance <= slack {
        return Ok(None);
    }
    // g at the far end of the bracket: still positive, no ball within reach touches b
    let far = b.nearest_in_box(p + inward * reach, foot.at, budget, stop)?;
    if far.distance - reach > 0.0 {
        return Ok(None);
    }
    let (mut lo, mut hi) = (0.0_f64, reach);
    // two walls straight apart: g(r) = d0 - 2 r, root d0 / 2
    let mut r = (0.5 * foot.distance).min(reach);
    let close = 4.0 * f64::EPSILON * (1.0 + reach);
    for _ in 0..MAX_BALL_STEPS {
        stop.check()?;
        let c = p + inward * r;
        foot = b.nearest_in_box(c, foot.at, budget, stop)?;
        let g = foot.distance - r;
        if g > 0.0 {
            lo = r;
        } else {
            hi = r;
        }
        if g.abs() <= close || hi - lo <= close {
            let Some(contact_n) = b.normal(foot.at) else {
                return Ok(None);
            };
            return Ok(Some(Ball {
                radius: r,
                centre: c,
                on_first: p,
                contact: foot.point,
                contact_uv: foot.at,
                opposed: n.dot(contact_n),
                square: touches_square(c, foot.point, contact_n),
            }));
        }
        // g' = e . inward - 1, e the unit vector from the foot to the centre
        let slope = if foot.distance > 0.0 {
            ((c - foot.point) * (1.0 / foot.distance)).dot(inward) - 1.0
        } else {
            -1.0
        };
        let newton = if slope < -f64::EPSILON {
            r - g / slope
        } else {
            f64::NAN
        };
        r = if newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
    }
    // the cap is this point's, not the budget's: the caller reads the next point
    Err(BodyqError::Unsupported(BodyqUnsupported::NotSettled {
        face: b.face,
    }))
}

/// How a wall's two faces relate ([`offset_relation`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Relation {
    /// The second face is the first's offset by `thickness` into the material, in closed
    /// form or by definition: the wall is `thickness ± bound` thick everywhere, `bound` how
    /// far from exactly aligned the two lie over the wall (0 for faces aligned exactly), or
    /// the bounds the faces' nets keep from their definitions.
    Exact {
        /// The wall's thickness.
        thickness: f64,
        /// The bound on how far the wall's thickness departs from it.
        bound: f64,
    },
    /// By proof (the pin's proof route, [`offset_bound`]): the second face's patch (its
    /// surface over its uv box) and the sheet `G`, the **first** face's patch moved by
    /// `thickness` into the material along the first face's own normal, are proved within
    /// `bound` of each other as point sets, both ways. The first face is always the one
    /// offset (the source): the same pair asked the other way round is another question and
    /// may answer otherwise. `bound` is `G`'s fit's, the proximity proof's and the second
    /// face's form's bounds, summed rounding up, never past the budget. Each part has its own
    /// argument: the distance and the side are `G`'s by construction (the move is against the
    /// first face's outward normal, on its own surface, `G`'s fold check proved over the
    /// whole box, its fit certified); the proximity is the proof's alone, which pairs no
    /// points (no identity of the two faces, no correspondence of their corners). Not
    /// claimed: that the second face's normals oppose the first's, or that the wall is
    /// `thickness ± bound` thick at every point by nearest feet (that needs a reach argument
    /// the proof does not make). The patches are the uv boxes, not the faces' trims (as the
    /// pin).
    Certified {
        /// The distance the first face is offset by: the wall's thickness as the balls
        /// read it.
        thickness: f64,
        /// The proved bound on how far the second face's patch and that offset lie from
        /// each other as point sets.
        bound: f64,
    },
    /// Not shown to be an offset wall within the budget.
    Unproved,
}

impl Relation {
    /// The thickness and its bound: for [`Relation::Exact`] the wall's, everywhere; for
    /// [`Relation::Certified`] the offset distance of the first face and how far the second
    /// face's patch lies from that offset as a point set (not a thickness at every point).
    #[must_use]
    pub const fn thickness(&self) -> Option<(f64, f64)> {
        match *self {
            Self::Exact { thickness, bound } | Self::Certified { thickness, bound } => {
                Some((thickness, bound))
            }
            Self::Unproved => None,
        }
    }
}

/// A surface of revolution or a plane, as the closed forms read it.
#[derive(Clone, Copy)]
enum Kind {
    Plane {
        origin: Point3,
        normal: Vec3,
    },
    Cone {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        tan: f64,
    },
    Sphere {
        centre: Point3,
        radius: f64,
    },
    Torus {
        centre: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
}

/// The kind of `s`, its axis the physical one: a cylinder's, cone's or torus's frame z times
/// its sense, the direction its `v` (a cone's radius `r + k v`) runs along.
fn kind_of(s: &Surface) -> Option<Kind> {
    Some(match s {
        Surface::Plane(p) => Kind::Plane {
            origin: p.frame().origin(),
            normal: p.frame().z().as_vec(),
        },
        Surface::Cylinder(c) => Kind::Cone {
            origin: c.frame().origin(),
            axis: c.frame().z().as_vec() * c.sense().sign(),
            radius: c.radius().mm(),
            tan: 0.0,
        },
        Surface::Cone(c) => Kind::Cone {
            origin: c.frame().origin(),
            axis: c.frame().z().as_vec() * c.sense().sign(),
            radius: c.radius().mm(),
            tan: c.slope(),
        },
        Surface::Sphere(s) => Kind::Sphere {
            centre: s.frame().origin(),
            radius: s.radius().mm(),
        },
        Surface::Torus(t) => Kind::Torus {
            centre: t.frame().origin(),
            axis: t.frame().z().as_vec() * t.sense().sign(),
            major: t.major().mm(),
            minor: t.minor().mm(),
        },
        _ => return None,
    })
}

impl Kind {
    /// The point the kind is placed by: a plane's or a cone's frame origin, a sphere's or a
    /// torus's centre.
    const fn origin(&self) -> Point3 {
        match *self {
            Self::Plane { origin, .. } | Self::Cone { origin, .. } => origin,
            Self::Sphere { centre, .. } | Self::Torus { centre, .. } => centre,
        }
    }
}

/// The distance between two analytic surfaces that are offsets of one another, in closed
/// form (the pin's `analytic_thickness`): parallel planes, coaxial cones of one half-angle
/// (cylinders among them, `|r_b - r_a| / sqrt(1 + tan^2)` at one point of the axis),
/// concentric spheres (`|R_a - R_b|`) and tori of one centre, axis and major radius
/// (`|r_a - r_b|`). Parallel and on one line or point as `near` reads it (coincidence over its
/// reach). `None` for two surfaces that are not, or not both analytic, or one on the other.
///
/// Read at `a`'s own origin (its frame's, or its centre): for two surfaces not exactly
/// aligned the distance differs from place to place, and [`offset_relation`] reads it over
/// the wall's patches.
#[must_use]
pub fn analytic_thickness(a: &Surface, b: &Surface, near: &Near) -> Option<f64> {
    let at = kind_of(a)?.origin();
    analytic_wall(a, b, near, at, 0.0, None).map(|(t, _)| t)
}

/// [`analytic_thickness`] read over the points within `within` of `at` (the wall's two
/// patches, `at` their box's centre): the thickness at the point of `a` nearest `at` (on a
/// cone, the point of its axis), and a bound on how far the distance between the two
/// surfaces departs from it at any point of either surface within `within` of `at`, to the
/// rounding of the coordinates (0 for surfaces aligned exactly).
///
/// The bound moves `b` onto `a`'s alignment by a rigid motion: no point within `D` of the
/// anchor moves farther than the anchors' offset plus `D` times the chord `|a_axis - b_axis|`
/// of the turn between them, and a distance changes by no more than the motion. Two aligned
/// kinds then differ only in size, read in closed form:
///
/// - planes, normals `n_a`, `n_b`, `s = |n_a × n_b|`: the anchor `q` is `at` dropped onto
///   `a`; a point `x` of `a` lies `(q - o_b) · n_b + (x - q) · n_b` from `b`, and `x - q` lies
///   in `a`, so the second term is at most `s |x - q|`; a point of `b` within `D` of `q` lies
///   within `t |n_a · n_b|` plus `s (D + t)` of `t` from `a`. Bound `s (D + 2 t)`.
/// - cones (cylinders among them), axes `a_a`, `a_b`, `σ` the sign of `a_a · a_b`, slopes
///   `k_a`, `σ k_b` differing by `δ`: the anchor `q` is `at` dropped onto `a`'s axis, `e` its
///   distance from `b`'s axis; once aligned, the radii at height `z` from `q` differ by
///   `Δ(z) = Δ(0) + δ z`, a point of either lies `|Δ(z)| / sqrt(1 + k^2)` from the other (`k`
///   the other's slope), and `|1 / sqrt(1 + k_a^2) - 1 / sqrt(1 + k_b^2)| <= δ`. Bound
///   `e + (|a_a - σ a_b| + δ) D + δ t sqrt(1 + k_a^2)`. The axes are the physical ones (the
///   frame's z times the sense, [`kind_of`]): a reversed cone's radius shrinks along its
///   frame's z, so two slopes of one sign on opposite senses are not alike. The generator
///   distance holds only while each point's foot on the other's generator is on its nappe:
///   with `heights` (the two patches' `v` spans), every point of both patches must be
///   ([`on_nappes`]), else `None`; past the apex the nearest point is the apex and the
///   distance grows faster than the bound reads.
/// - spheres: a point of `a` lies `| |x - c_b| - R_b |` from `b`, and `|x - c_b|` is within
///   `|c_a - c_b|` of `R_a`. Bound `|c_a - c_b|`, with no `D`.
/// - tori: centres `c_a`, `c_b`, the anchor `c_a`, `D` the farthest point from it; once
///   aligned, a point of `a`'s tube lies within `|R_a - R_b|` of `r_a` from `b`'s core
///   circle. Bound `|c_a - c_b| + |a_a - σ a_b| D + |R_a - R_b|`.
///
/// The pin reads the same classes with the terms at the frames' origins and the patches'
/// diameter (docs/12 `offset-bound-at-origins`), which misses where the patches lie far
/// from the origins.
fn analytic_wall(
    a: &Surface,
    b: &Surface,
    near: &Near,
    at: Point3,
    within: f64,
    heights: Option<[Extent1d; 2]>,
) -> Option<(f64, f64)> {
    let (ka, kb) = (kind_of(a)?, kind_of(b)?);
    let zone = near.coincidence().mm();
    let parallel = |x: Vec3, y: Vec3| near.one_line(x, y);
    // the angle the reach turns a coincidence into: the cones' tangents compared alike
    let sin_tol = zone / near.reach().mm();
    // the chord of the turn from x to y (or to -y), and its sign
    let turn = |x: Vec3, y: Vec3| {
        let sign = if x.dot(y) < 0.0 { -1.0 } else { 1.0 };
        ((x - y * sign).length(), sign)
    };
    // the farthest the points read lie from `q`
    let reach_of = |q: Point3| (q - at).length() + within;
    let (t, bound) = match (ka, kb) {
        (
            Kind::Plane {
                origin: oa,
                normal: na,
            },
            Kind::Plane {
                origin: ob,
                normal: nb,
            },
        ) if parallel(na, nb) => {
            let q = at - na * (at - oa).dot(na);
            let t = (q - ob).dot(nb).abs();
            (t, na.cross(nb).length() * (reach_of(q) + 2.0 * t))
        }
        (
            Kind::Cone {
                origin: oa,
                axis: aa,
                radius: ra,
                tan: ta,
            },
            Kind::Cone {
                origin: ob,
                axis: ab,
                radius: rb,
                tan: tb,
            },
        ) if parallel(aa, ab) => {
            let (chord, s) = turn(aa, ab);
            let q = oa + aa * (at - oa).dot(aa);
            // the anchor's distance from b's axis: the two axes on one line there
            let e = (q - ob).cross(ab).length();
            let delta = (s * tb - ta).abs();
            if e > zone || delta > sin_tol {
                return None;
            }
            // both radii at the anchor, and each `v` there
            let (va_q, vb_q) = ((q - oa).dot(aa), (q - ob).dot(ab));
            let ra_q = ra + ta * va_q;
            let rb_q = rb + tb * vb_q;
            let lean = (1.0 + ta * ta).sqrt();
            let t = (rb_q - ra_q).abs() / lean;
            let d = reach_of(q);
            if let Some([ha, hb]) = heights {
                // once aligned, heights `z` from `q` along a's axis: a's `v` at `va_q + z`,
                // b's at `vb_q + s z`
                let za = [ha.min() - va_q, ha.max() - va_q];
                let zb = [s * (hb.min() - vb_q), s * (hb.max() - vb_q)];
                let motion = e + chord * d;
                if !on_nappes((ra_q, ta), (rb_q, s * tb), za, zb, motion) {
                    return None;
                }
            }
            (t, e + (chord + delta) * d + delta * t * lean)
        }
        (
            Kind::Sphere {
                centre: ca,
                radius: ra,
            },
            Kind::Sphere {
                centre: cb,
                radius: rb,
            },
        ) if (ca - cb).length() <= zone => ((ra - rb).abs(), (ca - cb).length()),
        (
            Kind::Torus {
                centre: ca,
                axis: aa,
                major: ma,
                minor: na,
            },
            Kind::Torus {
                centre: cb,
                axis: ab,
                major: mb,
                minor: nb,
            },
        ) if (ca - cb).length() <= zone && parallel(aa, ab) && (ma - mb).abs() <= zone => {
            let (chord, _) = turn(aa, ab);
            (
                (na - nb).abs(),
                (ca - cb).length() + chord * reach_of(ca) + (ma - mb).abs(),
            )
        }
        _ => return None,
    };
    (t.is_finite() && t > zone && bound.is_finite()).then_some((t, bound))
}

/// Whether every point of each of two coaxial cones' patches has its foot on the other's
/// generator on the other's nappe, past the apex by more than `motion` can move it: the
/// condition under which a point's distance from the other cone is its distance from that
/// generator, `|R_a(z) - R_b(z)| / sqrt(1 + k^2)`, as [`analytic_wall`]'s bound reads it. Past
/// it, the point's nearest on the other cone is the apex (scx-surface `Cone::closest`).
///
/// Each cone is `(R, k)`, its radius `R + k z` at height `z` along the common axis; `za`,
/// `zb` the heights each patch spans. A point at height `z`, radius `rho`, has its foot on
/// the other's generator at radius `(R(z) + k^2 rho) / (1 + k^2)` (the generator through
/// the apex at angle `atan k` to the axis, the point dropped square onto it), which is on the
/// nappe while positive. On a patch, `rho` is the patch cone's own radius, so the foot's
/// radius is linear in `z`: its least is at an end of the patch's span. Moving the two cones
/// onto one axis moves no point farther than `motion`, which changes `R(z)` by at most
/// `|k| motion` and `rho` by at most `motion`: each end must clear `(|k| + k^2) motion`.
/// A cylinder (`k = 0`) has no apex and always holds.
fn on_nappes(a: (f64, f64), b: (f64, f64), za: [f64; 2], zb: [f64; 2], motion: f64) -> bool {
    // the least foot radius (times 1 + k^2) on `to` of `from`'s patch over `span`
    let clears = |to: (f64, f64), from: (f64, f64), span: [f64; 2]| {
        let (r, k) = to;
        let margin = (k.abs() + k * k) * motion;
        span.iter().all(|&z| {
            let foot = (r + k * z) + k * k * (from.0 + from.1 * z);
            foot.is_finite() && foot > margin
        })
    };
    clears(b, a, za) && clears(a, b, zb)
}

/// The certified box holding both sides' surfaces over their uv boxes: every point of the
/// wall lies in it. `None` where a box is refused or not finite.
fn patches(a: &Side<'_>, b: &Side<'_>) -> Option<Extent3d> {
    let both = a
        .surface
        .box_over(a.domain)?
        .union(b.surface.box_over(b.domain)?);
    let d = (both.max() - both.min()).length();
    d.is_finite().then_some(both)
}

/// Whether the wall between `a` and `b` is an offset wall, and how that is known (the pin's
/// `offset_relation`): in closed form, or by definition. `thickness` is the wall's thickness
/// as its balls read it; an exact thickness replaces it, taken only within `budget` of it
/// (and the definitions' bounds), with its bound within `budget`, so a relation never names
/// a wall other than the one the balls found.
///
/// - **Closed form** ([`analytic_wall`]): planes, cylinders, cones, spheres and tori, the
///   closed form and its bound read over the two patches (their certified box), not at the
///   surfaces' origins; analytic surfaces are aligned as `coincidence` over the wall's span
///   reads them. A pair the closed form reads is answered there.
/// - **By definition** ([`defined_thickness`]): one face an offset of the other's surface, or
///   both offsets of one base, the thickness exact from the definitions and proved
///   identities, the bound the faces' kept bounds ([`kept_bound`]). A kept bound only
///   stated ([`kept_bound_proved`] false: a net built under [`scx_num::Proofs::Defer`])
///   never enters it.
/// - **By proof** ([`offset_bound`]): every other pair, the first face's patch (`a`, always
///   the source: which face is offset is part of the answer, review 1218zzDH) offset by
///   `thickness` into the material and proved within `budget` of the second's, both ways:
///   [`Relation::Certified`] at `thickness`. [`Relation::Unproved`] where the proof is
///   refused, its offset is not certified, the second face has no form with a bound (an
///   analytic kind other than a plane) or the bound passes `budget`; the same pair asked the
///   other way round may then be proved, as offsetting the other face is another question.
///
/// Either is of the surfaces as defined; [`WallReading::rests_on`] says what those rest on.
///
/// # Errors
///
/// Refused for a `thickness`, `budget` or `coincidence` that is not finite and positive, and
/// for an `outward` other than `1` or `-1`; `work` running out ([`BodyqError::Exhausted`])
/// and `stop` ([`BodyqError::Cancelled`]) in the proof's offset; a defect of the offset's
/// fit.
pub fn offset_relation(
    a: &Side<'_>,
    b: &Side<'_>,
    thickness: f64,
    budget: f64,
    coincidence: f64,
    work: &mut Budget,
    stop: &Stop,
) -> Result<Relation, BodyqError> {
    for (x, name) in [(thickness, "thickness"), (budget, "budget")] {
        if !(x.is_finite() && x > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption { name }));
        }
    }
    outward_signs(a, b)?;
    if let Some((t, bound)) = closed_form(a, b, coincidence)? {
        return Ok(if (t - thickness).abs() <= budget && bound <= budget {
            Relation::Exact {
                thickness: t,
                bound,
            }
        } else {
            Relation::Unproved
        });
    }
    let (sa, sb) = (a.surface, b.surface);
    // a kept bound only stated (not proved) cannot enter a proved one
    if !(kept_bound_proved(sa) && kept_bound_proved(sb)) {
        return Ok(Relation::Unproved);
    }
    if let Some((t, bound)) = defined_thickness(a, b, thickness, budget) {
        // the definitions' bounds are the relation's: within the budget, or nothing is proved
        return Ok(if bound <= budget {
            Relation::Exact {
                thickness: t,
                bound,
            }
        } else {
            Relation::Unproved
        });
    }
    // The proof offsets the first face, as asked: exchanging which face is offset is another
    // operation, not the same distance read the other way (review 1218zzDH).
    Ok(match offset_bound(a, b, thickness, budget, work, stop)? {
        Some(bound) => Relation::Certified { thickness, bound },
        None => Relation::Unproved,
    })
}

/// The closed form's thickness and bound for the wall between `a` and `b`, read over the two
/// patches ([`analytic_wall`], with both patches' `v` spans for the cones' nappe gate);
/// `None` where the closed form does not read the pair (not two analytic surfaces of one
/// kind and ring, a patch box refused, or no span).
///
/// # Errors
///
/// Refused for a `coincidence` that is not finite and positive.
fn closed_form(
    a: &Side<'_>,
    b: &Side<'_>,
    coincidence: f64,
) -> Result<Option<(f64, f64)>, BodyqError> {
    let Some(both) = patches(a, b) else {
        return Ok(None);
    };
    let diagonal = (both.max() - both.min()).length();
    if diagonal <= 0.0 {
        return Ok(None);
    }
    let near = Near::new(Length::from_mm(coincidence), Length::from_mm(diagonal))?;
    let heights = [a.domain.y_interval(), b.domain.y_interval()];
    Ok(analytic_wall(
        a.surface,
        b.surface,
        &near,
        both.mid(),
        0.5 * diagonal,
        Some(heights),
    ))
}

/// Whether `s`'s net lies within a proved bound of the definition it keeps ([`kept_bound`])
/// (the pin's `kept_bound_proved`): true where it keeps none. A procedural surface whose net
/// was built under [`scx_num::Proofs::Defer`] ([`NetProof::Deferred`]: an offset sheet or a
/// blend fitted by the pin's sampled rule) states an estimate, not a bound, and may not enter
/// a wall's bound as proved. A net that stopped past its aim ([`NetProof::Unproven`]) keeps a
/// certified bound, only a looser one. True says how near the net is to that definition, not that
/// the definition is proved: [`Surface::rests_on`] says what it rests on without proof.
#[must_use]
pub fn kept_bound_proved(s: &Surface) -> bool {
    !matches!(s, Surface::Procedural(p) if matches!(p.proof(), NetProof::Deferred { .. }))
}

/// The bound `s`'s net keeps from its definition (the pin's `Surface::certified_bound`): a
/// procedural surface's net bound ([`Procedural::proof`](scx_surface::Procedural::proof)), infinite for one only estimated;
/// 0 for every other kind, which is its own form.
fn kept_bound(s: &Surface) -> f64 {
    match s {
        Surface::Procedural(p) => match p.proof() {
            NetProof::Certified { bound } | NetProof::Unproven { bound, .. } => bound,
            NetProof::Deferred { .. } => f64::INFINITY,
        },
        _ => 0.0,
    }
}

/// `side`'s offset definition (the pin's `definition`), where it is one the thickness may be
/// read from over the side's box, with that box in the base's parameters (through the
/// definition's flips): an offset sheet `B + d N` of its base `B` along the base's normal, its
/// net proved against it (not deferred) over a box holding the side's ([`Offset::over`]), the
/// side's box proved free of folds ([`Fold::Clear`] over an [`Offset::regular`] holding it,
/// checked over the whole of that box, not only a face's part of it, [`Offset::on_region`]:
/// where `1 - k d` is not proved positive the sheet need not lie `|d|` from the base), and not
/// placed ([`Offset::place`] the identity; a placed sheet is the image of the base's offset,
/// which the definition alone does not relate to the other face). The pin reads the
/// definition whatever box the face uses (docs/12 `offset-wall-definition-past-its-proofs`).
fn definition<'s>(side: &Side<'s>) -> Option<(&'s Offset, [f64; 4])> {
    let Surface::Procedural(p) = side.surface else {
        return None;
    };
    let Definition::Offset(o) = p.definition() else {
        return None;
    };
    let used = side.domain;
    let proved = !matches!(p.proof(), NetProof::Deferred { .. })
        && o.proof().fold() == Fold::Clear
        && !o.on_region()
        && within(corners(o.regular()), corners(used))
        && within(corners(o.over()), corners(used))
        && *o.place() == Affine::IDENTITY;
    if !proved {
        return None;
    }
    let ([u0, u1], [v0, v1]) = (span(used.x_interval()), span(used.y_interval()));
    let [fu, fv] = o.flip();
    let turned = |lo: f64, hi: f64, flip: bool| if flip { [-hi, -lo] } else { [lo, hi] };
    let ([bu0, bu1], [bv0, bv1]) = (turned(u0, u1, fu), turned(v0, v1, fv));
    Some((o, [bu0, bu1, bv0, bv1]))
}

/// Whether the box `r` lies in the box `outer` (both `[u0, u1, v0, v1]`).
fn within(outer: [f64; 4], r: [f64; 4]) -> bool {
    outer[0] <= r[0] && r[1] <= outer[1] && outer[2] <= r[2] && r[3] <= outer[3]
}

/// `[lo, hi]` of `e`.
fn span(e: Extent1d) -> [f64; 2] {
    [e.min(), e.max()]
}

/// The box `[u0, u1, v0, v1]` of `e`.
fn corners(e: Extent2d) -> [f64; 4] {
    let ([u0, u1], [v0, v1]) = (span(e.x_interval()), span(e.y_interval()));
    [u0, u1, v0, v1]
}

/// Whether `x` and `y` are one surface over the boxes `[u0, u1, v0, v1]` of each that are
/// used, and if so which way their normals run (the pin's `one_surface_sense`): `Some(1.0)`
/// where their normals run the same way, `Some(-1.0)` where they run opposite ways, `None`
/// where that is not proved. One record is one surface, its normal its own (no proof needed:
/// the identity map). Otherwise their exact NURBS forms are proved identical through an
/// affine parameter map ([`coincide::full`], a rational identity of their Bernstein
/// coefficients, no tolerance), whose orientation gives the sense
/// ([`coincide::AffineMap::keeps_orientation`]), and both used boxes lie in the overlap the
/// identity is proved on ([`coincide::Coincidence::covers_in_a`], its ends rounded inward):
/// an identity proved where the two overlap says nothing of a part of one past the other
/// (review 1218zzCJ; the pin asks for none, docs/12 `offset-wall-definition-past-its-proofs`).
fn one_surface_sense(
    (x, used_x): (&Surface, [f64; 4]),
    (y, used_y): (&Surface, [f64; 4]),
) -> Option<f64> {
    if x == y {
        return Some(1.0);
    }
    let proved = coincide::full(x.exact_net()?, y.exact_net()?, false)?;
    if !(proved.covers_in_a(used_x) && proved.covers_in_b(used_y)) {
        return None;
    }
    Some(if proved.map.keeps_orientation() {
        1.0
    } else {
        -1.0
    })
}

/// The thickness the definitions of `a` and `b`'s surfaces give over their boxes, when one is
/// the other's offset by definition, with the two faces' kept bounds (the pin's
/// `defined_thickness`). Each definition is a sheet `B + d N` of its base `B` along the base's
/// normal `N` ([`definition`]):
/// - a sheet defined on the other face's surface is `|d|` from it;
/// - two sheets defined on one base, `B + d_x N` and `B' + d_y N'` with `B'` proved `B` and
///   `N'` proved `s N` (`s` = ±1, [`one_surface_sense`]), are `|d_x - s d_y|` apart.
///
/// Every value is taken from the definitions and the proved identities alone; no reading
/// chooses between them ([`agreed`]). `None` where they disagree, miss the reading, or no
/// definition relates the faces over the boxes they use.
fn defined_thickness(a: &Side<'_>, b: &Side<'_>, estimate: f64, budget: f64) -> Option<(f64, f64)> {
    let (x, y) = (a.surface, b.surface);
    let bounds = kept_bound(x) + kept_bound(y);
    let (dx, dy) = (definition(a), definition(b));
    let mut values: Vec<f64> = Vec::new();
    if let Some((d, base)) = dy
        && one_surface_sense((d.base(), base), (x, corners(a.domain))).is_some()
    {
        values.push(d.distance().mm().abs());
    }
    if let Some((d, base)) = dx
        && one_surface_sense((d.base(), base), (y, corners(b.domain))).is_some()
    {
        values.push(d.distance().mm().abs());
    }
    if let (Some((dx, bx)), Some((dy, by))) = (dx, dy)
        && let Some(sense) = one_surface_sense((dx.base(), bx), (dy.base(), by))
    {
        values.push((dx.distance().mm() - sense * dy.distance().mm()).abs());
    }
    agreed(&values, estimate, budget, bounds).map(|t| (t, bounds))
}

/// The thickness `values` (each derived exactly) give (the pin's `agreed`): the first, where
/// every one is finite and positive, all agree with it within `bounds`, and it lies within
/// `budget + bounds` of `estimate`. `None` with no values or any other.
fn agreed(values: &[f64], estimate: f64, budget: f64, bounds: f64) -> Option<f64> {
    let first = *values.first()?;
    let sound = values
        .iter()
        .all(|t| t.is_finite() && *t > 0.0 && (t - first).abs() <= bounds);
    (sound && (first - estimate).abs() <= budget + bounds).then_some(first)
}

/// `s`'s NURBS form over `over` in its own uv, read as the proximity proof's target, with a
/// bound on how far the form's point at each `uv` of `over` lies from `s`'s (review
/// 1218zzDH: every change made in reaching the form is counted, none left out):
/// - a NURBS surface: itself, 0 (the proof reads it over `over` as it is,
///   [`coincide::within_tolerance_over`]: nothing restricted, refined or rounded first);
/// - a procedural surface: its net, which stands for it within its proved bound
///   ([`Procedural::net_over`](scx_surface::Procedural::net_over), the larger of that and
///   [`kept_bound`]), the net read over `over` as it is;
/// - a plane: its bilinear image ([`Surface::to_nurbs`]), whose four control points are the
///   plane's corners rounded: each corner's distance from the exact one is bounded by the
///   plane's formula in outward interval arithmetic, and the image is the bilinear blend of
///   its corners as the plane is of the exact ones, so no point is farther than the farthest
///   corner;
/// - any other kind: `None`. Its image's arcs carry weights no double holds, and nothing
///   bounds how far that moves its points.
fn target_form<'s>(s: &'s Surface, over: &Extent2d) -> Option<(Cow<'s, NurbsSurface<3>>, f64)> {
    match s {
        Surface::Nurbs(n) => Some((Cow::Borrowed(&**n), 0.0)),
        Surface::Procedural(p) => {
            let (net, pad) = p.net_over(over)?;
            Some((Cow::Borrowed(&**net), pad.max(kept_bound(s))))
        }
        Surface::Plane(plane) => {
            let form = s.to_nurbs(over).ok()?;
            let net = form.points();
            if (net.nrows(), net.ncols()) != (2, 2) || form.weights().is_some() {
                return None;
            }
            let ([u0, u1], [v0, v1]) = (span(over.x_interval()), span(over.y_interval()));
            let mut most = 0.0_f64;
            for (i, u) in [u0, u1].into_iter().enumerate() {
                for (j, v) in [v0, v1].into_iter().enumerate() {
                    let c = net.get(i, j)?;
                    let exact = plane.eval(Ivl::from(u), Ivl::from(v), Point2::new(u, v));
                    let gap = |x: f64, e: Ivl| {
                        let d = (x - e.lo).abs().max((e.hi - x).abs());
                        Ivl::from(d) * Ivl::from(d)
                    };
                    let squared = gap(c[0], exact.x) + gap(c[1], exact.y) + gap(c[2], exact.z);
                    most = most.max(squared.sqrt().hi);
                }
            }
            most.is_finite().then_some((Cow::Owned(form), most))
        }
        _ => None,
    }
}

/// Whether `side`'s surface is proved regular over its box where that is in question, an
/// offset sheet offset again (review 1218zzDY): its own fold check must have proved
/// [`Fold::Clear`] over an [`Offset::regular`] holding the read box (both in the sheet's own
/// coordinates: a reversed sheet's boxes are negated with it). A check run over a face's part
/// only ([`Offset::on_region`]) may leave folds elsewhere in that box, so the read box, carried
/// to the base's coordinates through the sheet's flips, is checked again over the whole box
/// ([`Offset::fold_on`], [`WholeBox`], the sheet's own distance). Past a proved box the sheet
/// may fold, where it has no normal to move along; the check of its own offset would then run
/// to [`scx_surface::MAX_FOLD_PIECES`] pieces and still prove nothing (the folding parabola's
/// sheet: minutes in a debug build). Every other surface: true (its offset's own fold check
/// decides).
///
/// # Errors
///
/// As [`fit_failed`]: `work` running out, `stop`, a defect of the base.
fn regular_source(side: &Side<'_>, work: &mut Budget, stop: &Stop) -> Result<bool, BodyqError> {
    let Surface::Procedural(p) = side.surface else {
        return Ok(true);
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(true);
    };
    let ([u0, u1], [v0, v1]) = (
        span(side.domain.x_interval()),
        span(side.domain.y_interval()),
    );
    if !(o.proof().fold() == Fold::Clear && within(corners(o.regular()), [u0, u1, v0, v1])) {
        return Ok(false);
    }
    if !o.on_region() {
        return Ok(true);
    }
    // the read box in the base's coordinates: each flipped direction negated back
    let [bu0, bu1, bv0, bv1] = on_base(side, o.flip());
    let Some(base_box) = Extent2d::from_bounds(bu0, bv0, bu1, bv1) else {
        return Ok(false);
    };
    match Offset::fold_on(o.base(), o.distance(), (base_box, &WholeBox), work, stop) {
        Ok(fold) => Ok(fold == Fold::Clear),
        Err(e) => fit_failed(e, side.face).map(|()| false),
    }
}

/// A fit or fold check's error as the proof route reads it: `work` running out and `stop`
/// carried through, a defect of `face`'s surface a defect; any other (a fold, no normal, a fit
/// refused) `Ok`, nothing proved.
fn fit_failed(e: ProceduralError, face: FaceId) -> Result<(), BodyqError> {
    match e {
        ProceduralError::Fit(ApproximateError::Exhausted(x)) => Err(BodyqError::of_budget(x)),
        ProceduralError::Fit(ApproximateError::Stopped(_)) => Err(BodyqError::Cancelled),
        e if e.kind() == ErrorKind::Defect => {
            Err(BodyqError::Defect(BodyqDefect::Surface { face }))
        }
        _ => Ok(()),
    }
}

/// Refuses a side whose `outward` is not `1` or `-1`, as [`medial_ball`] does: [`Side`] is
/// built by direct callers too, and another sign would scale the proof's move while the
/// answer names the depth asked (review 1218zzDY: depth 1 at outward -2 certified a wall 2
/// thick as 1).
fn outward_signs(a: &Side<'_>, b: &Side<'_>) -> Result<(), BodyqError> {
    if [a, b].iter().all(|s| s.outward == 1.0 || s.outward == -1.0) {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "outward",
        }))
    }
}

/// The source moved by `m`, as the proof reads it: a net, the uv box it is read over and the
/// bound of its distance from the exact move.
enum Moved<'s> {
    /// An offset fitted (certified: within its aim, its fold check `Clear` over the box).
    Fit(Offset),
    /// A surface's own form (the base itself, where the two moves cancel exactly).
    Form(Cow<'s, NurbsSurface<3>>),
}

impl Moved<'_> {
    fn net(&self) -> &NurbsSurface<3> {
        match self {
            Self::Fit(g) => g.net(),
            Self::Form(f) => f,
        }
    }
}

/// `side`'s box carried to its offset definition's base through the definition's flips.
fn on_base(side: &Side<'_>, flip: [bool; 2]) -> [f64; 4] {
    let ([u0, u1], [v0, v1]) = (
        span(side.domain.x_interval()),
        span(side.domain.y_interval()),
    );
    let turned = |lo: f64, hi: f64, flip: bool| if flip { [-hi, -lo] } else { [lo, hi] };
    let ([bu0, bu1], [bv0, bv1]) = (turned(u0, u1, flip[0]), turned(v0, v1, flip[1]));
    [bu0, bu1, bv0, bv1]
}

/// `a` moved `m` along its own normal, fitted within `quarter` (the proof's allocation), chosen
/// up front (review 1218zzEF; no swap, no second attempt):
///
/// - An offset sheet `S = B + h N` with no placement (already proved regular over the read box,
///   [`regular_source`]) is moved on its base: `S`'s unit normal is `sigma N` (`sigma` -1 for
///   one reversal of the definition, 1 for none or two), so `S + m sigma N` is exactly
///   `B + (h + sigma m) N` (the identity of `Offset::normal_direction_over`). The sum is
///   enclosed (an exact two-sum, else the doubles either side), the base offset by the end
///   farther from zero and the enclosure's width charged to the fit (`N` is a unit vector);
///   its fold check proves `1 - (h + sigma m) k > 0` at that end over the read box on the base,
///   so between it and zero too (linear in the distance): with `1 - h k > 0` (the sheet's own
///   check) the second fold factor `(1 - (h + sigma m) k) / (1 - h k)` is positive. Where the
///   two cancel exactly the move is the base itself, read as its own form with its error
///   ([`target_form`]). An enclosure holding zero, a sum not finite, or a fit and width past
///   `quarter`: `None`.
/// - Any other surface (a placed sheet among them: a shear or an uneven scale keeps no such
///   identity) is offset on itself ([`Offset::new`], its fit and fold check of the surface as
///   it is), over the read box.
///
/// # Errors
///
/// As [`fit_failed`].
fn moved_source<'s>(
    a: &Side<'s>,
    m: f64,
    quarter: f64,
    work: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Moved<'s>, [f64; 4], f64)>, BodyqError> {
    let fitted = |g: Offset, charge: f64, over: [f64; 4]| {
        // a fit past its aim or a fold left undecided proves nothing over the box (1218zzDH)
        let bound = add_up(g.bound(), charge);
        (g.proof().is_certified() && bound <= quarter).then_some((Moved::Fit(g), over, bound))
    };
    let on_itself = |work: &mut Budget| {
        match Offset::new(
            a.surface.clone(),
            Length::from_mm(m),
            a.domain,
            quarter,
            work,
            stop,
        ) {
            Ok(g) => Ok(fitted(g, 0.0, corners(a.domain))),
            // the offset folds, has no normal, or its fit is refused: nothing is proved
            Err(e) => fit_failed(e, a.face).map(|()| None),
        }
    };
    let Surface::Procedural(p) = a.surface else {
        return on_itself(work);
    };
    let Definition::Offset(o) = p.definition() else {
        return on_itself(work);
    };
    if *o.place() != Affine::IDENTITY {
        return on_itself(work);
    }
    let [fu, fv] = o.flip();
    let sm = if fu == fv { m } else { -m };
    let h = o.distance().mm();
    let s = h + sm;
    if !s.is_finite() {
        return Ok(None);
    }
    let over = on_base(a, o.flip());
    let Some(base_box) = Extent2d::from_bounds(over[0], over[2], over[1], over[3]) else {
        return Ok(None);
    };
    if s == 0.0 {
        // `h = -sigma m` exactly (a rounded sum is zero only then): the base itself
        return Ok(target_form(o.base(), &base_box).map(|(f, own)| (Moved::Form(f), over, own)));
    }
    // the rounding of `s` (two-sum, exact): zero only for an exact sum
    let back = s - h;
    let err = (h - (s - back)) + (sm - back);
    let (lo, hi) = if err == 0.0 {
        (s, s)
    } else {
        (s.next_down(), s.next_up())
    };
    if !(lo > 0.0 || hi < 0.0) {
        return Ok(None);
    }
    let far = if lo > 0.0 { hi } else { lo };
    // both ends of one sign within a factor of two: their difference is exact
    let width = hi - lo;
    let aim = (quarter - width).next_down();
    if aim.is_nan() || aim <= 0.0 {
        return Ok(None);
    }
    match Offset::new(
        o.base().clone(),
        Length::from_mm(far),
        base_box,
        aim,
        work,
        stop,
    ) {
        Ok(g) => Ok(fitted(g, width, over)),
        Err(e) => fit_failed(e, a.face).map(|()| None),
    }
}

/// `x + y` rounded up: at least the exact sum.
fn add_up(x: f64, y: f64) -> f64 {
    (x + y).next_up()
}

/// How far `b`'s patch lies from `a`'s patch offset by `depth` into the material (against
/// `a`'s outward normal), proved within `budget` (the pin's `offset_bound`): `G`, the offset
/// of `a`'s own surface over its uv box ([`Offset::new`], fitted within a quarter of
/// `budget`), certified ([`scx_surface::OffsetProof::is_certified`]: its net within the aim
/// of the offset and the box proved free of folds), is proved within what is left of `b`'s
/// form over its box ([`target_form`]), both ways ([`coincide::within_tolerance_over`]). The
/// bound is `G`'s, the proof's and the form's own, summed rounding up and checked against
/// `budget`. `None` where any step is refused, `G` is not certified, `b` has no form with a
/// bound, or the bound passes `budget`.
///
/// What the bound proves and why, part by part (reviews 1218zzCZ, 1218zzDH):
/// - an offset sheet as the source must be proved regular over its box first
///   ([`regular_source`]);
/// - `a` is the source, always: the sheet is `a`'s own surface moved along its own normal
///   (an analytic kind's, a NURBS surface's or a procedural surface's definition), never a
///   converted or restricted copy of it, so the move and the fold check are of the original
///   and no normal error enters;
/// - `G`'s net is within `G`'s bound of that sheet over the box, the fold check proved
///   ([`Fold::Clear`]) over the whole box, not a face's part of it;
/// - the proximity proof gives two-way set proximity of `G`'s net and `b`'s form over their
///   boxes and nothing else: it pairs no points, its corner check is a floating filter, and
///   its cells are each surface's own over exact sub-rectangles ([`scx_nurbs_surface::bezier::patch_on`],
///   each point with its rounding bound);
/// - `b`'s form is within its own bound of `b` at each `uv` ([`target_form`]).
///
/// So every point of `b`'s patch lies within the bound of the sheet and every point of the
/// sheet within it of `b`'s patch. It says nothing of `b`'s normals (they need not oppose
/// `a`'s), and it is not a nearest-foot thickness everywhere: that needs a reach argument
/// (the pin's `offset_wall` module conditions its ball argument on reach). The patches are the
/// uv boxes, not the trims (the pin's).
///
/// # Errors
///
/// Refused for a `depth` or `budget` that is not finite and positive and for an `outward`
/// other than `1` or `-1`; `work` running out and `stop` in the fold check and the offset's
/// fit; a defect of either.
fn offset_bound(
    a: &Side<'_>,
    b: &Side<'_>,
    depth: f64,
    budget: f64,
    work: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    for (x, name) in [(depth, "depth"), (budget, "budget")] {
        if !(x.is_finite() && x > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption { name }));
        }
    }
    outward_signs(a, b)?;
    stop.check()?;
    let (sa, sb) = (a.surface, b.surface);
    if !(kept_bound_proved(sa) && kept_bound_proved(sb)) {
        return Ok(None);
    }
    let Some((form, own)) = target_form(sb, &b.domain) else {
        return Ok(None);
    };
    if !regular_source(a, work, stop)? {
        return Ok(None);
    }
    // into the material: against the outward normal, `a`'s own
    let Some((g, over, fitted)) = moved_source(a, -a.outward * depth, 0.25 * budget, work, stop)?
    else {
        return Ok(None);
    };
    let spent = add_up(fitted, own);
    let left = (budget - spent).next_down();
    if left.is_nan() || left <= 0.0 {
        return Ok(None);
    }
    stop.check()?;
    let Some(e) =
        coincide::within_tolerance_over((g.net(), over), (&form, corners(b.domain)), left)
    else {
        return Ok(None);
    };
    let bound = add_up(spent, e);
    Ok((bound <= budget).then_some(bound))
}

/// What a wall may be (the pin's `WallLimits`, mm and degrees).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallLimits {
    /// The thinnest wall.
    pub min_thickness: f64,
    /// The thickest wall. Balls are sought up to this radius, so a wall up to twice as thick
    /// is still seen (and reported past the limit).
    pub max_thickness: f64,
    /// The largest angle between the two faces' normals, from straight apart (degrees).
    pub max_draft_degrees: f64,
    /// How far apart two points may be and be one.
    pub slack: f64,
    /// How far the mid-surface may lie from the true one, or with `tolerance_share` the most
    /// it may.
    pub tolerance: f64,
    /// A wall's tolerance as a share of its thickness, at most `tolerance`; 0 for
    /// `tolerance` itself.
    pub tolerance_share: f64,
}

impl WallLimits {
    /// Refuses limits that are not finite or in range.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::BadOption`] naming the first limit out of range.
    pub fn check(&self) -> Result<(), BodyqError> {
        let bad = |name| Err(BodyqError::Refused(BodyqRefusal::BadOption { name }));
        if !(self.min_thickness.is_finite() && self.min_thickness >= 0.0) {
            return bad("min_thickness");
        }
        if !(self.max_thickness.is_finite()
            && self.max_thickness > 0.0
            && self.min_thickness <= self.max_thickness)
        {
            return bad("max_thickness");
        }
        if !(self.max_draft_degrees.is_finite() && (0.0..90.0).contains(&self.max_draft_degrees)) {
            return bad("max_draft_degrees");
        }
        if !(self.slack.is_finite() && self.slack > 0.0) {
            return bad("slack");
        }
        if !(self.tolerance.is_finite() && self.tolerance > 0.0) {
            return bad("tolerance");
        }
        if !(self.tolerance_share.is_finite() && self.tolerance_share >= 0.0) {
            return bad("tolerance_share");
        }
        Ok(())
    }

    /// The tolerance of a wall `thickness` thick: `tolerance`, or `tolerance_share` of the
    /// thickness when that is less (and the share is not 0).
    #[must_use]
    pub fn tolerance_of(&self, thickness: f64) -> f64 {
        if self.tolerance_share > 0.0 {
            (self.tolerance_share * thickness).min(self.tolerance)
        } else {
            self.tolerance
        }
    }
}

/// How one face of a pair read against the other.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SideReading {
    /// Grid points inside the face.
    pub interior: usize,
    /// Of them, those that met the other face.
    pub met: usize,
    /// Of them, those whose ball found no face across within reach.
    pub missed: usize,
    /// Of them, those whose ball touched the other face's surface more than one wall past
    /// its edge, or not square, or where the two outward normals lie a right angle or more
    /// from straight apart.
    pub off: usize,
    /// Of them, those whose two normals lean further apart than the largest draft.
    pub steep: usize,
    /// Of them, those where the wall is thinner than the least thickness.
    pub too_thin: usize,
    /// Of them, those where the wall is thicker than the largest thickness.
    pub too_thick: usize,
    /// Edge points read.
    pub edges: usize,
    /// Of them, those that met the other face.
    pub edges_met: usize,
    /// The largest angle between the two normals over the points that met or were steep,
    /// from straight apart (degrees).
    pub draft_degrees: f64,
    /// Points, inside or on an edge, whose first ball was not square or was none and that
    /// were searched again (the pin's retry, [`Owed::PinRetry`]).
    pub reseeded: usize,
}

impl SideReading {
    /// Whether every point read met the other face.
    #[must_use]
    pub const fn whole(&self) -> bool {
        self.interior > 0 && self.met == self.interior && self.edges_met == self.edges
    }
}

/// What [`read_wall`] found between two faces.
#[derive(Debug, Clone, PartialEq)]
pub struct WallReading {
    /// The first face read against the second, and the second against the first.
    pub sides: [SideReading; 2],
    /// The wall's thickness at points that met: the ball's centre and its diameter. At most
    /// [`MAX_FIELD`], spread over the points.
    pub field: Vec<(Point3, f64)>,
    /// The mean, least and greatest diameter of the balls at points that met.
    pub thickness: Option<[f64; 3]>,
    /// The first ball from inside the first face (the second's, when the first has none)
    /// that touched the other face square, met or not.
    pub first: Option<Ball>,
    /// A face between the two, and a point of it inside the wall.
    pub blocked: Option<(FaceId, Point3)>,
    /// Of the balls checked (at most [`CLEAR_BALLS`]), those not proved clear of the other
    /// face's surface within the wall's tolerance ([`ball_clear_of`]).
    pub unproved_balls: usize,
    /// A point inside each face that met the other.
    pub inside: [Option<Point3>; 2],
    /// The holes (loops past the first) of each face.
    pub holes: [usize; 2],
    /// The wall's tolerance ([`WallLimits::tolerance_of`] its mean thickness).
    pub tolerance: f64,
    /// Whether the wall is an offset wall ([`offset_relation`] within twice `tolerance`, the
    /// first face the one offset where the relation is [`Relation::Certified`]),
    /// asked only of a [`WallReading::whole`] wall.
    pub relation: Relation,
    /// The reading's basis: always [`Basis::Sampled`], owed [`Owed::WallReading`] (module
    /// docs); `relation` is closed form on its own.
    pub basis: Basis,
    /// What `relation` rests on without proof, where it is not [`Relation::Unproved`]: the offset of
    /// one of the faces, or a face itself, defined on a pole read by estimate ([`Surface::rests_on`],
    /// [`Surface::offset_rests_on`], row `PF7215`). The bound is of the surfaces so defined.
    pub rests_on: Option<Owed>,
}

impl WallReading {
    /// [`Owed::PinRetry`] where a point of either face was searched again (the pin's
    /// `ball_at`, [`SideReading::reseeded`]); `None` where none was.
    #[must_use]
    pub const fn retried(&self) -> Option<Owed> {
        if self.sides[0].reseeded + self.sides[1].reseeded > 0 {
            Some(Owed::PinRetry)
        } else {
            None
        }
    }

    /// The diameter of the first ball found ([`WallReading::first`]).
    #[must_use]
    pub fn nearest(&self) -> Option<f64> {
        self.first.map(|b| 2.0 * b.radius)
    }

    /// Whether both faces met everywhere they were read, have as many holes, and nothing
    /// lies between them.
    #[must_use]
    pub fn whole(&self) -> bool {
        let [a, b] = &self.sides;
        let [ha, hb] = self.holes;
        a.whole() && b.whole() && ha == hb && self.blocked.is_none()
    }
}

const SAMPLED: Basis = Basis::Sampled {
    owed: Owed::WallReading,
};

/// Whether no point of `b`'s surface over its uv box comes nearer `ball`'s centre than its
/// radius less `margin`: a certified lower bound of the distance
/// ([`Surface::distance_floor`]). `false` where the bound falls short, none is proved, or
/// `ball.radius` or `margin` is not finite (or `margin` is negative).
#[must_use]
pub fn ball_clear_of(ball: &Ball, b: &Side<'_>, margin: f64) -> bool {
    if !(ball.radius.is_finite() && margin.is_finite() && margin >= 0.0) {
        return false;
    }
    let want = (ball.radius - margin).max(0.0);
    b.surface
        .distance_floor(ball.centre, Some(&b.domain), want)
        .is_some_and(|lower| lower >= want)
}

/// At most `most` of `items`, spread evenly over them in order: a running count.
fn spread<T>(items: &[T], most: usize) -> impl Iterator<Item = &T> {
    let len = items.len();
    let mut acc = len;
    items.iter().filter(move |_| {
        acc += most;
        if acc > len {
            acc -= len;
            true
        } else {
            false
        }
    })
}

/// The edges face `f` uses, each once, with the number of its uses of each (a seam twice).
fn face_edges(f: Face<'_>) -> Vec<(EdgeId, usize)> {
    let mut out: Vec<(EdgeId, usize)> = Vec::new();
    for u in f.uses() {
        let e = u.edge().id();
        match out.iter_mut().find(|(x, _)| *x == e) {
            Some((_, n)) => *n += 1,
            None => out.push((e, 1)),
        }
    }
    out
}

/// The edges that bound face `f` (its edges with a curve), less its seams.
///
/// # Errors
///
/// Refused for a face the body does not have.
pub fn boundary_edges(body: &Brep, face: FaceId) -> Result<Vec<EdgeId>, BodyqError> {
    let f = face_of(body, face)?;
    Ok(face_edges(f)
        .into_iter()
        .filter(|&(e, n)| {
            n == 1
                && body
                    .edge(e)
                    .is_some_and(|x| matches!(x.shape(), EdgeShape::Curve { .. }))
        })
        .map(|(e, _)| e)
        .collect())
}

/// Points along the edges of face `face` ([`EDGE_POINTS`] inside each edge at even fractions
/// of its interval, never its ends), at most [`MAX_EDGE_POINTS`], seams left out; and how many
/// holes the face has.
///
/// # Errors
///
/// Refused for a face the body does not have.
pub fn face_edge_points(body: &Brep, face: FaceId) -> Result<(Vec<Point3>, usize), BodyqError> {
    let f = face_of(body, face)?;
    let holes = f.loops().len().saturating_sub(1);
    let mut points = Vec::new();
    for e in boundary_edges(body, face)? {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        let (lo, hi) = (interval.min(), interval.max());
        for i in 1..=EDGE_POINTS {
            if points.len() >= MAX_EDGE_POINTS {
                return Ok((points, holes));
            }
            let t = lo + (hi - lo) * (f64::from(i) / (f64::from(EDGE_POINTS) + 1.0));
            points.push(curve.point(t));
        }
    }
    Ok((points, holes))
}

/// Whether `p` lies within `reach` of one of `edges` ([`edge_distance`]: a collapsed edge, a
/// sphere's or cone's pole, is its vertex).
fn near_boundary(
    body: &Brep,
    edges: &[EdgeId],
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    for &e in edges {
        if edge_distance(body, e, p, budget, stop)?.mm() <= reach {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The foot of `p` on face `face`'s surface when `p` lies on the face within `tolerance`
/// (the pin's `point_on_face` with its classification zone): the foot within `tolerance` of
/// `p`, and inside the face's loops or within `tolerance` of one of its edges.
///
/// # Errors
///
/// Refused for a `tolerance` not finite or negative; those of the face's foot and of its
/// edges' nearest points.
pub fn on_face_within(
    body: &Brep,
    face: FaceId,
    p: Point3,
    tolerance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BodyqError> {
    if !(tolerance.is_finite() && tolerance >= 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "tolerance",
        }));
    }
    let foot = face_uv(body, face, p, budget, stop)?;
    if foot.gap.mm() > tolerance {
        return Ok(None);
    }
    if foot.side == Some(UvSide::Inside) {
        return Ok(Some(foot.point));
    }
    let edges: Vec<EdgeId> = face_edges(face_of(body, face)?)
        .into_iter()
        .map(|(e, _)| e)
        .collect();
    Ok(near_boundary(body, &edges, foot.point, tolerance, budget, stop)?.then_some(foot.point))
}

/// The pairs of `faces` (indices into it, the lower first) whose tight boxes come within
/// `reach` of each other on every axis: a sweep along x over the boxes sorted by their least
/// x.
///
/// # Errors
///
/// Refused for a `reach` not finite or negative; those of the boxes.
pub fn wall_candidates(
    body: &Brep,
    faces: &[FaceId],
    reach: f64,
    cx: &mut Cx<'_>,
) -> Result<Vec<[usize; 2]>, BodyqError> {
    if !(reach.is_finite() && reach >= 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "reach",
        }));
    }
    let mut budget = cx.budget();
    let mut boxes = Vec::with_capacity(faces.len());
    for (i, &f) in faces.iter().enumerate() {
        cx.stop.check()?;
        let e = tight_box_charged(body, Entity::Face(f), cx.scratch, &mut budget, cx.stop)?;
        boxes.push((i, e));
    }
    boxes.sort_by(|p, q| p.1.x_min().total_cmp(&q.1.x_min()));
    let mut out = Vec::new();
    for (n, (i, ei)) in boxes.iter().enumerate() {
        for (j, ej) in boxes.iter().skip(n + 1) {
            if ej.x_min() > ei.x_max() + reach {
                break;
            }
            if boxes_meet(ei, ej, reach) {
                out.push([(*i).min(*j), (*i).max(*j)]);
            }
        }
    }
    out.sort_unstable();
    Ok(out)
}

/// Whether the boxes `p` and `q` come within `reach` of each other on every axis.
fn boxes_meet(p: &Extent3d, q: &Extent3d, reach: f64) -> bool {
    p.x_min() <= q.x_max() + reach
        && q.x_min() <= p.x_max() + reach
        && p.y_min() <= q.y_max() + reach
        && q.y_min() <= p.y_max() + reach
        && p.z_min() <= q.z_max() + reach
        && q.z_min() <= p.z_max() + reach
}

/// One face's reading against the other, as its points are read.
#[derive(Default)]
struct Read {
    side: SideReading,
    /// The balls at the points that met, interior first.
    met: Vec<Ball>,
    /// The first ball from inside the face that touched the other face square.
    first: Option<Ball>,
    /// Where the next search on the other face starts: the last square contact.
    guess: Option<Point2>,
}

/// The two faces of a pair, the first read against the second, and the limits.
#[derive(Clone, Copy)]
struct Pairing<'r, 's> {
    sides: [&'r Side<'s>; 2],
    /// The second face's boundary edges.
    across: &'r [EdgeId],
    /// The first face's.
    own: &'r [EdgeId],
    limits: &'r WallLimits,
}

/// The context every read takes.
struct Run<'b, 's> {
    body: &'b Brep,
    budget: &'s mut Budget,
    stop: &'s Stop,
}

impl Run<'_, '_> {
    fn on_face(&mut self, f: FaceId, p: Point3, tol: f64) -> Result<Option<Point3>, BodyqError> {
        on_face_within(self.body, f, p, tol, self.budget, self.stop)
    }

    fn near(&mut self, edges: &[EdgeId], p: Point3, reach: f64) -> Result<bool, BodyqError> {
        near_boundary(self.body, edges, p, reach, self.budget, self.stop)
    }

    /// The uvs of the centres of a `cells` × `cells` grid over `side`'s uv box that lie on
    /// its face within `slack`.
    fn grid_uvs(
        &mut self,
        side: &Side<'_>,
        cells: usize,
        slack: f64,
    ) -> Result<Vec<Point2>, BodyqError> {
        let d = side.domain;
        #[allow(clippy::cast_precision_loss)]
        let cell = |i: usize| (i as f64 + 0.5) / cells as f64;
        let mut out = Vec::new();
        for i in 0..cells {
            for j in 0..cells {
                self.stop.check()?;
                let uv = Point2::new(
                    d.x_min() + cell(i) * d.x_length(),
                    d.y_min() + cell(j) * d.y_length(),
                );
                if self
                    .on_face(side.face, side.surface.point(uv), slack)?
                    .is_some()
                {
                    out.push(uv);
                }
            }
        }
        Ok(out)
    }

    /// The uvs on face `f` of the points `edges`, and how many had none on its surface
    /// within the slack or the face's coincidence.
    fn edge_uvs(
        &mut self,
        f: FaceId,
        edges: &[Point3],
        slack: f64,
    ) -> Result<(Vec<Point2>, usize), BodyqError> {
        let within = slack.max(coincidence(self.body, face_of(self.body, f)?.accuracy()));
        let mut out = Vec::new();
        let mut unread = 0;
        for &p in edges.iter().take(MAX_EDGE_POINTS) {
            self.stop.check()?;
            let foot = face_uv(self.body, f, p, self.budget, self.stop)?;
            if foot.gap.mm() <= within {
                out.push(foot.uv);
            } else {
                unread += 1;
            }
        }
        Ok((out, unread))
    }

    /// The ball at `uv` of `a` that touches `other` ([`medial_ball`]), searched from `guess`
    /// on `other` (the pin's `ball_at`). One that does not touch square (its contact held on a
    /// side of `other`'s uv box, as a local search can be where the faces' parameters run
    /// differently, across a seam), or no ball, is searched again from the middle of
    /// `other`'s box and from the nearest point of its whole surface to the point; the first
    /// square ball is taken, else the first found. A search that does not settle is no ball.
    ///
    /// The second and third searches are the pin's retry ([`Owed::PinRetry`], RD row asked
    /// for in PF4587's hand-back): each point searched again is counted in
    /// [`SideReading::reseeded`].
    fn ball_at(
        &mut self,
        a: &Side<'_>,
        uv: Point2,
        other: &Side<'_>,
        guess: Point2,
        limits: &WallLimits,
        side: &mut SideReading,
    ) -> Result<Option<Ball>, BodyqError> {
        let solve = |seed: Point2, budget: &mut Budget| match medial_ball(
            a,
            uv,
            other,
            seed,
            limits.max_thickness,
            limits.slack,
            budget,
            self.stop,
        ) {
            Err(BodyqError::Unsupported(BodyqUnsupported::NotSettled { .. })) => Ok(None),
            found => found,
        };
        let first = solve(guess, self.budget)?;
        if first.is_some_and(|ball| ball.square) {
            return Ok(first);
        }
        side.reseeded += 1;
        let global = other
            .foot(
                a.surface.point(uv),
                other.domain.mid(),
                self.budget,
                self.stop,
            )?
            .at;
        let mut found = first;
        for seed in [other.domain.mid(), global] {
            match solve(seed, self.budget)? {
                Some(ball) if ball.square => return Ok(Some(ball)),
                Some(ball) if found.is_none() => found = Some(ball),
                _ => {}
            }
        }
        Ok(found)
    }

    /// Reads the points `uvs` of the pair's first face against its second, into `read`.
    fn read_points(
        &mut self,
        pairing: Pairing<'_, '_>,
        uvs: &[Point2],
        on_edge: bool,
        read: &mut Read,
    ) -> Result<(), BodyqError> {
        let Pairing {
            sides: [a, other],
            limits,
            ..
        } = pairing;
        let cos_draft = fmath::cos(limits.max_draft_degrees.to_radians());
        let draft_of = |ball: &Ball| fmath::acos((-ball.opposed).clamp(-1.0, 1.0)).to_degrees();
        let middle = other.domain.mid();
        for &uv in uvs {
            self.stop.check()?;
            if on_edge {
                read.side.edges += 1;
            } else {
                read.side.interior += 1;
            }
            let guess = read.guess.unwrap_or(middle);
            let Some(ball) = self.ball_at(a, uv, other, guess, limits, &mut read.side)? else {
                if !on_edge {
                    read.side.missed += 1;
                }
                continue;
            };
            if ball.square {
                read.guess = Some(ball.contact_uv);
            }
            let thickness = 2.0 * ball.radius;
            // the other face, or its surface within one wall past its edge
            let rim = thickness.max(limits.slack);
            if on_edge {
                // across from the other face's boundary, not its material
                if self.near(pairing.across, ball.contact, rim)? {
                    read.side.edges_met += 1;
                }
                continue;
            }
            let touches = ball.square
                && ball.opposed < 0.0
                && self.on_face(other.face, ball.contact, rim)?.is_some();
            if !touches {
                // a rim crossed at a slant, the ball held at the other face's edge: it meets,
                // and gives no thickness
                let at_rim = !ball.square
                    && ball.opposed < 0.0
                    && self.near(pairing.own, ball.on_first, rim)?
                    && self.near(pairing.across, ball.contact, limits.slack.max(RIM_FLOOR))?;
                if at_rim {
                    read.side.met += 1;
                } else {
                    read.side.off += 1;
                }
                continue;
            }
            if read.first.is_none() {
                read.first = Some(ball);
            }
            let side = &mut read.side;
            if ball.opposed > -cos_draft {
                side.steep += 1;
                side.draft_degrees = side.draft_degrees.max(draft_of(&ball));
            } else if thickness < limits.min_thickness - limits.slack {
                side.too_thin += 1;
            } else if thickness > limits.max_thickness + limits.slack {
                side.too_thick += 1;
            } else {
                side.met += 1;
                side.draft_degrees = side.draft_degrees.max(draft_of(&ball));
                read.met.push(ball);
            }
        }
        Ok(())
    }

    /// The pair's first face read against the second on a `cells` × `cells` grid.
    fn read_inside(&mut self, pairing: Pairing<'_, '_>, cells: usize) -> Result<Read, BodyqError> {
        let uvs = self.grid_uvs(pairing.sides[0], cells, pairing.limits.slack)?;
        let mut read = Read::default();
        self.read_points(pairing, &uvs, false, &mut read)?;
        Ok(read)
    }

    /// The pair's first face's edges read against the second, into `read`; its holes.
    fn read_edges(
        &mut self,
        pairing: Pairing<'_, '_>,
        read: &mut Read,
    ) -> Result<usize, BodyqError> {
        let f = pairing.sides[0].face;
        let (points, holes) = face_edge_points(self.body, f)?;
        let (uvs, unread) = self.edge_uvs(f, &points, pairing.limits.slack)?;
        read.side.edges += unread;
        self.read_points(pairing, &uvs, true, read)?;
        Ok(holes)
    }

    /// A face inside the wall `thickness` thick between `sides` and a point of it there:
    /// of the faces that share no edge with either and whose box comes within `thickness` of
    /// theirs, the first with a point in the wall over both faces (feet within `slack` of
    /// them). The point is the face's at the middle of its uv box when that lies on the face,
    /// else its first edge point.
    fn face_inside(
        &mut self,
        sides: [&Side<'_>; 2],
        thickness: f64,
        slack: f64,
    ) -> Result<Option<(FaceId, Point3)>, BodyqError> {
        let body = self.body;
        let mut touching = vec![sides[0].face, sides[1].face];
        let mut wall: Option<Extent3d> = None;
        for s in sides {
            let f = face_of(body, s.face)?;
            for (e, _) in face_edges(f) {
                for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                    if !touching.contains(&fin.face) {
                        touching.push(fin.face);
                    }
                }
            }
            let b = f
                .bounding_box()
                .ok_or(BodyqError::Defect(BodyqDefect::NoFaceBox { face: s.face }))?;
            wall = Some(wall.map_or(b, |w| w.union(b)));
        }
        let Some(wall) = wall else {
            return Ok(None);
        };
        for g in body.faces() {
            self.stop.check()?;
            let id = g.id();
            if touching.contains(&id) {
                continue;
            }
            let Some(gb) = g.bounding_box() else {
                continue;
            };
            if !boxes_meet(&gb, &wall, thickness) {
                continue;
            }
            let middle = match g.uv_box() {
                Some(d) => self.on_face(id, g.surface().point(d.mid()), slack)?,
                None => None,
            };
            let point = match middle {
                Some(p) => Some(p),
                None => face_edge_points(body, id)?.0.first().copied(),
            };
            if let Some(p) = point
                && self.holds(sides, thickness, &[p], slack, slack)?
            {
                return Ok(Some((id, p)));
            }
        }
        Ok(None)
    }

    /// [`offset_wall_holds`], each foot on its face within `past` of its edges.
    fn holds(
        &mut self,
        sides: [&Side<'_>; 2],
        thickness: f64,
        points: &[Point3],
        slack: f64,
        past: f64,
    ) -> Result<bool, BodyqError> {
        for &p in points {
            finite_point(p)?;
            let mut sum = 0.0;
            for s in sides {
                let foot = s.foot(p, s.domain.mid(), self.budget, self.stop)?;
                if self.on_face(s.face, foot.point, past)?.is_none() {
                    return Ok(false);
                }
                sum += foot.distance;
            }
            if sum > thickness + slack {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The reading of a pair that is no wall.
fn no_wall(
    sides: [SideReading; 2],
    first: Option<Ball>,
    holes: [usize; 2],
    limits: &WallLimits,
) -> WallReading {
    WallReading {
        sides,
        field: Vec::new(),
        thickness: None,
        first,
        blocked: None,
        unproved_balls: 0,
        inside: [None, None],
        holes,
        tolerance: limits.tolerance_of(limits.max_thickness),
        relation: Relation::Unproved,
        basis: SAMPLED,
        rests_on: None,
    }
}

fn holes_of(body: &Brep, f: FaceId) -> Result<usize, BodyqError> {
    Ok(face_of(body, f)?.loops().len().saturating_sub(1))
}

/// The evidence that faces `fa` and `fb` of `body` bound one wall (module docs; the pin's
/// `read_wall`): each face read against the other at its grid and its edges, the thickness
/// the balls give, whether something lies between them, and for a whole wall whether it is an
/// offset wall in closed form within twice its tolerance ([`offset_relation`]). `Ok(None)` for
/// a face with material on both sides or neither.
///
/// A pair is first read on a [`COARSE`] grid of each face: where points of both lie on their
/// faces and none meets the other, it is no wall. The first face's edges, and the second
/// face, are read only once a point inside the first met.
///
/// # Errors
///
/// Refused for limits out of range ([`WallLimits::check`]) or one face twice; those of the
/// faces' inversions and edges; Exhausted or Cancelled.
pub fn read_wall(
    body: &Brep,
    fa: FaceId,
    fb: FaceId,
    limits: &WallLimits,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<WallReading>, BodyqError> {
    limits.check()?;
    if fa == fb {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "faces",
        }));
    }
    let (Some(sa), Some(sb)) = (wall_side(body, fa)?, wall_side(body, fb)?) else {
        return Ok(None);
    };
    let (edges_a, edges_b) = (boundary_edges(body, fa)?, boundary_edges(body, fb)?);
    let ab = Pairing {
        sides: [&sa, &sb],
        across: &edges_b,
        own: &edges_a,
        limits,
    };
    let ba = Pairing {
        sides: [&sb, &sa],
        across: &edges_a,
        own: &edges_b,
        limits,
    };
    let mut run = Run { body, budget, stop };
    // coarse: a pair whose faces both read somewhere and meet nowhere is no wall
    let (ca, cb) = (run.read_inside(ab, COARSE)?, run.read_inside(ba, COARSE)?);
    if ca.side.interior > 0 && cb.side.interior > 0 && ca.side.met == 0 && cb.side.met == 0 {
        let holes = [holes_of(body, fa)?, holes_of(body, fb)?];
        return Ok(Some(no_wall(
            [ca.side, cb.side],
            ca.first.or(cb.first),
            holes,
            limits,
        )));
    }
    let mut ra = run.read_inside(ab, GRID)?;
    // the coarse reading's searches again count with the full reading's
    ra.side.reseeded += ca.side.reseeded;
    if ra.side.met == 0 {
        let holes = [holes_of(body, fa)?, holes_of(body, fb)?];
        return Ok(Some(no_wall(
            [
                ra.side,
                SideReading {
                    reseeded: cb.side.reseeded,
                    ..SideReading::default()
                },
            ],
            ra.first.or(cb.first),
            holes,
            limits,
        )));
    }
    let holes_a = run.read_edges(ab, &mut ra)?;
    let mut rb = run.read_inside(ba, GRID)?;
    rb.side.reseeded += cb.side.reseeded;
    let holes_b = run.read_edges(ba, &mut rb)?;
    let balls: Vec<f64> = ra
        .met
        .iter()
        .chain(&rb.met)
        .map(|m| 2.0 * m.radius)
        .collect();
    #[allow(clippy::cast_precision_loss)]
    let thickness = (!balls.is_empty()).then(|| {
        let mean = balls.iter().sum::<f64>() / balls.len() as f64;
        let least = balls.iter().copied().fold(f64::INFINITY, f64::min);
        let most = balls.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        [mean, least, most]
    });
    let tolerance = thickness.map_or_else(
        || limits.tolerance_of(limits.max_thickness),
        |[mean, ..]| limits.tolerance_of(mean),
    );
    let blocked = match thickness {
        Some([_, _, most]) => run.face_inside([&sa, &sb], most, limits.slack)?,
        None => None,
    };
    let unproved_balls = spread(&ra.met, CLEAR_BALLS)
        .filter(|ball| !ball_clear_of(ball, &sb, tolerance))
        .count();
    let both: Vec<&Ball> = ra.met.iter().chain(&rb.met).collect();
    let field = spread(&both, MAX_FIELD)
        .map(|m| (m.centre, 2.0 * m.radius))
        .collect();
    let mut reading = WallReading {
        sides: [ra.side, rb.side],
        field,
        thickness,
        first: ra.first,
        blocked,
        unproved_balls,
        inside: [
            ra.met.first().map(|m| m.on_first),
            rb.met.first().map(|m| m.on_first),
        ],
        holes: [holes_a, holes_b],
        tolerance,
        relation: Relation::Unproved,
        basis: SAMPLED,
        rests_on: None,
    };
    if let Some([mean, ..]) = thickness.filter(|_| reading.whole()) {
        let zone = coincidence(body, None);
        reading.relation =
            offset_relation(&sa, &sb, mean, 2.0 * tolerance, zone, run.budget, run.stop)?;
        if reading.relation != Relation::Unproved {
            reading.rests_on =
                (sa.surface.offset_rests_on()).or_else(|| sb.surface.offset_rests_on());
        }
    }
    Ok(Some(reading))
}

/// Whether every one of `points` lies in the wall `thickness` thick between `faces` of `body`
/// within `slack` (the pin's `wall_holds`, ops `offset_wall_holds`): its distances to the two
/// faces' surfaces add up to no more than `thickness + slack`, and each foot lies on its face
/// or within `thickness` past its edges. True for no points. The feet are on the faces' surfaces as
/// defined: what one rests on without proof is [`Surface::rests_on`]'s to say, and whether the
/// distances still hold for the body meant is no part of the answer.
///
/// # Errors
///
/// Refused for a `thickness` or `slack` not finite and positive, a face with material on both
/// sides or neither, or a point not finite; those of the feet.
pub fn offset_wall_holds(
    body: &Brep,
    faces: [FaceId; 2],
    thickness: f64,
    points: &[Point3],
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    for (x, name) in [(thickness, "thickness"), (slack, "slack")] {
        if !(x.is_finite() && x > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption { name }));
        }
    }
    if points.is_empty() {
        return Ok(true);
    }
    let side = |f: FaceId| {
        wall_side(body, f)?.ok_or(BodyqError::Refused(BodyqRefusal::NoMaterialSide {
            face: f,
        }))
    };
    let (sa, sb) = (side(faces[0])?, side(faces[1])?);
    Run { body, budget, stop }.holds([&sa, &sb], thickness, points, slack, thickness)
}

/// How far face `fs` of `sheet`, a sheet made as face `f` of `body` offset by `depth` into
/// its material, lies from that exact offset, proved within `budget` ([`offset_bound`]; the
/// pin's `sheet_offset_bound`): what a sheet built halfway through a wall adds to its distance
/// from the wall's true mid-surface. `None` where it is not proved within `budget`, `f` has
/// material on both sides or neither, or a face's kept bound is only stated
/// ([`kept_bound_proved`]: the pin proves it first on a copy, `prove_kept_bound`, not ported
/// as Defer is being removed). The sheet's face is read on its surface alone: which side its
/// material is on does not enter. `f` is the source, offset on its own surface; a sheet face
/// of an analytic kind other than a plane has no form with a bound ([`offset_bound`]) and gives
/// `None`. The bound is of the surfaces as defined: what `f`'s offset rests on without proof is
/// [`Surface::offset_rests_on`]'s to say.
///
/// # Errors
///
/// Refused for a `depth` or `budget` not finite and positive, or a face a body does not
/// have; a defect for a face whose uv region has no box; `work` running out and `stop`; a
/// defect of the offset's fit.
pub fn sheet_offset_bound(
    body: &Brep,
    f: FaceId,
    sheet: &Brep,
    fs: FaceId,
    depth: f64,
    budget: f64,
    work: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    for (x, name) in [(depth, "depth"), (budget, "budget")] {
        if !(x.is_finite() && x > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption { name }));
        }
    }
    let made = face_of(sheet, fs)?;
    let made = Side {
        face: fs,
        surface: made.surface(),
        domain: made
            .uv_box()
            .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face: fs }))?,
        outward: 1.0,
    };
    let Some(side) = wall_side(body, f)? else {
        return Ok(None);
    };
    offset_bound(&side, &made, depth, budget, work, stop)
}

/// [`sheet_offset_bound`] under the caller's [`Cx`] (the pin's ops `offset_sheet_bound`,
/// there on record indices): its budget and stop flag. As there, the bound is from the offset as
/// defined; ask [`Surface::offset_rests_on`] of the surface of `face` for what that offset rests on
/// without proof, and [`Surface::rests_on`] of the sheet's.
///
/// # Errors
///
/// As [`sheet_offset_bound`].
pub fn offset_sheet_bound(
    body: &Brep,
    face: FaceId,
    (sheet, sheet_face): (&Brep, FaceId),
    depth: f64,
    budget: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, BodyqError> {
    let mut work = cx.budget();
    sheet_offset_bound(
        body, face, sheet, sheet_face, depth, budget, &mut work, cx.stop,
    )
}

/// One pair [`offset_walls`] read.
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetWall {
    /// The two faces, as indices into the caller's faces, the lower first.
    pub pair: [usize; 2],
    /// What [`read_wall`] read, the first index's face first; or its refusal of the pair.
    pub reading: Result<WallReading, BodyqError>,
}

/// The walls among `faces` of `body` (the pin's ops `offset_walls`): every pair whose tight
/// boxes come within the largest thickness ([`wall_candidates`]) and that holds a face of
/// `any_of` (every pair when it is empty), read by [`read_wall`], each once, in order. A pair
/// with a face with material on both sides or neither is left out; one the reading refuses is
/// listed with its refusal, and the others are still read.
///
/// # Errors
///
/// Refused for a face listed twice or limits out of range; those of the boxes; Exhausted or
/// Cancelled.
pub fn offset_walls(
    body: &Brep,
    faces: &[FaceId],
    any_of: &[FaceId],
    limits: &WallLimits,
    cx: &mut Cx<'_>,
) -> Result<Vec<OffsetWall>, BodyqError> {
    for (i, f) in faces.iter().enumerate() {
        if faces.get(..i).is_some_and(|before| before.contains(f)) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "faces",
            }));
        }
    }
    // limits out of range are the call's refusal, not every pair's
    limits.check()?;
    let mut out = Vec::new();
    for [i, j] in wall_candidates(body, faces, limits.max_thickness, cx)? {
        let (Some(&fa), Some(&fb)) = (faces.get(i), faces.get(j)) else {
            continue;
        };
        if !any_of.is_empty() && !any_of.contains(&fa) && !any_of.contains(&fb) {
            continue;
        }
        let mut budget = cx.budget();
        match read_wall(body, fa, fb, limits, &mut budget, cx.stop) {
            Ok(Some(r)) => out.push(OffsetWall {
                pair: [i, j],
                reading: Ok(r),
            }),
            Ok(None) => {}
            Err(e @ (BodyqError::Cancelled | BodyqError::Exhausted { .. })) => return Err(e),
            Err(e) => out.push(OffsetWall {
                pair: [i, j],
                reading: Err(e),
            }),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{agreed, spread};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::ParamAxis::U;
    use scx_nurbs_surface::{Net, NurbsSurface, coincide};

    /// The bicubic Bézier patch over `[0, 1]²` whose control points are `f` at the thirds
    /// (the pin's `bezier`).
    fn bezier(f: impl Fn(f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
        let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                points.push(f(f64::from(i) / 3.0, f64::from(j) / 3.0));
            }
        }
        NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
    }

    /// `s` with each of `ts` inserted once along `axis`.
    fn inserted(
        s: &NurbsSurface<3>,
        axis: scx_nurbs_surface::ParamAxis,
        ts: &[f64],
    ) -> NurbsSurface<3> {
        ts.iter()
            .fold(s.clone(), |out, &t| out.insert_knot(axis, t, 1).unwrap())
    }

    fn size(s: &NurbsSurface<3>) -> (usize, usize) {
        (s.points().nrows(), s.points().ncols())
    }

    /// The proof reads two nets of one surface broken at different knots, one run its
    /// parameters another way, as they are: nothing is refined or turned first (the pin's
    /// `knots_to_add`, `with_knots_of` and `aligned` are not ported, review 1218zzDH; their
    /// tests `a_refinement_past_the_cap_on_control_points_is_not_made` and
    /// `a_net_running_its_parameters_another_way_is_aligned_before_the_proof` as this
    /// geometry check). The wavy patch broken at its u-tenths, and that net transposed and
    /// reversed in u: each is proved within 1e-9 of the patch over its whole box (one surface:
    /// only the rounding of the insertions and of the reversed knots sets them apart).
    #[test]
    fn nets_broken_or_run_another_way_are_read_as_they_are() {
        let wavy = bezier(|u, v| [40.0 * u, 30.0 * v, 6.0 * u * (1.0 - u) + 4.0 * v * v]);
        let tenths: Vec<f64> = (1..10).map(|i| f64::from(i) / 10.0).collect();
        let fine = inserted(&wavy, U, &tenths);
        assert_eq!(size(&fine), (13, 4));
        let turned = fine.swapped().reversed(U);
        assert_ne!(turned.knots(U), fine.knots(U));
        let whole = |s: &NurbsSurface<3>| {
            let d = s.domain();
            [d.x_min(), d.x_max(), d.y_min(), d.y_max()]
        };
        for other in [&fine, &turned] {
            let e =
                coincide::within_tolerance_over((&wavy, whole(&wavy)), (other, whole(other)), 1e-6)
                    .unwrap();
            assert!(e <= 1e-9, "{e}");
        }
    }

    /// The values the definitions give are each exact: they must agree, and the balls' reading
    /// only checks the one they give; it never chooses between values (the pin's
    /// `definition_thicknesses_are_taken_only_when_they_agree_with_each_other_and_the_reading`).
    #[test]
    fn definition_thicknesses_are_taken_only_when_they_agree_with_each_other_and_the_reading() {
        assert_eq!(agreed(&[1.99], 1.99, 0.005, 0.0), Some(1.99));
        assert_eq!(agreed(&[2.0, 2.0], 2.0, 0.01, 0.0), Some(2.0));
        assert_eq!(agreed(&[2.0, 2.0 + 1e-9], 2.0, 0.01, 1e-8), Some(2.0));
        assert_eq!(agreed(&[1.99, 2.01], 2.0, 0.1, 0.0), None);
        assert_eq!(agreed(&[1.99], 2.01, 0.005, 0.0), None);
        assert_eq!(agreed(&[], 2.0, 0.01, 0.0), None);
        assert_eq!(agreed(&[f64::NAN], 2.0, 0.01, 0.0), None);
        assert_eq!(agreed(&[2.0, -2.0], 2.0, 0.01, 0.0), None);
    }

    #[test]
    fn spread_keeps_at_most_the_number_asked_spread_over_the_items() {
        let items: Vec<usize> = (0..10).collect();
        let three: Vec<usize> = spread(&items, 3).copied().collect();
        assert_eq!(three.len(), 3);
        // one in each third
        assert!(
            three.first().is_some_and(|x| *x < 4)
                && three.get(1).is_some_and(|x| (3..7).contains(x))
                && three.get(2).is_some_and(|x| *x >= 6),
            "{three:?}"
        );
        assert_eq!(spread(&items, 20).count(), 10);
        assert_eq!(spread(&items, 10).count(), 10);
        assert_eq!(spread(&items, 0).count(), 0);
        assert_eq!(spread::<usize>(&[], 5).count(), 0);
    }
}
