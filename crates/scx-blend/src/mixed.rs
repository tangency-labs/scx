// Written for solidcorex. Apache-2.0.
//! The certified Mixed corner's vertices (row `BL35m`, first step; research 80 "`BL35m` as
//! built"): where two blends of opposite convexity leave a vertex `V` along one tangent on a
//! common plane face `T` ([`CornerRoute::RailsCross`](crate::corner::CornerRoute::RailsCross),
//! the tangent peg's front edge and concave arc), the six vertices of the pin's Mixed corner
//! (`blend::blend_corner::mixed`, `calc_mixed_vert_geom`), in closed form.
//!
//! **The corner.** `B1` and `B2` are the two blends, `F1` and `F2` their other supports (the
//! walls), meeting at `V` on the unblended seam, a line along `T`'s normal. On `T` the blends'
//! rails cross at `X`. Each blend is trimmed by the other's rail on `T` swept along `T`'s
//! normal: `A` is where `B1`'s wall rail crosses that prism of `B2`'s rail, `B` where `B2`'s
//! wall rail crosses `B1`'s. `P` is where `B1`'s wall rail crosses the seam's line on the
//! seam's side of `V`, `Q` where `B2`'s crosses it past `V`. Which blend is `B1` is read from
//! that: the one whose wall rail meets the seam edge itself.
//!
//! **Closed form.** Every curve the corner reads is a line or a circle whose plane is
//! parallel to `T` (the seam a line along `T`'s normal), so each crossing is one of two such
//! curves seen along `T`'s normal: a line and a line, a line and a circle, or two circles in
//! `T`'s frame, solved in closed form and lifted back onto the curve it lies on, which keeps
//! its height above `T`. Each crossing is taken only inside the runs of the rails it lies on,
//! `A` and `B` only ahead of `V` towards `X` (a rail that runs out at `V` runs on past it,
//! where the other prism crosses it a second time), and only where exactly one is there: no search, no seed, no tolerance raised. The rails
//! are the blend faces' own for an analytic round (a line along a line, a coaxial circle along
//! a circle, through the traced feet); a round that is not analytic, a curve
//! of another kind, or a crossing that is missing or not unique is refused by name
//! ([`MixedError`]).
//!
//! **What this step proves.** The vertices are exact up to the closed forms' rounding, and
//! the corner has room: `X` lies strictly inside both rails' runs and off `V`, `A` and `B`
//! off the seam (`A ≠ P`, `B ≠ Q`), `P` and `Q` on opposite sides of `V`. That is the third
//! part of the corner's certificate ("room for the trimmed blends").
//!
//! **The faces (rows `BL65b`, `BL65c`; research 80 "`BL65b` as built").** For two rounds
//! [`corner`] builds the pin's two tangent patches ([`round`]), `L` over `X, A, P, V` and `U`
//! over `X, V, Q, B`, split along a conic `X`-`V` in `T`, trims each blend's rails back to
//! `X` and to `A` or `B`, and ends each blend at its rib there. The patches' interior hull
//! bound is not proved, so the ribs are Sampled ([`Owed::MixedCorner`]), parity first.
//!
//! **No blend is built with it now.** Rounds there are refused as the pin refuses them
//! (`blend_rails_cross`); their path is kept for when the pin builds it. Chamfers never take
//! the corner (rows `PF36`, `PF889`, `PF917`): where the edges turn over, the convex bevel
//! cuts the concave one, and the corner would leave it whole. They are built in turns
//! ([`turned_over`]).

pub(crate) mod algebra;
pub(crate) mod chamfer_pair;
pub(crate) mod concave_nxn;
pub(crate) mod convex_nxn;
mod flat_gap;
pub(crate) mod rib_normal;
pub(crate) mod round;
mod side_sense;
pub(crate) mod swept_3x2;
pub(crate) mod tangent_sides;
pub(crate) mod three_two;
pub(crate) mod variational_3x2;

use core::fmt;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Inversion, Line};
use scx_make::PatchSide;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{PcurveAim, PcurveFit, PcurveFitError, Surface, fit_pcurve, pcurve_of};

use crate::corner::{Contact, CornerError, CornerFace, Seam, SidesFrom, ends_at, face_at};
use crate::plan::Bend;
use crate::pole_fault::over_pole;
use crate::retried::Retried;
use crate::{BlendAsk, BlendFace, CornerKind, FaceEnd, FaceRail, Plan, PlanError, Rib};

pub use algebra::MixedStep;
pub use concave_nxn::ConcaveNxNStep;
pub use convex_nxn::ConvexNxNStep;
pub use three_two::{ThreeTwoPoint, ThreeTwoStep};

/// One of the Mixed corner's vertices, as the module docs name them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MixedPoint {
    /// The rails' crossing on `T`.
    X,
    /// A wall rail across the other blend's rail swept along `T`'s normal: `A` for the
    /// plan's first blended edge (before the seam says which blend is `B1`).
    A,
    /// The same for the plan's second blended edge.
    B,
    /// A wall rail across the seam's line (`P` or `Q`, before the sides are read).
    Seam,
}

/// The six vertices of a Mixed corner ([`mixed_vertices`]) and the entities they lie on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MixedVertices {
    /// The corner's vertex.
    pub vertex: VertexId,
    /// The blends' common face, a plane.
    pub top: FaceId,
    /// The unblended seam at `V`, a line along `T`'s normal.
    pub seam: EdgeId,
    /// `B1` (the blend whose wall rail meets the seam edge), then `B2`.
    pub blends: [EdgeId; 2],
    /// `F1` and `F2`, the blends' other supports.
    pub walls: [FaceId; 2],
    /// The rails' crossing on `T`.
    pub x: Point3,
    /// `B1`'s wall rail across `B2`'s prism.
    pub a: Point3,
    /// `B1`'s wall rail across the seam.
    pub p: Point3,
    /// The vertex.
    pub v: Point3,
    /// `B2`'s wall rail across the seam's line past `V`.
    pub q: Point3,
    /// `B2`'s wall rail across `B1`'s prism.
    pub b: Point3,
}

/// Why a Mixed corner's vertices are not placed ([`mixed_vertices`]). Every cause is
/// [`ErrorKind::Unsupported`]: the corner is one this step does not place in closed form.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MixedError {
    /// The plan has no corner at the vertex of two blended edges and one other.
    NotMixed {
        /// The vertex.
        vertex: VertexId,
    },
    /// A blended edge has no traced run of an analytic round, or its rails are not the
    /// spine's rigid copies.
    NotClosedForm {
        /// The edge.
        edge: EdgeId,
    },
    /// The two blends share no plane support.
    NoPlaneTop,
    /// The seam is not a line along the top's normal through the vertex.
    SeamNotNormal {
        /// The seam.
        edge: EdgeId,
    },
    /// A rail is neither a line nor a circle whose plane is parallel to the top.
    RailNotFlat {
        /// The blended edge whose rail it is.
        edge: EdgeId,
    },
    /// A crossing is missing inside its rails' runs, or not unique there.
    Crossing {
        /// Which.
        point: MixedPoint,
        /// How many crossings lie inside the runs.
        found: usize,
    },
    /// The wall rails do not cross the seam's line one on each side of the vertex.
    SeamSides,
    /// Two of the corner's vertices coincide, so a trimmed blend or a side has no length.
    NoRoom {
        /// The vertex that meets another.
        point: MixedPoint,
    },
    /// The inflection conic's end tangents do not meet ahead of `X` and behind `V` (the pin's
    /// `InflectionTangentsMiss`).
    InflectionTangentsMiss,
    /// A rounded corner's step of the pin's round path refuses ([`MixedStep`]).
    Round {
        /// The step and its cause.
        step: MixedStep,
    },
    /// A 3x2 mixed corner's step refuses (row `PT11e`, [`three_two`]).
    ThreeTwo {
        /// The step and its cause.
        step: ThreeTwoStep,
    },
    /// The concave N x N corner's step refuses (rows `PT67g'b1`, `PT67g'b2`, [`concave_nxn`]).
    ConcaveNxN {
        /// The step and its cause.
        step: ConcaveNxNStep,
    },
    /// The convex N x N corner's step refuses (row `PF2442`, [`convex_nxn`]).
    ConvexNxN {
        /// The step and its cause.
        step: ConvexNxNStep,
    },
}

impl MixedError {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotMixed { .. } => "mixed_not_mixed",
            Self::NotClosedForm { .. } => "mixed_not_closed_form",
            Self::NoPlaneTop => "mixed_no_plane_top",
            Self::SeamNotNormal { .. } => "mixed_seam_not_normal",
            Self::RailNotFlat { .. } => "mixed_rail_not_flat",
            Self::Crossing { .. } => "mixed_crossing",
            Self::SeamSides => "mixed_seam_sides",
            Self::NoRoom { .. } => "mixed_no_room",
            Self::InflectionTangentsMiss => "mixed_inflection_tangents_miss",
            Self::Round { step } => step.name(),
            Self::ThreeTwo { step } => step.name(),
            Self::ConcaveNxN { step } => step.name(),
            Self::ConvexNxN { step } => step.name(),
        }
    }

    /// Every cause is [`ErrorKind::Unsupported`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Unsupported
    }
}

impl fmt::Display for MixedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = self.name();
        match self {
            Self::NotMixed { .. } => {
                write!(f, "{name}: the plan has no mixed corner at the vertex")
            }
            Self::NotClosedForm { .. } => write!(
                f,
                "{name}: a blended edge has no traced run of an analytic round"
            ),
            Self::NoPlaneTop => write!(f, "{name}: the two blends share no plane support"),
            Self::SeamNotNormal { .. } => write!(
                f,
                "{name}: the seam is not a line along the top's normal through the vertex"
            ),
            Self::RailNotFlat { .. } => write!(
                f,
                "{name}: a rail is neither a line nor a circle parallel to the top"
            ),
            Self::Crossing { found, .. } => write!(
                f,
                "{name}: a rail crossing is missing or not unique ({found} found)"
            ),
            Self::SeamSides => write!(
                f,
                "{name}: the wall rails do not cross the seam's line one on each side"
            ),
            Self::NoRoom { .. } => write!(f, "{name}: two vertices of the corner coincide"),
            Self::InflectionTangentsMiss => {
                write!(f, "{name}: the inflection conic's end tangents do not meet")
            }
            Self::Round { .. } => write!(f, "{name}: the rounded corner's step refuses"),
            Self::ThreeTwo { .. } => write!(f, "{name}: the 3x2 corner's step refuses"),
            Self::ConcaveNxN { .. } => write!(f, "{name}: the concave corner's step refuses"),
            Self::ConvexNxN { .. } => {
                write!(f, "{name}: the convex N x N corner's step refuses")
            }
        }
    }
}

impl std::error::Error for MixedError {}

/// A curve seen along the top's normal, in the top's frame.
#[derive(Debug, Clone, Copy)]
enum Flat {
    /// `o + t d`, by the curve's own parameter.
    Line { o: Point2, d: Vec2 },
    /// Centre and radius.
    Circle { c: Point2, r: f64 },
}

/// One blend's rails: on the top, then on its wall, each with its run.
#[derive(Debug, Clone)]
struct Rails {
    edge: EdgeId,
    wall: FaceId,
    top: (Curve, Extent1d),
    on_wall: (Curve, Extent1d),
}

/// The six vertices of the Mixed corner at `vertex` (module docs), from `plan`'s traced runs,
/// within `tolerance` (the plan's): the crossings' tests that a point lies inside a run
/// and that two vertices differ read it, and nothing else.
///
/// Work: per blend one closed-form rail per support; then four plane crossings of two lines
/// or circles and two seam crossings, each a few products and at most one square root.
///
/// # Errors
///
/// [`MixedError`], each named in its variant.
pub fn mixed_vertices(
    body: &Brep,
    plan: &Plan,
    vertex: VertexId,
    tolerance: Length,
) -> Result<MixedVertices, MixedError> {
    let tol = tolerance.mm();
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == vertex)
        .filter(|c| {
            matches!(
                c.kind(),
                CornerKind::Mixed | CornerKind::Meet { bend: None }
            ) && c.blended().len() == 2
                && c.others().len() == 1
        })
        .ok_or(MixedError::NotMixed { vertex })?;
    let (&[e0, e1], &[seam]) = (corner.blended(), corner.others()) else {
        return Err(MixedError::NotMixed { vertex });
    };
    let v = body
        .vertex(vertex)
        .ok_or(MixedError::NotMixed { vertex })?
        .point();
    let (r0, r1) = (run_faces(plan, e0)?, run_faces(plan, e1)?);
    let top = r0
        .iter()
        .copied()
        .find(|f| r1.contains(f) && matches!(surface(body, *f), Some(Surface::Plane(_))))
        .ok_or(MixedError::NoPlaneTop)?;
    let Some(Surface::Plane(plane)) = surface(body, top) else {
        return Err(MixedError::NoPlaneTop);
    };
    let frame = *plane.frame();
    let n = frame.z().as_vec();
    let along = seam_direction(body, seam, vertex, n, tol)?;
    let (ra, rb) = (rails(plan, e0, top, tol)?, rails(plan, e1, top, tol)?);
    let flat =
        |c: &Curve, e: EdgeId| flat(c, &frame, tol).ok_or(MixedError::RailNotFlat { edge: e });
    let (ft0, ft1) = (flat(&ra.top.0, e0)?, flat(&rb.top.0, e1)?);
    let (fw0, fw1) = (flat(&ra.on_wall.0, e0)?, flat(&rb.on_wall.0, e1)?);

    // X: the rails on T cross inside both runs
    let x = one(
        MixedPoint::X,
        crossings(ft0, ft1)
            .into_iter()
            .filter_map(|p| lift(&ra.top.0, ft0, &frame, p))
            .filter(|&p| inside(&ra.top, p, tol) && inside(&rb.top, p, tol)),
    )?;
    // each wall rail across the other blend's rail on T swept along T's normal, on the
    // corner's side of V: a run-out rail runs on past V, where the prism crosses it again
    let toward = x - v;
    let ahead = |p: Point3| (p - v).dot(toward) > 0.0;
    let across = |r: &Rails, point: MixedPoint, fw: Flat, ft: Flat| {
        one(
            point,
            crossings(fw, ft)
                .into_iter()
                .filter_map(|p| lift(&r.on_wall.0, fw, &frame, p))
                .filter(|&p| inside(&r.on_wall, p, tol) && ahead(p)),
        )
    };
    let walls = [
        across(&ra, MixedPoint::A, fw0, ft1)?,
        across(&rb, MixedPoint::B, fw1, ft0)?,
    ];
    // each wall rail across the seam's line: the seam is seen as V's point
    let at_seam = |r: &Rails, fw: Flat| {
        let s = local(&frame, v);
        let hits = match fw {
            Flat::Line { o, d } => {
                let foot = o + d * ((s - o).dot(d) / d.dot(d));
                ((foot - s).length() <= tol).then_some(foot)
            }
            Flat::Circle { c, r } => (((s - c).length() - r).abs() <= tol).then_some(s),
        };
        one(
            MixedPoint::Seam,
            hits.and_then(|p| lift(&r.on_wall.0, fw, &frame, p))
                .into_iter()
                .filter(|&p| inside(&r.on_wall, p, tol)),
        )
    };
    let seams = [at_seam(&ra, fw0)?, at_seam(&rb, fw1)?];
    // B1 crosses the seam edge (along it from V), B2 its line past V
    let side = |p: Point3| (p - v).dot(along);
    let b1 = match (side(seams[0]) > tol, side(seams[1]) > tol) {
        (true, false) if side(seams[1]) < -tol => 0,
        (false, true) if side(seams[0]) < -tol => 1,
        _ => return Err(MixedError::SeamSides),
    };
    let (r0, r1) = (&ra, &rb);
    let ([w0, w1], [s0, s1]) = (walls, seams);
    let (rail1, rail2, a, p, q, b) = if b1 == 0 {
        (r0, r1, w0, s0, s1, w1)
    } else {
        (r1, r0, w1, s1, s0, w0)
    };
    let out = MixedVertices {
        vertex,
        top,
        seam,
        blends: [rail1.edge, rail2.edge],
        walls: [rail1.wall, rail2.wall],
        x,
        a,
        p,
        v,
        q,
        b,
    };
    room(&out, tol)?;
    Ok(out)
}

/// The room the corner needs: `X` off `V`, `A` off `P`, `B` off `Q`, `X` off `A` and `B`.
fn room(m: &MixedVertices, tol: f64) -> Result<(), MixedError> {
    let apart = |p: Point3, q: Point3| (p - q).length() > tol;
    for (ok, point) in [
        (apart(m.x, m.v), MixedPoint::X),
        (apart(m.x, m.a) && apart(m.a, m.p), MixedPoint::A),
        (apart(m.x, m.b) && apart(m.b, m.q), MixedPoint::B),
    ] {
        if !ok {
            return Err(MixedError::NoRoom { point });
        }
    }
    Ok(())
}

/// The one point of `found`, or the count.
fn one(point: MixedPoint, found: impl Iterator<Item = Point3>) -> Result<Point3, MixedError> {
    let all: Vec<Point3> = found.collect();
    match all.as_slice() {
        [p] => Ok(*p),
        _ => Err(MixedError::Crossing {
            point,
            found: all.len(),
        }),
    }
}

/// The faces of `e`'s traced run, support order.
fn run_faces(plan: &Plan, e: EdgeId) -> Result<[FaceId; 2], MixedError> {
    crate::runout::run_of(plan, e)
        .map(|(run, _)| run.faces())
        .ok_or(MixedError::NotClosedForm { edge: e })
}

/// The surface of face `f`.
fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// The unit direction from `vertex` into the seam, a line along `n`.
fn seam_direction(
    body: &Brep,
    seam: EdgeId,
    vertex: VertexId,
    n: Vec3,
    tol: f64,
) -> Result<Vec3, MixedError> {
    let refuse = MixedError::SeamNotNormal { edge: seam };
    let e = body.edge(seam).ok_or(refuse)?;
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = e.shape()
    else {
        return Err(refuse);
    };
    let v = body.vertex(vertex).ok_or(refuse)?.point();
    let (p0, p1) = (line.point(interval.min()), line.point(interval.max()));
    let (near, far) = if (p0 - v).length() <= (p1 - v).length() {
        (p0, p1)
    } else {
        (p1, p0)
    };
    let d = far - near;
    let len = d.length();
    // the line runs through V, square to the top within the tolerance over its length
    if (near - v).length() > tol || len.is_nan() || len <= tol || d.cross(n).length() > tol {
        return Err(refuse);
    }
    Ok(d * (1.0 / len))
}

/// `e`'s closed-form rails, on `top` and on its wall, each over its run: an analytic round's
/// rails as the blend faces take them ([`crate::geom::analytic_rail`], the spine's rigid
/// copy through the traced feet, checked against the traced rail within its bound).
fn rails(plan: &Plan, e: EdgeId, top: FaceId, tol: f64) -> Result<Rails, MixedError> {
    let refuse = MixedError::NotClosedForm { edge: e };
    let (run, _) = crate::runout::run_of(plan, e).ok_or(refuse)?;
    if run.exact().is_none() {
        return Err(refuse);
    }
    let faces = run.faces();
    let k = faces.iter().position(|&f| f == top).ok_or(refuse)?;
    let rail = |j: usize| -> Result<(Curve, Extent1d), MixedError> {
        let s = run.blend().supports().get(j).ok_or(refuse)?;
        let [t0, t1] = *run.rails().get(j).ok_or(refuse)?;
        let over = Extent1d::new(t0.min(t1), t0.max(t1)).ok_or(refuse)?;
        let curve = crate::geom::analytic_rail(run, s, over, tol).ok_or(refuse)?;
        Ok((curve, over))
    };
    let wall = faces.get(1 - k).copied().ok_or(refuse)?;
    Ok(Rails {
        edge: e,
        wall,
        top: rail(k)?,
        on_wall: rail(1 - k)?,
    })
}

/// `c` seen along `frame`'s z: a line not along it, or a circle whose axis is along it,
/// within `tol` over the circle's radius.
fn flat(c: &Curve, frame: &Frame, tol: f64) -> Option<Flat> {
    let n = frame.z().as_vec();
    match c {
        Curve::Line(l) => {
            let d = l.direction();
            let d2 = Vec2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()));
            (d2.length() > 1e-3 * d.length()).then_some(Flat::Line {
                o: local(frame, l.origin()),
                d: d2,
            })
        }
        Curve::Circle(k) => {
            let r = k.radius().mm();
            (k.frame().z().as_vec().cross(n).length() * r <= tol).then_some(Flat::Circle {
                c: local(frame, k.frame().origin()),
                r,
            })
        }
        _ => None,
    }
}

/// The crossings of two flat curves, in the frame.
fn crossings(a: Flat, b: Flat) -> Vec<Point2> {
    match (a, b) {
        (Flat::Line { o: p, d: u }, Flat::Line { o: q, d: w }) => {
            let den = cross(u, w);
            if den.abs() <= 1e-12 * u.length() * w.length() {
                return vec![];
            }
            vec![p + u * (cross(q - p, w) / den)]
        }
        (Flat::Line { o, d }, Flat::Circle { c, r })
        | (Flat::Circle { c, r }, Flat::Line { o, d }) => {
            // |o + t d - c|^2 = r^2, its roots in the stable pair
            let f = o - c;
            let (qa, qb, qc) = (d.dot(d), 2.0 * f.dot(d), f.dot(f) - r * r);
            let disc = qb * qb - 4.0 * qa * qc;
            if disc < 0.0 {
                return vec![];
            }
            let m = -0.5 * (qb + qb.signum() * disc.sqrt());
            let mut ts = if m == 0.0 {
                vec![0.0]
            } else {
                vec![m / qa, qc / m]
            };
            ts.dedup();
            ts.into_iter().map(|t| o + d * t).collect()
        }
        (Flat::Circle { c: c0, r: r0 }, Flat::Circle { c: c1, r: r1 }) => {
            let dc = c1 - c0;
            let dd = dc.length();
            if dd.is_nan() || dd <= 0.0 || dd > r0 + r1 || dd < (r0 - r1).abs() {
                return vec![];
            }
            let a = (r0 * r0 - r1 * r1 + dd * dd) / (2.0 * dd);
            let h = (r0 * r0 - a * a).max(0.0).sqrt();
            let m = c0 + dc * (a / dd);
            let perp = Vec2::new(-dc.y, dc.x) * (1.0 / dd);
            vec![m + perp * h, m + perp * (-h)]
        }
    }
}

/// `u x w`, the plane cross product.
pub(crate) fn cross(u: Vec2, w: Vec2) -> f64 {
    u.x * w.y - u.y * w.x
}

/// The point of `c` (seen as `f`) that `p` is the view of; `None` where `f` is not `c`'s view.
fn lift(c: &Curve, f: Flat, frame: &Frame, p: Point2) -> Option<Point3> {
    match (c, f) {
        (Curve::Line(l), Flat::Line { o, d }) => Some(l.point((p - o).dot(d) / d.dot(d))),
        (Curve::Circle(k), Flat::Circle { c: c2, .. }) => {
            let off = p - c2;
            Some(k.frame().origin() + frame.x().as_vec() * off.x + frame.y().as_vec() * off.y)
        }
        _ => None,
    }
}

/// Whether `p` lies on the rail within its run (its ends included), within `tol`.
fn inside((c, over): &(Curve, Extent1d), p: Point3, tol: f64) -> bool {
    let near_end = |t: f64| (c.point(t) - p).length() <= tol;
    match c.invert(p, Some(over)) {
        Ok(Inversion::Inside(f)) => f.distance <= tol,
        Ok(Inversion::Outside(_)) => near_end(over.min()) || near_end(over.max()),
        Err(_) => false,
    }
}

/// `p` in `frame`'s x and y.
fn local(frame: &Frame, p: Point3) -> Point2 {
    let d = p - frame.origin();
    Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()))
}

/// The seven edges of a Mixed corner, each the curve and the interval of it that is one side
/// of the corner's faces, in the pin's construction (`calc_mixed_edge_geom`): the trimlines,
/// the walls' rail pieces, the seam's two lines and the inflection conic in `T`.
pub(crate) struct MixedEdges {
    /// The corner's vertices.
    pub(crate) corner: MixedVertices,
    /// `X–A` on `B1` and `X–B` on `B2`: each blend's section by the other blend's rail on
    /// `T` swept along `T`'s normal, in closed form (a conic or a line).
    pub(crate) trims: [PatchSide; 2],
    /// `A–P` on `B1`'s wall rail and `B–Q` on `B2`'s.
    pub(crate) walls: [PatchSide; 2],
    /// `P–V` and `V–Q`, along the seam's line.
    pub(crate) seam: [PatchSide; 2],
    /// `X–V` in `T`: the rational quadratic from `X` along the trimlines' bisector to `V`
    /// along the convex edge, weighted as a circle's arc of that turn.
    pub(crate) inflection: PatchSide,
}

/// The piece of `curve` over `run` between `ends`, both on it within `tol`.
fn piece(
    (curve, run): &(Curve, Extent1d),
    edge: EdgeId,
    ends: [Point3; 2],
    tol: f64,
) -> Result<PatchSide, MixedError> {
    let refuse = MixedError::NotClosedForm { edge };
    let mut at = Vec::with_capacity(2);
    for &p in &ends {
        let foot = *curve.invert(p, Some(run)).map_err(|_| refuse)?.foot();
        if foot.distance > tol {
            return Err(refuse);
        }
        at.push(foot.at);
    }
    let [t0, t1] = at[..] else {
        return Err(refuse);
    };
    let over = Extent1d::new(t0.min(t1), t0.max(t1)).ok_or(refuse)?;
    if over.length() <= 0.0 {
        return Err(refuse);
    }
    Ok(PatchSide::new(curve.clone(), over))
}

/// The line from `a` to `b` over `[0, 1]`.
fn segment(a: Point3, b: Point3, seam: EdgeId) -> Result<PatchSide, MixedError> {
    let line = Line::new(a, b - a).map_err(|_| MixedError::SeamNotNormal { edge: seam })?;
    let over = Extent1d::new(0.0, 1.0).ok_or(MixedError::SeamNotNormal { edge: seam })?;
    Ok(PatchSide::new(Curve::Line(line), over))
}

/// The unit direction `side` leaves `from` in, `from` one of its ends.
fn leaving(side: &PatchSide, from: Point3) -> Option<Vec3> {
    let (lo, hi) = (side.interval.min(), side.interval.max());
    let at_lo = (side.curve.point(lo) - from).length() <= (side.curve.point(hi) - from).length();
    let (t, approach, sign) = if at_lo {
        (lo, Approach::Above, 1.0)
    } else {
        (hi, Approach::Below, -1.0)
    };
    Some(side.curve.tangent_dir(t, approach)?.as_vec() * sign)
}

/// The convex blend's edge's direction arriving at `V` (the pin's `chain`): one blend
/// convex and the other concave.
fn chain_into(body: &Brep, plan: &Plan, m: &MixedVertices) -> Result<Vec3, MixedError> {
    let refuse = MixedError::NotMixed { vertex: m.vertex };
    let bend = |e: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.covers(e)))
            .map(crate::plan::Planned::bend)
    };
    let convex = match (bend(m.blends[0]), bend(m.blends[1])) {
        (Some(Bend::Convex), Some(Bend::Concave)) => m.blends[0],
        (Some(Bend::Concave), Some(Bend::Convex)) => m.blends[1],
        _ => return Err(refuse),
    };
    let e = body.edge(convex).ok_or(refuse)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(refuse);
    };
    let out = leaving(&PatchSide::new(curve.clone(), *interval), m.v).ok_or(refuse)?;
    Ok(-out)
}

/// The Mixed corner's faces (row `BL65`, [`corner`]) and the vertices its contacts end at
/// that no rail ends at.
pub(crate) struct Solved {
    /// The shape the corner has.
    pub(crate) shape: crate::made_corner::CornerShape,
    /// `L` beside `B1`, then `U` beside `B2`.
    pub(crate) faces: Vec<CornerFace>,
    /// `P` on `F1` and `F2`, `V` on `T`, `Q` on `F2`: made before the faces' edges, so the
    /// seam re-ends at `P` and the contacts find their ends.
    pub(crate) points: Vec<(Point3, Vec<FaceId>)>,
}

/// Solves the rounded Mixed corner at `v` (rows `BL65b`, `BL65c`): the pin's
/// `blend::blend_corner::mixed` (`create_mixed_patches`), ported Sampled
/// ([`Owed::MixedCorner`]).
///
/// The corner's edges and its faces `L` (`X–A–P–V`) and `U` (`X–V–Q–B`) are
/// [`round::rounded`]'s, split along the inflection `X–V` in `T`. `B1` is trimmed to `X` on
/// `T` and `A` on `F1` and ends on `X–A` (slot 0, on `L`); `B2` to `X` and `B` and ends on
/// `X–B` (slot 1, on `U`); `X–V` is the seam between the faces (slot 2). `L` meets `F1` on
/// `A–P` and `F2` on `P–V` (the seam's line, where `F1` and `F2` touch); `U` meets `F2` on
/// `V–Q` and `Q–B`. `T` keeps no gap: its two rails end at `X`.
///
/// Work: [`round::rounded`]; four rail trims and their closed-form pcurves; the corner's
/// eleven pcurves on the patches, each fitted and certified where it has no closed form.
///
/// # Errors
///
/// [`CornerError::Mixed`] for [`round::rounded`]'s causes (a blend that is no analytic round
/// among them); [`CornerError::Patch`] where a pcurve on a patch is not made within
/// `tolerance`; [`CornerError::Faces`] where the blends' face ends are not the corner's two;
/// [`CornerError::Trim`] where a rail does not reach its new end;
/// [`CornerError::Pcurve`] for a rail's or a contact's pcurve on an analytic face;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    tolerance: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let made = round::rounded(body, plan, v, tolerance, budget, stop).map_err(|h| match h {
        round::Halted::Refused(e) => CornerError::Mixed(e),
        round::Halted::Exhausted(x) => CornerError::Exhausted(x),
        round::Halted::Stopped => CornerError::Stopped,
    })?;
    finish(
        body,
        all,
        v,
        &made.edges,
        [made.lower, made.upper],
        made.gap,
        res,
        tolerance.mm(),
        budget,
        stop,
    )
}

/// The Mixed corner's tail on its edges `e` and faces `[L, U]` ([`corner`]), `fitted` the
/// largest gap of a face's side or a traced edge so far.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn finish(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    e: &MixedEdges,
    [lower, upper]: [Surface; 2],
    mut fitted: f64,
    res: Resolution,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let m = e.corner;
    // the blends' face ends at the corner: B1's, then B2's
    let at = ends_at(all, v);
    let mut ends = [None, None];
    for &x in &at {
        let edge = face_at(all, x)?.at_vertex(body, v);
        if let Some(k) = m.blends.iter().position(|&b| b == edge)
            && let Some(slot) = ends.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x1), Some(x2)], 2) = (ends, at.len()) else {
        return Err(CornerError::Faces);
    };
    // each blend's rails trimmed: on T to X, on its wall to A (B1) or B (B2)
    for (x, wall, end) in [(x1, m.walls[0], m.a), (x2, m.walls[1], m.b)] {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        for rail in &mut f.rails {
            let to = if rail.face == m.top {
                m.x
            } else if rail.face == wall {
                end
            } else {
                return Err(CornerError::Faces);
            };
            trim_to(body, &surface, rail, x.2, to, res, tol, edge)?;
        }
    }
    let mut on = |curve: &Curve, over: Extent1d, s: &Surface| -> Result<Curve2, CornerError> {
        match fit_pcurve(curve, s, over, PcurveAim::within(tol), res, budget, stop) {
            Ok(PcurveFit::Exact(pc)) => Ok(pc),
            Ok(PcurveFit::Fitted(f)) => {
                fitted = fitted.max(f.bound);
                Ok(Curve2::Nurbs(f.pcurve))
            }
            Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
            Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
            Err(_) => Err(CornerError::Patch),
        }
    };
    // each blend's rib, its pcurves on the blend and on its patch
    let mut ribs = Vec::with_capacity(2);
    for (slot, (x, side, s)) in [(x1, &e.trims[0], &lower), (x2, &e.trims[1], &upper)]
        .into_iter()
        .enumerate()
    {
        let blend = face_at(all, x)?.surface.clone();
        let on_blend = on(&side.curve, side.interval, &blend)?;
        let on_corner = on(&side.curve, side.interval, s)?;
        ribs.push((x, slot, side, on_blend, on_corner));
    }
    // the seam X–V on both patches
    let inflection = &e.inflection;
    let seam_l = on(&inflection.curve, inflection.interval, &lower)?;
    let seam_u = on(&inflection.curve, inflection.interval, &upper)?;
    // the contacts: L on F1 (A–P) and F2 (P–V), U on F2 (V–Q, Q–B)
    let [f1, f2] = m.walls;
    let mut contact = |side: &PatchSide, face: FaceId, s: &Surface| {
        let support = body.face(face).ok_or(CornerError::Faces)?.surface();
        let on_face = pcurve_of(&side.curve, support, side.interval, res)
            .map_err(|e| over_pole(support, &side.curve, res, e))?;
        Ok::<_, CornerError>(Contact {
            on_face_stands: None,
            face,
            curve: side.curve.clone(),
            over: side.interval,
            on_corner: on(&side.curve, side.interval, s)?,
            on_face,
        })
    };
    let lower_contacts = vec![
        contact(&e.walls[0], f1, &lower)?,
        contact(&e.seam[0], f2, &lower)?,
    ];
    let upper_contacts = vec![
        contact(&e.seam[1], f2, &upper)?,
        contact(&e.walls[1], f2, &upper)?,
    ];
    // the record every rib of the corner carries: sampled, owed the patches' hull and G1
    // bounds, its accuracy the largest certified side and pcurve gap
    let acc = Accuracy::new(Length::from_mm(fitted.max(f64::EPSILON))).ok_or(CornerError::Patch)?;
    let record = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let mut corner_ribs = [Vec::with_capacity(2), Vec::with_capacity(2)];
    for (x, slot, side, on_blend, on_corner) in ribs {
        let f = face_at(all, x)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    grown: None,
                    curve: side.curve.clone(),
                    over: side.interval,
                    on_blend,
                    on_face: None,
                    sampled: Some(Arc::clone(&record)),
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        if let Some(r) = corner_ribs.get_mut(slot) {
            r.push((slot, on_corner));
        }
    }
    let [mut ribs_l, mut ribs_u] = corner_ribs;
    ribs_l.push((2, seam_l));
    ribs_u.push((2, seam_u));
    let faces = vec![
        CornerFace {
            vertex: v,
            surface: lower,
            ribs: ribs_l,
            like: x1,
            sides: SidesFrom::Rib,
            contacts: lower_contacts,
            seams: vec![Seam {
                slot: 2,
                curve: inflection.curve.clone(),
                over: inflection.interval,
            }],
            pole: false,
        },
        CornerFace {
            vertex: v,
            surface: upper,
            ribs: ribs_u,
            like: x2,
            sides: SidesFrom::Rib,
            contacts: upper_contacts,
            seams: Vec::new(),
            pole: false,
        },
    ];
    Ok(Solved {
        shape: crate::made_corner::CornerShape::MixedPatch,
        faces,
        points: vec![(m.p, vec![f1, f2]), (m.v, vec![m.top]), (m.q, vec![f2])],
    })
}

/// Moves end `k` of `rail` to its point nearest `p` (on it within `tol`), and rebuilds its
/// closed-form pcurves on the blend's `surface` and its support there; a pcurve that is not
/// a closed form (on a net, or a traced rail on the support) is kept, by the same parameter,
/// and the run may then only shorten.
#[allow(clippy::too_many_arguments)]
fn trim_to(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    p: Point3,
    res: Resolution,
    tol: f64,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    // a NURBS rail (a net round's, row `PF1717`) by the certified search
    let foot = *rail
        .curve
        .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
        .map_err(|_| bad)?
        .foot();
    if foot.distance.is_nan() || foot.distance > tol {
        return Err(bad);
    }
    let old = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    let mut t = foot.at;
    if let Some(period) = rail.curve.domain().period() {
        t += period * ((old - t) / period).round();
    }
    crate::corner::retrim(body, surface, rail, k, t, res, edge)
}

/// [`trim_to`] for a traced rail, a NURBS curve whose pcurves run on its own parameter over
/// its whole run: end `k` moves to the foot of `p` found over the run (on it within `tol`),
/// and the pcurves are kept, read over the shorter run.
#[allow(clippy::too_many_arguments)]
fn trim_traced(
    rail: &mut FaceRail,
    k: usize,
    p: Point3,
    tol: f64,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let (t, off) = crate::turn::rail_foot(rail, p, budget, stop)?;
    if off.is_nan() || off > tol {
        return Err(bad);
    }
    rail.over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    Ok(())
}

/// The angle within which two asked edges leave a vertex in one direction, or one runs on
/// from the other, for [`turned_over`]: the pin's `TURN_OVER_ANGLE` (SolidCraft's tangent
/// chain's, 2 degrees), as its cosine.
const TURN_OVER_COS: f64 = 0.999_390_827_019_095_7;

/// The chamfers `asks` split into two turns where some of their edges turn over (pin
/// #24186, `turned_over`): a convex asked edge and a concave one meet tangentially at a
/// shared vertex, folding back on each other (they leave it within 2 degrees of one
/// direction), so the face between them ends in a point there, as a slot's top rim and the
/// foot of a post standing on the slot's rounded end, coaxial with it. Chamfered together,
/// the two bevels would meet at that point in a corner of their own (the Mixed corner,
/// [`mixed_edges`]); the convex edges chamfered first and the concave ones after, on what the
/// first turn left, give the shape the edges chamfered one at a time give: the convex bevel
/// runs on until it meets the face the concave edge bounds, and the concave bevel, cut by the
/// convex one, ends in a point.
///
/// So too where the concave edge runs on from the convex one and the faces of both turn tangent
/// there, the crease changing its bend (row `PF1992`: the two halves of a mitred elbow's joint).
/// The convex chamfer keeps its distances up to that vertex and is capped there
/// ([`crate::EndKind::AtSmooth`]), the concave one narrows into it
/// ([`crate::EndKind::Vanishes`]): they share the vertex and nothing else, so one after the other
/// is both.
///
/// The second turn is each such concave edge, then each concave asked edge that runs on from
/// one of those (within 2 degrees, concave too), and so on; the first turn every other asked
/// edge. Each turn keeps its edges' asks, in order. `None` where no asked edge turns over, or
/// every one does. Decided from the geometry before anything is built: topology, one tangent
/// per asked edge end at a vertex another asked edge shares, and each touching pair's
/// convexity ([`crate::plan::character`], read along the whole edge where the pin reads it at
/// the vertex: an edge whose convexity changes along it is not sharp there, and turns over
/// nothing). A convexity whose read is refused other than by the budget or the stop is read
/// as not sharp, so it turns over nothing: the pin's own swallow (`turned_over_second`, `Ok(None)
/// | Err(_) => return Ok(None)`, RD13), owing [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry)
/// whatever the turns come to.
///
/// # Errors
///
/// A spent budget or a stop while reading a convexity.
pub(crate) fn turned_over(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<[Vec<BlendAsk>; 2]>>, PlanError> {
    let picked: Vec<(EdgeId, f64)> = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(|&e| (e, a.size.scale().mm())))
        .collect();
    // each picked edge's ends, with its direction leaving each (none for a closed edge)
    let ends: Vec<Vec<(VertexId, Vec3)>> =
        picked.iter().map(|&(e, _)| ends_leaving(body, e)).collect();
    let mut bend: Vec<Option<Option<Bend>>> = vec![None; picked.len()];
    let mut retried = None;
    let mut bend_of = |i: usize, budget: &mut Budget| -> Result<Option<Bend>, PlanError> {
        if let Some(Some(b)) = bend.get(i) {
            return Ok(*b);
        }
        let Some(&(e, size)) = picked.get(i) else {
            return Ok(None);
        };
        let b = match crate::plan::character(body, e, size, budget, stop) {
            Ok(crate::plan::Character::Sharp(b)) => Some(b),
            Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => return Err(e),
            Ok(crate::plan::Character::Smooth) => None,
            // the pin's own swallow of a convexity it cannot classify (RD13)
            Err(_) => {
                retried = Some(Owed::PinRetry);
                None
            }
        };
        if let Some(slot) = bend.get_mut(i) {
            *slot = Some(b);
        }
        Ok(b)
    };
    // each picked edge's asked pairs `c` meeting it at a vertex, with the cosine between
    // their directions leaving it, and the vertex
    let meetings: Vec<Vec<(usize, f64, VertexId)>> = ends
        .iter()
        .enumerate()
        .map(|(a, at)| {
            let mut out = Vec::new();
            for &(v, da) in at {
                for (c, other) in ends.iter().enumerate() {
                    let same = picked.get(c).map(|p| p.0) == picked.get(a).map(|p| p.0);
                    if let Some(&(_, dc)) = other.iter().find(|(w, _)| *w == v)
                        && c != a
                        && !same
                    {
                        out.push((c, da.dot(dc), v));
                    }
                }
            }
            out
        })
        .collect();
    let meets = |a: usize| meetings.get(a).map_or(&[][..], Vec::as_slice);
    // whether the faces beside a picked edge turn tangent at its end `v`; a foot refused there is
    // read as not tangent, as the pin reads it (RD18)
    let mut unread = None;
    let mut flat_at = |i: usize, v: VertexId, budget: &mut Budget| -> Result<bool, PlanError> {
        let Some(&(e, _)) = picked.get(i) else {
            return Ok(false);
        };
        match crate::corner::tangent_at(body, e, v, budget, stop) {
            Ok(read) => {
                unread = unread.or(read.retried);
                Ok(read.value)
            }
            Err(crate::TraceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
            Err(_) => Err(PlanError::Stopped),
        }
    };
    let mut second = vec![false; picked.len()];
    for a in 0..picked.len() {
        for &(c, cos, v) in meets(a) {
            if cos.abs() > TURN_OVER_COS
                && bend_of(a, budget)? == Some(Bend::Convex)
                && bend_of(c, budget)? == Some(Bend::Concave)
                && (cos > 0.0 || (flat_at(a, v, budget)? && flat_at(c, v, budget)?))
                && let Some(s) = second.get_mut(c)
            {
                *s = true;
            }
        }
    }
    // the concave chains they start, along the picked edges
    let mut grown = true;
    while grown {
        grown = false;
        for a in 0..picked.len() {
            if !second.get(a).copied().unwrap_or(false) {
                continue;
            }
            for &(c, cos, _) in meets(a) {
                if !second.get(c).copied().unwrap_or(true)
                    && cos < -TURN_OVER_COS
                    && bend_of(c, budget)? == Some(Bend::Concave)
                    && let Some(s) = second.get_mut(c)
                {
                    *s = true;
                    grown = true;
                }
            }
        }
    }
    let retried = retried.or(unread);
    if !second.contains(&true) || !second.contains(&false) {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    let mut turns: [Vec<BlendAsk>; 2] = [Vec::new(), Vec::new()];
    let mut i = 0;
    for a in asks {
        let mut edges: [Vec<EdgeId>; 2] = [Vec::new(), Vec::new()];
        for &e in &a.edges {
            let s = second.get(i).copied().unwrap_or(false);
            if let Some(to) = edges.get_mut(usize::from(s)) {
                to.push(e);
            }
            i += 1;
        }
        for (turn, edges) in turns.iter_mut().zip(edges) {
            if !edges.is_empty() {
                turn.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
            }
        }
    }
    Ok(Retried {
        value: Some(turns),
        retried,
    })
}

/// Each end of edge `e` with its unit direction leaving it there; none for a closed edge, a
/// collapsed one, or a direction that does not normalise.
fn ends_leaving(body: &Brep, e: EdgeId) -> Vec<(VertexId, Vec3)> {
    let (Some(edge), Ok((curve, [a, b]))) = (body.edge(e), crate::chain::curve_of(body, e)) else {
        return Vec::new();
    };
    let [s, t] = [edge.start().id(), edge.end().id()];
    if s == t {
        return Vec::new();
    }
    let unit = |d: Vec3| {
        let l = d.length();
        (l > 0.0 && l.is_finite()).then(|| d / l)
    };
    [
        (s, unit(curve.jet::<1>(a, Approach::Above).d[0])),
        (t, unit(-curve.jet::<1>(b, Approach::Below).d[0])),
    ]
    .into_iter()
    .filter_map(|(v, d)| Some((v, d?)))
    .collect()
}

impl scx_brep::Located for MixedError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotMixed { vertex } => vertex.loci(),
            Self::NotClosedForm { edge }
            | Self::SeamNotNormal { edge }
            | Self::RailNotFlat { edge } => edge.loci(),
            Self::ThreeTwo { step } => step.loci(),
            Self::ConcaveNxN { step } => step.loci(),
            Self::ConvexNxN { step } => step.loci(),
            Self::NoPlaneTop
            | Self::Crossing { .. }
            | Self::SeamSides
            | Self::NoRoom { .. }
            | Self::InflectionTangentsMiss
            | Self::Round { .. } => Vec::new(),
        }
    }
}
