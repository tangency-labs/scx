// Written for solidcorex. Apache-2.0.
//! A torus's silhouette, in closed form.
//!
//! On the torus of frame `(o; e1, e2, a)`, major radius `R` and minor radius `r`, write the
//! view `d = d1 e1 + d2 e2 + da a`, `ρ̂(θ) = cos θ e1 + sin θ e2`, `k(θ) = d · ρ̂(θ)` and
//! `s(θ) = √(da² + k²)`. The point of the meridian at `θ` whose outward normal is
//! `n = σ (−da ρ̂ + k a) / s` (`σ = ±1`) has `n · d = σ(−da k + k da)/s = 0`, so
//!
//! ```text
//! p_σ(θ) = o + R ρ̂(θ) + r σ (−da ρ̂(θ) + k(θ) a) / s(θ)
//! ```
//!
//! is the whole silhouette: two closed branches, one per `σ`, each a point per meridian.
//! (On the screen it is the projected spine circle, an ellipse, offset by `r` along its
//! normal: the torus is the envelope of spheres of radius `r` on its spine, and a sphere's
//! outline is a circle of radius `r` about its centre's image.) `s` is never zero unless
//! `da = 0`, where the branches become four circles: the top and bottom circles (radius `R`
//! at heights `±r`) and the two meridians in the plane normal to `d` through the axis. With
//! `d1 = d2 = 0` they are the two equators, radius `R ± r`. The view is taken as across the
//! axis only on an exact zero. It is taken as along the axis when `|(d1, d2)|` is below
//! [`PARALLEL`], the rule cylinders and cones follow: the branches then lie within
//! `r |(d1, d2)| / |da|`, under one rounding error of `r`, of the equators, and the general
//! form would draw a circle that is rounding off the face's boundary circles as thousands of
//! chords (the pin's `Rev::silhouette` takes the circles below `1e-12`). Near either form
//! the general form is exact too.
//!
//! **Boundary crossings, in closed form.** A torus face is bounded by meridians (circles in
//! a plane through the axis, `θ = θ0`) and parallels (circles about the axis at height `h`
//! and radius `ρc`, `w = v0`). A branch meets the meridian at `θ0` at `θ0` itself. It meets
//! the parallel where its normal's slope is the parallel's: `cos w = −σ da / s` and
//! `sin w = σ k / s` give `k(θ) = −da tan v0`, so with `k(θ) = |dρ| cos(θ − φd)`,
//!
//! ```text
//! θ = φd ± acos(q),   q = −da h / (|dρ| (ρc − R))
//! ```
//!
//! (on one branch only, but both are split: an extra split changes nothing). A NURBS
//! boundary edge (a torus cut by a plane or another surface) is crossed where the torus's
//! implicit gradient along it is square to the view, found by halving its Bernstein form
//! ([`nurbs_edge`]), and every candidate is split at those points too. A boundary edge of any
//! other shape is named ([`Undecided::TorusEdge`]).

use core::f64::consts::{PI, TAU};

use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Torus;

use crate::error::HlrError;
use crate::silhouette::{Candidate, Rim, SilhouetteCurve, Splitter, Undecided, locate, whole_turn};
use crate::tolerance::PARALLEL;
use crate::view::{View, place_point, place_vec};

pub(crate) mod nurbs_edge;

/// Which branch of a torus's contour: the sign `σ` of its normal `σ (−da ρ̂ + k a) / s`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Branch {
    /// `σ = +1`.
    Plus,
    /// `σ = −1`.
    Minus,
}

impl Branch {
    const fn sign(self) -> f64 {
        match self {
            Self::Plus => 1.0,
            Self::Minus => -1.0,
        }
    }
}

/// One branch of a torus's silhouette under a view the torus's axis is neither along nor
/// across, parametrised by the meridian angle `θ ∈ [0, 2π]` (see the module notes).
#[derive(Debug, Clone, PartialEq)]
pub struct TorusContour {
    frame: Frame,
    major: f64,
    minor: f64,
    sight: [f64; 3],
    branch: Branch,
}

impl TorusContour {
    /// The torus's frame: its centre and axes, `z` the axis.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The major radius.
    #[must_use]
    pub const fn major(&self) -> Length {
        Length::from_mm(self.major)
    }

    /// The minor radius.
    #[must_use]
    pub const fn minor(&self) -> Length {
        Length::from_mm(self.minor)
    }

    /// The direction of sight's components along the frame's `x`, `y` and `z`.
    #[must_use]
    pub const fn sight(&self) -> [f64; 3] {
        self.sight
    }

    /// The branch.
    #[must_use]
    pub const fn branch(&self) -> Branch {
        self.branch
    }

    /// The radial direction `ρ̂(θ)` and the branch's surface normal at `θ`.
    fn at(&self, theta: f64) -> (Vec3, Vec3) {
        let (s, c) = fmath::sin_cos(theta);
        let f = &self.frame;
        let rho = *f.x() * c + *f.y() * s;
        let [d1, d2, da] = self.sight;
        let k = d1 * c + d2 * s;
        let len = fmath::hypot(da, k);
        let n = (rho * -da + *f.z() * k) * (self.branch.sign() / len);
        (rho, n)
    }

    /// The point at `θ`.
    #[must_use]
    pub fn point(&self, theta: f64) -> Point3 {
        let (rho, n) = self.at(theta);
        self.frame.origin() + rho * self.major + n * self.minor
    }

    /// The torus's outward normal at the point at `θ` (normal to the direction of sight).
    #[must_use]
    pub fn normal(&self, theta: f64) -> Vec3 {
        self.at(theta).1
    }

    /// The meridian angle of `p`, in `[0, 2π)`.
    pub(crate) fn angle_of(&self, p: Point3) -> f64 {
        let r = p - self.frame.origin();
        fmath::atan2(r.dot(*self.frame.y()), r.dot(*self.frame.x())).rem_euclid(TAU)
    }

    /// The same contour on the torus placed by `place` (the sight's components in the
    /// torus's frame do not change).
    pub(crate) fn placed(&self, place: &Frame) -> Option<Self> {
        let f = &self.frame;
        let frame = Frame::from_axes(
            place_point(place, f.origin()),
            place_vec(place, *f.x()),
            place_vec(place, *f.z()),
        )
        .ok()?;
        Some(Self {
            frame,
            ..self.clone()
        })
    }
}

/// What a torus face's boundary edge is to the torus.
enum Kind {
    /// The meridian at this angle.
    Meridian(f64),
    /// The parallel at this height and radius.
    Parallel { h: f64, rho: f64 },
    /// A NURBS edge, with the points near which the contour crosses it
    /// ([`nurbs_edge::crossings`]).
    Points(Vec<Point3>),
}

/// The kind of `rim` on the torus `(f, major, minor)`, within its `near`.
fn kind(
    rim: &Rim<'_>,
    f: &Frame,
    major: f64,
    minor: f64,
    crossed: &Crossed,
) -> Result<Kind, Undecided> {
    let c = match rim.curve {
        Curve::Circle(c) => c,
        Curve::Nurbs(_) => {
            if let Some(k) = nurbs_circle(rim, f) {
                return Ok(k);
            }
            return match crossed.get(&rim.edge) {
                Some(Ok(t)) => Ok(Kind::Points(
                    t.iter().map(|&t| rim.curve.point(t)).collect(),
                )),
                Some(Err(why)) => Err(*why),
                None => Err(Undecided::NurbsEdge { edge: rim.edge }),
            };
        }
        _ => return Err(Undecided::TorusEdge { edge: rim.edge }),
    };
    let near = rim.near;
    let a = *f.z();
    let rad = c.radius().mm();
    let nz = *c.frame().z();
    let rel = c.frame().origin() - f.origin();
    let h = rel.dot(a);
    let radial = rel - a * h;
    let dist = radial.length();
    if dist <= near && nz.cross(a).length() * rad <= near {
        return Ok(Kind::Parallel { h, rho: rad });
    }
    let in_axis_plane = radial
        .normalized()
        .is_some_and(|u| nz.dot(*u).abs() * rad <= near);
    if h.abs() <= near
        && (dist - major).abs() <= near
        && (rad - minor).abs() <= near
        && nz.dot(a).abs() * rad <= near
        && in_axis_plane
    {
        return Ok(Kind::Meridian(fmath::atan2(
            rel.dot(*f.y()),
            rel.dot(*f.x()),
        )));
    }
    Err(Undecided::TorusEdge { edge: rim.edge })
}

/// Whether `rim` is a NURBS edge lying along a meridian or a parallel of `torus`
/// ([`nurbs_circle`]): its crossings with the contour are then the closed forms', not
/// [`nurbs_edge::crossings`]' (which leaves an edge running along the contour undecided).
pub(crate) fn nurbs_on_circle(rim: &Rim<'_>, torus: &Torus) -> bool {
    nurbs_circle(rim, torus.frame()).is_some()
}

/// A NURBS edge of a face on the torus of frame `f` that is a parallel or a meridian, read
/// from its control polygon: with every weight positive the curve lies in the hull of its
/// control points, so where every point lies within the edge's `near` of the plane square
/// to the axis at the height of the edge's middle, the edge lies in that plane, and being on
/// the torus it runs along the parallel through its middle (the plane cuts the torus in at
/// most two circles, apart unless they are one, and the edge is connected). Likewise where
/// every point lies within `near` of the plane through the axis and the edge's middle, and
/// strictly on the middle's side of the axis: the edge is on that meridian. A corner ball's
/// or a rim round's edge written as a rational arc (2903, 851, 14283) is such an edge, and
/// under a view across that meridian it runs along the contour. `None` for any other edge,
/// which goes on to [`nurbs_edge::crossings`]. The test is one pass over the points.
fn nurbs_circle(rim: &Rim<'_>, f: &Frame) -> Option<Kind> {
    let Curve::Nurbs(n) = rim.curve else {
        return None;
    };
    if n.weights()
        .is_some_and(|w| w.iter().any(|&w| w.is_nan() || w <= 0.0))
    {
        return None;
    }
    let (o, a) = (f.origin(), *f.z());
    let points = || n.points().iter().map(|p| Point3::new(p[0], p[1], p[2]) - o);
    let near = rim.near;
    let mid = rim.curve.point(rim.interval.mid()) - o;
    let h = mid.dot(a);
    let radial = mid - a * h;
    if points().all(|p| (p.dot(a) - h).abs() <= near) {
        return Some(Kind::Parallel {
            h,
            rho: radial.length(),
        });
    }
    let u = radial.normalized()?;
    let across = a.cross(*u);
    if points().all(|p| p.dot(across).abs() <= near && p.dot(*u) > near) {
        return Some(Kind::Meridian(fmath::atan2(
            mid.dot(*f.y()),
            mid.dot(*f.x()),
        )));
    }
    None
}

/// The silhouette candidates of a torus face bounded by `rims`.
pub(crate) fn candidates(
    face: FaceId,
    torus: &Torus,
    view: &View,
    rims: &[Rim<'_>],
    crossed: &Crossed,
) -> Result<Vec<Candidate>, HlrError> {
    let f = torus.frame();
    let (major, minor) = (torus.major().mm(), torus.minor().mm());
    let d = *view.d();
    let (d1, d2, da) = (d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z()));
    let m = fmath::hypot(d1, d2);
    let kinds: Result<Vec<Kind>, Undecided> = rims
        .iter()
        .map(|r| kind(r, f, major, minor, crossed))
        .collect();
    let points: Vec<Point3> = kinds
        .as_deref()
        .unwrap_or_default()
        .iter()
        .flat_map(|k| match k {
            Kind::Points(p) => p.as_slice(),
            _ => &[],
        })
        .copied()
        .collect();
    let meridians = |kinds: &[Kind]| -> Vec<f64> {
        kinds
            .iter()
            .filter_map(|k| match k {
                Kind::Meridian(t) => Some(*t),
                Kind::Parallel { .. } | Kind::Points(_) => None,
            })
            .collect()
    };
    let circle = |frame: Frame, radius: f64, splits: Result<Vec<f64>, Undecided>| {
        Circle::new(frame, Length::from_mm(radius), Sense::Forward)
            .map_err(|error| HlrError::Curve { face, error })
            .and_then(|c| {
                Ok(Candidate {
                    curve: SilhouetteCurve::Circle(c),
                    range: whole_turn()?,
                    closed: true,
                    splitter: Splitter::Found(splits),
                })
            })
    };
    let frame_at = |origin: Point3, x: Vec3, z: Vec3| {
        Frame::from_axes(origin, x, z).map_err(|_| HlrError::Defect {
            reason: "a torus circle's axes give no frame",
        })
    };
    let (o, e1, a) = (f.origin(), *f.x(), *f.z());
    let mut out = Vec::new();
    if m <= PARALLEL {
        // Along the axis (to rounding): the equators, parametrised by θ.
        let splits = kinds.as_deref().map(meridians).map_err(|e| *e);
        out.push(circle(frame_at(o, e1, a)?, major + minor, splits.clone())?);
        if major > minor {
            out.push(circle(frame_at(o, e1, a)?, major - minor, splits)?);
        }
        return Ok(with_points(out, &points));
    }
    if da == 0.0 {
        // Across the axis: the top and bottom circles, parametrised by θ, and the two
        // meridians normal to the view, parametrised by the minor angle w.
        let splits = kinds.as_deref().map(meridians).map_err(|e| *e);
        for z in [minor, -minor] {
            out.push(circle(frame_at(o + a * z, e1, a)?, major, splits.clone())?);
        }
        let star = (*f.x() * -d2 + *f.y() * d1) * (1.0 / m);
        let parallels = kinds.as_deref().map_err(|e| *e).map(|ks| {
            ks.iter()
                .filter_map(|k| match k {
                    Kind::Parallel { h, rho } => Some(fmath::atan2(*h, rho - major)),
                    Kind::Meridian(_) | Kind::Points(_) => None,
                })
                .collect::<Vec<_>>()
        });
        for rho in [star, -star] {
            let frame = frame_at(o + rho * major, rho, rho.cross(a))?;
            out.push(circle(frame, minor, parallels.clone())?);
        }
        return Ok(with_points(out, &points));
    }
    let phi = fmath::atan2(d2, d1);
    let splits = kinds.map(|ks| {
        let mut s = Vec::new();
        for k in &ks {
            match *k {
                Kind::Points(_) => {}
                Kind::Meridian(t) => s.push(t),
                Kind::Parallel { h, rho } => {
                    let q = -da * h / (m * (rho - major));
                    if q.abs() <= 1.0 + PARALLEL {
                        let g = fmath::acos(q.clamp(-1.0, 1.0));
                        s.push(phi + g);
                        s.push(phi - g);
                    }
                }
            }
        }
        s
    });
    for branch in [Branch::Plus, Branch::Minus] {
        out.push(Candidate {
            curve: SilhouetteCurve::Torus(TorusContour {
                frame: *f,
                major,
                minor,
                sight: [d1, d2, da],
                branch,
            }),
            range: whole_turn()?,
            closed: true,
            splitter: Splitter::Found(splits.clone()),
        });
    }
    Ok(with_points(out, &points))
}

/// Each NURBS boundary edge's crossings with the contour, by edge
/// ([`nurbs_edge::crossings`]): its parameters, or why they are not decided.
pub(crate) type Crossed = BTreeMap<EdgeId, Result<Vec<f64>, Undecided>>;

/// `out` with each candidate split at its parameters of `points` too (the NURBS edges'
/// crossings): an extra split changes nothing, so every candidate takes all of them.
fn with_points(mut out: Vec<Candidate>, points: &[Point3]) -> Vec<Candidate> {
    for c in &mut out {
        if let Splitter::Found(Ok(s)) = &mut c.splitter {
            s.extend(points.iter().map(|&q| locate(&c.curve, q).0));
        }
    }
    out
}

/// Planes that cut the boundary edge `rim` of a torus face wherever the face's normal is
/// square to the view (`n · d = 0`): the edge's crossings with the contour, found as
/// crossings with planes (the edge lies on the torus, so a plane's crossings with it are
/// among the planes' own; an extra plane crossing changes nothing).
///
/// - A meridian at angle `θ` (the outward `ρ̂ = cos θ x + sin θ y`): the normal at the
///   minor angle `φ` is `cos φ ρ̂ + sin φ a`, square to `d` at `φ0 = atan2(ρ̂·d, -d_a)` and
///   `φ0 + π`; the planes are the horizontal ones at the heights `r sin φ`.
/// - A parallel at height `h`, radius `ρ`: `n · d` is `((ρ - R) m cos(θ - φ_d) + h d_a) / r`
///   with `m = |d_ρ|` and `φ_d = atan2(d_y, d_x)`, so zero at `θ = φ_d ± acos q`,
///   `q = -d_a h / (m (ρ - R))` (the torus code's own); the planes are the ones through the
///   axis holding those meridians. None where the factor is zero (the sign is then constant
///   along the parallel).
///
/// # Errors
///
/// [`Undecided`] for a NURBS edge or one that is neither a meridian nor a parallel.
pub(crate) fn edge_planes(
    rim: &Rim<'_>,
    torus: &Torus,
    view: &View,
) -> Result<Vec<Frame>, Undecided> {
    let f = torus.frame();
    let (major, minor) = (torus.major().mm(), torus.minor().mm());
    let d = *view.d();
    let (d1, d2, da) = (d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z()));
    let (o, a) = (f.origin(), *f.z());
    let m = fmath::hypot(d1, d2);
    let mut out = Vec::new();
    match kind(rim, f, major, minor, &Crossed::new())? {
        // Taken by the caller from [`nurbs_edge::crossings`].
        Kind::Points(_) => {}
        Kind::Meridian(theta) => {
            let rho_d = fmath::cos(theta) * d1 + fmath::sin(theta) * d2;
            if fmath::hypot(rho_d, da) > PARALLEL {
                let phi = fmath::atan2(rho_d, -da);
                for p in [phi, phi + PI] {
                    if let Some(fr) = Frame::new(o + a * (minor * fmath::sin(p)), a, *f.x()) {
                        out.push(fr);
                    }
                }
            }
        }
        Kind::Parallel { h, rho } => {
            let k = m * (rho - major);
            if m > PARALLEL && k.abs() > PARALLEL * major.max(minor) {
                let q = -da * h / k;
                if q.abs() <= 1.0 + PARALLEL {
                    let g = fmath::acos(q.clamp(-1.0, 1.0));
                    let phi = fmath::atan2(d2, d1);
                    for t in [phi + g, phi - g] {
                        let n = *f.x() * -fmath::sin(t) + *f.y() * fmath::cos(t);
                        if let Some(fr) = Frame::new(o, n, a) {
                            out.push(fr);
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use core::f64::consts::TAU;
    use std::sync::Arc;

    use scx_brep::EdgeId;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::*;

    const R: f64 = 5.0;
    const SMALL: f64 = 2.0;
    const NEAR: f64 = 1e-7;

    fn torus() -> Torus {
        let f = Frame::new(
            Point3::new(0.3, -1.2, 0.7),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, -0.4, 0.1),
        )
        .unwrap();
        Torus::new(
            f,
            Length::from_mm(R),
            Length::from_mm(SMALL),
            Sense::Forward,
        )
        .unwrap()
    }

    /// A quarter of `c` from `from`, as a rational NURBS edge (a corner ball's or a round's
    /// edge is written so).
    fn quarter(c: Circle, from: f64) -> Curve {
        let over = Extent1d::new(from, from + TAU / 4.0).unwrap();
        Curve::Nurbs(Arc::new(Curve::Circle(c).nurbs_over(over).unwrap()))
    }

    fn rim(curve: &Curve) -> Rim<'_> {
        let Curve::Nurbs(n) = curve else {
            panic!("a NURBS edge")
        };
        Rim {
            edge: EdgeId::from_raw(0),
            curve,
            interval: n.domain(),
            near: NEAR,
        }
    }

    /// The meridian circle at major angle `th`, and the direction out to it.
    fn meridian(t: &Torus, th: f64) -> (Circle, Vec3) {
        let f = t.frame();
        let radial = *f.x() * fmath::cos(th) + *f.y() * fmath::sin(th);
        let frame = Frame::new(f.origin() + radial * R, radial.cross(*f.z()), radial).unwrap();
        (
            Circle::new(frame, Length::from_mm(SMALL), Sense::Forward).unwrap(),
            radial,
        )
    }

    /// A NURBS quarter of a meridian is the meridian, at its angle, and one of a parallel is
    /// the parallel, at its height and radius; a quarter of a circle in neither kind of
    /// plane is neither, and goes on to the crossings search.
    #[test]
    fn nurbs_meridians_and_parallels_are_read_from_their_points() {
        let t = torus();
        let f = *t.frame();
        for th in [0.0, 0.9, 2.2, 4.0] {
            for from in [0.0, 1.0, 3.5] {
                let (c, _) = meridian(&t, th);
                let e = quarter(c, from);
                match nurbs_circle(&rim(&e), &f) {
                    Some(Kind::Meridian(got)) => {
                        let off = (got - th + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
                        assert!(off.abs() < 1e-12, "{th} {from}: {got}");
                    }
                    _ => panic!("{th} {from}: not a meridian"),
                }
            }
        }
        for v0 in [0.3, 1.2, 2.5, -0.7, -2.9] {
            let (c, s) = (fmath::cos(v0), fmath::sin(v0));
            let frame = Frame::new(f.origin() + *f.z() * (SMALL * s), *f.z(), *f.x()).unwrap();
            let circle =
                Circle::new(frame, Length::from_mm(R + SMALL * c), Sense::Forward).unwrap();
            let e = quarter(circle, 0.4);
            match nurbs_circle(&rim(&e), &f) {
                Some(Kind::Parallel { h, rho }) => {
                    assert!((h - SMALL * s).abs() < 1e-12, "{v0}: {h}");
                    assert!((rho - (R + SMALL * c)).abs() < 1e-12, "{v0}: {rho}");
                }
                _ => panic!("{v0}: not a parallel"),
            }
        }
        // Tilted off the axis plane and off square to the axis by 1e-3 rad.
        let tilt = *f.z() + *f.y() * 1e-3;
        let frame = Frame::new(f.origin(), tilt, *f.x()).unwrap();
        let circle = Circle::new(frame, Length::from_mm(R), Sense::Forward).unwrap();
        let e = quarter(circle, 0.2);
        assert!(nurbs_circle(&rim(&e), &f).is_none());
        let (c, radial) = meridian(&t, 0.9);
        let turned =
            Frame::new(c.frame().origin(), *c.frame().z() + radial * 1e-3, radial).unwrap();
        let off = Circle::new(turned, Length::from_mm(SMALL), Sense::Forward).unwrap();
        assert!(nurbs_circle(&rim(&quarter(off, 0.5)), &f).is_none());
    }

    /// A NURBS meridian seen square to its plane runs along the contour: the crossings
    /// search leaves it undecided or, where the axis's part of the sight rounds to little
    /// enough, finds where the top circle crosses it, and the candidates take it as the
    /// meridian it is, every splitter decided (the census's 2903 and 851 rounds: a corner
    /// ball's edge).
    #[test]
    fn a_nurbs_meridian_along_the_contour_splits_as_a_meridian() {
        let t = torus();
        let f = *t.frame();
        for th in [0.0, 0.9, 2.2, 4.0] {
            let (c, radial) = meridian(&t, th);
            let e = quarter(c, 0.3);
            let r = rim(&e);
            let d = radial.cross(*f.z());
            let view = View::new(d, *f.z()).unwrap();
            let searched =
                nurbs_edge::crossings(&r, &t, &view, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            // the quarter from 0.3 on holds the top circle's corner, at a quarter turn
            let top = f.origin() + radial * t.major().mm() + *f.z() * t.minor().mm();
            if let Ok(found) = searched {
                assert!(!found.is_empty(), "{th}");
                for u in found {
                    assert!(e.point(u).distance(top) <= r.near, "{th}: {u}");
                }
            }
            assert!(nurbs_on_circle(&r, &t));
            let got = candidates(FaceId::from_raw(0), &t, &view, &[r], &Crossed::new()).unwrap();
            assert!(!got.is_empty());
            for c in &got {
                assert!(
                    matches!(&c.splitter, Splitter::Found(Ok(_)) | Splitter::Plane(_)),
                    "{th}: a splitter not decided"
                );
            }
        }
    }
}
