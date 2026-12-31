// Written for solidcorex. Apache-2.0.
//! [`Surface`]: every surface kind as one value, dispatched by `match` (63 §4.3, 01 C10;
//! an enum, not a trait object, as `scx_curve::Curve` is, 63 A7).
//!
//! Each method is the kind's own call under one `match`, so a dispatched result has the
//! kind's bits. [`Surface::eval_many`] and [`Surface::eval_grid`] match once per batch,
//! outside the loop.
//!
//! The `Nurbs` arm holds its [`NurbsSurface`] behind an `Arc` (63 A7): cloning a surface is
//! a count, and the enum keeps the size of its largest analytic arm. Its calls are the
//! surface's own: [`NurbsSurface::point`], [`NurbsSurface::eval_many`] and
//! [`NurbsSurface::eval_grid`] on the pieces above `uv`, and [`NurbsSurface::jet`] on the
//! pieces `side` picks. These calls cannot fail here, so where the surface's call errs (a parameter that is not finite, a value that overflows,
//! a jet past [`scx_nurbs::MAX_ORDER`]) every coordinate is NaN, as an analytic kind's are at
//! an infinite parameter.
//!
//! The scalar-generic evaluation (each kind's `eval` over a [`Ring`](scx_num::ring::Ring))
//! is not on the enum yet: a NURBS surface has none, and an enum method that refused one arm
//! would change its signature when it arrives (63 §4.7).
//!
//! The `Procedural` arm holds a [`Procedural`] (a revolution or extrusion: its definition
//! and its exact net, built once) behind an `Arc`. Its point, jet and normal read the
//! definition; its inversion reads the net (research 75 §13.27).
//!
//! The enum is `#[non_exhaustive]` (01 C10): the swept kinds join later, so a match outside
//! this crate keeps a wildcard arm. It is not `Copy`: the `Nurbs` arm
//! holds an `Arc`.

use std::collections::HashMap;
use std::sync::Arc;

use scx_curve::{Chart, ChartKind, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::domain::UvDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::jet::{CurveJet, SurfaceJet};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, Jets, NurbsSurface};

use crate::common::{AxesAt, check_lengths};
use crate::error::SurfaceError;
use crate::invert::Inversion;
use crate::nurbs_invert;
use crate::procedural::{TurnAt, WallLine};
use crate::to_nurbs::{ABOUT, Enclosed, restrict, restrict_about};
use crate::{Cone, Cylinder, Definition, Plane, Procedural, Sphere, Torus};
use crate::{cone, sphere, torus};

/// A surface in space: one of the kinds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Surface {
    /// A plane, over every `uv`.
    Plane(Plane),
    /// A cylinder.
    Cylinder(Cylinder),
    /// A cone.
    Cone(Cone),
    /// A sphere.
    Sphere(Sphere),
    /// A torus.
    Torus(Torus),
    /// A NURBS surface, over its knots' domain and continuing its end pieces past it.
    Nurbs(Arc<NurbsSurface<3>>),
    /// A procedural surface (a revolution or an extrusion): its definition and its exact
    /// net, built once (research 75 §13.27).
    Procedural(Arc<Procedural>),
}

// The largest arm (a cone or torus: a frame, two sizes and a sense) plus the tag (63 §4.3);
// an arm that would grow past this goes behind an `Arc` (63 A7), as `Nurbs` does.
const _: () = assert!(size_of::<Surface>() <= 128);

/// Every method once: each analytic arm calls the kind's method of the same name, the
/// `Nurbs` arm the second expression.
macro_rules! dispatch {
    ($self:expr, $k:ident => $call:expr, $n:ident => $nurbs:expr, $p:ident => $proc:expr) => {
        match $self {
            Self::Plane($k) => $call,
            Self::Cylinder($k) => $call,
            Self::Cone($k) => $call,
            Self::Sphere($k) => $call,
            Self::Torus($k) => $call,
            Self::Nurbs($n) => $nurbs,
            Self::Procedural($p) => $proc,
        }
    };
}

/// The pieces above `uv` in both directions, for the calls that take no side.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

const NAN3: Point3 = Point3::new(f64::NAN, f64::NAN, f64::NAN);

#[inline]
fn point3([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

#[inline]
fn vec3([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

/// A NURBS surface's point on the pieces above `uv`, NaN where it errs.
///
/// The `Nurbs` helpers are never inlined: their bodies are large, and inlined beside the
/// analytic arms the match's frame and spills cost every arm (63 §4.7: a plane's point
/// took 13 ns through the enum against 5 ns direct while they were inlined). A NURBS
/// evaluation is over 100 ns, so the call is noise there.
#[inline(never)]
fn nurbs_point(n: &NurbsSurface<3>, uv: Point2) -> Point3 {
    n.point(uv.to_array(), ABOVE).map_or(NAN3, point3)
}

/// A NURBS surface's partials to total order `D` on the pieces `side` picks, NaN where it
/// errs.
#[inline(never)]
fn nurbs_jet<const D: usize>(
    n: &NurbsSurface<3>,
    uv: Point2,
    side: [Approach; 2],
) -> SurfaceJet<Vec3, D> {
    match n.jet::<D>(uv.to_array(), side) {
        Ok(j) => j.map(vec3),
        Err(_) => SurfaceJet::from_fn(|_, _| Vec3::splat(f64::NAN)),
    }
}

/// [`Surface::jet`] at many parameters: a NURBS surface computes each direction's basis
/// once per parameter ([`Jets`]), a revolution or screw sweep reads its profile once per `v`,
/// every other kind evaluates as [`Surface::jet`] does.
/// [`SurfaceJets::jet`] is `surface.jet(uv, side)` bit for bit. Built by [`Surface::jets`].
#[derive(Debug, Clone)]
pub struct SurfaceJets<'a, const D: usize>(JetsOf<'a, D>);

#[derive(Debug, Clone)]
enum JetsOf<'a, const D: usize> {
    Nurbs(Box<Jets<'a, 3, D>>),
    Profiled(Box<Profiled<'a, D>>),
    /// An offset's first partials, from its base's own table of second ones.
    Moved(Box<Moved<'a>>),
    Other(&'a Surface),
}

/// An offset read from its base's jets ([`crate::Offset::moved_jet`]): a quadrature along `v` reads
/// the base's bases of its shared nodes once.
#[derive(Debug, Clone)]
struct Moved<'a> {
    surface: &'a Procedural,
    offset: &'a crate::Offset,
    base: SurfaceJets<'a, 2>,
}

impl Moved<'_> {
    /// [`Procedural::jet`] to order `D` (1: [`Surface::jets`] makes no other), bit for bit.
    fn jet<const D: usize>(&mut self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        let (at, sides) = self.offset.base_at(uv, side);
        let b = self.base.jet(at, sides);
        match self.offset.moved_jet(at, sides, &b) {
            Some(j) => {
                SurfaceJet::from_fn(|i, k| j.get(i, k).unwrap_or_else(|| Vec3::splat(f64::NAN)))
            }
            None => self.surface.jet(uv, side),
        }
    }
}

/// The profiles read so far at each parameter of a revolution or a screw sweep, whose jet at
/// `(u, v)` turns the profile's jet at `v` by `u` ([`Procedural::profile_jet`]): a quadrature
/// that integrates along `v` for many `u` reads the same `v` again and again.
#[derive(Debug, Clone)]
struct Profiled<'a, const D: usize> {
    surface: &'a Procedural,
    /// The profile's jet by `v` (its bits) and the side it was read on.
    read: HashMap<(u64, bool), CurveJet<D>>,
}

/// The profiles kept before the memo starts over: bounded, and every entry is a pure function of
/// its key, so a restart changes no result.
const PROFILES_KEPT: usize = 4096;

impl<'a, const D: usize> SurfaceJets<'a, D> {
    /// `S(u, v)` and its partials to total order `D`: [`Surface::jet`]`::<D>(uv, side)` bit
    /// for bit, NaN where it errs.
    pub fn jet(&mut self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        match &mut self.0 {
            JetsOf::Nurbs(j) => match j.jet(uv.to_array(), side) {
                Ok(j) => j.map(vec3),
                Err(_) => SurfaceJet::from_fn(|_, _| Vec3::splat(f64::NAN)),
            },
            JetsOf::Profiled(p) => p.jet(uv, side),
            JetsOf::Moved(m) => m.jet(uv, side),
            JetsOf::Other(s) => s.jet(uv, side),
        }
    }

    /// The jets along the iso-`u` line at `u`, on the arc `side` picks there: for a run of
    /// samples at one `u` (a quadrature's inner integral). A turned kind (cylinder, cone,
    /// sphere, torus) builds its axes and the trig at `u` once here, not per sample, a
    /// revolution or screw sweep its turn ([`Procedural::turn_at`]), and a drafted wall reads
    /// its generator at `u` once;
    /// [`IsoU::jet`] is [`Self::jet`] bit for bit.
    pub fn iso_u(&mut self, u: f64, side: Approach) -> IsoU<'_, 'a, D> {
        let turn = match &self.0 {
            JetsOf::Other(Surface::Cylinder(k)) => {
                Some(k.axes().at_u(&k.arcs().trig::<D>(u, side)))
            }
            JetsOf::Other(Surface::Cone(k)) => Some(k.axes().at_u(&cone::U.trig::<D>(u, side))),
            JetsOf::Other(Surface::Sphere(k)) => Some(k.axes().at_u(&sphere::U.trig::<D>(u, side))),
            JetsOf::Other(Surface::Torus(k)) => {
                Some(k.axes().at_u(&torus::TURN.trig::<D>(u, side)))
            }
            _ => None,
        };
        let line = match &self.0 {
            JetsOf::Other(Surface::Procedural(p)) => p.wall_line::<D>(u, side),
            _ => None,
        };
        let profiled = match &self.0 {
            JetsOf::Profiled(p) => p.surface.turn_at::<D>(u, side),
            _ => None,
        };
        IsoU {
            jets: self,
            u,
            side,
            turn,
            line,
            profiled,
        }
    }
}

/// [`SurfaceJets`] along one iso-`u` line, built by [`SurfaceJets::iso_u`].
#[derive(Debug)]
pub struct IsoU<'j, 'a, const D: usize> {
    jets: &'j mut SurfaceJets<'a, D>,
    u: f64,
    side: Approach,
    /// A turned kind's axes at `u`.
    turn: Option<AxesAt<D>>,
    /// A drafted wall's line at `u`: its generator read once, not per sample.
    line: Option<WallLine>,
    /// A revolution's or screw sweep's turn at `u`: its trig read once, not per sample.
    profiled: Option<TurnAt<D>>,
}

impl<const D: usize> IsoU<'_, '_, D> {
    /// `S(u, v)` and its partials to total order `D`, `side` picking the piece in `v`:
    /// [`SurfaceJets::jet`] at `(u, v)` bit for bit.
    pub fn jet(&mut self, v: f64, side: Approach) -> SurfaceJet<Vec3, D> {
        let uv = Point2::new(self.u, v);
        let sides = [self.side, side];
        if let (JetsOf::Profiled(p), Some(t)) = (&mut self.jets.0, &self.profiled) {
            return p.jet_at(t, uv, sides);
        }
        match (&self.jets.0, &self.turn) {
            (JetsOf::Other(Surface::Cylinder(k)), Some(a)) => k.jet_on(a, uv),
            (JetsOf::Other(Surface::Cone(k)), Some(a)) => k.jet_on(a, uv),
            (JetsOf::Other(Surface::Sphere(k)), Some(a)) => k.jet_on(a, uv, sides),
            (JetsOf::Other(Surface::Torus(k)), Some(a)) => k.jet_on(a, uv, sides),
            (JetsOf::Other(Surface::Procedural(p)), _) => match &self.line {
                Some(line) => p
                    .jet_on_line(line, v)
                    .unwrap_or_else(|| self.jets.jet(uv, sides)),
                None => self.jets.jet(uv, sides),
            },
            _ => self.jets.jet(uv, sides),
        }
    }
}

impl<const D: usize> Profiled<'_, D> {
    fn jet(&mut self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        let Some(g) = self.profile(uv.y, side[1]) else {
            return self.surface.jet(uv, side);
        };
        self.surface
            .jet_from_profile(uv.x, side[0], &g)
            .unwrap_or_else(|| self.surface.jet(uv, side))
    }

    /// [`Profiled::jet`] at `(u, v)` from the turn read at `u` on `side[0]`
    /// ([`Procedural::turn_at`]), bit for bit.
    fn jet_at(&mut self, turn: &TurnAt<D>, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        let Some(g) = self.profile(uv.y, side[1]) else {
            return self.surface.jet(uv, side);
        };
        self.surface
            .jet_from_profile_at(turn, &g)
            .unwrap_or_else(|| self.surface.jet(uv, side))
    }

    /// The profile's jet at `v`, read once per `v` and side.
    fn profile(&mut self, v: f64, side: Approach) -> Option<CurveJet<D>> {
        let key = (v.to_bits(), side == Approach::Below);
        if let Some(g) = self.read.get(&key) {
            return Some(*g);
        }
        let g = self.surface.profile_jet::<D>(v, side)?;
        if self.read.len() >= PROFILES_KEPT {
            self.read.clear();
        }
        self.read.insert(key, g);
        Some(g)
    }
}

/// A NURBS surface's unit `S_u x S_v` on the pieces `side` picks; `None` where it errs or
/// the cross product is too short to point (a collapsed edge, a cusp).
#[inline(never)]
pub(crate) fn nurbs_normal(
    n: &NurbsSurface<3>,
    uv: Point2,
    side: [Approach; 2],
) -> Option<UnitVec3> {
    let j = n.jet::<1>(uv.to_array(), side).ok()?;
    let (su, sv) = (vec3(j.get(1, 0)?), vec3(j.get(0, 1)?));
    su.cross(sv).normalized()
}

/// The principal curvatures about the unit normal `n`, the larger first, from the first and
/// second partials; `None` where they are degenerate or not finite.
fn principal_pair([su, sv]: [Vec3; 2], [suu, suv, svv]: [Vec3; 3], n: Vec3) -> Option<[f64; 2]> {
    let (mean, gap) = principal_mean_and_gap(
        [su.dot(su), su.dot(sv), sv.dot(sv)],
        [suu.dot(n), suv.dot(n), svv.dot(n)],
    )?;
    let k = [mean + gap, mean - gap];
    k.iter().all(|k| k.is_finite()).then_some(k)
}

/// The mean of the principal curvatures and half the gap between them, from the first
/// fundamental form `[E, F, G]` and the second `[L, M, N]`: the eigenvalues of the shape operator
/// `I^-1 II`, their half gap read off its entries, not as `sqrt(H^2 - K)`, which cancels to
/// `sqrt(eps)` at an umbilic. `None` for degenerate partials.
///
/// A half gap within the rounding of the entries is zero (the pin's #35102, at scx's own
/// rounding): each entry is two products, a difference and a division by the shared `det`, so
/// within 4 ulps of the largest entry; at an umbilic the half difference is then within 4 ulps
/// and the cross term within the square of that, and the half gap within `sqrt 2 * 4 < 6` ulps.
/// So a sphere reads one curvature at every point, and any split larger than its rounding
/// (a spheroid's `1e-7`) is kept.
#[must_use]
pub fn principal_mean_and_gap([e, f, g]: [f64; 3], [l, m, n]: [f64; 3]) -> Option<(f64, f64)> {
    let det = e * g - f * f;
    if !(det.is_finite() && det > 0.0) {
        return None;
    }
    let (sa, sb) = ((g * l - f * m) / det, (g * m - f * n) / det);
    let (sc, sd) = ((e * m - f * l) / det, (e * n - f * m) / det);
    let half = 0.5 * (sa - sd);
    let gap = (half * half + sb * sc).max(0.0).sqrt();
    let rounding = 6.0 * f64::EPSILON * sa.abs().max(sb.abs()).max(sc.abs()).max(sd.abs());
    Some((0.5 * (sa + sd), if gap <= rounding { 0.0 } else { gap }))
}

/// A surface's normal curvature along a direction ([`Surface::normal_curvature`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NormalBend {
    /// The normal curvature along the direction, about the surface's normal.
    pub along: f64,
    /// The magnitude of the largest principal curvature there.
    pub largest: f64,
}

impl Surface {
    /// The surface as its points are certified: a procedural surface that is exactly its net
    /// (a blend's face, [`Procedural::exact_net`](crate::Procedural::exact_net)) as that NURBS
    /// surface, any other as itself. A query that has a NURBS route but none for a procedural
    /// definition (a crossing, a section) reads a blend's face through this one reader.
    #[must_use]
    pub fn exact(&self) -> std::borrow::Cow<'_, Self> {
        match self {
            Self::Procedural(p) => p
                .exact_shared_net()
                .map_or(std::borrow::Cow::Borrowed(self), |n| {
                    std::borrow::Cow::Owned(Self::Nurbs(Arc::clone(n)))
                }),
            _ => std::borrow::Cow::Borrowed(self),
        }
    }

    /// The NURBS surface whose points this surface's are (exactly for a NURBS surface, or a
    /// procedural surface's net within its [`Procedural::bound`](crate::Procedural::bound)).
    /// `None` for any of the five analytic kinds. The net is the surface's own, whole and
    /// borrowed: a face's trim does not cut it.
    #[inline]
    #[must_use]
    pub fn net(&self) -> Option<&NurbsSurface<3>> {
        match self {
            Self::Nurbs(n) => Some(n),
            Self::Procedural(p) => Some(p.net()),
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => None,
        }
    }

    /// The NURBS surface whose points this surface's are exactly, at the same uv: a NURBS
    /// surface itself, or a procedural one's exact net
    /// ([`Procedural::exact_net`](crate::Procedural::exact_net)). `None` for any other,
    /// one of the analytic kinds or a procedural surface whose net is a fit. The net is the
    /// surface's own, whole and borrowed: a face's trim does not cut it.
    #[inline]
    #[must_use]
    pub fn exact_net(&self) -> Option<&NurbsSurface<3>> {
        match self {
            Self::Nurbs(n) => Some(n),
            Self::Procedural(p) => p.exact_net(),
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => None,
        }
    }

    /// Whether it is held as one of the five analytic kinds: a plane, cylinder, cone, sphere or
    /// torus.
    ///
    /// It asks how the surface is held, not what shape it has: a NURBS or procedural surface is
    /// not analytic here even where its points are a cylinder's exactly, and `false` is no cause
    /// to [`recognize`](crate::recognize) it as one. What an operation builds must not depend on
    /// such a reading.
    #[inline]
    #[must_use]
    pub const fn is_analytic(&self) -> bool {
        match self {
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => true,
            Self::Nurbs(_) | Self::Procedural(_) => false,
        }
    }

    /// The closed-form inverse of the kind's uv (63 D13), as a [`Chart`]: `None` for a
    /// NURBS surface, which has none.
    #[must_use]
    pub fn chart(&self) -> Option<Chart> {
        let (frame, sense, kind) = match self {
            Self::Plane(p) => (p.frame(), Sense::Forward, ChartKind::Plane),
            Self::Cylinder(c) => (
                c.frame(),
                c.sense(),
                ChartKind::Cylinder { radius: c.radius() },
            ),
            Self::Cone(c) => (c.frame(), c.sense(), ChartKind::Cone),
            Self::Sphere(s) => (s.frame(), s.sense(), ChartKind::Sphere),
            Self::Torus(t) => (t.frame(), t.sense(), ChartKind::Torus { major: t.major() }),
            Self::Nurbs(_) | Self::Procedural(_) => return None,
        };
        // Every surface's sizes passed the same checks the chart makes.
        Chart::new(*frame, sense, kind).ok()
    }

    /// Whether a NURBS surface's `side` is one point (a pole), to rounding. The closed forms'
    /// poles are their own ([`Sphere::poles`], [`Cone::pole`]), and a side nothing proves is
    /// none.
    #[must_use]
    pub fn collapsed_side(&self, side: Boundary) -> bool {
        matches!(self, Self::Nurbs(n) if n.boundary_collapsed(side, 0.0).unwrap_or(false))
    }

    /// The iso lines at constant `v` that collapse to a point: a sphere's two poles, a cone's
    /// apex, a horn or spindle torus's pole, a procedural revolution's generator ends on its
    /// axis ([`Revolution::poles`](crate::Revolution::poles), lowest `v` first); none for
    /// another kind. A NURBS surface's collapsed rows and other procedural definitions' are
    /// not listed (an open question in research 63 §6.7).
    #[must_use]
    pub fn pole_lines(&self) -> [Option<crate::Pole>; 2] {
        match self {
            Self::Sphere(k) => k.poles().map(Some),
            Self::Cone(k) => [Some(k.pole()), None],
            Self::Torus(k) => [k.pole(), None],
            Self::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => {
                    let poles = r.poles();
                    [poles.first().copied(), poles.get(1).copied()]
                }
                _ => [None, None],
            },
            Self::Plane(_) | Self::Cylinder(_) | Self::Nurbs(_) => [None, None],
        }
    }

    /// The parameter's domain: the kind's, and for a NURBS surface its knots' range in
    /// each direction, periodic where its period was proved
    /// ([`NurbsSurface::with_period`]) and bounded elsewhere.
    #[inline]
    #[must_use]
    pub fn domain(&self) -> UvDomain {
        use scx_nurbs_surface::ParamAxis::{U, V};
        dispatch!(self, k => k.domain(), n => {
            UvDomain::new(n.param_domain(U), n.param_domain(V))
        }, p => p.domain())
    }

    /// The exact NURBS image over `over`, in the same uv (63 §4.8): the analytic kind's
    /// `to_nurbs`, and for a NURBS surface its restriction to `over` (split at each end of
    /// `over` inside its domain; the surface itself, cloned, where `over` is its domain).
    ///
    /// # Errors
    ///
    /// The kind's (`EmptyExtent`, `OutsideDomain`, `Nurbs` on overflow); for a NURBS
    /// surface, `EmptyExtent`, `OutsideDomain` past its knots' domain, and `Nurbs` with
    /// the split's error.
    pub fn to_nurbs(&self, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
        dispatch!(self, k => k.to_nurbs(over), n => restrict(n, over), p => p.to_nurbs(over))
    }

    /// [`Surface::to_nurbs`] over `over`, the box enclosing a trimmed region that itself
    /// reaches only `held` (a face's `uv_box` and `uv_extent`). Where an end of `over` passes
    /// a joint of the surface's net by a rounding and the region stops at the joint, the image
    /// has no span of that rounding: the span beside it runs on to the end of `over` (PF7771).
    /// No point then moves, at the same uv, by more than `within` or by more than the rounding
    /// of its own coordinates; an end where one would is cut as [`Surface::to_nurbs`] cuts it,
    /// and so is an end of the net's own domain. An analytic kind's
    /// arcs run on past their breaks to such an end wherever they are the surface at the same uv
    /// to a rounding (PF8396).
    ///
    /// # Errors
    ///
    /// As [`Surface::to_nurbs`].
    pub fn to_nurbs_about(
        &self,
        over: &Extent2d,
        held: &Extent2d,
        within: f64,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        let trim = Enclosed {
            held: *held,
            within,
        };
        dispatch!(self,
            k => k.image_about(over, ABOUT),
            n => restrict_about(n, over, &trim),
            p => p.to_nurbs_about(over, &trim))
    }

    /// Whether a procedural surface is affine in `v` at each `u`: an extrusion `G(u) + v d`
    /// and a drafted wall `place(G(u) + v (k + t n(u)))` for any generator; and a line
    /// generator `G(v)` carried by a motion that places the profile by an affine map at each
    /// `u`: a revolution (a turn about the axis), a path motion
    /// (`P(a) + R(a) k(a) Rot (C(v) - P0)`) and a screw with no radial law (a turn and a
    /// lift). Along a `v` line such a surface is a straight segment, so a coordinate is
    /// affine along it (the tight box reads its sides off the boundary) and the mass
    /// integrand is a low polynomial in `v` (a volume's inner integral is one Gauss piece). The
    /// analytic kinds and NURBS surfaces answer `false` whatever their shape: their callers
    /// treat a plane, cylinder and cone by kind.
    #[must_use]
    pub fn affine_along_v(&self) -> bool {
        let Self::Procedural(p) = self else {
            return false;
        };
        match p.definition() {
            Definition::Extrusion(_) | Definition::DraftWall(_) => true,
            Definition::Revolution(r) => {
                matches!(r.generator(), crate::Generator::Line { .. })
            }
            Definition::Sweep(s) => {
                matches!(s.generator(), crate::Generator::Line { .. })
                    && match s.motion() {
                        crate::Motion::Path(_) => true,
                        crate::Motion::Screw(m) => m.law().is_none_or(crate::RadialLaw::is_nought),
                    }
            }
            _ => false,
        }
    }

    /// `S(u, v)` (on the pieces above `uv` for a NURBS surface, which is continuous).
    #[inline]
    #[must_use]
    pub fn point(&self, uv: Point2) -> Point3 {
        dispatch!(self, k => k.point(uv), n => nurbs_point(n, uv), p => procedural_point(p, uv))
    }

    /// The partials `S^(i,j)` for every `i + j <= D` at `uv`, on the piece `side` picks in
    /// each direction where the surface is not smooth there (an analytic kind's arc break,
    /// a NURBS surface's knot).
    #[inline]
    #[must_use]
    pub fn jet<const D: usize>(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        dispatch!(self, k => k.jet(uv, side), n => nurbs_jet(n, uv, side), p => procedural_jet(p, uv, side))
    }

    /// The jets of this surface to total order `D` at many parameters ([`SurfaceJets`]): for
    /// a quadrature or a walk that reads parameters again.
    #[must_use]
    pub fn jets<const D: usize>(&self) -> SurfaceJets<'_, D> {
        SurfaceJets(match self {
            Self::Nurbs(n) => JetsOf::Nurbs(Box::new(n.jets::<D>())),
            // A blend's jet is its placed net's ([`Procedural::exact_net`]), so read through
            // the net's own basis cache, bit for bit (PF4310).
            Self::Procedural(p) => match p.exact_net() {
                Some(n) => JetsOf::Nurbs(Box::new(n.jets::<D>())),
                None if p.has_profile_jet() => JetsOf::Profiled(Box::new(Profiled {
                    surface: p,
                    read: HashMap::new(),
                })),
                None => match p.definition() {
                    Definition::Offset(o) if D == 1 && o.has_moved_jet() => {
                        JetsOf::Moved(Box::new(Moved {
                            surface: p,
                            offset: o,
                            base: o.base().jets::<2>(),
                        }))
                    }
                    _ => JetsOf::Other(self),
                },
            },
            _ => JetsOf::Other(self),
        })
    }

    /// The unit normal along `S_u x S_v`, from the pieces `side` picks (a NURBS surface's
    /// normal may differ across a knot; every analytic kind's is the same on both sides).
    ///
    /// `None` where there is none: a cone's apex, and a NURBS surface's point where the
    /// partials err or their cross product is too short to point. The analytic kinds that
    /// have a normal everywhere always return `Some`.
    #[inline]
    #[must_use]
    pub fn normal(&self, uv: Point2, side: [Approach; 2]) -> Option<UnitVec3> {
        match self {
            Self::Plane(k) => Some(k.normal(uv)),
            Self::Cylinder(k) => Some(k.normal(uv)),
            Self::Cone(k) => k.normal(uv),
            Self::Sphere(k) => Some(k.normal(uv)),
            Self::Torus(k) => Some(k.normal(uv)),
            Self::Nurbs(n) => nurbs_normal(n, uv, side),
            Self::Procedural(p) => procedural_normal(p, uv, side),
        }
    }

    /// The jet to second order a surface's bending is read from: a blend face's on its
    /// blend's definition ([`BlendSurface::definition_jet`], row PF5633, the pin's
    /// `face_evaluation::principal_curvatures`: the net is only within its bound of the
    /// definition, which bounds no curvature), every other surface's own [`Surface::jet`].
    /// Each partial is `NaN` where a blend's definition is not read there.
    ///
    /// [`BlendSurface::definition_jet`]: crate::BlendSurface::definition_jet
    #[must_use]
    pub fn curvature_jet(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, 2> {
        if let Self::Procedural(p) = self
            && let Definition::Blend(b) = p.definition()
        {
            return b
                .definition_jet(uv, side)
                .unwrap_or_else(|| SurfaceJet::from_fn(|_, _| Vec3::splat(f64::NAN)));
        }
        self.jet::<2>(uv, side)
    }

    /// The principal curvatures at `uv` about the normal [`Surface::normal`] gives, the larger
    /// first: positive where the surface bends toward that normal, so the surface moved along
    /// it by `1 / k` folds there. From [`Surface::curvature_jet`]: a blend face's are its
    /// definition's (row PF5633), about the definition's own normal turned to the net's side.
    ///
    /// `None` where there is no normal or the partials are degenerate.
    #[must_use]
    pub fn principal_curvatures(&self, uv: Point2, side: [Approach; 2]) -> Option<[f64; 2]> {
        let n = self.normal(uv, side)?.as_vec();
        // a ball bends alike everywhere, at its poles too, where its chart's partials do not say
        // so (row PF7490)
        if let Self::Sphere(s) = self {
            return Some([s.curvature(uv); 2]);
        }
        let jet = self.curvature_jet(uv, side);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
        // a blend's definition's normal, on the net's side: within the net's bound of its
        // normal, but the tangential parts of the second partials read a tilted normal's error
        let n = match self {
            Self::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
                let own = su.cross(sv).normalized()?.as_vec();
                if own.dot(n) < 0.0 { -own } else { own }
            }
            _ => n,
        };
        principal_pair([su, sv], [suu, suv, svv], n)
    }

    /// The principal curvatures of the surface as it is drawn, as
    /// [`Surface::principal_curvatures`] gives them: a blend face's are its net's
    /// ([`Surface::jet`]), not its definition's. For what is itself read off the net, its points
    /// and normals, as an offset of it is.
    ///
    /// With them, an **estimate** of how far a blend's net bends from its definition there, 0 for
    /// every other surface. It is no bound: a net states how far it stands from its definition
    /// ([`BlendSurface::bound`]), which bounds no curvature. It is `32 bound / h^2`, `h` the
    /// shorter way across the net's span at `uv`: a cubic that meets a curve's ends and tangents
    /// over a length `h` stands off it by at most `h^4 M / 384` and off its second derivative by
    /// at most `h^2 M / 12`, `M` the fourth derivative's size. A net fitted by samples states no
    /// bound: its largest sampled distance ([`BlendNet::sampled`]), doubled, is read in its place.
    /// Infinite where there is neither.
    ///
    /// [`BlendSurface::bound`]: crate::BlendSurface::bound
    /// [`BlendNet::sampled`]: crate::blend::BlendNet::sampled
    #[must_use]
    pub fn drawn_curvatures(&self, uv: Point2, side: [Approach; 2]) -> Option<([f64; 2], f64)> {
        use scx_nurbs_surface::ParamAxis;
        let n = self.normal(uv, side)?.as_vec();
        let jet = self.jet::<2>(uv, side);
        let first = [jet.get(1, 0)?, jet.get(0, 1)?];
        let second = [jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?];
        let k = principal_pair(first, second, n)?;
        let Self::Procedural(p) = self else {
            return Some((k, 0.0));
        };
        let Definition::Blend(b) = p.definition() else {
            return Some((k, 0.0));
        };
        let across = |axis: ParamAxis, t: f64, side: Approach, rate: Vec3| {
            let on = b.net().row_span(axis, t, side)?;
            let knots = b.net().knots(axis);
            Some((knots.get(on.span + 1)? - knots.get(on.span)?) * rate.length())
        };
        let [su, sv] = first;
        let h =
            across(ParamAxis::U, uv.x, side[0], su)?.min(across(ParamAxis::V, uv.y, side[1], sv)?);
        let off = 32.0 * b.gap_estimate() / (h * h);
        Some((k, if off.is_nan() { f64::INFINITY } else { off }))
    }

    /// The normal curvature at `uv` along the tangent direction `d` (a vector in the
    /// tangent plane, any length), about the normal [`Surface::normal`] gives: positive
    /// where the surface bends toward that normal. With it, the largest principal
    /// curvature's magnitude, which bounds how far the first moves as `uv` or `d` does.
    /// From the first and second fundamental forms of the jet, so exact for the analytic
    /// kinds up to rounding.
    ///
    /// `None` where there is no normal, the partials are degenerate (not on a sphere, read from
    /// its radius), or `d` has no part in the tangent plane.
    #[must_use]
    pub fn normal_curvature(&self, uv: Point2, side: [Approach; 2], d: Vec3) -> Option<NormalBend> {
        if let Self::Sphere(k) = self {
            // a sphere bends alike every way, by its radius about its centre: read so, as the
            // fundamental forms have no inverse at its poles (row PF1992: a held chamfer's
            // wedge read where its edge ends at a pole)
            let n = k.normal(uv).as_vec();
            let r = k.radius().mm();
            let along = -n.dot(k.point(uv) - k.frame().origin()) / (r * r);
            let tangent = d - n * n.dot(d);
            return (tangent.length() > 0.0 && along.is_finite()).then_some(NormalBend {
                along,
                largest: 1.0 / r,
            });
        }
        let n = self.normal(uv, side)?.as_vec();
        let jet = self.jet::<2>(uv, side);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
        let det = e * g - f * f;
        let (mean, gap) = principal_mean_and_gap([e, f, g], [l, m, nn])?;
        let largest = mean.abs() + gap;
        // `d` in uv: the least-squares solution of `J w = d`.
        let (a, b) = (su.dot(d), sv.dot(d));
        let (w1, w2) = ((g * a - f * b) / det, (e * b - f * a) / det);
        let first = e * w1 * w1 + 2.0 * f * w1 * w2 + g * w2 * w2;
        let second = l * w1 * w1 + 2.0 * m * w1 * w2 + nn * w2 * w2;
        let along = second / first;
        (first > 0.0 && along.is_finite() && largest.is_finite())
            .then_some(NormalBend { along, largest })
    }

    /// What gives a quadric's normal sections their conic (row PF6787): the tangent `T` of a
    /// cone's half angle, 0 for a plane, a cylinder and a sphere. `None` for any other surface.
    ///
    /// At a point with largest principal curvature `k`, the section by the plane of the normal
    /// and a direction whose curvature is `kappa` is, `s` along the direction and `z` along the
    /// normal to the side it bends to (`kappa >= 0`),
    ///
    /// `2 (1 + a s) z + b z^2 = kappa s^2`, `a = k T cos theta`, `b = k (T^2 - 1)`,
    ///
    /// `theta` the direction's angle to a cone's ruling away from the apex, so
    /// `kappa = k sin^2 theta`. For a cone it is `2 u z T + z^2 (T^2 - 1) = y^2` with
    /// `u = 1 / (k T) + s cos theta` from the apex along the ruling and `y = s sin theta` across
    /// it. A cylinder is the cone of `T = 0`; a sphere's section is the cylinder's circle
    /// (`kappa = k`); a plane has `k = 0`.
    #[must_use]
    pub fn quadric_tan(&self) -> Option<f64> {
        match self {
            Self::Plane(_) | Self::Cylinder(_) | Self::Sphere(_) => Some(0.0),
            Self::Cone(c) => Some(scx_num::fmath::tan(c.half_angle()).abs()),
            Self::Torus(_) | Self::Nurbs(_) | Self::Procedural(_) => None,
        }
    }

    /// The point at each of `uv`, into `out`: `out[i]` is [`Surface::point`]`(uv[i])`, bit
    /// for bit (a NaN is a NaN; Rust leaves its sign and payload open). The kind is matched
    /// once; an analytic kind reads its frame once, and a NURBS surface reuses its basis
    /// along a row or column ([`NurbsSurface::eval_many`]).
    ///
    /// # Panics
    ///
    /// If `uv` and `out` differ in length.
    pub fn eval_many(&self, uv: &[Point2], out: &mut [Point3]) {
        check_lengths(uv, out);
        match self {
            Self::Plane(k) => k.eval_many(uv, out),
            Self::Cylinder(k) => k.eval_many(uv, out),
            Self::Cone(k) => k.eval_many(uv, out),
            Self::Sphere(k) => k.eval_many(uv, out),
            Self::Torus(k) => k.eval_many(uv, out),
            Self::Nurbs(n) => nurbs_many(n, uv, out),
            Self::Procedural(p) => procedural_many(p, uv, out),
        }
    }

    /// The points of the grid `us × vs`, into `out` row by row: `out[i * vs.len() + j]` is
    /// [`Surface::point`]`((us[i], vs[j]))`, bit for bit. A NURBS surface computes each
    /// basis once ([`NurbsSurface::eval_grid`]); an analytic kind evaluates each point.
    ///
    /// # Panics
    ///
    /// If `out.len()` is not `us.len() * vs.len()`.
    pub fn eval_grid(&self, us: &[f64], vs: &[f64], out: &mut [Point3]) {
        assert_eq!(
            us.len().checked_mul(vs.len()),
            Some(out.len()),
            "eval_grid: out is not us.len() * vs.len() long"
        );
        dispatch!(
            self,
            k => grid_by_point(us, vs, out, |uv| k.point(uv)),
            n => nurbs_grid(n, us, vs, out),
            p => procedural_grid(p, us, vs, out)
        );
    }

    /// The nearest point of the surface to `p`, placed against `domain` (`None`: the
    /// surface's own), as [`Inversion::Inside`] or [`Inversion::Outside`] it; the foot is the
    /// nearest point over the whole surface either way (63 §4.2, X8).
    ///
    /// An analytic kind's foot is its closed form (each kind's `invert`), which takes no
    /// budget and cannot fail. A NURBS surface's is a certified search over its Bezier
    /// patches ([`crate::nurbs_invert`]): the nearest of the points at floating point `uv`s,
    /// to a gap of `1e-12` of the control net's size plus the distance, or to the rounding of
    /// the net's own coefficients where that is more; charged to `budget` and polled against
    /// `stop`. `near` is a warm start for it (the analytic arms ignore it). It changes the work, and
    /// may change which of several feet as near to within that gap is found: the guarantee is of
    /// the foot's distance, and says nothing of how far those feet are from one another.
    ///
    /// The gap is not one of the continuous surface: over a knot span with no floating point
    /// value inside, the surface between the span's two edges is at no `uv` this could return,
    /// and may be nearer than the foot by any amount. A caller that needs a lower bound of the
    /// distance to all of the surface asks [`Self::invert_gapped`], whose gap holds those
    /// points too, or [`Self::all_farther_than`], which then proves nothing.
    ///
    /// A foot outside `domain` is given as the domain's own point, inside, only where that is
    /// as near to within the `1e-12` above, or is proved the same point (a side that is one).
    ///
    /// # Errors
    ///
    /// For a NURBS surface only: [`SurfaceError::Exhausted`] when `budget` runs out,
    /// [`SurfaceError::Stopped`] when `stop` is set, and [`SurfaceError::Defect`] where the
    /// search fails inside. None of these returns a partial foot.
    pub fn invert(
        &self,
        p: Point3,
        near: Option<Point2>,
        domain: Option<&Extent2d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion<Point2>, SurfaceError> {
        dispatch!(
            self,
            k => Ok(k.invert(p, domain)),
            n => nurbs_invert::invert(n, p, near, domain, budget, stop),
            q => q.invert(p, near, domain, budget, stop)
        )
    }

    /// Where `p`, a point on this surface within `tol`, lies on the part of it that holds `uv`: a
    /// net that turns back over itself passes `p` twice, and [`Self::invert`] finds either
    /// place. The foot is walked to from `uv` by steps each proved to cross no line the surface
    /// turns back at (`part_foot`); no step is retried another way. `None` where that part is not
    /// proved to pass `p` within `tol`, and for a kind with a closed form, which has no such part:
    /// theirs is [`Self::invert`]'s.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn known_foot(
        &self,
        p: Point3,
        (uv, tol): (Point2, Length),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        if !matches!(self, Self::Nurbs(_) | Self::Procedural(_)) {
            return Ok(None);
        }
        let foot = crate::part_foot::part_foot(self, p, uv, budget, stop)?;
        Ok(foot.filter(|(_, off)| *off <= tol.mm()).map(|(at, _)| at))
    }

    /// The foot of `p` on the part of this surface that holds `uv`, to read the surface's side or
    /// normal at: `uv` says which part and no more, as a pcurve lies off its edge by up to its
    /// recorded bound, and a normal read there is off by that over the radius.
    ///
    /// A net's, and a procedural surface's that is exactly its net, is [`Self::known_foot`]'s, and `None` where that has none: its nearest point may
    /// be on a part that faces the other way, so it is not taken instead. A kind with a closed form
    /// has [`Self::invert`]'s. So has any other procedural surface whose normals have no enclosure at
    /// `uv` ([`Self::normal_direction_over`]): an exception, with no promise of the side.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn foot_by(
        &self,
        p: Point3,
        (uv, tol): (Point2, Length),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let walked = match self {
            Self::Nurbs(_) => true,
            Self::Procedural(p) => {
                p.exact_net().is_some()
                    || Extent2d::from_point(uv)
                        .and_then(|r| self.normal_direction_over(r))
                        .is_some()
            }
            _ => false,
        };
        if walked {
            return self.known_foot(p, (uv, tol), budget, stop);
        }
        Ok(Some(self.invert(p, None, None, budget, stop)?.foot().at))
    }

    /// [`Self::invert`] in a decision site's sampled arm (research 105; the licence is the
    /// arm's): on a NURBS surface the pin's global point solve, seeds and Newton with no
    /// region bounded (`nurbs_invert::sampled_invert`, `tol` the caller's tolerance, as the
    /// pin's solve takes it), so the foot may be a local nearest only; every other kind's
    /// foot is [`Self::invert`]'s, its closed form or certified search.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    #[allow(clippy::too_many_arguments)]
    pub fn invert_sampled(
        &self,
        licence: &Licence<'_>,
        p: Point3,
        near: Option<Point2>,
        domain: Option<&Extent2d>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unproved<Inversion<Point2>>, SurfaceError> {
        let inv = self.invert_in_arm(licence, p, near, domain, tol, budget, stop)?;
        Ok(licence.unproved(inv))
    }

    /// [`Self::invert_sampled`]'s foot as a plain value, for a sampled arm that reads many
    /// feet into the one value it returns (row PF3745: a blend's fits, each a search over
    /// many feet). It takes the arm's licence, so no Prove code can call it (research 105
    /// §3.1, R4); the arm's own value carries the mark.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    #[allow(clippy::too_many_arguments)]
    pub fn invert_in_arm(
        &self,
        licence: &Licence<'_>,
        p: Point3,
        near: Option<Point2>,
        domain: Option<&Extent2d>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion<Point2>, SurfaceError> {
        match self {
            Self::Nurbs(n) => {
                nurbs_invert::sampled_invert(licence, n, p, near, domain, tol, budget, stop)
            }
            _ => self.invert(p, near, domain, budget, stop),
        }
    }

    /// [`Self::invert`] of a NURBS surface with the gap its search certified: no point of the
    /// surface, at a floating point `uv` or between two, is nearer to `p` than the foot less
    /// the gap. It is [`crate::nurbs_invert`]'s `eps`, `1e-12` of the control net's diagonal
    /// plus the distance, or wider: by a rounding where a piece closed at its own, and by up
    /// to the whole distance where a knot span with no floating point value inside may pass
    /// nearer. A caller that needs the distance to a given width compares the gap with it: a
    /// wider one says the search could not give that. `None` for every other kind, whose foot
    /// carries no certified gap here.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`] for a NURBS surface.
    pub fn invert_gapped(
        &self,
        p: Point3,
        near: Option<Point2>,
        domain: Option<&Extent2d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Inversion<Point2>, f64)>, SurfaceError> {
        match self {
            Self::Nurbs(n) => {
                nurbs_invert::invert_gapped(n, p, near, domain, 0.0, budget, stop).map(Some)
            }
            _ => Ok(None),
        }
    }

    /// What the surface's definition rests on without proof ([`Procedural::rests_on`]).
    #[must_use]
    pub fn rests_on(&self) -> Option<scx_num::cert::Owed> {
        match self {
            Self::Procedural(p) => p.rests_on(),
            _ => None,
        }
    }

    /// The unit normal's limit at a smooth pole, on the side of [`Surface::normal`]'s beside it, for a
    /// `uv` on a side of a net's domain that is one point; `None` on any other side, at a cone's apex,
    /// and on a surface that is neither a net, a placed blend nor an offset of one. There
    /// [`Surface::normal`] has no normal to give, or reads one off the roundings of the side's points.
    ///
    /// What is read off a pole known only by estimate rests on [`Self::offset_rests_on`].
    ///
    /// # Errors
    ///
    /// [`ProceduralError::PoleUnstated`](crate::ProceduralError::PoleUnstated) where the side is one
    /// point to rounding and nothing says whether it is a point.
    pub fn pole_normal(&self, uv: Point2) -> Result<Option<UnitVec3>, crate::ProceduralError> {
        crate::procedural::offset::pole_normal(self, uv)
    }

    /// Whether a whole side of the domain is a smooth pole: one where [`Self::pole_normal`] has a limit.
    /// Asked of the side itself, so no parameter on it has to be told from its corners.
    ///
    /// # Errors
    ///
    /// As [`Self::pole_normal`].
    pub fn is_smooth_pole(&self, side: Boundary) -> Result<bool, crate::ProceduralError> {
        crate::procedural::offset::is_smooth_pole(self, side)
    }

    /// What an offset of the surface may rest on without proof: what it rests on itself, or
    /// `Owed::LegacyPole` where the net an offset reads the surface's poles on, its own or a blend's
    /// placed one, has a smooth pole by estimate alone ([`scx_nurbs_surface::SmoothPole::Estimated`],
    /// row `PF7215`). A blend whose offset is the blend of its supports' offsets rests on theirs.
    ///
    /// Asked of the surface offset, not of the result: an offset replaced by a surface fitted to it, or
    /// tried and dropped, leaves none to ask [`Self::rests_on`] of.
    #[must_use]
    pub fn offset_rests_on(&self) -> Option<scx_num::cert::Owed> {
        if let Some(owed) = self.rests_on() {
            return Some(owed);
        }
        if crate::procedural::offset::has_estimated_pole(self) {
            return Some(scx_num::cert::Owed::LegacyPole);
        }
        let Self::Procedural(p) = self else {
            return None;
        };
        match p.definition() {
            Definition::Blend(b) => {
                (b.base().blend().supports().iter()).find_map(|s| s.surface().offset_rests_on())
            }
            _ => None,
        }
    }

    /// Whether every point of the surface is proved farther than `d` from `p`, without looking
    /// for the nearest: for a caller that needs the foot only where it is within `d`. On a
    /// NURBS surface the certified search of [`Self::invert`] bounded by `d`; on a procedural
    /// one its net's, `d` widened by the net's certified distance from the surface. `false`
    /// proves nothing: on every other kind the foot is a closed form and costs no more. Of the
    /// surface as defined: whether that rests on an estimate is [`Self::rests_on`].
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn all_farther_than(
        &self,
        p: Point3,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        match self {
            Self::Nurbs(n) => nurbs_invert::all_farther_than(n, p, d, budget, stop),
            Self::Procedural(q) => match q.proof() {
                crate::NetProof::Certified { bound } => {
                    let d = (d + bound) * (1.0 + 4.0 * f64::EPSILON);
                    nurbs_invert::all_farther_than(q.net(), p, d, budget, stop)
                }
                _ => Ok(false),
            },
            _ => Ok(false),
        }
    }

    /// Whether the point of `curve` at `t` is proved farther than `d` from every point of the
    /// surface: [`Self::all_farther_than`] of the point as evaluated, `d` widened by how far off the
    /// curve's own point that may be. `false` proves nothing.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn curve_point_farther_than(
        &self,
        curve: &Curve,
        t: f64,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        let Some((p, off)) = nurbs_invert::enclosed_point(curve, t) else {
            return Ok(false);
        };
        let d = (Ivl::from(d) + Ivl::from(off)).hi;
        self.all_farther_than(p, d, budget, stop)
    }

    /// Enclosures of the foot's `u` and `v` that [`Self::invert`] gives for every point
    /// within `widen` of `b` on each coordinate, rounding included, on each axis where the
    /// kind's foot parameter is affine in the point: a plane's `u` and `v`, a cylinder's
    /// height `v`. `None` on every other axis and kind. Where an enclosure lies past a side of
    /// a domain, every such point inverts outside it, past that side (PF2311: the general
    /// trace skips placing such points).
    #[must_use]
    pub fn foot_over(&self, b: &Extent3d, widen: f64) -> [Option<Ivl>; 2] {
        match self {
            Self::Plane(s) => s.foot_over(b, widen).map(Some),
            Self::Cylinder(s) => [None, Some(s.foot_height_over(b, widen))],
            _ => [None, None],
        }
    }

    /// The parameters of `p` on this surface: its foot over the whole surface
    /// ([`Self::invert`], from `near` when given), each periodic direction turned by whole
    /// periods to lie nearest `near`, when the foot is within `tol` of `p`; `None` farther (and
    /// for a point not finite, which no point of the surface is within `tol` of). The pin's
    /// `eval::plan::uv::qualified_parameters` with its `unwrap`, which SolidCraft calls on a
    /// face's bare evaluator (`FaceGeometry::parameters`, through solidcore-ops
    /// `face_surface::chart_parameters`); `scx_bodyq::chart_parameters` is this on a face of
    /// a body.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn chart_parameters(
        &self,
        p: Point3,
        near: Option<Point2>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        if !p.is_finite() {
            return Ok(None);
        }
        let foot = self.invert(p, near, None, budget, stop)?.into_foot();
        if foot.distance.is_nan() || foot.distance > tol {
            return Ok(None);
        }
        let Some(near) = near else {
            return Ok(Some(foot.at));
        };
        let d = self.domain();
        let unwrap = |x: f64, near: f64, period: Option<f64>| match period {
            Some(q) if q > 0.0 => x - ((x - near) / q).round() * q,
            _ => x,
        };
        Ok(Some(Point2::new(
            unwrap(foot.at.x, near.x, d.u.period()),
            unwrap(foot.at.y, near.y, d.v.period()),
        )))
    }

    /// For each of `ps`, the distance of a point of the surface near it: an upper bound of its
    /// distance from the surface. On a NURBS surface the first is the nearest point
    /// ([`Self::invert`]) and each after it is found by Newton from the last one's, the global
    /// search run only where that finds none. Newton can settle on a farther foot, so a
    /// distance may be overstated and is never understated; order `ps` so that neighbours are
    /// near each other, and on a smooth surface each is then the nearest. On any other kind
    /// each is the nearest distance.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn distances_along(
        &self,
        ps: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, SurfaceError> {
        let mut last: Option<Point2> = None;
        let mut out = Vec::with_capacity(ps.len());
        for &p in ps {
            if let (Self::Nurbs(n), Some(start)) = (self, last)
                && let Some((uv, d)) = nurbs_invert::local_foot(n, p, start, budget, stop)?
            {
                last = Some(uv);
                out.push(d);
                continue;
            }
            let at = self.invert(p, None, None, budget, stop)?.foot().at;
            last = Some(at);
            out.push((self.point(at) - p).length());
        }
        Ok(out)
    }

    /// A foot of `p` on the surface near `start`, the foot of a nearby point: on a NURBS
    /// surface found by Newton from `start` alone, the global search ([`Self::invert`]) run
    /// only where that finds none, as [`Self::distances_along`] does; on any other kind the
    /// nearest point, as [`Self::invert`]. On a procedural surface whose foot is its net's the
    /// global search is left out where the foot Newton comes to is proved the whole surface's only
    /// nearest one ([`Self::invert_along`], row PF7284: a round's ball marched along a spindle
    /// searched all of it at every step, two thirds of the build).
    /// On a NURBS surface Newton can settle on a farther foot than the nearest, the one that continues `start`'s:
    /// for a caller following a point along the surface (a march), not for one that needs the
    /// nearest.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    #[inline]
    pub fn foot_near(
        &self,
        p: Point3,
        start: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2, SurfaceError> {
        if let Self::Nurbs(n) = self
            && let Some((uv, _)) = nurbs_invert::local_foot(n, p, start, budget, stop)?
        {
            return Ok(uv);
        }
        if let Self::Procedural(q) = self
            // One question, the nearest point, and one answer to it: a foot proved to be it needs no
            // search, and nothing is told of the search's answer from one that is not.
            && q.foot_is_nets()
            && let Some(uv) = nurbs_invert::proved_foot(q.net(), p, start, budget, stop)?
        {
            return Ok(uv);
        }
        Ok(self.invert(p, Some(start), None, budget, stop)?.foot().at)
    }
}

impl Surface {
    /// A point of the surface near `p`, its `uv`, found without any search: on a NURBS or
    /// procedural surface by Newton from `start` alone (a procedural surface's net, then its
    /// definition, as [`Self::invert`] polishes), on any other kind the closed form nearest
    /// point ([`Self::invert`]). `None` where Newton finds no point (`p` not finite).
    ///
    /// Any point of the surface bounds the nearest distance above, so a caller that wants an
    /// upper bound (a contact search's witness, which `scx_bodyq::contact` takes from it)
    /// needs no certified foot; the point may be a local nearest only, or no nearest at all
    /// where Newton stops early. Unlike [`Self::foot_near`] nothing falls back to the global
    /// search.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`]: the budget, `stop`, or a surface it cannot evaluate.
    pub fn point_near(
        &self,
        p: Point3,
        start: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        match self {
            Self::Nurbs(n) => {
                Ok(nurbs_invert::local_foot(n, p, start, budget, stop)?.map(|(uv, _)| uv))
            }
            Self::Procedural(q) => q.point_near(p, start, budget, stop),
            _ => Ok(Some(
                self.invert(p, Some(start), None, budget, stop)?.foot().at,
            )),
        }
    }

    /// [`Self::invert`]'s foot of `p`, the next of a run of points along the surface, `from`
    /// the foot of the last (`None` at the first): Newton from `from` where its foot is proved
    /// the surface's only nearest one, else the search over the whole surface. The answer is
    /// the search's either way; `from` changes only the work.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn invert_along(
        &self,
        p: Point3,
        from: Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2, SurfaceError> {
        let proved = match (self, from) {
            (Self::Nurbs(n), Some(from)) => nurbs_invert::proved_foot(n, p, from, budget, stop)?,
            // A definition whose foot is its net's own (the others are polished after).
            (Self::Procedural(q), Some(from)) if q.foot_is_nets() => {
                nurbs_invert::proved_foot(q.net(), p, from, budget, stop)?
            }
            _ => None,
        };
        if let Some(at) = proved {
            return Ok(at);
        }
        Ok(self.invert(p, None, None, budget, stop)?.foot().at)
    }

    /// A foot of `p`, the next of a run of points along the surface, `from` the foot of the
    /// last: Newton from `from` ([`Self::point_near`]), kept only where it is within `within`
    /// of `p`. Where it is not (Newton stopped short, or stayed on another sheet, or on the
    /// far side of a cusp or a seam the run has crossed), and at the first point of a run
    /// (`from` `None`), the nearest point over the whole surface ([`Self::invert`]). `within`
    /// is the distance at which the caller takes a point of the surface as `p`'s place. Of two
    /// sheets both that near `p` it may be on the farther: for a caller that asks only whether
    /// the surface is within `within`, not for one that reads the surface at the foot
    /// ([`Self::invert_along`]).
    ///
    /// Only the distance is held: another point of the surface may be nearer, and Newton may
    /// have stopped short of its own minimum. Not for a caller that reads the normal there.
    ///
    /// # Errors
    ///
    /// As [`Self::invert`].
    pub fn foot_along(
        &self,
        p: Point3,
        from: Option<Point2>,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2, SurfaceError> {
        // Any other kind's nearest point is its closed form.
        if let (Self::Nurbs(_) | Self::Procedural(_), Some(from)) = (self, from)
            && let Some(at) = self.point_near(p, from, budget, stop)?
            && (self.point(at) - p).length() <= within
        {
            return Ok(at);
        }
        Ok(self.invert(p, None, None, budget, stop)?.foot().at)
    }
}

/// How many points the `Nurbs` arm of [`Surface::eval_many`] passes at a time: its `uv`
/// and points go through buffers on the stack (`Point2` and `Point3` have no layout promise,
/// and `unsafe` is forbidden), and a basis is recomputed only at a chunk's first point.
const CHUNK: usize = 64;

/// [`NurbsSurface::eval_many`] into `out`, a chunk at a time. A chunk errs at its first bad
/// point, so then each of its points is taken alone, NaN only where its own call errs.
#[inline(never)]
fn nurbs_many(n: &NurbsSurface<3>, uv: &[Point2], out: &mut [Point3]) {
    let mut at = [[0.0; 2]; CHUNK];
    let mut ps = [[0.0; 3]; CHUNK];
    for (uv, out) in uv.chunks(CHUNK).zip(out.chunks_mut(CHUNK)) {
        // Both buffers hold `CHUNK`, so the prefixes always exist.
        let bufs = at.get_mut(..uv.len()).zip(ps.get_mut(..uv.len()));
        let done = bufs.is_some_and(|(at, ps)| {
            for (a, p) in at.iter_mut().zip(uv) {
                *a = p.to_array();
            }
            let ok = n.eval_many(at, ABOVE, ps).is_ok();
            if ok {
                for (o, &p) in out.iter_mut().zip(ps.iter()) {
                    *o = point3(p);
                }
            }
            ok
        });
        if !done {
            for (o, &p) in out.iter_mut().zip(uv) {
                *o = nurbs_point(n, p);
            }
        }
    }
}

/// [`NurbsSurface::eval_grid`] into `out`, through one buffer of the grid's size; where the
/// grid errs, each point is taken alone, NaN only where its own call errs.
#[inline(never)]
fn nurbs_grid(n: &NurbsSurface<3>, us: &[f64], vs: &[f64], out: &mut [Point3]) {
    let mut ps = vec![[0.0; 3]; out.len()];
    if n.eval_grid(us, vs, ABOVE, &mut ps).is_ok() {
        for (o, p) in out.iter_mut().zip(ps) {
            *o = point3(p);
        }
    } else {
        grid_by_point(us, vs, out, |uv| nurbs_point(n, uv));
    }
}

/// A procedural surface's point from its definition. The procedural helpers are never
/// inlined, as the `Nurbs` helpers are not, so the analytic arms keep their frame.
#[inline(never)]
fn procedural_point(p: &Procedural, uv: Point2) -> Point3 {
    p.point(uv)
}

#[inline(never)]
fn procedural_jet<const D: usize>(
    p: &Procedural,
    uv: Point2,
    side: [Approach; 2],
) -> SurfaceJet<Vec3, D> {
    p.jet(uv, side)
}

#[inline(never)]
fn procedural_normal(p: &Procedural, uv: Point2, side: [Approach; 2]) -> Option<UnitVec3> {
    p.normal(uv, side)
}

#[inline(never)]
fn procedural_many(p: &Procedural, uv: &[Point2], out: &mut [Point3]) {
    for (o, &q) in out.iter_mut().zip(uv) {
        *o = p.point(q);
    }
}

#[inline(never)]
fn procedural_grid(p: &Procedural, us: &[f64], vs: &[f64], out: &mut [Point3]) {
    grid_by_point(us, vs, out, |uv| p.point(uv));
}

/// `out[i * vs.len() + j] = f((us[i], vs[j]))`.
#[inline]
fn grid_by_point(us: &[f64], vs: &[f64], out: &mut [Point3], f: impl Fn(Point2) -> Point3) {
    for (&u, row) in us.iter().zip(out.chunks_mut(vs.len().max(1))) {
        for (o, &v) in row.iter_mut().zip(vs) {
            *o = f(Point2::new(u, v));
        }
    }
}

macro_rules! from_kind {
    ($($kind:ident),*) => {$(
        impl From<$kind> for Surface {
            fn from(k: $kind) -> Self {
                Self::$kind(k)
            }
        }
    )*};
}

from_kind!(Plane, Cylinder, Cone, Sphere, Torus);

impl From<Arc<NurbsSurface<3>>> for Surface {
    fn from(n: Arc<NurbsSurface<3>>) -> Self {
        Self::Nurbs(n)
    }
}

impl From<Arc<Procedural>> for Surface {
    fn from(p: Arc<Procedural>) -> Self {
        Self::Procedural(p)
    }
}

impl From<Procedural> for Surface {
    fn from(p: Procedural) -> Self {
        Self::Procedural(Arc::new(p))
    }
}

impl From<NurbsSurface<3>> for Surface {
    fn from(n: NurbsSurface<3>) -> Self {
        Self::Nurbs(Arc::new(n))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use scx_base::hash::Rng;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    const SIDES: [[Approach; 2]; 4] = [
        [Approach::Below, Approach::Below],
        [Approach::Below, Approach::Above],
        [Approach::Above, Approach::Below],
        [Approach::Above, Approach::Above],
    ];

    fn signed(rng: &mut Rng, scale: f64) -> f64 {
        scale * rng.next_signed_unit()
    }

    fn sense(i: usize) -> Sense {
        if i.is_multiple_of(2) {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    }

    /// 60 seeded placements at three scales and both senses, each as every analytic kind.
    pub(crate) fn analytic(rng: &mut Rng) -> Vec<Surface> {
        let mut out = Vec::new();
        for (i, scale) in [1.0, 1e-3, 1e4].into_iter().cycle().take(60).enumerate() {
            let p = Point3::from(core::array::from_fn(|_| signed(rng, scale)));
            let z = Vec3::from(core::array::from_fn(|_| signed(rng, 1.0)));
            let x = Vec3::from(core::array::from_fn(|_| signed(rng, 1.0)));
            let Some(f) = Frame::new(p, z, x) else {
                continue;
            };
            let r = scale * (0.25 + rng.next_f64());
            let (len, s) = (Length::from_mm, sense(i));
            let angle = 1.4 * signed(rng, 1.0);
            out.push(Plane::new(f).into());
            out.push(Cylinder::new(f, len(r), s).unwrap().into());
            if let Ok(c) = Cone::new(f, len(r * rng.next_f64()), angle, s) {
                out.push(c.into());
            }
            out.push(Sphere::new(f, len(r), s).unwrap().into());
            let minor = r * (0.05 + 0.9 * rng.next_f64());
            out.push(Torus::new(f, len(r), len(minor), s).unwrap().into());
        }
        out
    }

    /// NURBS surfaces of every knot and weight kind, degrees 1..=4 and 9, without the picks
    /// whose interior knot repeats past the degree, which are not surfaces.
    pub(crate) fn nurbs(rng: &mut Rng) -> Vec<Surface> {
        let mut out = Vec::new();
        for (pu, pv) in [(1, 1), (1, 3), (2, 2), (3, 4), (9, 2)] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = |degree| Spec {
                        degree,
                        count: degree + 3,
                        knots,
                    };
                    let d = sample::surface::<3>(rng, (spec(pu), spec(pv)), weights);
                    let built = (|| {
                        let u = KnotVector::new(d.degrees.0, d.knots_u.clone()).ok()?;
                        let v = KnotVector::new(d.degrees.1, d.knots_v.clone()).ok()?;
                        let (rows, cols) = (u.point_count(), v.point_count());
                        let points = Net::new(rows, cols, d.points.clone()).ok()?;
                        let w = match d.weights.clone() {
                            Some(w) => Some(Net::new(rows, cols, w).ok()?),
                            None => None,
                        };
                        NurbsSurface::new(u, v, points, w).ok()
                    })();
                    out.extend(built.map(Surface::from));
                }
            }
        }
        assert!(out.len() > 30, "{}", out.len());
        out
    }

    fn surfaces(seed: u64) -> Vec<Surface> {
        let mut rng = Rng::new(seed);
        let mut out = analytic(&mut rng);
        out.extend(nurbs(&mut rng));
        out
    }

    /// Ordinary parameters, the analytic breaks and a NURBS surface's knots, both domain
    /// ends and past them, large values, signed zero, infinities and NaN, paired up.
    fn params(rng: &mut Rng, s: &Surface) -> Vec<Point2> {
        let mut t = vec![
            0.0,
            -0.0,
            0.25,
            0.5,
            1.0,
            -1.0,
            1e-300,
            1e6,
            -3.75e5,
            f64::INFINITY,
            f64::NAN,
        ];
        if let Surface::Nurbs(n) = s {
            t.extend(n.knots(ParamAxis::U).iter().take(6));
            t.extend(n.knots(ParamAxis::V).iter().rev().take(6));
        }
        while t.len() < 33 {
            t.push(1.5 * rng.next_signed_unit());
        }
        let mut uv: Vec<Point2> = t.iter().map(|&u| Point2::new(u, u)).collect();
        // Each `u` with another list entry's `v` (7 is prime to the length, 33 or more).
        for (i, &u) in t.iter().enumerate() {
            uv.push(Point2::new(u, t[(7 * i + 3) % t.len()]));
        }
        uv
    }

    /// The bits, with every NaN one pattern: Rust leaves a NaN's sign and payload
    /// unspecified (an optimised loop and a single call may differ), so no caller can key on
    /// them. Signed zeros stay apart.
    fn bits(x: f64) -> u64 {
        if x.is_nan() {
            f64::NAN.to_bits()
        } else {
            x.to_bits()
        }
    }

    fn bits3(p: [f64; 3]) -> [u64; 3] {
        p.map(bits)
    }

    fn jbits<const D: usize>(j: &SurfaceJet<Vec3, D>) -> Vec<[u64; 3]> {
        j.iter().map(|(_, v)| bits3(v.to_array())).collect()
    }

    fn nbits(n: Option<UnitVec3>) -> Option<[u64; 3]> {
        n.map(|n| bits3(n.as_vec().to_array()))
    }

    /// The kind's own calls, for comparison with the dispatch.
    struct Direct {
        domain: UvDomain,
        point: Point3,
        jet: SurfaceJet<Vec3, 4>,
        jet0: SurfaceJet<Vec3, 0>,
        jet1: SurfaceJet<Vec3, 1>,
        normal: Option<UnitVec3>,
    }

    fn direct(s: &Surface, uv: Point2, side: [Approach; 2]) -> Direct {
        macro_rules! of {
            ($k:expr, $normal:expr) => {
                Direct {
                    domain: $k.domain(),
                    point: $k.point(uv),
                    jet: $k.jet::<4>(uv, side),
                    jet0: $k.jet::<0>(uv, side),
                    jet1: $k.jet::<1>(uv, side),
                    normal: $normal,
                }
            };
        }
        match s {
            Surface::Plane(k) => of!(k, Some(k.normal(uv))),
            Surface::Cylinder(k) => of!(k, Some(k.normal(uv))),
            Surface::Cone(k) => of!(k, k.normal(uv)),
            Surface::Sphere(k) => of!(k, Some(k.normal(uv))),
            Surface::Torus(k) => of!(k, Some(k.normal(uv))),
            Surface::Nurbs(n) => {
                let nan = |_, _| Vec3::splat(f64::NAN);
                let jet1 = n.jet::<1>(uv.to_array(), side);
                Direct {
                    domain: UvDomain::new(
                        n.param_domain(ParamAxis::U),
                        n.param_domain(ParamAxis::V),
                    ),
                    point: n.point(uv.to_array(), ABOVE).map_or(NAN3, Point3::from),
                    jet: n
                        .jet::<4>(uv.to_array(), side)
                        .map_or_else(|_| SurfaceJet::from_fn(nan), |j| j.map(Vec3::from)),
                    jet0: n
                        .jet::<0>(uv.to_array(), side)
                        .map_or_else(|_| SurfaceJet::from_fn(nan), |j| j.map(Vec3::from)),
                    jet1: jet1.map_or_else(|_| SurfaceJet::from_fn(nan), |j| j.map(Vec3::from)),
                    normal: jet1.ok().and_then(|j| {
                        let [su, sv] = [j.get(1, 0).unwrap(), j.get(0, 1).unwrap()];
                        Vec3::from(su).cross(Vec3::from(sv)).normalized()
                    }),
                }
            }
            Surface::Procedural(k) => of!(k, k.normal(uv, side)),
        }
    }

    #[test]
    fn dispatch_has_the_bits_of_the_kind() {
        let mut rng = Rng::new(31);
        let (mut n, mut nurbs, mut none) = (0, 0, 0);
        for s in surfaces(30) {
            for uv in params(&mut rng, &s) {
                for side in SIDES {
                    let want = direct(&s, uv, side);
                    assert_eq!(s.domain(), want.domain);
                    let p = s.point(uv);
                    assert_eq!(bits3(p.to_array()), bits3(want.point.to_array()), "{uv:?}");
                    assert_eq!(jbits(&s.jet::<4>(uv, side)), jbits(&want.jet), "{uv:?}");
                    assert_eq!(jbits(&s.jet::<0>(uv, side)), jbits(&want.jet0));
                    assert_eq!(jbits(&s.jet::<1>(uv, side)), jbits(&want.jet1));
                    let normal = s.normal(uv, side);
                    assert_eq!(nbits(normal), nbits(want.normal), "{uv:?}");
                    n += 1;
                    nurbs += usize::from(matches!(s, Surface::Nurbs(_)));
                    none += usize::from(normal.is_none());
                }
            }
        }
        assert!(
            n > 30_000 && nurbs > 5_000 && none > 0,
            "{n} {nurbs} {none}"
        );
    }

    #[test]
    fn eval_many_has_the_bits_of_point() {
        let mut rng = Rng::new(33);
        for s in surfaces(32) {
            let uv = params(&mut rng, &s);
            let mut out = vec![Point3::ORIGIN; uv.len()];
            s.eval_many(&uv, &mut out);
            for (p, &q) in out.iter().zip(&uv) {
                assert_eq!(bits3(p.to_array()), bits3(s.point(q).to_array()), "{q:?}");
            }
            // Finite parameters only: the NURBS arm's batch path, with no fallback.
            let finite: Vec<Point2> = uv
                .iter()
                .copied()
                .filter(|p| p.x.abs() < 2.0 && p.y.abs() < 2.0)
                .collect();
            let mut out = vec![Point3::ORIGIN; finite.len()];
            s.eval_many(&finite, &mut out);
            for (p, &q) in out.iter().zip(&finite) {
                assert_eq!(bits3(p.to_array()), bits3(s.point(q).to_array()), "{q:?}");
            }
            s.eval_many(&[], &mut []);
            // Grids: from the same parameters (an infinity and a NaN among them, so a NURBS
            // grid errs and takes the per-point path), and from finite ones (its batch path).
            let us: Vec<f64> = uv.iter().map(|p| p.x).take(20).collect();
            let vs: Vec<f64> = uv.iter().map(|p| p.y).skip(20).take(13).collect();
            let finite =
                |t: &[f64]| -> Vec<f64> { t.iter().copied().filter(|x| x.abs() < 2.0).collect() };
            for (us, vs) in [(us.clone(), vs.clone()), (finite(&us), finite(&vs))] {
                let mut out = vec![Point3::ORIGIN; us.len() * vs.len()];
                s.eval_grid(&us, &vs, &mut out);
                for (k, p) in out.iter().enumerate() {
                    let q = Point2::new(us[k / vs.len()], vs[k % vs.len()]);
                    assert_eq!(bits3(p.to_array()), bits3(s.point(q).to_array()), "{q:?}");
                }
            }
            s.eval_grid(&[], &[0.5], &mut []);
            s.eval_grid(&[0.5], &[], &mut []);
        }
    }

    #[test]
    #[should_panic(expected = "differ in length")]
    fn eval_many_refuses_slices_of_different_lengths() {
        let s = Surface::from(Plane::new(Frame::WORLD));
        s.eval_many(&[Point2::ORIGIN; 2], &mut [Point3::ORIGIN]);
    }

    #[test]
    #[should_panic(expected = "us.len() * vs.len()")]
    fn eval_grid_refuses_an_output_of_the_wrong_length() {
        let s = Surface::from(Plane::new(Frame::WORLD));
        s.eval_grid(&[0.0, 1.0], &[0.0, 1.0], &mut [Point3::ORIGIN; 3]);
    }

    #[test]
    #[should_panic(expected = "differ in length")]
    fn a_kind_refuses_slices_of_different_lengths() {
        let s = Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        s.eval_many(&[Point2::ORIGIN], &mut []);
    }

    #[test]
    fn every_kind_converts_into_its_arm() {
        let f = Frame::WORLD;
        let (r, s) = (Length::from_mm(2.0), Sense::Forward);
        let pl = Plane::new(f);
        let cy = Cylinder::new(f, r, s).unwrap();
        let co = Cone::new(f, r, 0.5, s).unwrap();
        let sp = Sphere::new(f, r, s).unwrap();
        let to = Torus::new(f, r, Length::from_mm(1.0), s).unwrap();
        assert_eq!(Surface::from(pl), Surface::Plane(pl));
        assert_eq!(Surface::from(cy), Surface::Cylinder(cy));
        assert_eq!(Surface::from(co), Surface::Cone(co));
        assert_eq!(Surface::from(sp), Surface::Sphere(sp));
        assert_eq!(Surface::from(to), Surface::Torus(to));
        for s in [
            pl.into(),
            cy.into(),
            co.into(),
            sp.into(),
            Surface::from(to),
        ] {
            assert!(s.is_analytic() && s.exact_net().is_none(), "{s:?}");
        }
        let Surface::Nurbs(n) = nurbs(&mut Rng::new(34)).remove(0) else {
            unreachable!()
        };
        let by_value = Surface::from((*n).clone());
        let shared = Surface::from(Arc::clone(&n));
        assert_eq!(by_value, shared);
        let Surface::Nurbs(m) = &shared else {
            unreachable!()
        };
        assert!(Arc::ptr_eq(m, &n));
        assert!(!shared.is_analytic());
        assert!(std::ptr::eq(shared.exact_net().unwrap(), &raw const *n));
        assert!(std::ptr::eq(shared.net().unwrap(), &raw const *n));
        assert_ne!(Surface::from(cy), Surface::from(sp));
    }

    #[test]
    fn surface_net_returns_nurbs_and_procedural_nets_only() {
        let f = Frame::WORLD;
        let analytics: [Surface; 5] = [
            Plane::new(f).into(),
            Cylinder::new(f, Length::from_mm(2.0), Sense::Forward)
                .unwrap()
                .into(),
            Cone::new(f, Length::from_mm(2.0), 0.3, Sense::Forward)
                .unwrap()
                .into(),
            Sphere::new(f, Length::from_mm(3.0), Sense::Forward)
                .unwrap()
                .into(),
            Torus::new(
                f,
                Length::from_mm(4.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap()
            .into(),
        ];
        for s in analytics {
            assert!(s.net().is_none(), "{s:?}");
        }

        let Surface::Nurbs(n) = nurbs(&mut Rng::new(35)).remove(0) else {
            unreachable!()
        };
        let nurbs_surface = Surface::from(Arc::clone(&n));
        assert!(std::ptr::eq(nurbs_surface.net().unwrap(), &raw const *n));

        let line = Curve::Line(scx_curve::Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::X).unwrap());
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let proc = Arc::new(
            Procedural::new(crate::Extrusion::new(&line, unit, Vec3::Z, unit).unwrap()).unwrap(),
        );
        let proc_surface = Surface::from(Arc::clone(&proc));
        assert!(std::ptr::eq(proc_surface.net().unwrap(), proc.net()));
    }

    /// A turned or drawn curve has a net and no exact net, and the net's points are its own at
    /// the same uv, within its bound and the rounding of the two evaluations.
    #[test]
    fn a_fitted_surfaces_net_holds_its_points_within_its_bound() {
        let line = Curve::Line(
            scx_curve::Line::through(Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0))
                .unwrap(),
        );
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let turned = crate::Revolution::new(&line, unit, Point3::ORIGIN, Vec3::Z).unwrap();
        let drawn = crate::Extrusion::new(&line, unit, Vec3::Y, unit).unwrap();
        for held in [Procedural::new(turned), Procedural::new(drawn)].map(Result::unwrap) {
            let bound = held.bound();
            let surface = Surface::from(Arc::new(held));
            assert!(surface.exact_net().is_none());
            let net = surface.net().unwrap();
            let domain = net.domain();
            let own = Surface::from(net.clone());
            for i in 0_u32..=8 {
                for j in 0_u32..=8 {
                    let uv = domain.evaluate(f64::from(i) / 8.0, f64::from(j) / 8.0);
                    let gap = (own.point(uv) - surface.point(uv)).length();
                    assert!(gap <= bound + 1e-14, "{gap:e} past {bound:e} at {uv:?}");
                }
            }
        }
    }

    /// A C0 knot line: the normal differs by side, and the enum follows `side`.
    #[test]
    fn a_nurbs_normal_follows_the_side_at_a_crease() {
        // Two flat bilinear patches meeting at u = 0.5 at a right angle.
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let s = Surface::from(NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap());
        let at = Point2::new(0.5, 0.5);
        let below = s.normal(at, [Approach::Below, Approach::Above]).unwrap();
        let above = s.normal(at, [Approach::Above, Approach::Above]).unwrap();
        assert_eq!(below.as_vec().to_array(), [0.0, 0.0, 1.0]);
        assert_eq!(above.as_vec().to_array(), [-1.0, 0.0, 0.0]);
    }

    /// The forms of the sphere `S(u, v) = r (cos v cos u, cos v sin u, sin v)` at `(u, v)`,
    /// about its outward normal: `[E, F, G]` and `[L, M, N]` from its partials.
    fn sphere_forms(r: f64, u: f64, v: f64) -> ([f64; 3], [f64; 3]) {
        use scx_num::fmath::{cos, sin};
        let (su, cu, sv, cv) = (sin(u), cos(u), sin(v), cos(v));
        let pu = Vec3::new(-r * cv * su, r * cv * cu, 0.0);
        let pv = Vec3::new(-r * sv * cu, -r * sv * su, r * cv);
        let puu = Vec3::new(-r * cv * cu, -r * cv * su, 0.0);
        let puv = Vec3::new(r * sv * su, -r * sv * cu, 0.0);
        let pvv = Vec3::new(-r * cv * cu, -r * cv * su, -r * sv);
        let n = pu.cross(pv).normalized().unwrap().as_vec();
        (
            [pu.dot(pu), pu.dot(pv), pv.dot(pv)],
            [puu.dot(n), puv.dot(n), pvv.dot(n)],
        )
    }

    /// Pin #35102 (`a_sphere_reads_one_principal_curvature_at_every_point`): every point of a
    /// sphere is an umbilic, so both principal curvatures are `-1 / r` about the outward normal,
    /// one value, within its rounding (1e-12 relative).
    #[test]
    fn a_sphere_reads_one_principal_curvature_at_every_point() {
        for r in [4.0_f64, 1.0, 0.3, 7.25, 250.0] {
            for i in 0..24 {
                for j in 0..24 {
                    let u = -3.0 + 0.25 * f64::from(i);
                    let v = -1.4 + 2.8 * f64::from(j) / 23.0;
                    let (first, second) = sphere_forms(r, u, v);
                    let (mean, gap) = principal_mean_and_gap(first, second).unwrap();
                    assert_eq!(gap, 0.0, "r {r} at ({u}, {v})");
                    assert!(
                        (mean * r + 1.0).abs() <= 1e-12,
                        "r {r} at ({u}, {v}): {mean}"
                    );
                }
            }
        }
        let s =
            Surface::from(Sphere::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap());
        for (u, v) in [(0.3, 0.2), (0.7, 0.7), (0.95, 0.45)] {
            let [k1, k2] = s
                .principal_curvatures(Point2::new(u, v), [Approach::Above; 2])
                .unwrap();
            assert_eq!(k1, k2, "({u}, {v})");
            assert!((k1.abs() * 4.0 - 1.0).abs() <= 1e-12, "({u}, {v}): {k1}");
        }
    }

    /// Row `PF7490`: a ball's curvatures at its poles are those beside them, on either side of it.
    #[test]
    fn a_balls_poles_bend_as_the_rest_of_it() {
        for (sense, k) in [(Sense::Forward, -0.25), (Sense::Reversed, 0.25)] {
            let ball = Sphere::new(Frame::WORLD, Length::from_mm(4.0), sense).unwrap();
            let s = Surface::from(ball);
            for v in [0.0, 0.1, 0.5, 0.999, 1.0] {
                let got = s.principal_curvatures(Point2::new(0.3, v), [Approach::Above; 2]);
                assert_eq!(got, Some([k, k]), "{sense:?}, v {v}");
            }
        }
    }

    /// Row `PF7490`: a small ball so far out that its placed points round to its centre bends as it
    /// does at home, at its equator, at its poles and past one, where its chart's normal turns.
    #[test]
    fn a_ball_far_out_bends_as_at_home() {
        let far = Point3::new(17_592_186_044_416.0, 0.0, 0.0); // 2^44
        let frame = Frame::new(far, Vec3::Z, Vec3::X).unwrap();
        for (sense, k) in [(Sense::Forward, -1024.0), (Sense::Reversed, 1024.0)] {
            let ball = Sphere::new(frame, Length::from_mm(1.0 / 1024.0), sense).unwrap();
            assert_eq!(
                ball.point(Point2::new(0.0, 0.5)),
                far,
                "rounded to the centre"
            );
            let s = Surface::from(ball);
            for (v, k) in [(0.5, k), (0.0, k), (1.0, k), (1.1, -k), (-0.1, -k)] {
                let got = s.principal_curvatures(Point2::new(0.0, v), [Approach::Above; 2]);
                assert_eq!(got, Some([k, k]), "{sense:?}, v {v}");
            }
        }
    }

    /// Pin #35102 (`a_near_umbilic_keeps_its_two_principal_curvatures`): a surface whose
    /// curvatures are `-1` and `-(1 - s)` keeps the split `s` (1e-6, 2e-7).
    #[test]
    fn a_near_umbilic_keeps_its_two_principal_curvatures() {
        for s in [1e-6_f64, 2e-7] {
            let c = 1.0 / (1.0 - s).sqrt();
            // S_u = Y, S_v = c Z, S_uu = S_vv = -X, S_uv = 0; normal X
            let (mean, gap) = principal_mean_and_gap([1.0, 0.0, c * c], [-1.0, 0.0, -1.0]).unwrap();
            let (k1, k2) = (mean + gap, mean - gap);
            assert!(((k1 - k2) - s).abs() <= 0.05 * s, "{s}: split {}", k1 - k2);
            assert!((k2 + 1.0).abs() <= 0.05 * s, "{s}: {k2}");
            assert!((k1 + 1.0 - s).abs() <= 0.05 * s, "{s}: {k1}");
        }
    }
}
