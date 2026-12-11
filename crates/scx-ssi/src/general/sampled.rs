// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the Hermite refit of a loose traced branch (row `BO40`,
//! moved here from the Boolean for `PT16b` so the local replace takes the same test): a
//! branch whose certificate is looser than the caller's bar is re-traced by Hermite cubic
//! spans and judged by the pin's `test_span_accuracy`. A sampled test, not a bound: a
//! caller that takes the result records it Sampled, owing what [`Taken::owed`] names
//! (`Owed::TracedSpan`, or `Owed::TangentContact` where the surfaces touch on the branch,
//! row `PT13f`).

use std::sync::Arc;

use scx_algo::krawczyk::solve4;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;

use crate::analytic::Contact;
use crate::error::SsiError;

/// A loose branch as the pin's intersector would emit it: re-traced by Hermite cubic spans
/// whose ends are points of the intersection (the pin marches Hermite cubics, so its curves
/// have few spans where the certified march's chords, at a sag within half the bar, have
/// thousands). The branch only guides: each span end is its point solved onto both surfaces
/// ([`onto`]), and each span is kept where the pin's span test passes on it, else halved
/// ([`hermite_spans`]); the whole is then judged by [`sampled_deviation`]. `None` where the
/// spans do not pass ([`MAX_HERMITE_SPANS`] reached, a span that cannot be halved or an end
/// that does not solve) or the test fails: the branch is then refused as before. `contact`
/// is the trace's own proof of how the surfaces meet along the branch.
pub fn refit(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], Taken)>, SsiError> {
    // The refit spends at most a share of what the call has left, charged to it after: a
    // branch too costly to refit stays refused, and the call keeps the rest to build with.
    // A refit that runs out records the batch it was charging past its share; the call is
    // charged the share at most.
    let share = budget.remaining() / REFIT_BUDGET_SHARE;
    let mut own = Budget::new(share);
    let out = refit_within(curve, pcurves, contact, surfaces, tol, &mut own, stop);
    budget.charge(own.used().min(share))?;
    out
}

/// [`refit`] within the budget it is given.
fn refit_within(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], Taken)>, SsiError> {
    let [Curve2::Nurbs(na), Curve2::Nurbs(nb)] = pcurves else {
        return Ok(None);
    };
    let uv: [&NurbsCurve<2>; 2] = [na, nb];
    let Some((spans, tangent)) = hermite_spans(curve, uv, contact, surfaces, tol, budget, stop)?
    else {
        return Ok(None);
    };
    let (Some(c3), Some(pa), Some(pb)) = (
        chain(&spans, |s| s.space),
        chain(&spans, |s| s.uv.0),
        chain(&spans, |s| s.uv.1),
    ) else {
        return Ok(None);
    };
    let pcurves = [pa, pb].map(|p| Curve2::Nurbs(Arc::new(p)));
    Ok(sampled_deviation(&c3, &pcurves, surfaces, tol).map(|t| {
        // An end placed where the surfaces touch owes the tangent proof too.
        let taken = if tangent {
            Taken {
                owed: Owed::TangentContact,
                ..t
            }
        } else {
            t
        };
        (c3, pcurves, taken)
    }))
}

/// What the pin's sampled span test took: the branch's sampled deviation, in mm, and the
/// proof its record owes. [`Owed::TracedSpan`] where every sample was solved onto the
/// intersection to first order; [`Owed::TangentContact`] where the surfaces touch on the
/// branch (a tangent node or contact line, row `PT13f`): a sample or a span end whose
/// normals are parallel ([`SAMPLED_PARALLEL`]) is judged by the pin's measure alone (the
/// surface points within `tol` of each other and of the curve, and the span's tangent
/// turn within the pin's [`PIN_SPAN_TURN`]), as the pin's `test_span_accuracy` judges
/// every span, with no normal-angle test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Taken {
    /// The largest deviation of a sample, in mm.
    pub dev: f64,
    /// The proof a record of the branch owes.
    pub owed: Owed,
}

/// The pin's bound on the turn of a traced span's 3D tangent (`test_span_accuracy`'s
/// `this_ang_tol_rad`, 20 degrees by default), in radians: tested on a span judged by the
/// pin's measure where the surfaces touch ([`Taken`]).
const PIN_SPAN_TURN: f64 = 20.0 * (std::f64::consts::PI / 180.0);

/// The share of the call's remaining budget a refit may spend, as its divisor ([`refit`]).
const REFIT_BUDGET_SHARE: u64 = 4;

/// The most Hermite spans a refit makes: [`scx_nurbs::fit::MAX_CONTROL_POINTS`] control
/// points of the chain.
const MAX_HERMITE_SPANS: usize = scx_nurbs::fit::MAX_CONTROL_POINTS / 3;

/// One end of a Hermite span: the point and the first derivative of the curve and of each
/// pcurve at a parameter.
#[derive(Clone, Copy)]
struct Jet<const D: usize> {
    at: [f64; D],
    d1: [f64; D],
}

/// A span's end on the curve and its two pcurves.
#[derive(Clone, Copy)]
struct Ends3 {
    t: f64,
    space: Jet<3>,
    uv: (Jet<2>, Jet<2>),
    /// Placed where the surfaces touch ([`onto`]): the derivative is the branch's own.
    tangent: bool,
    /// Placed where the normals are within [`NEAR_PARALLEL`] of parallel: beside a tangent
    /// node, where the guide's derivative is no guide ([`hermite_spans`]).
    near: bool,
}

/// Normals closer to parallel than this (the squared sine of their angle) are beside a
/// tangent node: an end of the branch there is oriented by its span's chord, not by the
/// guide's derivative, which turns at the node the guide was joined through (row `PT13f`).
const NEAR_PARALLEL: f64 = 1e-8;

/// A Hermite span's Bezier points on the curve and its two pcurves, over `[from, to]`.
#[derive(Clone, Copy)]
struct Span3 {
    from: f64,
    to: f64,
    space: [[f64; 3]; 4],
    uv: ([[f64; 2]; 4], [[f64; 2]; 4]),
}

/// The jet of `c` at `t`, on the side `side` picks.
fn jet<const D: usize>(c: &NurbsCurve<D>, t: f64, side: Approach) -> Option<Jet<D>> {
    let [at, d1] = c.derivs::<2>(t, side).ok()?;
    Some(Jet { at, d1 })
}

/// The ends at `t`, each curve on the side `side` picks.
fn ends_at(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    t: f64,
    side: Approach,
) -> Option<Ends3> {
    let [a, b] = uv;
    Some(Ends3 {
        t,
        space: jet(curve, t, side)?,
        uv: (jet(a, t, side)?, jet(b, t, side)?),
        tangent: false,
        near: false,
    })
}

/// The branch's ends at `t` solved onto the intersection of `surfaces`, as the pin's
/// `SurfaceLocalSurfaceIntersect` solves each traced point: Newton on the four unknowns of
/// both pcurves' points, `S_A(u, v) = S_B(s, t)` and the middle of the two on the plane
/// through the branch's point across its tangent, from the pcurves' points (at most
/// [`ONTO_STEPS`] steps, while each step is at most half the last after the first two). The
/// point is the middle of the two surface points; the curve's derivative is along
/// `n_A x n_B`, on the branch's side and of its speed, and each pcurve's is the uv velocity
/// on its surface that gives it. A side whose guide point is off the branch's point by more
/// than `tol` starts from the foot of that point where its surface has a closed form (a
/// guide beside a sphere's pole, PF2231). `None` where Newton does not settle within a
/// sixteenth of `tol` (beside a NURBS surface's pole, where its chart is singular and the uv
/// steps do not contract): the branch then stays refused. On a branch proved
/// a tangency ([`Contact::Tangent`]) the point is first solved as the surfaces' contact
/// ([`touching`]), marked `tangent`, and as a crossing only where that has no root. Where the
/// surfaces touch at the point (their normals parallel, [`SAMPLED_PARALLEL`]: a tangent
/// node, where two branches cross) `n_A x n_B` has no direction, and beside one it is
/// rounding that turns off the branch by more than the pin's span turn
/// ([`PIN_SPAN_TURN`]): the derivative is then the branch's own, moved into the first
/// surface's tangent plane, and the end is marked `tangent` (row `PT13f`, [`Taken`]).
fn onto(
    e: Ends3,
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    chord: Option<Vec3>,
    side: Approach,
) -> Option<Ends3> {
    let v3 = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let x0 = Point3::new(e.space.at[0], e.space.at[1], e.space.at[2]);
    let n = Vec3::from(v3(e.space.d1).normalized()?);
    let mut uv = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
    // PF2231: a side whose guide point lies off the branch's point by more than `tol` (a
    // pcurve beside a sphere's pole, where the march's chart is singular and its uv runs
    // ahead of the curve) starts from the foot of the branch's point instead, where its
    // surface has a closed-form foot (an analytic kind: no search, no budget). From the
    // guide's uv Newton steps across the chart and does not settle; from the foot it does.
    for (q, s) in uv.iter_mut().zip(surfaces) {
        if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
            && s.point(*q).distance(x0) > tol
            && let Ok(Some(f)) = s.chart_parameters(
                x0,
                Some(*q),
                f64::INFINITY,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        {
            *q = f;
        }
    }
    let partials = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let mut last = f64::INFINITY;
    let mut settled = None;
    // Where the surfaces touch along the branch the crossing is a double root, which Newton
    // nears slowly or not at all; the contact there is a simple one.
    let touch = match contact {
        Contact::Tangent => touching(x0, n, uv, surfaces, tol),
        Contact::Transversal => None,
    };
    if let Some(t) = &touch {
        uv = t.uv;
        settled = Some((t.at, t.d1));
    }
    let steps = if touch.is_some() { 0 } else { ONTO_STEPS };
    for step in 0..steps {
        let (pa, au, av) = partials(surfaces[0], uv[0])?;
        let (pb, bu, bv) = partials(surfaces[1], uv[1])?;
        let d = pa - pb;
        let m = pa + (pb - pa) * 0.5;
        let plane = (m - x0).dot(n);
        if d.length() <= tol / 16.0 && plane.abs() <= tol / 16.0 {
            settled = Some((m, [(au, av), (bu, bv)]));
        }
        let a = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            [
                0.5 * au.dot(n),
                0.5 * av.dot(n),
                0.5 * bu.dot(n),
                0.5 * bv.dot(n),
            ],
        ];
        let Ok([du, dv, ds, dt]) = solve4(&a, &[-d.x, -d.y, -d.z, -plane]) else {
            break;
        };
        let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
        if !size.is_finite() || (step >= 2 && size > 0.5 * last) {
            break;
        }
        let scale = uv[0]
            .x
            .abs()
            .max(uv[0].y.abs())
            .max(uv[1].x.abs())
            .max(uv[1].y.abs())
            + 1.0;
        if size <= 4.0 * f64::EPSILON * scale {
            break;
        }
        last = size;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
        settled = None;
    }
    let (m, [(au, av), (bu, bv)]) = settled?;
    // PF1280: an end on a surface's pole (a sphere's, a NURBS surface's collapsed side)
    // takes that surface's singular parameter, normal and uv velocity in the limit along
    // the branch (the pin's `StepBackFromSingularity` with `pole_singular_parameter`):
    // the partials there are degenerate and give neither.
    let leaving = {
        let d = chord.unwrap_or(n);
        if side == Approach::Below { -d } else { d }
    };
    let [sa, sb] = surfaces;
    let poles = [
        PoleLimit::of(sa, uv[0], leaving),
        PoleLimit::of(sb, uv[1], leaving),
    ];
    for (q, p) in uv.iter_mut().zip(&poles) {
        if let Some(p) = p {
            *q = p.uv;
        }
    }
    let normal = |p: &Option<PoleLimit>, su: Vec3, sv: Vec3| match p {
        Some(p) => Some(p.normal),
        None => su.cross(sv).normalized().map(Vec3::from),
    };
    let (na, nb) = (normal(&poles[0], au, av)?, normal(&poles[1], bu, bv)?);
    let cross = na.cross(nb);
    // The direction the normals' line must keep to: the chord's where one is given.
    let toward = chord.and_then(Vec3::normalized).map_or(n, Vec3::from);
    let near = cross.dot(cross) < NEAR_PARALLEL;
    // The normals' line, where it has a direction and keeps to the branch within the pin's
    // span turn; beside a tangent node it is rounding and turns off the branch.
    let normals = (cross.dot(cross) > SAMPLED_PARALLEL)
        .then(|| au.cross(av).cross(bu.cross(bv)).normalized())
        .flatten()
        .map(Vec3::from)
        .filter(|c| c.dot(toward).abs() >= scx_num::fmath::cos(PIN_SPAN_TURN));
    // A point of the contact solve is no crossing, whatever the normals' angle: its gap is
    // computed, not proved, and it owes the contact's proof.
    let tangent = touch.is_some() || normals.is_none();
    let along = if let Some(c) = normals {
        c
    } else if let Some(c) = touch
        .map(|t| t.along)
        .filter(|c| c.dot(toward).abs() >= scx_num::fmath::cos(PIN_SPAN_TURN))
    {
        c
    } else {
        let d = chord.unwrap_or_else(|| v3(e.space.d1));
        Vec3::from((d - na * d.dot(na)).normalized()?)
    };
    let speed = v3(e.space.d1).length();
    let t = if along.dot(toward) < 0.0 {
        -along
    } else {
        along
    } * speed;
    let velocity = |su: Vec3, sv: Vec3| {
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        let (ru, rv) = (su.dot(t), sv.dot(t));
        (det > 0.0 && det.is_finite()).then(|| [(c * ru - b * rv) / det, (a * rv - b * ru) / det])
    };
    Some(Ends3 {
        t: e.t,
        space: Jet {
            at: [m.x, m.y, m.z],
            d1: [t.x, t.y, t.z],
        },
        uv: (
            Jet {
                at: uv[0].to_array(),
                d1: poles[0]
                    .as_ref()
                    .map_or_else(|| velocity(au, av), |p| p.velocity(t))?,
            },
            Jet {
                at: uv[1].to_array(),
                d1: poles[1]
                    .as_ref()
                    .map_or_else(|| velocity(bu, bv), |p| p.velocity(t))?,
            },
        ),
        tangent,
        near,
    })
}

/// An end on a pole of a surface: the point's parameters there in the limit along the
/// branch, as the pin's `StepBackFromSingularity` takes them (the singular parameter by
/// `pole_singular_parameter`, `FindDegenParamForDirection`), here at the limit itself rather
/// than a step back: the parameter along the collapsed iso line whose crossing iso line
/// leaves the pole along the branch, the surface's limit normal there, and the partial
/// across the pole at that parameter, the one that does not vanish.
pub(super) struct PoleLimit {
    /// The point's parameters, the singular one replaced by the limit's.
    pub(super) uv: Point2,
    /// The limit normal.
    pub(super) normal: Vec3,
    /// Which parameter is singular (runs along the collapsed iso line).
    singular: ParamAxis,
    /// The partial across the pole, along the other parameter.
    pub(super) across: Vec3,
}

impl PoleLimit {
    /// The limit at `uv` of `s` where `uv` lies on one of its poles and a branch leaves it
    /// along `leaving`; `None` off a pole, on a kind of pole not read here (a cone's apex,
    /// a torus's or a procedural surface's), or where the limit cannot be taken.
    pub(super) fn of(s: &Surface, uv: Point2, leaving: Vec3) -> Option<Self> {
        let d = Vec3::from(leaving.normalized()?);
        match s {
            Surface::Sphere(k) => {
                let pole = k.poles().into_iter().find(|p| p.v == uv.y)?;
                let at = |u: f64| Point2::new(u, pole.v);
                let across = |q: Point2| s.jet::<1>(q, [Approach::Above; 2]).get(0, 1);
                // The meridian leaving the pole along `d` is the one through the point the
                // tangent `d` points at: a surface of revolution's nearest point keeps the
                // azimuth. The partial across the pole sets the scale.
                let scale = across(uv)?.length();
                let foot = k.invert(pole.point + d * scale, None);
                let u = foot.foot().at.x;
                // The period's image nearest the point's own parameter (its side of the seam).
                let u = u + (uv.x - u).round();
                let q = at(u);
                Some(Self {
                    uv: q,
                    normal: Vec3::from(k.normal(q)),
                    singular: ParamAxis::U,
                    across: across(q)?,
                })
            }
            Surface::Nurbs(n) => {
                let dom = n.domain();
                let (lo, hi) = (dom.min(), dom.max());
                let side = Boundary::ALL.into_iter().find(|&b| {
                    let on = match b {
                        Boundary::UMin => uv.x == lo.x,
                        Boundary::UMax => uv.x == hi.x,
                        Boundary::VMin => uv.y == lo.y,
                        Boundary::VMax => uv.y == hi.y,
                    };
                    on && n.boundary_collapsed(b, 0.0).unwrap_or(false)
                })?;
                let (singular, near, into) = match side {
                    Boundary::UMin => (ParamAxis::V, uv.y, [1.0, 0.0]),
                    Boundary::UMax => (ParamAxis::V, uv.y, [-1.0, 0.0]),
                    Boundary::VMin => (ParamAxis::U, uv.x, [0.0, 1.0]),
                    Boundary::VMax => (ParamAxis::U, uv.x, [0.0, -1.0]),
                };
                let param = n
                    .pole_param_toward(side, [d.x, d.y, d.z], near, 0.0)
                    .ok()?
                    .param;
                let q = match singular {
                    ParamAxis::U => Point2::new(param, uv.y),
                    ParamAxis::V => Point2::new(uv.x, param),
                };
                let normal = n.pole_normal([q.x, q.y], into, 0.0).ok()?.normal;
                let toward = |x: f64| {
                    if x < 0.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let jet = s.jet::<1>(q, [toward(into[0]), toward(into[1])]);
                let across = match singular {
                    ParamAxis::U => jet.get(0, 1)?,
                    ParamAxis::V => jet.get(1, 0)?,
                };
                Some(Self {
                    uv: q,
                    normal: Vec3::new(normal[0], normal[1], normal[2]),
                    singular,
                    across,
                })
            }
            _ => None,
        }
    }

    /// The uv velocity that gives the 3D velocity `t` at the pole: along the parameter
    /// across it only (the singular one stays at the limit's).
    pub(super) fn velocity(&self, t: Vec3) -> Option<[f64; 2]> {
        let a = self.across.dot(self.across);
        let r = t.dot(self.across) / a;
        (a > 0.0 && r.is_finite()).then_some(match self.singular {
            ParamAxis::U => [0.0, r],
            ParamAxis::V => [r, 0.0],
        })
    }
}

/// A point where two surfaces touch, as [`touching`] places it.
struct Touching {
    /// The middle of the two surface points.
    at: Point3,
    uv: [Point2; 2],
    /// Each surface's first partials there.
    d1: [(Vec3, Vec3); 2],
    /// The unit direction of the line of contact.
    along: Vec3,
}

/// The surfaces' contact on the plane through `x0` across `n`, from `uv`: Newton on
/// `S_A - S_B` along `n` and along `e` (across the branch in the first surface), the middle
/// of the two points on the plane, and the unit normals' parts along `e` equal. On that
/// plane the two sections then have parallel tangents and their points are nearest each
/// other, a simple root wherever their curvatures differ, where the crossing [`onto`] solves
/// is a double one (the surfaces touch along a whole branch, research 88 `PF692`). The line of
/// contact's direction is the root's derivative as the plane moves. `None` where it does not
/// settle in [`ONTO_STEPS`] steps or the two points are farther apart than a sixteenth of `tol`
/// ([`onto`]'s bar): the surfaces then do not touch there.
fn touching(
    x0: Point3,
    n: Vec3,
    mut uv: [Point2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<Touching> {
    let mut frame: Option<(Vec3, f64)> = None;
    let mut within_bar = None;
    for _ in 0..ONTO_STEPS {
        let [a, b] = [turn(surfaces[0], uv[0])?, turn(surfaces[1], uv[1])?];
        let (e, same) = if let Some(f) = frame {
            f
        } else {
            let f = (
                Vec3::from(a.n.cross(n).normalized()?),
                if a.n.dot(b.n) < 0.0 { -1.0 } else { 1.0 },
            );
            *frame.insert(f)
        };
        let (d, m) = (a.p - b.p, a.p + (b.p - a.p) * 0.5);
        let plane = (m - x0).dot(n);
        let j = [
            [a.su.dot(n), a.sv.dot(n), -b.su.dot(n), -b.sv.dot(n)],
            [a.su.dot(e), a.sv.dot(e), -b.su.dot(e), -b.sv.dot(e)],
            [
                0.5 * a.su.dot(n),
                0.5 * a.sv.dot(n),
                0.5 * b.su.dot(n),
                0.5 * b.sv.dot(n),
            ],
            [
                a.nu.dot(e),
                a.nv.dot(e),
                -same * b.nu.dot(e),
                -same * b.nv.dot(e),
            ],
        ];
        let off = (a.n - b.n * same).dot(e);
        let [du, dv, ds, dt] = solve4(&j, &[-d.dot(n), -d.dot(e), -plane, -off]).ok()?;
        // How far the step moves the two surface points.
        let moved = (a.su * du + a.sv * dv)
            .length()
            .max((b.su * ds + b.sv * dt).length());
        let on_bar = d.length() <= tol / 16.0 && plane.abs() <= tol / 16.0;
        let here = |j: &[[f64; 4]; 4]| {
            let [tu, tv, _, _] = solve4(j, &[0.0, 0.0, 1.0, 0.0]).ok()?;
            Some(Touching {
                at: m,
                uv,
                d1: [(a.su, a.sv), (b.su, b.sv)],
                along: Vec3::from((a.su * tu + a.sv * tv).normalized()?),
            })
        };
        if moved <= tol * CONTACT_STEP {
            return if on_bar { here(&j) } else { None };
        }
        // A point on both surfaces and the plane within the bar, as `onto`'s own Newton
        // settles one: where the contact is of a higher order than the solve's (the two
        // sections' curvatures equal there, rig 23057 tilted -1e-10 at the cylinder's rim),
        // the steps along the branch do not shrink, though each lands within the bar.
        if on_bar {
            within_bar = here(&j).or(within_bar);
        }
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
    }
    within_bar
}

/// The share of the tolerance a step of [`touching`] moves its points by when it has settled.
const CONTACT_STEP: f64 = 1e-3;

/// A surface's point, first partials, unit normal and the normal's partials.
pub(super) struct Turn {
    pub(super) p: Point3,
    pub(super) su: Vec3,
    pub(super) sv: Vec3,
    pub(super) n: Vec3,
    pub(super) nu: Vec3,
    pub(super) nv: Vec3,
}

/// `s` at `uv` to second order, or `None` where it has no normal there.
pub(super) fn turn(s: &Surface, uv: Point2) -> Option<Turn> {
    let j = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
    let c = su.cross(sv);
    let n = Vec3::from(c.normalized()?);
    let size = c.length();
    let of = |d: Vec3| (d - n * d.dot(n)) / size;
    Some(Turn {
        p: s.point(uv),
        su,
        sv,
        n,
        nu: of(suu.cross(sv) + su.cross(suv)),
        nv: of(suv.cross(sv) + su.cross(svv)),
    })
}

/// The most Newton steps [`onto`] takes.
const ONTO_STEPS: usize = 16;

/// The cubic Hermite span from `a` to `b` over a parameter step `h`, as Bezier points.
fn hermite<const D: usize>(a: &Jet<D>, b: &Jet<D>, h: f64) -> [[f64; D]; 4] {
    let off = |p: [f64; D], d: [f64; D], k: f64| {
        let mut o = p;
        for (x, v) in o.iter_mut().zip(d) {
            *x += v * k;
        }
        o
    };
    [
        a.at,
        off(a.at, a.d1, h / 3.0),
        off(b.at, b.d1, -h / 3.0),
        b.at,
    ]
}

/// The cubic Bezier `p` at `s` in `[0, 1]`.
fn bezier3<const D: usize>(p: &[[f64; D]; 4], s: f64) -> [f64; D] {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut out = [0.0; D];
    for (q, wi) in p.iter().zip(w) {
        for (o, x) in out.iter_mut().zip(q) {
            *o += wi * x;
        }
    }
    out
}

/// The pin's march of Hermite spans (`sm_TraceCurve` with `TestSpanAccuracy`) over the
/// branch's parameter, with the branch as its predictor: each span a Hermite cubic of the
/// curve and its two pcurves through their ends solved onto the intersection ([`onto`]),
/// tested at [`SPAN_SAMPLES`] points (the pcurves' surface points within `tol` of each
/// other and of the curve's point, the pin's test, and the sample's first-order deviation
/// within `tol`, the test the whole is judged by), and halved at its middle parameter
/// where the test fails. The spans in order, and whether an end or a sample of one was
/// placed where the surfaces touch ([`Taken`]; such a span also keeps the pin's tangent
/// turn, [`PIN_SPAN_TURN`]); `None` where more than [`MAX_HERMITE_SPANS`]
/// are needed, a failing span's middle is not inside it, an end does not solve, or the
/// refit's budget share runs out. The pin passes a span shorter than `1/1500` of the
/// interval untested; here every span is tested, and the span count and budget bound the
/// work instead.
fn hermite_spans(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<Span3>, bool)>, SsiError> {
    let d = curve.domain();
    let (lo, hi) = (d.min(), d.max());
    let solved = |t: f64, side: Approach| {
        ends_at(curve, uv, t, side).and_then(|e| onto(e, contact, surfaces, tol, None, side))
    };
    // An end of the branch at a tangent node (an end placed where the surfaces touch or
    // nearly do, or one whose span is within the tolerance, a piece inside the node's
    // group) takes its
    // direction from the span's chord instead of the guide's: the guide turns at the node
    // it was joined through, the normals' line there is rounding, and the chord tends to
    // the branch's own direction as the span halves. The imprint orders the edges leaving
    // the node by it.
    let at_chord = |e: &Ends3, side: Approach, from: &Ends3, to: &Ends3| {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let c = v(to.space.at) - v(from.space.at);
        ends_at(curve, uv, e.t, side).and_then(|f| onto(f, contact, surfaces, tol, Some(c), side))
    };
    let Some(mut last) = solved(lo, Approach::Above) else {
        return Ok(None);
    };
    let Some(end) = solved(hi, Approach::Below) else {
        return Ok(None);
    };
    // The span ends still ahead, the nearest last (the pin's stack).
    let mut ahead = vec![end];
    let mut out = Vec::new();
    let mut touched = false;
    while let Some(&next) = ahead.last() {
        stop.check().map_err(|_| SsiError::Stopped)?;
        // Out of the refit's share: not refitted (the call keeps the rest).
        if budget.charge(1).is_err() {
            return Ok(None);
        }
        // A span is short where the guide between its ends stays within `tol` of one, not
        // where its ends alone are: a closed branch's two ends are one point, and the chord
        // between them is rounding with no direction, which turned the refit's end
        // derivatives against the branch (PF2717: a needle's wall met by a curved sheet, a
        // loop from its seam node round to it, refitted with a hook at each end).
        let short = |a: &Ends3, b: &Ends3| {
            let v = |x: [f64; 3]| Vec3::new(x[0], x[1], x[2]);
            (v(a.space.at) - v(b.space.at)).length() <= tol
                && guide_within(curve, a.t, b.t, a.space.at, tol)
        };
        // A chord across the surfaces' common normal (a span of a contact line too long
        // for its chord to lie in the tangent plane) gives no direction: the span is halved.
        let mut chordless = false;
        if last.t == lo && (last.near || last.tangent || short(&last, &next)) {
            match at_chord(&last, Approach::Above, &last, &next) {
                Some(e) => last = e,
                None => chordless = true,
            }
        }
        if !chordless && next.t == hi && (next.near || next.tangent || short(&next, &last)) {
            match at_chord(&next, Approach::Below, &last, &next) {
                Some(e) => {
                    if let Some(top) = ahead.last_mut() {
                        *top = e;
                    }
                }
                None => chordless = true,
            }
        }
        let Some(&next) = ahead.last() else { break };
        let h = next.t - last.t;
        let span = Span3 {
            from: last.t,
            to: next.t,
            space: hermite(&last.space, &next.space, h),
            uv: (
                hermite(&last.uv.0, &next.uv.0, h),
                hermite(&last.uv.1, &next.uv.1, h),
            ),
        };
        // The pin's test (the surface points within `tol` of each other and of the curve's
        // point) and the first-order solve [`sampled_deviation`] judges the whole by: a span
        // the pin's test alone passes could fail the whole (row `PT16b`), so it is halved, as
        // is one with a sample the solve cannot place.
        let mut tangent = last.tangent || next.tangent;
        let within = (1..=SPAN_SAMPLES).all(|i| {
            let s = f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = bezier3(&span.space, s);
            let [ua, va] = bezier3(&span.uv.0, s);
            let [ub, vb] = bezier3(&span.uv.1, s);
            let uv = [Point2::new(ua, va), Point2::new(ub, vb)];
            let apart = surfaces[0].point(uv[0]).distance(surfaces[1].point(uv[1]));
            apart <= tol
                && sample_deviation(Point3::new(x, y, z), uv, surfaces).is_some_and(|d| {
                    tangent |= d.tangent;
                    d.dev <= tol
                })
        });
        // Where the surfaces touch, the pin's tangent turn too (its first test of a span),
        // on a span longer than the tolerance: the branch's own derivative at a tangent end
        // turns at the node it was joined through, and a shorter span within the measure
        // is within the tolerance whatever its ends' turn.
        let turned = || {
            let [a, b] = [last.space.d1, next.space.d1].map(|d| Vec3::new(d[0], d[1], d[2]));
            let [p, q] = [last.space.at, next.space.at].map(|d| Vec3::new(d[0], d[1], d[2]));
            (q - p).length() > tol
                && a.normalized().zip(b.normalized()).is_none_or(|(a, b)| {
                    Vec3::from(a).dot(Vec3::from(b)) < scx_num::fmath::cos(PIN_SPAN_TURN)
                })
        };
        if !chordless && within && !(tangent && turned()) {
            touched |= tangent;
            out.push(span);
            last = next;
            ahead.pop();
            continue;
        }
        let mid = last.t + h / 2.0;
        if out.len() + ahead.len() >= MAX_HERMITE_SPANS || mid <= last.t || mid >= next.t {
            return Ok(None);
        }
        let Some(m) = solved(mid, Approach::Above) else {
            return Ok(None);
        };
        ahead.push(m);
    }
    Ok(Some((out, touched)))
}

/// Whether `curve` between the parameters `a` and `b` stays within `tol` of `p`: every
/// control point of the knot spans covering them does, and the curve there lies in their
/// hull (its weights positive). One pass over those points; `false` where a parameter is
/// not finite.
fn guide_within(curve: &NurbsCurve<3>, a: f64, b: f64, p: [f64; 3], tol: f64) -> bool {
    let kv = curve.knot_vector();
    let (lo, hi) = (a.min(b), a.max(b));
    let (Ok(first), Ok(last)) = (kv.span(lo, Approach::Above), kv.span(hi, Approach::Below)) else {
        return false;
    };
    let q = Point3::new(p[0], p[1], p[2]);
    curve
        .points()
        .get(first.saturating_sub(curve.degree())..=last)
        .is_some_and(|pts| {
            pts.iter()
                .all(|c| Point3::new(c[0], c[1], c[2]).distance(q) <= tol)
        })
}

/// The C1 cubic through the spans' Bezier points that `pick` takes, each span between its
/// own two knots (each inner break a triple knot), on the branch's parameter.
fn chain<const D: usize>(
    spans: &[Span3],
    pick: impl Fn(&Span3) -> [[f64; D]; 4],
) -> Option<NurbsCurve<D>> {
    let (first, rest) = spans.split_first()?;
    let mut knots = vec![first.from; 4];
    let mut points = pick(first).to_vec();
    for s in rest {
        knots.extend([s.from; 3]);
        points.extend(pick(s).into_iter().skip(1));
    }
    let last = rest.last().unwrap_or(first);
    knots.extend([last.to; 4]);
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// How many points of each span the sampled span test checks: the pin's `NUM_TEST_POINTS`.
pub const SPAN_SAMPLES: u32 = 5;

/// Normals closer to parallel than this (the squared sine of their angle) leave the
/// sampled span test no plane pair to solve: the surfaces touch there, and the sample is
/// judged by the pin's measure alone ([`Taken`], `Owed::TangentContact`).
const SAMPLED_PARALLEL: f64 = 1e-12;

/// The pin's sampled span test (`intersect::surface_intersector::test_span_accuracy`,
/// ported for BO40): on each knot span of `curve`, [`SPAN_SAMPLES`] interior points, each
/// the curve's point `p` and each pcurve's point `S_i(uv_i(t))` on its surface. The
/// intersection near `p` is solved to first order on the plane across the curve (the two
/// tangent planes at the surface points and the plane through `p` across `n_a x n_b`, as
/// the pin's local point solve does by Newton); the deviation at the sample is the largest
/// of `p`'s distance from that point and from both surface points. The branch's deviation,
/// where every sample is within `tol`; `None` where one is not, where a pcurve is not on
/// the curve's parameter. Where the normals are parallel (a tangent contact the solve
/// cannot place) the sample is the pin's measure alone, and the result owes
/// `Owed::TangentContact` ([`Taken`]). A sampled test, not a bound: the result is Sampled.
pub fn sampled_deviation(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<Taken> {
    let d = curve.domain();
    if pcurves
        .iter()
        .any(|p| !matches!(p.domain(), ParamDomain::Bounded(pd) if pd == d))
    {
        return None;
    }
    let mut breaks: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| k >= d.min() && k <= d.max())
        .collect();
    breaks.dedup();
    let mut worst = 0.0_f64;
    let mut tangent = false;
    for w in breaks.windows(2) {
        let &[k0, k1] = w else { continue };
        for i in 1..=SPAN_SAMPLES {
            let t = k0 + (k1 - k0) * f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = curve.point(t, Approach::Above).ok()?;
            let dev = sample_deviation(
                Point3::new(x, y, z),
                [pcurves[0].point(t), pcurves[1].point(t)],
                surfaces,
            )?;
            if dev.dev > tol {
                return None;
            }
            worst = worst.max(dev.dev);
            tangent |= dev.tangent;
        }
    }
    Some(if tangent {
        Taken {
            dev: worst,
            owed: Owed::TangentContact,
        }
    } else {
        Taken {
            dev: worst,
            owed: Owed::TracedSpan,
        }
    })
}

/// One sample's deviation, and whether the surfaces touch there (the pin's measure alone).
#[derive(Clone, Copy)]
struct Sample {
    dev: f64,
    tangent: bool,
}

/// One sample of [`sampled_deviation`]: the curve's point `p` and each pcurve's point `uv`
/// on its surface. The intersection near `p` solved to first order (the two tangent planes
/// and the plane through `p` across `n_a x n_b`); the largest of `p`'s distance from that
/// point and from both surface points. Where the normals are parallel ([`SAMPLED_PARALLEL`])
/// the surfaces touch and there is no plane pair to solve: the pin's measure alone (the
/// largest of the surface points' distances from each other and from `p`), marked
/// `tangent`. `None` where a normal is undefined or the deviation is not a number.
fn sample_deviation(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> Option<Sample> {
    let mut on = [(Point3::ORIGIN, Vec3::ZERO); 2];
    for (o, (uv, s)) in on.iter_mut().zip(uv.into_iter().zip(surfaces)) {
        let n = s.normal(uv, [Approach::Above; 2])?;
        *o = (s.point(uv), Vec3::from(n));
    }
    let [(sa, na), (sb, nb)] = on;
    let along = na.cross(nb);
    let den = along.dot(along);
    let on = sa.distance(p).max(sb.distance(p));
    if den <= SAMPLED_PARALLEL {
        let dev = on.max(sa.distance(sb));
        return (!dev.is_nan()).then_some(Sample { dev, tangent: true });
    }
    let delta = (nb.cross(along) * na.dot(sa - p) + along.cross(na) * nb.dot(sb - p)) / den;
    let dev = delta.length().max(on);
    (!dev.is_nan()).then_some(Sample {
        dev,
        tangent: false,
    })
}
