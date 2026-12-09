// Written for solidcorex. Apache-2.0.

//! A NURBS face as wide as the ball along the edge, read by its curvature (pin #2652).
//!
//! A NURBS face that is not proved a cylinder or torus over its whole box
//! ([`super::recognised`]) may still be as wide as the ball where the ball rolls: along the
//! edge, its larger radius of curvature toward the ball is the ball's. The pin reads that at
//! 17 stations along the edge (`fillet_exact.rs` `edge_match`, from `bending_toward_ball`):
//! - at every station, the face's offset by the ball collapses onto its focal curve, whose
//!   tangent line through the ball's centre at the edge's middle stands in for a cylinder's
//!   axis (`focal_offset`). Here the face is read as the cylinder of the ball's radius about
//!   that line, and the still ball is found on it as on any cylinder; the ball's great circle
//!   between the edge's ends must then lie on the face, touching it, at 16 steps
//!   (`ball_on_face_along_arc`), and the largest distance found counts in the run's bound;
//! - at some stations only, or with the radius crossing the ball's between two, the face is
//!   as wide as the ball along part of the edge only, and the round is refused naming the
//!   face's least radius there ([`Match::Partial`]);
//! - at none, the face is not read here.
//!
//! Both readings are sampled, as the pin's are: the stations and steps are the pin's, and
//! the proof is owed under [`Owed::FocalSampled`].

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Still, Support};
use scx_surface::{Cylinder, Surface};

use super::{Ask, EFF_ZERO_SQRT, SHARE, constant2, foot_on};
use crate::TraceError;
use crate::chain::curve_of;

/// The pin's stations along the edge (`edge_match`'s `STATIONS`, 16 spans).
const STATIONS: u32 = 16;

/// The pin's steps along the ball's contact arc (`ball_on_face_along_arc`'s `STEPS`).
const STEPS: u32 = 16;

/// The most steps along the focal curve to the still ball's centre (row `PF2398`, [`still`]).
const FOCAL_STEPS: u32 = 16;

/// A face's bending toward the ball at a point (the pin's `Bending`).
#[derive(Debug, Clone, Copy)]
struct Bending {
    point: Point3,
    /// The unit normal toward the ball.
    normal: Vec3,
    /// The larger principal curvature toward the ball.
    k_max: f64,
    /// The smaller.
    k_min: f64,
    /// The unit principal direction of `k_max`.
    direction: Vec3,
}

/// The face's bending toward the ball at `uv` (`toward`: the sign of the ball's side of
/// `S_u x S_v`), from its second fundamental form: the roots of
/// `(L - kE)(N - kG) - (M - kF)^2`, the larger first, and its principal direction from the
/// larger row of `II - k I` (the pin's `bending_toward_ball`). `None` at a pole or where the
/// direction is not defined (an umbilic).
fn bending(s: &Surface, uv: Point2, toward: f64) -> Option<Bending> {
    let jet = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    let m = su.cross(sv);
    let dl = m.length();
    if !(dl > f64::EPSILON * su.length() * sv.length()) {
        return None;
    }
    let n = m * (toward / dl);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (l, mm, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
    let a = l * nn - mm * mm;
    let b = e * nn + g * l - 2.0 * f * mm;
    let c = e * g - f * f;
    let disc = b * b - 4.0 * a * c;
    let root = disc.max(0.0).sqrt();
    let (k_max, k_min) = ((b + root) / (2.0 * c), (b - root) / (2.0 * c));
    let r0 = (l - k_max * e, mm - k_max * f);
    let r1 = (mm - k_max * f, nn - k_max * g);
    let (p, q) = if r0.0.abs() + r0.1.abs() >= r1.0.abs() + r1.1.abs() {
        r0
    } else {
        r1
    };
    let direction = *(su * (-q) + sv * p).normalized()?;
    Some(Bending {
        point: s.point(uv),
        normal: n,
        k_max,
        k_min,
        direction,
    })
}

/// The face's offset by the ball (radius `r`) at `uv` where its larger radius of curvature
/// toward the ball is `r` within `tol` (the pin's `focal_offset`): the ball's centre there
/// and the focal curve's unit tangent, or no tangent where both radii are `r` (the offset
/// collapses to a point). `None` where it does not collapse there.
fn focal_at(
    s: &Surface,
    uv: Point2,
    toward: f64,
    r: f64,
    tol: f64,
) -> Option<(Point3, Option<Vec3>)> {
    let b = bending(s, uv, toward)?;
    if !(b.k_max > 0.0 && (1.0 / b.k_max - r).abs() <= tol) {
        return None;
    }
    let centre = b.point + b.normal * r;
    if b.k_min > 0.0 && (1.0 / b.k_min - r).abs() <= tol {
        return Some((centre, None));
    }
    Some((centre, Some(*b.normal.cross(b.direction).normalized()?)))
}

/// How a face matches the ball along the edge (the pin's `EdgeMatch`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Match {
    /// As wide as the ball along the whole edge: the ball's centre at the edge's middle and
    /// the focal curve's unit tangent there (none where the offset collapses to a point),
    /// and the face's radius there.
    Full {
        centre: Point3,
        along: Option<Vec3>,
        radius: f64,
    },
    /// Along part of it: the face's least radius of curvature toward the ball there.
    Partial(f64),
    /// Nowhere.
    None,
}

/// How support `k`'s face matches a ball of radius `r` along the asked edge, read at the
/// pin's 17 stations (`edge_match`; [`Owed::FocalSampled`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn along(
    ask: &Ask<'_, '_>,
    k: usize,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Match, TraceError> {
    let Some(support) = ask.blend.supports().get(k) else {
        return Ok(Match::None);
    };
    let (s, toward) = (support.surface(), support.side().sign());
    let (curve, [a, b]) = curve_of(ask.body, ask.edge)?;
    let (mut all, mut some, mut crosses) = (true, false, false);
    let mut side = 0.0_f64;
    let mut least = f64::INFINITY;
    let mut near = ask.seeds.get(k).copied();
    let mut middle = None;
    for i in 0..=STATIONS {
        let t = a + (b - a) * f64::from(i) / f64::from(STATIONS);
        let Some((uv, _)) = foot_on(s, curve.point(t), near, budget, stop)? else {
            return Ok(Match::None);
        };
        near = Some(uv);
        let rho = match bending(s, uv, toward) {
            Some(b) if b.k_max > 0.0 => 1.0 / b.k_max,
            _ => f64::INFINITY,
        };
        if i == STATIONS / 2 {
            middle = Some((uv, rho));
        }
        least = least.min(rho);
        if (rho - r).abs() <= ask.tol {
            some = true;
            continue;
        }
        all = false;
        let here = if rho < r { -1.0 } else { 1.0 };
        if side != 0.0 && here != side {
            crosses = true;
        }
        side = here;
    }
    Ok(if all {
        let Some((uv, radius)) = middle else {
            return Ok(Match::None);
        };
        match focal_at(s, uv, toward, r, ask.tol) {
            Some((centre, along)) => Match::Full {
                centre,
                along,
                radius,
            },
            None => Match::None,
        }
    } else if some || crosses {
        Match::Partial(least)
    } else {
        Match::None
    })
}

/// One step of [`still`]'s walk along the focal curve: the line the face was read about (a
/// point of it and its unit tangent) and the still ball's centre found on it, where the line
/// crosses the other face's offset. The crossing is the one Newton's walk from the asking
/// station's rails reaches ([`Blend::still`]); every other read of the walk is a global foot
/// ([`Surface::invert`](scx_surface::Surface::invert): the nearest point over the whole
/// face, whatever the warm start), so the crossings are all a station adds (row `PF2412`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Step {
    at: Point3,
    along: Vec3,
    centre: Point3,
}

/// What [`still`] reads: the still ball, the largest distance of its great circle from the
/// face between the edge's ends and the face's radius's gap from the ball's, summed, and the
/// walk that found it, step by step ([`Step`]).
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Read {
    pub(super) still: Still,
    pub(super) off: f64,
    pub(super) walk: Vec<Step>,
}

/// The still ball on the cylinder of the ball's radius `r` about the line through `centre`
/// along `along`, read as support `k`'s face: the ball touching the other face whose centre
/// is on that line, reached from `ask`'s rails ([`Blend::still`]). `None` where the line
/// gives no cylinder or no such ball.
///
/// # Errors
///
/// The budget's and the stop's.
fn on_line(
    ask: &Ask<'_, '_>,
    k: usize,
    (centre, along): (Point3, Vec3),
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Still>, TraceError> {
    let [s0, s1] = ask.blend.supports();
    let own = if k == 0 { s0 } else { s1 };
    // the cylinder's normal at the face's point is the face's `S_u x S_v`: outward from the
    // axis there is away from the ball
    let sense = if own.side().sign() < 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let Some(&seed) = ask.seeds.get(k) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(centre, along, any_square(along)) else {
        return Ok(None);
    };
    let Ok(cylinder) = Cylinder::new(frame, Length::from_mm(r), sense) else {
        return Ok(None);
    };
    let cylinder = Surface::Cylinder(cylinder);
    let Some((uv, _)) = foot_on(&cylinder, own.surface().point(seed), None, budget, stop)? else {
        return Ok(None);
    };
    let Some(rail) = constant2(uv) else {
        return Ok(None);
    };
    let as_read = Support::new(Arc::new(cylinder), own.side(), rail);
    let pair = if k == 0 {
        [as_read, s1.clone()]
    } else {
        [s0.clone(), as_read]
    };
    let Ok(blend) = Blend::new(
        pair,
        ask.blend.spine().clone(),
        ask.blend.size(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    Ok(blend
        .still(Length::from_mm(SHARE * ask.tol))
        .filter(|s| s.collapsed() == k))
}

/// Whether `ask`'s rails reach, on every line of `walk` (made from another station's), the
/// same crossing that station did, to the share of the tolerance: then `ask`'s own read of
/// support `k`'s face walks the same lines to the same still ball, as every other read of
/// the walk is a global foot ([`Step`]; row `PF2412`).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn walks_alike(
    ask: &Ask<'_, '_>,
    k: usize,
    walk: &[Step],
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    for step in walk {
        let Some(still) = on_line(ask, k, (step.at, step.along), r, budget, stop)? else {
            return Ok(false);
        };
        if !((still.centre() - step.centre).length() <= SHARE * ask.tol) {
            return Ok(false);
        }
    }
    Ok(!walk.is_empty())
}

/// The still ball on support `k`'s face read as the cylinder of the ball's radius `r` about
/// its focal curve's tangent line through `centre` along `along` (module docs), with the
/// largest distance of the ball's great circle from the face between the edge's ends and
/// the face's radius's gap from the ball's, summed, and the walk that found it. `None` where
/// no still ball is found or the circle does not lie on the face, touching it, at every step
/// (the pin's `ball_on_face_along_arc`; [`Owed::FocalSampled`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn still(
    ask: &Ask<'_, '_>,
    k: usize,
    (centre, along, radius): (Point3, Vec3, f64),
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, TraceError> {
    let [s0, s1] = ask.blend.supports();
    let own = if k == 0 { s0 } else { s1 };
    let toward = own.side().sign();
    let Some(&seed) = ask.seeds.get(k) else {
        return Ok(None);
    };
    // the still ball on the cylinder of radius `r` about the line through `centre` along
    // `along`: the ball touching the other face whose centre is on that line
    let Some(mut still) = on_line(ask, k, (centre, along), r, budget, stop)? else {
        return Ok(None);
    };
    let mut walk = vec![Step {
        at: centre,
        along,
        centre: still.centre(),
    }];
    // row PF2398: the focal curve need not be a line (an earlier round along a curved edge,
    // as the first R2 round on 3374's bore-bore curve: its core is that edge's centre curve).
    // The ball on the line through the edge's middle centre is then off the face; the still
    // ball is where the focal curve itself meets the other face's offset. Each step reads the
    // focal curve again at the foot of the last ball's centre (any foot: the whole circle of
    // contact drops onto the one focal point) and takes the ball on its tangent line there,
    // Newton's step along the curve, until the centre moves less than the share of the
    // tolerance, or stops shrinking within the tolerance: a NURBS face read by its curvature
    // holds its focal curve only to its own fit (3374's first round: 2.2e-8 at the third
    // step and no closer). What the run's bound counts is the ball's great circle's distance
    // from the face, measured below at the pin's steps, not this. A straight focal curve (a
    // cylinder read by its curvature) stops at once.
    let mut near = Some(seed);
    let mut settled = false;
    let mut last = f64::INFINITY;
    for _ in 0..FOCAL_STEPS {
        let c = still.centre();
        let Some((uv, _)) = foot_on(own.surface(), c, near, budget, stop)? else {
            return Ok(None);
        };
        near = Some(uv);
        let Some((at, Some(dir))) = focal_at(own.surface(), uv, toward, r, ask.tol) else {
            return Ok(None);
        };
        let moved = (at - c).length();
        if moved <= SHARE * ask.tol || (moved <= ask.tol && moved > 0.5 * last) {
            settled = true;
            break;
        }
        last = moved;
        let Some(next) = on_line(ask, k, (at, dir), r, budget, stop)? else {
            return Ok(None);
        };
        walk.push(Step {
            at,
            along: dir,
            centre: next.centre(),
        });
        still = next;
    }
    if !settled {
        return Ok(None);
    }
    // the great circle between the edge's ends, on the face at every step
    let Some(edge) = ask.body.edge(ask.edge) else {
        return Ok(None);
    };
    let (Some(e0), Some(e1)) = (
        still.towards(edge.start().point()),
        still.towards(edge.end().point()),
    ) else {
        return Ok(None);
    };
    let c = still.centre();
    let normal = e0.cross(e1);
    if !(normal.length() > ask.tol / r) {
        return Ok(None);
    }
    let (Some(axis), x) = (normal.normalized(), e0) else {
        return Ok(None);
    };
    let y = axis.cross(x);
    let turn = fmath::atan2(e1.dot(y), e1.dot(x));
    let mut gap: f64 = 0.0;
    let mut near = Some(seed);
    for i in 1..STEPS {
        let a = turn * f64::from(i) / f64::from(STEPS);
        let p = c + (x * fmath::cos(a) + y * fmath::sin(a)) * r;
        let Some((uv, q)) = foot_on(own.surface(), p, near, budget, stop)? else {
            return Ok(None);
        };
        near = Some(uv);
        let Some(n) = own.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let d = (q - p).length();
        if !(d <= ask.tol) || n.dot(p - c).abs() < r * (1.0 - EFF_ZERO_SQRT) {
            return Ok(None);
        }
        gap = gap.max(d);
    }
    Ok(Some(Read {
        still,
        off: gap + (radius - r).abs() + still.gap(),
        walk,
    }))
}

/// The ball's centre and the focal curve's unit tangent where the edge's end `v` drops onto
/// support `k`'s face (the pin re-reads `focal_offset` at each end's own foot), `None` where
/// the offset does not collapse there; the tangent is `None` where it collapses to a point.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn at_end(
    ask: &Ask<'_, '_>,
    k: usize,
    v: Point3,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Option<Vec3>)>, TraceError> {
    let Some(support) = ask.blend.supports().get(k) else {
        return Ok(None);
    };
    let s = support.surface();
    let Some((uv, _)) = foot_on(s, v, ask.seeds.get(k).copied(), budget, stop)? else {
        return Ok(None);
    };
    Ok(focal_at(s, uv, support.side().sign(), r, ask.tol))
}

/// A unit vector square to the unit `z`: the world axis least along it, made square.
fn any_square(z: Vec3) -> Vec3 {
    let (x, y, w) = (z.x.abs(), z.y.abs(), z.z.abs());
    let hint = if x <= y && x <= w {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= w {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    hint - z * hint.dot(z)
}

/// The tag a still ball read by its curvature carries.
pub(super) const OWED: Owed = Owed::FocalSampled;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::extent2d::Extent2d;
    use scx_surface::Torus;

    /// Row PF2398: a canal surface about a curved core, the torus of tube radius 2 about the
    /// circle of radius 10 in `z = 0` (the core), stored as its NURBS image so it is read by
    /// its curvature: at every point the ball of radius 2 on the tube's inner side has its
    /// centre on the core, the point of the core at the point's own angle, and the focal
    /// curve's tangent there is the core's, square to the radius in `z = 0`. A ball of another
    /// radius gets no focal reading, and on the side away from the core the face bends away.
    #[test]
    fn a_canal_surface_about_a_curved_core_collapses_onto_its_core() {
        let (major, minor) = (10.0, 2.0);
        let torus = Torus::new(
            Frame::WORLD,
            Length::from_mm(major),
            Length::from_mm(minor),
            Sense::Forward,
        )
        .unwrap();
        let over = Extent2d::from_bounds(0.05, 0.1, 0.3, 0.45).unwrap();
        let s = Surface::Nurbs(Arc::new(torus.to_nurbs(&over).unwrap()));
        let tol = 1e-5;
        for i in 0..=4 {
            for j in 0..=4 {
                let uv = Point2::new(
                    0.05 + 0.25 * f64::from(i) / 4.0,
                    0.1 + 0.35 * f64::from(j) / 4.0,
                );
                let p = s.point(uv);
                let a = fmath::atan2(p.y, p.x);
                let core = Point3::new(major * fmath::cos(a), major * fmath::sin(a), 0.0);
                let along = Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
                // the side of `S_u x S_v` the core is on
                let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let toward = if n.dot(core - p) > 0.0 { 1.0 } else { -1.0 };
                let (centre, dir) = focal_at(&s, uv, toward, minor, tol).unwrap();
                assert!(
                    (centre - core).length() <= 1e-9,
                    "{uv:?}: {centre:?} {core:?}"
                );
                let dir = dir.unwrap();
                assert!(
                    (dir.dot(along).abs() - 1.0).abs() <= 1e-9,
                    "{uv:?}: {dir:?}"
                );
                // the ball's radius is the tube's: another radius past the tolerance has none
                assert_eq!(focal_at(&s, uv, toward, minor + 10.0 * tol, tol), None);
                // the other side bends away from a ball there
                assert_eq!(focal_at(&s, uv, -toward, minor, tol), None);
            }
        }
    }
}
