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
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{Blend, Size, Still, Support};
use scx_surface::{Cylinder, Plane, Surface};

use super::{Ask, EFF_ZERO_SQRT, SHARE, constant2, foot_on};
use crate::TraceError;

/// Rule out a focal radius anywhere in the natural domain before
/// projecting the edge onto a spline. If the first fundamental form
/// minus (r + tol) times the oriented second form is positive definite,
/// every normal curvature toward the ball is strictly below 1/(r+tol).
/// Both sides of every interior knot are enclosed separately. This
/// test is only for edge projections: extrapolated contacts need not
/// belong to that domain.
fn wider_everywhere(
    s: &Surface,
    toward: f64,
    r: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    // Bound the optional work on large or nearly singular nets. An
    // inconclusive box always leaves the station search in charge.
    const MAX_BOXES: u64 = 2048;
    let Surface::Nurbs(n) = s else {
        return Ok(false);
    };
    let [u, v] = [ParamAxis::U, ParamAxis::V];
    if n.period(u).is_some() || n.period(v).is_some() || budget.remaining() < 2 * MAX_BOXES {
        return Ok(false);
    }
    let spans = |axis| {
        let p = n.degree(axis);
        let knots = n.knots(axis);
        knots
            .get(p..knots.len().saturating_sub(p))
            .unwrap_or_default()
            .windows(2)
            .filter_map(|pair| match *pair {
                [a, b] if a < b => Some(Ivl::new(a, b)),
                _ => None,
            })
    };
    let reach = (Ivl::from(r) + Ivl::from(tol)) * Ivl::from(toward);
    let mut left = MAX_BOXES;
    let mut todo = Vec::new();
    for x in spans(u) {
        for y in spans(v) {
            todo.push(([x, y], 0));
            while let Some(([x, y], depth)) = todo.pop() {
                if left == 0 {
                    return Ok(false);
                }
                left -= 1;
                stop.check()?;
                budget.charge(1)?;
                let at = Point2::new(x.mid(), y.mid());
                if !(at.x < x.hi && at.y < y.hi) {
                    return Ok(false);
                }
                let Some(j) = scx_surface::patch::Patch::at(s, at).and_then(|p| p.jet(x, y)) else {
                    return Ok(false);
                };
                let normal = j.su.cross(j.sv);
                let length = normal.norm();
                if length.lo > 0. {
                    let scaled = normal * (reach / length);
                    let a = j.su.dot(j.su) - j.suu.dot(scaled);
                    let b = j.su.dot(j.sv) - j.suv.dot(scaled);
                    let c = j.sv.dot(j.sv) - j.svv.dot(scaled);
                    let det = a * c - b * b;
                    if a.is_finite() && det.is_finite() && a.lo > 0. && det.lo > 0. {
                        continue;
                    }
                    if a.hi <= 0. || c.hi <= 0. || det.hi <= 0. {
                        return Ok(false);
                    }
                }
                if depth >= 20 {
                    return Ok(false);
                }
                // Split where the two tangents vary most relative to
                // their lengths. This only orders the next two proofs.
                let (du, dv) = (j.su.norm().hi, j.sv.norm().hi);
                let uv = j.suv.norm().hi;
                let horizontal = (x.hi - x.lo) * (j.suu.norm().hi * dv + uv * du);
                let vertical = (y.hi - y.lo) * (j.svv.norm().hi * du + uv * dv);
                let across = horizontal > vertical;
                let side = if across { x } else { y };
                let m = side.mid();
                if !(side.lo < m && m < side.hi) {
                    return Ok(false);
                }
                for part in [Ivl::new(side.lo, m), Ivl::new(m, side.hi)] {
                    todo.push((if across { [part, y] } else { [x, part] }, depth + 1));
                }
            }
        }
    }
    Ok(left < MAX_BOXES)
}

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
/// direction is not defined (an umbilic). A point of a net is a pole where the whole
/// line of the net through it is proved within `tol` of one point
/// ([`scx_nurbs_surface::NurbsSurface::collapsed`]): a rounded pole is a row of points a rounding
/// apart, and the tangent along it is that rounding, any way it points (row PF8857: read as a
/// tangent, a ball's net bent there by a radius of nothing). A row that is only slow at `uv` is no
/// pole, and bends as it does.
fn bending(s: &Surface, uv: Point2, toward: f64, tol: f64) -> Option<Bending> {
    let jet = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    if let Surface::Nurbs(net) = s {
        let d = net.domain();
        let (u, v) = (d.x_interval().length(), d.y_interval().length());
        // a line within `tol` of a point is slow all along it, but for how its speed varies: the
        // speed here says which may be one, and the net's points say which is
        let lines = [
            (su.length() * u, ParamAxis::U),
            (sv.length() * v, ParamAxis::V),
        ];
        let pole = |&(long, axis): &(f64, ParamAxis)| {
            long <= tol
                && net
                    .collapsed(axis, [uv.x, uv.y], tol, None)
                    .is_ok_and(|x| x)
        };
        if lines.iter().any(pole) {
            return None;
        }
    }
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
    let b = bending(s, uv, toward, tol)?;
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
/// Given `contacts` (the ball's section's feet on the two supports at each station,
/// [`contacts`]), a station is read where the ball touches the face, not at the edge's point
/// (the pin's `contact_uv`, solidcraft #23594): a face that bends tighter than the ball only on
/// the strip beside the edge, which the round takes away (a wave's crest), has no offset
/// collapsing where the ball rolls. A station with no contact, or whose bending reads nothing
/// there, is read at the edge's point, as without them; the edge's point must still drop onto
/// the face. The middle's focal reading is taken at its contact the same way.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn along(
    ask: &Ask<'_, '_>,
    k: usize,
    r: f64,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Match, TraceError> {
    let Some(support) = ask.blend.supports().get(k) else {
        return Ok(Match::None);
    };
    let (s, toward) = (support.surface(), support.side().sign());
    let (curve, [a, b]) = ask.edge.curve(ask.body)?;
    if contacts.is_empty() && wider_everywhere(s, toward, r, ask.tol, budget, stop)? {
        return Ok(Match::None);
    }
    let (mut all, mut some, mut crosses) = (true, false, false);
    let mut side = 0.0_f64;
    let mut least = f64::INFINITY;
    let mut near = ask.seeds.get(k).copied();
    let mut middle = None;
    let mut read = Vec::new();
    for i in 0..=STATIONS {
        let t = a + (b - a) * f64::from(i) / f64::from(STATIONS);
        let Some((uv, _)) = foot_on(s, curve.point(t), near, budget, stop)? else {
            return Ok(Match::None);
        };
        near = Some(uv);
        // (solidcraft #23594) where the ball touches the face, else the edge's point
        let contact = contact_uv(contacts, i, k);
        let rho = radius_at(s, contact, uv, toward, ask.tol);
        read.push(Station {
            t,
            uv,
            contact,
            rho,
        });
        if i == STATIONS / 2 {
            middle = Some((contact, uv));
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
    // (row `PF5199`) every station reads the face wider than the ball, but its least radius
    // may lie between two, as an ellipse wall's tip does: read at its least about the least
    // station, a face as wide as the ball there is as wide along part of the edge
    if !all && !some && !crosses && side > 0.0 {
        let dip = least_between(s, curve, &read, toward, ask.tol, budget, stop)?;
        if dip <= r + ask.tol {
            least = least.min(dip);
            some = true;
        }
    }
    Ok(if all {
        let Some((contact, uv)) = middle else {
            return Ok(Match::None);
        };
        // (solidcraft #23594) the middle read where the ball touches the face; a contact that
        // reads no collapse is read at the edge's point, as the pin's `ball_zone_state` reads
        // it. The radius named is the face's where it was read.
        let read = |at: Point2| {
            let (centre, along) = focal_at(s, at, toward, r, ask.tol)?;
            Some((centre, along, 1.0 / bending(s, at, toward, ask.tol)?.k_max))
        };
        match contact.and_then(read).or_else(|| read(uv)) {
            Some((centre, along, radius)) => Match::Full {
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

/// Whether support `k`'s face is as wide as the asked ball at the edge's middle: where it is not,
/// [`along`] reads no [`Match::Full`].
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn wide_at_middle(
    ask: &Ask<'_, '_>,
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (Some(s), Size::Constant(r)) = (ask.blend.supports().get(k), ask.blend.size()) else {
        return Ok(false);
    };
    let (curve, [a, b]) = ask.edge.curve(ask.body)?;
    let p = curve.point(0.5 * (a + b));
    let seed = ask.seeds.get(k).copied();
    let Some((uv, _)) = foot_on(s.surface(), p, seed, budget, stop)? else {
        return Ok(false);
    };
    let rho = radius_at(s.surface(), None, uv, s.side().sign(), ask.tol);
    Ok((rho - r.mm()).abs() <= ask.tol)
}

/// The face's larger radius of curvature toward the ball (infinite where it bends away or
/// is not read), read where the ball touches the face, else at the edge's point `uv` (the
/// pin's `contact_uv`, solidcraft #23594).
fn radius_at(s: &Surface, contact: Option<Point2>, uv: Point2, toward: f64, tol: f64) -> f64 {
    match contact
        .and_then(|at| bending(s, at, toward, tol))
        .or_else(|| bending(s, uv, toward, tol))
    {
        Some(b) if b.k_max > 0.0 => 1.0 / b.k_max,
        _ => f64::INFINITY,
    }
}

/// One of [`along`]'s stations: the edge's parameter, its foot on the face, the ball's
/// contact there (if solved) and the face's radius read there ([`radius_at`]).
#[derive(Debug, Clone, Copy)]
struct Station {
    t: f64,
    uv: Point2,
    contact: Option<Point2>,
    rho: f64,
}

/// The face's least radius toward the ball between the two stations beside the least of
/// `read` (row `PF5199`): golden-section search on the edge's parameter, each point read as
/// its station is (where both stations beside it had the ball's contact, at the contact
/// interpolated between theirs, else at the edge's point dropped on the face), until the
/// bracket spans no more than `tol` along the edge or its readings lie within `tol` of one
/// another. Sampled as the stations are ([`Owed::FocalSampled`]): the search assumes one
/// least between the stations beside the least one.
///
/// # Errors
///
/// The budget's and the stop's.
fn least_between(
    s: &Surface,
    curve: &scx_curve::Curve,
    read: &[Station],
    toward: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let Some((i, at)) = read
        .iter()
        .enumerate()
        .min_by(|x, y| x.1.rho.total_cmp(&y.1.rho))
    else {
        return Ok(f64::INFINITY);
    };
    let (Some(lo), Some(hi)) = (read.get(i.saturating_sub(1)), read.get(i + 1).or(Some(at))) else {
        return Ok(f64::INFINITY);
    };
    // the radius at `t`: the contact interpolated between the stations bracketing `t`
    let radius = |t: f64, budget: &mut Budget| -> Result<f64, TraceError> {
        stop.check()?;
        let (p, q) = if t <= at.t { (lo, at) } else { (at, hi) };
        let Some((uv, _)) = foot_on(s, curve.point(t), Some(p.uv), budget, stop)? else {
            return Ok(f64::INFINITY);
        };
        let contact = match (p.contact, q.contact) {
            (Some(c0), Some(c1)) if q.t > p.t => {
                let w = (t - p.t) / (q.t - p.t);
                Some(Point2::new(
                    c0.x + (c1.x - c0.x) * w,
                    c0.y + (c1.y - c0.y) * w,
                ))
            }
            _ => None,
        };
        Ok(radius_at(s, contact, uv, toward, tol))
    };
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut x0, mut x3) = (lo.t, hi.t);
    let (mut r0, mut r3) = (lo.rho, hi.rho);
    let mut x1 = x3 - golden * (x3 - x0);
    let mut x2 = x0 + golden * (x3 - x0);
    let (mut r1, mut r2) = (radius(x1, budget)?, radius(x2, budget)?);
    let mut least = at.rho.min(r1).min(r2);
    loop {
        let span = (curve.point(x3) - curve.point(x0)).length();
        let reads = [r0, r1, r2, r3];
        let (lowest, highest) = reads
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| {
                (l.min(x), h.max(x))
            });
        if span <= tol || highest - lowest <= tol || !(x0 < x1 && x1 < x2 && x2 < x3) {
            return Ok(least);
        }
        if r1 <= r2 {
            (x3, r3) = (x2, r2);
            (x2, r2) = (x1, r1);
            x1 = x3 - golden * (x3 - x0);
            r1 = radius(x1, budget)?;
            least = least.min(r1);
        } else {
            (x0, r0) = (x1, r1);
            (x1, r1) = (x2, r2);
            x2 = x0 + golden * (x3 - x0);
            r2 = radius(x2, budget)?;
            least = least.min(r2);
        }
    }
}

/// The ball's feet on its two supports at each of [`along`]'s stations (`None` at a station
/// without a section), solved by [`contacts`].
pub(super) type Contacts = Vec<Option<[Point2; 2]>>;

/// The ball's contact on support `k` at `station` of `contacts` (the pin's `contact_uv`,
/// solidcraft #23594), `None` where none was solved there.
fn contact_uv(contacts: &[Option<[Point2; 2]>], station: u32, k: usize) -> Option<Point2> {
    contacts
        .get(usize::try_from(station).ok()?)
        .copied()
        .flatten()
        .and_then(|c| c.get(k).copied())
}

/// The ball's section's feet on the two supports at each of [`along`]'s stations (the pin's
/// `ball_contacts_along_edge`, solidcraft #23594): each the section of the asked blend in the
/// plane square to the edge there, Newton's from the edge's point dropped on each support
/// with the last section found as its start ([`crate::trace::ball_section_at`], the pin's
/// `ball_section_at`), `None` at a station where none is found. Unproved, as the pin reads
/// them: what they decide is sampled ([`Owed::FocalSampled`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn contacts(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Contacts, TraceError> {
    let (_, [a, b]) = ask.edge.curve(ask.body)?;
    let mut near = ask.seeds;
    let mut out = Vec::new();
    for i in 0..=STATIONS {
        stop.check()?;
        let t = a + (b - a) * f64::from(i) / f64::from(STATIONS);
        let section = crate::trace::ball_section_at(ask.blend, t, near, ask.tol, budget, stop)?;
        if let Some(s) = &section {
            near = s.uv;
        }
        out.push(section.map(|s| s.uv));
    }
    Ok(out)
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
/// is on that line, reached from `ask`'s rails ([`Blend::still`]). Another NURBS face is read as
/// its tangent plane at `centre`'s foot on it (row `PF7913`), Newton's step to the ball that
/// touches it: [`still`]'s walk takes the plane again until the ball stands on the face. `None`
/// where the line gives no cylinder or no such ball.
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
    let other = if k == 0 { s1 } else { s0 };
    let other = if matches!(other.surface(), Surface::Nurbs(_)) {
        let near = ask.seeds.get(1 - k).copied();
        let Some((uv, foot)) = foot_on(other.surface(), centre, near, budget, stop)? else {
            return Ok(None);
        };
        let normal = other.surface().normal(uv, [Approach::Above; 2]);
        let plane = normal
            .map(scx_num::vector3d::UnitVec3::as_vec)
            .and_then(|n| {
                let x = any_square(n);
                Some(Plane::new(Frame::new(foot, n, x)?))
            });
        let (Some(plane), Some(rail)) = (plane, constant2(Point2::ORIGIN)) else {
            return Ok(None);
        };
        Support::new(Arc::new(Surface::Plane(plane)), other.side(), rail)
    } else {
        other.clone()
    };
    let pair = if k == 0 {
        [as_read, other]
    } else {
        [other, as_read]
    };
    let Ok(blend) = Blend::new(
        pair,
        ask.blend.spine().clone(),
        ask.blend.size().clone(),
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
    let (own, other) = if k == 0 { (s0, s1) } else { (s1, s0) };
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
        let still_moves = !(moved <= SHARE * ask.tol || (moved <= ask.tol && moved > 0.5 * last));
        // on another net's tangent plane the ball must touch the net itself
        if !still_moves && touches(other, c, r, ask, budget, stop)? {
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
    let Some([start, end]) = ask.edge.vertices(ask.body) else {
        return Ok(None);
    };
    let (Some(e0), Some(e1)) = (still.towards(start.point()), still.towards(end.point())) else {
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

/// Whether the ball of radius `r` about `c` touches `s`, to the share of the tolerance, where `s`
/// is a NURBS face, which [`on_line`] read as a tangent plane; any other it solved as it is.
fn touches(
    s: &Support,
    c: Point3,
    r: f64,
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    if !matches!(s.surface(), Surface::Nurbs(_)) {
        return Ok(true);
    }
    let foot = foot_on(s.surface(), c, None, budget, stop)?;
    Ok(foot.is_some_and(|(_, q)| ((q - c).length() - r).abs() <= SHARE * ask.tol))
}

/// The ball's centre and the focal curve's unit tangent where the edge's `end` (0 or 1) `v`
/// drops onto support `k`'s face (the pin re-reads `focal_offset` at each end's own foot), or
/// where the ball touches the face there, given its `contacts` (solidcraft #23594); `None`
/// where the offset does not collapse there; the tangent is `None` where it collapses to a
/// point.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn at_end(
    ask: &Ask<'_, '_>,
    k: usize,
    (end, v): (usize, Point3),
    r: f64,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Option<Vec3>)>, TraceError> {
    let Some(support) = ask.blend.supports().get(k) else {
        return Ok(None);
    };
    let s = support.surface();
    let station = if end == 0 { 0 } else { STATIONS };
    let uv = if let Some(uv) = contact_uv(contacts, station, k) {
        uv
    } else {
        let Some((uv, _)) = foot_on(s, v, ask.seeds.get(k).copied(), budget, stop)? else {
            return Ok(None);
        };
        uv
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

    /// t2 1295J: `(u^3 + 8e-6 u, v, v^2 / 2)` at its corner. Its row along `u` starts at 8e-6 to the
    /// parameter, under the tolerance over the whole range, and is 1 long: no pole, and its bend of
    /// radius 1 across is read. The same net with that row drawn into a point is one.
    #[test]
    fn a_slow_row_is_no_pole() {
        let knots = |d: usize| {
            let k = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
            scx_nurbs::KnotVector::new(d, k).unwrap()
        };
        let net = |size: f64| {
            let mut points = Vec::new();
            for x in [0.0, 8e-6 / 3.0, 16e-6 / 3.0, 1.0 + 8e-6] {
                points.extend([[size * x, 0.0, 0.0], [x, 0.5, 0.0], [x, 1.0, 0.5]]);
            }
            let points = scx_nurbs_surface::Net::new(4, 3, points).unwrap();
            let n = scx_nurbs_surface::NurbsSurface::new(knots(3), knots(2), points, None);
            Surface::Nurbs(Arc::new(n.unwrap()))
        };
        let (at, tol) = (Point2::new(0.0, 0.0), 1e-5);
        let slow = bending(&net(1.0), at, 1.0, tol).unwrap();
        assert!((slow.k_max - 1.0).abs() < 1e-9, "{}", slow.k_max);
        let rho = radius_at(&net(1.0), None, at, 1.0, tol);
        assert!((rho - 1.0).abs() < 1e-9, "{rho}");
        assert!(bending(&net(1e-9), at, 1.0, tol).is_none());
    }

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
    /// Parabolic cylinder (u,v,v²/2). Its greatest curvature is one
    /// at v=0, including the boundary where a strict exclusion must fail.
    #[test]
    fn focal_exclusion_respects_orientation_and_the_threshold() {
        let knots = |d: usize| {
            scx_nurbs::KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap()
        };
        let points = [0., 1.]
            .into_iter()
            .flat_map(|u| [[u, 0., 0.], [u, 0.5, 0.], [u, 1., 0.5]])
            .collect();
        let net = scx_nurbs_surface::Net::new(2, 3, points).unwrap();
        let wall = Surface::Nurbs(
            scx_nurbs_surface::NurbsSurface::new(knots(1), knots(2), net, None)
                .unwrap()
                .into(),
        );
        let excluded = |sign, r| {
            wider_everywhere(&wall, sign, r, 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        assert!(excluded(1., 0.9));
        assert!(!excluded(1., 1. - 1e-6));
        assert!(!excluded(1., 1.1));
        assert!(excluded(-1., 1.1));
    }
}
