// Written for solidcorex. Apache-2.0.
//! The cylinder and cone pairs off one axis that still have a closed form (research 73
//! §4.2; the table in [`super`]): two cylinders with parallel axes, and the Miller-Goldman
//! pairs, two cylinders or cones whose axes meet and that share an inscribed sphere; a
//! sphere touching a cylinder or torus is [`super::touch`]'s, a torus and a parallel
//! cylinder on opposite sides of the plane through their axes [`super::mirrored`]'s, and
//! the nodal pairs (Viviani, the tangent tee) are [`super::nodal`]'s, tried first.
//!
//! **Parallel cylinders.** Moved onto `a`'s direction, `b`'s axis moves no point of its
//! extent by more than its tilt times its reach, `delta`; within the tolerance the pair is
//! two circles in `a`'s cross-section, solved as two meridians are ([`circles`]), and each
//! meeting point is a line along the axes. Their lens no deeper than the tolerance is one
//! tangent line, as everywhere here.
//!
//! **Parallel walls.** A cone and a cone or cylinder whose axes are parallel within the
//! tolerance meet in a quartic in general ([`Closed::General`]), but where their overlap
//! across each cut square to the axes is no more than the tolerance and greatest at an end of
//! the heights both extents share, they cross nowhere: they touch at the ends' touch points,
//! along the generator between them when both ends touch, or stand apart (the pin's
//! `parallel_walls_in_contact`, #23277: a hole whose wall grazes a hollow cone's inner wall
//! at its rim, which a traced lens left in no region).
//!
//! **Parallel walls sloping alike.** Where the overlap crosses, two cones whose axes are
//! parallel and whose walls slope alike, `k_b = +- k_a` (crossed chamfers, the pin's #24197),
//! still meet in one conic: in `a`'s axes, with `q` the cut's point and `c` `b`'s axis,
//! `|q|^2 = (r_a + k_a h)^2` and `|q - c|^2 = (r_b + k_b h)^2` differ by an equation linear in
//! `q` and `h`, the squares of the heights cancelling, so the curve is `a`'s section by that
//! plane, on `b` too, clipped to both extents (the rest of the quartic is at infinity). The
//! pin traces these; the section is the exact curve. `General` where tilting or resloping
//! `b` onto `a` moves a point past the tolerance, or the section grazes `a`.
//!
//! **Miller-Goldman.** With the sphere `S(x) = |x - O|^2 - rho^2` centred where the axes
//! meet, a cylinder or cone tangent to it along a circle is `S = L^2`, `L` linear: a
//! cylinder's `L = (x - O) . z`, a cone's `L = ((x - O) . V - rho^2) / sqrt(|V|^2 - rho^2)`,
//! `V` its apex from `O` (`L = 0` is the plane of the circle of contact). Two of them meet
//! where `L_a^2 = L_b^2`: on the two planes `L_a = +- L_b`, so the answer is `a`'s sections
//! by those planes, conics, each on `b` too. They cross where both circles of contact meet
//! (`L_a = L_b = 0` on the sphere), the surfaces tangent there: those branch points are
//! points of the answer, and the curves are cut at them. Two cylinders of one radius whose
//! axes meet are the plainest case: the planes bisect the axes, the conics are ellipses.
//!
//! Two cylinders are one only where their branches cross in space, decided by
//! [`super::crossing`], which gives the section of every other pair of nearly equal cylinders.
//!
//! Any other pair is a Miller-Goldman one when moving `b`'s axis onto `a`'s point nearest it and
//! changing its size to the sphere's moves no point by more than the tolerance (the axes'
//! distance plus the spheres' radii apart); past it the pair is [`Closed::General`], so the
//! general path sees the near case. So is a pair whose sections hold a tangent piece or a
//! touch (a plane grazing `a`): there the closed form's depth rule would decide what the
//! general path must.
//!
//! **Cones sharing an apex.** Two cones whose apexes meet within the tolerance have no
//! inscribed sphere (its radius is zero there), and meet only along generators through the
//! apex, lines `d` from it with `d . z_a = +- cos alpha_a` and `d . z_b = +- cos alpha_b`:
//! for each sign two linear conditions on `d` with `|d| = 1`, so two lines, one tangent
//! line, or none and the apex alone ([`common_apex`]; brep-bench's two spherical sectors on
//! one apex). The pin traces this pair (its `intersect_with_cone` solves only parallel axes);
//! the lines are exact. Axes parallel within the tolerance are [`parallel_walls`]' and
//! `coaxial`'s.

use core::f64::consts::FRAC_PI_2;

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface};

use super::Contact::{Tangent, Transversal};
use super::clip::{Clip, Raw, Shape};
use super::coaxial::{Depth, Form, Meet, Revolution, circles};
use super::crossing;
use super::section::{self, Found};
use super::{Intersection, ThinLens};

/// What a closed form's answer is, besides the answer.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Told {
    /// That of two cylinders given as the ellipses that cross in two nodes, and by no other route.
    pub(super) nodes: bool,
    /// That of a ring torus and a cylinder with a thin lens read as one touch, whose place against
    /// the faces' sides was asked at five places of it (`ring_rod`).
    pub(super) sides: bool,
}

/// Two curved surfaces off one axis (module docs), `ra` and `rb` their revolutions and
/// `clip` their extents: `General` for every other pair. `told` is set to what the answer is besides
/// ([`Told`]).
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, its extents, how it is read and what it was given as"
)]
pub(super) fn pair(
    (a, ae): (&Surface, &Extent2d),
    b: &Surface,
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
    zone: f64,
    lens: ThinLens,
    told: &mut Told,
) -> Closed<Intersection> {
    if let Some(answer) = parallel([a, b], ra, rb, clip, tol, zone) {
        return answer;
    }
    if lens == ThinLens::Touch
        && let Some(answer) = leaning_touch(ra, rb, clip, tol)
    {
        return answer;
    }
    if let Some(answer) = parallel_walls(ra, rb, clip, tol) {
        if matches!(answer, Closed::General) || lens == ThinLens::Closing {
            return equal_slopes((a, ae), [ra, rb], clip, tol);
        }
        return answer;
    }
    if let Some(answer) = super::nodal::nodal([ra, rb], clip, tol) {
        return answer;
    }
    if let Some(answer) = super::ball_post::section([ra, rb], clip, tol) {
        return answer;
    }
    if let Some(answer) = super::touch::touch(ra, rb, clip, tol) {
        return answer;
    }
    if let Some((answer, sampled)) = super::ring_rod::touch(ra, rb, clip, tol, zone, lens) {
        told.sides = sampled;
        return answer;
    }
    if let Some(answer) = super::mirrored::opposite(ra, rb, clip, tol) {
        return answer;
    }
    match (a, b) {
        (Surface::Cone(_), Surface::Cone(_)) => {
            common_apex([ra, rb], clip, tol).unwrap_or_else(|| {
                match miller_goldman((a, ae), [ra, rb], clip, tol) {
                    // Two cones tangent along a shared generator (PF4222). perf: a few dot
                    // products for two cones past Miller-Goldman.
                    Closed::General => super::tangent_cones::shared((a, ae), [ra, rb], clip, tol),
                    solved => solved,
                }
            })
        }
        (Surface::Cylinder(_), Surface::Cylinder(_)) => {
            cylinders((a, ae), [ra, rb], clip, tol, &mut told.nodes)
        }
        (Surface::Cylinder(_) | Surface::Cone(_), Surface::Cylinder(_) | Surface::Cone(_)) => {
            match miller_goldman((a, ae), [ra, rb], clip, tol) {
                // A cone and a cylinder sharing a generator (PF1996). perf: a few dot
                // products for a cone and a cylinder past Miller-Goldman.
                Closed::General => super::generator::shared([ra, rb], clip, tol),
                solved => solved,
            }
        }
        _ => Closed::General,
    }
}

/// Two cylinders whose axes are parallel within the tolerance, in `a`'s cross-section.
pub(super) struct Parallel {
    /// The radii, `a`'s then `b`'s.
    pub(super) r: [f64; 2],
    /// The tilt's reach: the farthest the axes' angle moves a point of `b`'s extent.
    pub(super) delta: f64,
    /// `b`'s centre in `a`'s axes.
    pub(super) c: Point2,
    /// How the two circles meet.
    pub(super) meet: Option<Meet>,
    /// How deep a lens between them may be and still read as one touch: the document's
    /// zone, and the rounding of `c`.
    pub(super) depth: Depth,
}

impl Parallel {
    /// `None` unless both are cylinders whose axes are parallel within the tolerance. A lens
    /// between their walls is one touch only where it is proved thinner than `zone`
    /// ([`Depth`]).
    pub(super) fn of(ra: &Revolution, rb: &Revolution, tol: f64, zone: f64) -> Option<Self> {
        let (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) = (ra.form, rb.form) else {
            return None;
        };
        let (za, zb) = (ra.axes.z, rb.axes.z);
        let dir = zb.dot(za).signum();
        let delta = (zb - za * dir).length() * rb.reach;
        if delta > tol {
            return None;
        }
        let [x, y, _] = ra.axes.local(rb.axes.o);
        let c = Point2::new(x, y);
        // `c` is `b`'s origin less `a`'s (each coordinate rounded by a unit in the last place
        // of the difference `v`) dotted with `a`'s x and y (three more units of `|v|`), axes
        // unit and square within a few units ([`Frame`](scx_num::frame::Frame)): within
        // `gamma(8) |v|` of the true offset square to `a`'s axis, `v`'s run along the axis
        // included. The depth is read in `a`'s cross-section through `b`'s origin, as the
        // pair's touch and crossings are placed: the tilt's change of it over the extents
        // (up to `delta`) is the leaning readings' (`leaning_touch`), not added here (a
        // tilt's reach bounds it loosely, by `b`'s whole extent, and would read a lean of
        // 1e-6 under a 3e-6 lens as crossing).
        //
        // A lens under the zone by less than the rounding of copies at the walls' coordinates is a
        // crossing, as a node's lens is (`section`): every later reading of the pair, off its rims, seams and
        // caps, rounds as much. Read as a touch here it was as deep as the zone there (PF7777: a rod at
        // 1300 mm sunk by 1e-5 as written, 2e-13 less as stored).
        let far = |r: &Revolution| (r.axes.o - Point3::ORIGIN).length() + r.reach;
        let moved = gamma(8) * (rb.axes.o - ra.axes.o).length();
        let depth = Depth::Zone {
            zone,
            moved,
            copies: scx_num::tol::rounding_of_copies(far(ra).max(far(rb))).mm(),
        };
        let meet = circles(Point2::ORIGIN, r1, c, r2, tol, tol + delta, depth);
        // Two crossings only of a lens deeper than `c` was read to: else its lines may be one, and it is
        // neither a touch nor a crossing here.
        let d = c.to_vec().length();
        let deep = (r1 + r2 - d).min(d - (r1 - r2).abs());
        let meet = meet.filter(|m| {
            !matches!(m, Meet::Points(p) if p.iter().any(|x| x.1 == Transversal)) || deep > moved
        });
        Some(Self {
            r: [r1, r2],
            delta,
            c,
            meet,
            depth,
        })
    }
}

/// The transversal crossings among the circles' meeting points.
pub(super) fn crossings_of(points: &[(Point2, super::Contact)]) -> Vec<Point2> {
    points
        .iter()
        .filter(|(_, k)| *k == Transversal)
        .map(|&(q, _)| q)
        .collect()
}

/// Two cylinders whose axes are parallel within the tolerance: their lines. `None` when the
/// pair is no such pair.
fn parallel(
    [a, b]: [&Surface; 2],
    ra: &Revolution,
    rb: &Revolution,
    clip: &Clip<'_>,
    tol: f64,
    zone: f64,
) -> Option<Closed<Intersection>> {
    let Parallel {
        r: [r1, r2],
        delta,
        c,
        meet,
        ..
    } = Parallel::of(ra, rb, tol, zone)?;
    let za = ra.axes.z;
    let Some(Meet::Points(points)) = meet else {
        // Between the tolerance and its slack, or one cylinder within the tolerance but off
        // its axis by more once tilted (`coaxial` answers the coincident pair).
        return Some(Closed::General);
    };
    // Crossings under the small-angle bar are their bands (PF670, [`super::band`]).
    let crossings = crossings_of(&points);
    // perf: bands are made only where the walls never part by more than twice the tolerance
    // (the exact route cannot decide them; it refused them on main): their pieces and rulings
    // add interval gap proofs there (8.1x main's op on the screws at 1.5 and 2 zones, which main
    // mostly refused), and nothing where the crossing stands (PF670).
    let banded = if crossings.is_empty() {
        None
    } else {
        super::band::bands((a, ra, r1), (b, rb, r2), c, &crossings, clip, tol, delta)
    };
    // A touch read where the walls part or overlap by up to the tolerance lies midway across
    // that gap, off each wall by up to half of it: carried as the line's `near` with the tilt
    // and the rounding (as a band's rulings carry theirs), so an edge made of it records its
    // gap (PF1179: two cylinders overlapping by exactly the tolerance read touching at the
    // coincidence reach). A touch on both walls to the rounding stays exact.
    let rounding = gamma(8) * (r1 + r2 + c.to_vec().length());
    let touch_near = points
        .iter()
        .find(|(_, k)| *k == Tangent)
        .and_then(|&(q, _)| {
            let off = (q.to_vec().length() - r1)
                .abs()
                .max(((q - c).length() - r2).abs());
            (off > rounding).then_some(off + delta + rounding)
        });
    let mut found = Found::default();
    let mut k = 0;
    for (q, contact) in points {
        let plain = if contact == Transversal {
            k += 1;
            banded.as_ref().is_none_or(|bd| bd.plain.contains(&(k - 1)))
        } else {
            true
        };
        if plain {
            let o = ra.axes.point([q.x, q.y, 0.0]);
            found.raws.push(Raw::new(Shape::Line { o, d: za }, contact));
        }
    }
    let mut answer = section::clipped(clip, found, tol);
    if let (Some(near), Closed::Solved(Intersection::Pieces { curves, .. })) =
        (touch_near, &mut answer)
    {
        for k in curves.iter_mut().filter(|k| k.contact == Tangent) {
            k.near = Length::from_mm(near);
        }
    }
    let Some(bd) = banded.filter(|bd| !bd.overlaps.is_empty() || !bd.curves.is_empty()) else {
        return Some(answer);
    };
    let Closed::Solved(answer) = answer else {
        return Some(answer);
    };
    let (mut curves, points) = match answer {
        Intersection::Pieces { curves, points } => (curves, points),
        Intersection::Empty => (Vec::new(), Vec::new()),
        other => return Some(Closed::Solved(other)),
    };
    curves.extend(bd.curves);
    // A band is partly one surface ([`Intersection::Mixed`]) even where it fills the faces'
    // shared stretch and leaves no curve (PF2238): the walls part past it.
    Some(Closed::Solved(if bd.overlaps.is_empty() {
        Intersection::pieces(curves, points)
    } else {
        Intersection::Mixed {
            overlaps: bd.overlaps,
            curves,
            points,
        }
    }))
}

/// Two cylinders whose axes lean too far apart for [`parallel`] (the tilt moves a point of
/// `b`'s extent past the tolerance) but whose walls stay within the tolerance of each other
/// over every height both extents share, crossing from outside (PF4035: radii 12.5 leaning
/// 1e-6, overlapping 2e-6..8e-6 over a height of 6, or 2e-6 apart at one end and 4e-6 deep
/// at the other): one tangent line, by the depth rule, as [`parallel`] reads a lens no deeper
/// than the tolerance. Asked instead, the general method traces the lens's two edges a hair
/// apart, a solid under the resolution that the op neither builds nor names (both orders,
/// every seam), and [`miller_goldman`], for equal radii, solves the bisecting planes'
/// ellipses, which meet the walls only to the rounding of the lean.
///
/// In `a`'s axes `b`'s axis passes through `c(h)` at `a`'s height `h`, linear in `h`, so the
/// overlap across `a`'s cut at `h`, `r_a + r_b - |c(h)|` (`b`'s cut is an ellipse of
/// semi-axes `r_b` and `r_b / cos t`, `t` the tilt, within `e = r_b (1 / cos t - 1)` of that
/// circle), is greatest where `c(h)` passes nearest `a`'s axis and least at an end. The line
/// joins the touch points at the shared heights' ends, midway across the walls' gap there;
/// between them it stands off each wall by at most half the largest overlap or gap, plus the
/// chord's sag from the touch points' path (the angle between the ends' directions, `dt`,
/// giving `r_a dt^2 / 8`, and `|c|`'s bow from its chord, `|c1 - c0|^2 / (8 min |c|)`), `e`
/// and the rounding: carried as the line's `near`. `None` for every other pair, and where the
/// lens or the gap passes the tolerance at some height (the walls cross there: the general
/// method's).
///
/// perf: a dozen products per pair of cylinders whose axes are not parallel.
fn leaning_touch(
    ra: &Revolution,
    rb: &Revolution,
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) = (ra.form, rb.form) else {
        return None;
    };
    // The line runs along the first operand's axis, whichever reads the pair.
    let up = ra.axes.z;
    // Read in the larger's sections, so `e` is the smaller radius's and both operand orders
    // read the pair alike (radii 50 and 3 crossed at 1e-3: `e` 1.5e-6 one way, 2.5e-5 the
    // other, a tangent line one order and the general method the other).
    let (ra, rb, r1, r2) = if r2 > r1 {
        (rb, ra, r2, r1)
    } else {
        (ra, rb, r1, r2)
    };
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let cos = zb.dot(za);
    let sin = zb.cross(za).length();
    if sin == 0.0 || cos.abs() < 0.5 {
        return None;
    }
    // `b`'s axis at `a`'s height `h`: `ob + zb (h - hb) / cos`.
    let [_, _, hb] = ra.axes.local(rb.axes.o);
    let [t0, t1] = rb.heights;
    let (b0, b1) = (hb + t0 * cos, hb + t1 * cos);
    let low = ra.heights[0].max(b0.min(b1));
    let high = ra.heights[1].min(b0.max(b1));
    if (high - low).is_nan() || high - low <= tol {
        return None;
    }
    let centre = |h: f64| {
        let [x, y, _] = ra.axes.local(rb.axes.o + zb * ((h - hb) / cos));
        Point2::new(x, y)
    };
    let (c0, c1) = (centre(low), centre(high));
    let (d0, d1) = (c0.to_vec().length(), c1.to_vec().length());
    // The nearest `c` passes `a`'s axis over the shared heights.
    let run = c1 - c0;
    let len2 = run.dot(run);
    let s = if len2 > 0.0 {
        (-(c0.to_vec().dot(run)) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let dmin = (c0 + run * s).to_vec().length().min(d0).min(d1);
    let dmax = d0.max(d1);
    let e = r2 * sin * sin / (cos.abs() * (1.0 + cos.abs()));
    let rounding = gamma(16) * (r1 + r2 + dmax + ra.reach + rb.reach);
    // Crossing from outside: the smaller's centre outside the larger past the tolerance.
    if dmin - (r1 - r2).abs() <= tol {
        return None;
    }
    let (most, least) = (r1 + r2 - dmin, r1 + r2 - dmax);
    if most + e + rounding > tol || least - e - rounding < -tol {
        return None;
    }
    // The touch point at each end, midway across the walls' gap along the line of centres.
    let touch = |c: Point2, d: f64, h: f64| {
        let u = c.to_vec() / d;
        let q = u * (0.5 * (d + r1 - r2));
        (ra.axes.point([q.x, q.y, h]), u)
    };
    let ((p0, u0), (p1, u1)) = (touch(c0, d0, low), touch(c1, d1, high));
    let turn = fmath::atan2(u0.x * u1.y - u0.y * u1.x, u0.dot(u1)).abs();
    // The line is the contact only where it stays on one ruling of each wall: the touch
    // points move round the walls by up to `r1 turn`. Axes crossed past that (B tilted
    // square to the line of centres, PF4035 lean-lens-fix-2: 1e-4 over a height of 60 moves
    // the touch 4.3e-3 round a radius of 12.5) leave a line that runs across both walls'
    // rulings, through their seams at a grazing angle no loop can order (`LoopSense`,
    // `Loops`), and a lens whose edges stand its width (`2 sqrt(2 r h)`, 1e-2 at a depth of
    // 3e-6) apart over its whole height: the general method's, which traces both.
    if r1 * turn > tol {
        return None;
    }
    let near = 0.5 * most.abs().max(least.abs())
        + r1 * turn * turn / 8.0
        + len2 / (8.0 * dmin)
        + e
        + rounding;
    let dir = if (p1 - p0).dot(up) < 0.0 {
        p0 - p1
    } else {
        p1 - p0
    };
    let mut found = Found::default();
    found.line(p0, dir, Tangent)?;
    let mut answer = section::clipped(clip, found, tol);
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer {
        for k in curves.iter_mut() {
            k.near = Length::from_mm(near);
        }
    }
    Some(answer)
}

/// The radius at height 0 and the slope of a cylinder's or cone's wall; `None` for a
/// sphere or a torus.
fn wall(form: Form) -> Option<(f64, f64)> {
    match form {
        Form::Cylinder { r } => Some((r, 0.0)),
        Form::Cone { r, k } => Some((r, k)),
        Form::Sphere { .. } | Form::Torus { .. } => None,
    }
}

/// A cone and a cone or cylinder whose axes are parallel within the tolerance, off one
/// axis (module docs, the pin's `parallel_walls_in_contact`, #23277): where they touch at
/// the ends of the heights both extents share or stand apart, and nowhere cross. `None`
/// when the pair is no such pair; `General` where the walls may cross.
///
/// Every plane square to the axes cuts the walls in two circles whose radii are linear in
/// the height and whose centres lie the axes' distance `d` apart, so the two ways they
/// overlap past touching, `r1 + r2 - d` from outside and `d - |r1 - r2|` one inside the
/// other, are linear in the height, and the overlap, the smaller of the two, is concave and
/// piecewise linear: over the shared heights it is greatest at an end or where a radius is
/// `d` or the radii are equal. Where it is greatest at an end and no more than the
/// tolerance there, the walls cross nowhere: each end's circles touch or stand apart
/// ([`circles`], the depth rule), and the walls touch at each end's touch point, along the
/// generator between them when both ends touch. A gap across a cut is a gap along the
/// surfaces' normals times no less than the steeper wall's `cos`, so the slack for apart is
/// widened by its `sec`.
///
/// `General` where the overlap is past the tolerance or greatest between the ends, a radius
/// is negative over the shared heights, or the extents share no more than one height (a
/// drill's point against the other's wall, which meet only at their rims).
fn parallel_walls(
    ra: &Revolution,
    rb: &Revolution,
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let ((r1, k1), (r2, k2)) = (wall(ra.form)?, wall(rb.form)?);
    if k1 == 0.0 && k2 == 0.0 {
        // Two cylinders: `parallel`'s.
        return None;
    }
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let dir = zb.dot(za).signum();
    let delta = (zb - za * dir).length() * rb.reach;
    if delta > tol {
        return None;
    }
    // `b` in `a`'s axes: its axis through `(x, y)`, its own height at `a`'s `h` being
    // `dir (h - h0)`.
    let [x, y, h0] = ra.axes.local(rb.axes.o);
    let centre = Point2::new(x, y);
    let d = fmath::hypot(x, y);
    let [b0, b1] = rb.heights.map(|t| h0 + dir * t);
    let low = ra.heights[0].max(b0.min(b1));
    let high = ra.heights[1].min(b0.max(b1));
    if (high - low).is_nan() || high - low <= tol {
        return Some(Closed::General);
    }
    let radius_a = |h: f64| r1 + k1 * h;
    let slope_b = k2 * dir;
    let radius_b = |h: f64| r2 + slope_b * (h - h0);
    let overlap = |h: f64| {
        let (p, q) = (radius_a(h), radius_b(h));
        (p + q - d).min(d - (p - q).abs())
    };
    if [low, high]
        .into_iter()
        .any(|h| radius_a(h) < 0.0 || radius_b(h) < 0.0)
    {
        return Some(Closed::General);
    }
    let ends = overlap(low).max(overlap(high));
    if ends.is_nan() || ends > tol {
        return Some(Closed::General);
    }
    // The breakpoints between the ends: a radius equal to `d`, or the radii equal.
    let (a_low, b_low) = (radius_a(low), radius_b(low));
    for (rate, offset) in [
        (k1, a_low - d),
        (slope_b, b_low - d),
        (k1 - slope_b, a_low - b_low),
    ] {
        if rate != 0.0 {
            let h = low - offset / rate;
            if h > low && h < high && overlap(h) > ends {
                return Some(Closed::General);
            }
        }
    }
    let sec = fmath::hypot(1.0, k1).max(fmath::hypot(1.0, k2));
    let slack = (tol + delta) * sec;
    let mut touches = Vec::with_capacity(2);
    for h in [low, high] {
        // The reach, not the zone ([`Depth::Reach`]): a lens the zone deep at one end only
        // tapers to nothing within the extent, a crossing of no length there.
        match circles(
            Point2::ORIGIN,
            radius_a(h),
            centre,
            radius_b(h),
            tol,
            slack,
            Depth::Reach,
        ) {
            Some(Meet::Points(found)) => match found.as_slice() {
                [] => {}
                [(q, Tangent)] => touches.push(ra.axes.point([q.x, q.y, h])),
                _ => return Some(Closed::General),
            },
            Some(Meet::Coincident) | None => return Some(Closed::General),
        }
    }
    let mut found = Found::default();
    match touches.as_slice() {
        [p, q] if p.distance(*q) > tol => {
            found.raws.push(Raw::new(
                Shape::Line {
                    o: *p,
                    d: *(*q - *p).normalized()?,
                },
                Tangent,
            ));
        }
        [p, ..] => found.touches.push(*p),
        [] => {}
    }
    Some(section::clipped(clip, found, tol))
}

/// Two cones whose axes are parallel within the tolerance and whose walls slope alike
/// (module docs): `a`'s section by the plane the two cones' equations differ by, clipped to
/// both extents. `General` where moving `b` onto `a`'s direction and slope moves a point by
/// past the tolerance, where the plane is no plane (the axes one), where the section
/// grazes `a` (the walls touch; [`parallel_walls`] measured the touches it can), or where there is
/// none and the walls stand apart by no more than the move: `b` as it is may cross `a` where `b`
/// moved does not.
fn equal_slopes(
    (a, ae): (&Surface, &Extent2d),
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let (Surface::Cone(cone), Form::Cone { r: r1, k: k1 }, Form::Cone { r: r2, k: k2 }) =
        (a, ra.form, rb.form)
    else {
        return Closed::General;
    };
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let dir = zb.dot(za).signum();
    // `b`'s slope in `a`'s heights, moved onto `a`'s up to its sign.
    let slope_b = k2 * dir;
    let s = k1.abs().copysign(slope_b);
    let tilt = (zb - za * dir).length() * rb.reach;
    let reslope = (slope_b - s).abs() * rb.reach;
    // As for Miller-Goldman: the section lies on `b` moved, so the move must clear the
    // tolerance by the rounding of evaluating it.
    let [x, y, h0] = ra.axes.local(rb.axes.o);
    let rounding = 16.0 * f64::EPSILON * (ra.axes.o.to_vec().length() + ra.reach + rb.reach);
    if tilt + reslope > tol - rounding {
        return Closed::General;
    }
    // With `q` the cut's point and `c` `b`'s axis there, `|q|^2 = (r1 + k1 h)^2` and
    // `|q - c|^2 = (beta + s h)^2`; their difference is linear, `k1^2 = s^2`:
    // `2 c . q - 2 (r1 k1 - beta s) h = |c|^2 + r1^2 - beta^2`.
    let beta = r2 - s * h0;
    let c = ra.axes.point([x, y, 0.0]) - ra.axes.o;
    let m = r1 * k1 - beta * s;
    let normal = c * 2.0 - za * (2.0 * m);
    let length = normal.length();
    let rhs = x * x + y * y + r1 * r1 - beta * beta;
    if length * ra.reach <= tol {
        // The plane's equation all but constant over `a`'s extent: no plane, the cones
        // one (`coaxial`'s) or apart.
        return Closed::General;
    }
    let n = normal / length;
    let p0 = ra.axes.o + n * (rhs / length);
    let mut found = Found::default();
    if section::cone(cone, ae, n, p0, tol, &mut found).is_none()
        || !found.touches.is_empty()
        || found.raws.iter().any(|r| r.contact == Tangent)
    {
        return Closed::General;
    }
    if found.raws.is_empty() {
        // The walls' cross-sections at a height: two circles, `d` between their centres, one
        // inside the other or beside it, `apart` between them, and so `apart cos` in space. It
        // is linear in the height for walls that lean one way, so least at an end of the heights.
        let d = fmath::hypot(x, y);
        let apart = |h: f64| {
            let (p, q) = (r1 + k1 * h, beta + s * h);
            ((p - q).abs() - d).max(d - p - q)
        };
        let ends = rb.heights.map(|t| h0 + dir * t);
        let low = ra.heights[0].max(ends[0].min(ends[1]));
        let high = ra.heights[1].min(ends[0].max(ends[1]));
        let least = apart(low).min(apart(high)) / fmath::hypot(1.0, k1);
        if low <= high && least >= 0.0 && least <= tilt + reslope {
            return Closed::General;
        }
    }
    section::clipped(clip, found, tol)
}

/// The apex of a cone's revolution, `None` for every other form.
fn apex(rev: &Revolution) -> Option<Point3> {
    match rev.form {
        Form::Cone { r, k } if k != 0.0 => Some(rev.axes.point([0.0, 0.0, -r / k])),
        _ => None,
    }
}

/// Two cones whose apexes meet within the tolerance, their axes apart (module docs): the
/// generators through `a`'s apex that lie on both, or the apex alone. `None` when the pair
/// is no such pair (a cylinder, apexes apart, or axes parallel within the tolerance, which
/// [`parallel_walls`] and `coaxial` answer).
///
/// A line `A + t d` through the apex, `d` unit, lies on `a`'s cone where `(d . z_a)^2 =
/// cos^2 alpha_a`. Taking `d . z_a = cos alpha_a`, the line is on `b` where `d . z_b = sigma
/// cos alpha_b`, `sigma = +-1`: for each sign two linear conditions on `d` and `|d| = 1`.
/// With `c = z_a . sigma z_b` and `s^2 = 1 - c^2`, `d = p z_a + q sigma z_b + g w / |w|`,
/// `w = z_a x z_b`, where `p = (cos alpha_a - c cos alpha_b) / s^2`,
/// `q = (cos alpha_b - c cos alpha_a) / s^2` and `g^2 = 1 - p cos alpha_a - q cos alpha_b`:
/// two lines, one where `g = 0` (the cones tangent along it), none past that.
///
/// The angle between the axes is `theta` (between `z_a` and `sigma z_b`): the cones' nappes
/// meet where `|alpha_a - alpha_b| <= theta <= alpha_a + alpha_b`, and `e = max(theta -
/// alpha_a - alpha_b, |alpha_a - alpha_b| - theta)` is how far they miss (`e > 0`) or
/// overlap (`e < 0`) in angle. At a distance `rho` from the apex the surfaces then part by
/// about `rho sin |e|`: within the tolerance over the nearer extent's farthest point the
/// pair is one tangent generator (the depth rule, as a plane through a cone's apex is in
/// [`section::cone`]); past it two crossing generators or none, the apex then a touch.
fn common_apex(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (Form::Cone { k: ka, .. }, Form::Cone { k: kb, .. }) = (ra.form, rb.form) else {
        return None;
    };
    let (o, ob) = (apex(ra)?, apex(rb)?);
    // The lines lie on `a` and within the apexes' distance of `b`: as for Miller-Goldman,
    // that move must clear the tolerance by the rounding of evaluating them.
    let rounding = 16.0 * f64::EPSILON * (o.to_vec().length() + ra.reach + rb.reach);
    if o.distance(ob) > tol - rounding {
        return None;
    }
    // The farthest each extent reaches from the apex; the lens lies in both.
    let reach = (o.distance(ra.axes.o) + ra.reach).min(ob.distance(rb.axes.o) + rb.reach);
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let w = za.cross(zb);
    let sin = w.length();
    if sin * reach <= tol {
        return None;
    }
    let along = w / sin;
    let (half_a, half_b) = (fmath::atan(ka.abs()), fmath::atan(kb.abs()));
    let (cos_a, cos_b) = (1.0 / fmath::hypot(ka, 1.0), 1.0 / fmath::hypot(kb, 1.0));
    let mut found = Found::default();
    for sigma in [1.0, -1.0] {
        let zs = zb * sigma;
        let c = za.dot(zs);
        let theta = fmath::atan2(sin, c);
        let e = (theta - half_a - half_b).max((half_a - half_b).abs() - theta);
        let p = (cos_a - c * cos_b) / (sin * sin);
        let q = (cos_b - c * cos_a) / (sin * sin);
        let mid = za * p + zs * q;
        if reach * fmath::sin(e.abs().min(FRAC_PI_2)) <= tol {
            found.line(o, mid, Tangent)?;
        } else if e < 0.0 {
            let g = (1.0 - p * cos_a - q * cos_b).max(0.0).sqrt();
            for side in [1.0, -1.0] {
                found.line(o, mid + along * (side * g), Transversal)?;
            }
        }
    }
    if found.raws.is_empty() {
        found.touches.push(o);
    }
    Some(section::clipped(clip, found, tol))
}

/// The linear `L(x) = g . (x - O) + c` of a cylinder or cone about a sphere centred at `O`
/// on its axis (module docs), `g = s z` along the axis's unit direction `z`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Polar {
    z: Vec3,
    s: f64,
    c: f64,
}

impl Polar {
    fn g(self) -> Vec3 {
        self.z * self.s
    }

    /// `g - sign g_other`, without cancellation where the two axes nearly agree (PF4035).
    ///
    /// The difference of two unit directions `u`, `v` an angle `t` apart is `2 sin(t / 2)`
    /// long and square to `u + v`; formed as `u - v` it keeps what the components' rounding
    /// leaves, and its part along the axes, `1 - cos t`, is all rounding at small angles
    /// (two cylinders of one radius leaning 1e-6: `5e-13` read from components of `1 -
    /// 5e-13`, a quarter of it wrong, which moved their sections' ellipse 3300 mm along its
    /// 2.5e7 mm axis, off both walls). Read instead as `(u + v) x (u x v) / (1 + u . v)`, the
    /// same vector for unit `u`, `v`, every component a product: exact to the rounding of
    /// the angle itself, whatever the lengths' last bits. The axes' scales then add their
    /// own difference along `v`: `s_u u - s_v v = s_u (u - v) + (s_u - s_v) v`.
    fn less(self, other: Self, sign: f64) -> Vec3 {
        let (u, v) = (self.z, other.z * sign);
        let c = u.dot(v);
        let d = if c > 0.0 {
            (u + v).cross(u.cross(v)) / (1.0 + c)
        } else {
            u - v
        };
        d * self.s + v * (self.s - other.s)
    }
}

/// The radius of the sphere about `o`, a point of `r`'s axis, tangent to it along a circle,
/// and its [`Polar`] there; `None` for a sphere or torus, or a cone's point on its apex or
/// past it.
fn inscribed(rev: &Revolution, o: Point3) -> Option<(f64, Polar)> {
    let z = rev.axes.z;
    match rev.form {
        Form::Cylinder { r } => Some((r, Polar { z, s: 1.0, c: 0.0 })),
        Form::Cone { r, k } => {
            let h = (o - rev.axes.o).dot(z);
            let rho_axis = r + k * h;
            if rho_axis <= 0.0 {
                return None;
            }
            let rho = rho_axis / fmath::hypot(k, 1.0);
            // The apex from `o`: at `h = -r / k` on the axis.
            let along = -r / k - h;
            let q = ((along.abs() - rho) * (along.abs() + rho)).sqrt();
            (q > 0.0).then(|| {
                (
                    rho,
                    Polar {
                        z,
                        s: along / q,
                        c: -rho * rho / q,
                    },
                )
            })
        }
        Form::Sphere { .. } | Form::Torus { .. } => None,
    }
}

/// Two cylinders whose axes are not parallel: where the bisecting planes' ellipses are proved
/// within the tolerance of the section ([`crossing::Pair::node`]), those, crossing in two nodes,
/// else the section itself ([`crossing`]). Decided by where the branches run, not by how near the
/// two are to equal: radii `1e-7` apart on axes `3.4e-4` rad apart pass each other 0.08 mm apart,
/// and cut as if they crossed a face there had two sides (PF7179). Pairs that are not nearly equal
/// ([`crossing::Pair::of`]) are the general method's. `nodes` as [`pair`]'s: every step that may still
/// decline the ellipses, their planes, the branch points and the clipping, is behind it.
fn cylinders(
    (a, ae): (&Surface, &Extent2d),
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
    nodes: &mut bool,
) -> Closed<Intersection> {
    let Some(pair) = crossing::Pair::of(ra, rb, tol) else {
        return Closed::General;
    };
    // Owed: the lobes of a node at one side alone. The section's proof has no rate at a node, and
    // `nodal`'s near tee takes the radii's difference only well past the opening. Read as two
    // nodes, the pair builds where the other neck is short beside what it bounds, and is refused
    // on nearly one axis. Nothing bounds how far these ellipses stand from the section.
    let near = pair.node(tol);
    let stored = near.is_none() && (clip.capture()).is_some_and(|c| pair.stored([ra, rb], tol, c));
    if !stored && pair.touches(tol) {
        let answer = miller_goldman((a, ae), [ra, rb], clip, tol);
        *nodes = matches!(answer, Closed::Solved(_));
        return answer;
    }
    if near.is_none() && !stored {
        return crossing::section(&pair, clip, tol).unwrap_or(Closed::General);
    }
    let near = near.unwrap_or(0.0);
    let mut answer = miller_goldman((a, ae), [ra, rb], clip, tol);
    if (near > 0.0 || stored)
        && let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer
    {
        for k in curves {
            k.near = Length::from_mm(near);
            // Read off the ellipse as it is written, whatever its plane, centre and frame were
            // rounded by. A point of the ideal one is on one wall with `|y'| = |y|`, so `d` and the
            // radii's difference at most off the other: rounds of 15 whose axes a rounding parts by
            // `8e-14`, 0.46 rad apart, have branches `2.3e-6` from ellipses on both walls to `1e-12`.
            let off = |w: &Revolution, r: f64| {
                scx_surface::conic_off_wall(&k.curve, (w.axes.o, w.axes.z), Length::from_mm(r))
            };
            k.on_surfaces = match (ra.form, rb.form) {
                (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) => {
                    off(ra, r1).zip(off(rb, r2)).map(|(a, b)| a.max(b))
                }
                _ => None,
            };
            // The section may stand farther off: only the distance from the walls is stated.
            if stored {
                let Some(off) = k.on_surfaces else {
                    return Closed::General;
                };
                k.near = off;
            }
        }
    }
    *nodes = matches!(answer, Closed::Solved(_));
    answer
}

/// The sphere inscribed in `ra` at the axes' common normal, its centre, radius and polar, where `rb`'s is the same
/// within the tolerance: the pairs [`miller_goldman`] takes.
pub(super) fn one_inscribed([ra, rb]: [&Revolution; 2], tol: f64) -> Option<(Point3, f64, Polar)> {
    let (za, zb) = (ra.axes.z, rb.axes.z);
    let w = za.cross(zb);
    let ww = w.dot(w);
    if ww == 0.0 {
        return None;
    }
    // The axes' nearest points.
    let between = rb.axes.o - ra.axes.o;
    let o = ra.axes.o + za * (between.dot(zb.cross(w)) / ww);
    let ob = rb.axes.o + zb * (between.dot(za.cross(w)) / ww);
    let ((rho, la), (rho_b, _)) = (inscribed(ra, o)?, inscribed(rb, ob)?);
    // The sections lie on `a` and within the move of `b`: a move at the tolerance itself
    // leaves them that far from `b` plus the rounding of evaluating them, past its reach,
    // so the move must clear the tolerance by that rounding (one place or two at the
    // boundary is the general path's).
    let rounding = 16.0 * f64::EPSILON * (o.to_vec().length() + ra.reach + rb.reach);
    let past = o.distance(ob) + (rho - rho_b).abs() > tol - rounding;
    (!past).then_some((o, rho, la))
}

/// Two cylinders or cones sharing an inscribed sphere within the tolerance: `a`'s sections
/// by the planes `L_a = +- L_b`, cut at the branch points.
fn miller_goldman(
    (a, ae): (&Surface, &Extent2d),
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let Some((o, rho, la)) = one_inscribed([ra, rb], tol) else {
        return Closed::General;
    };
    let zb = rb.axes.z;
    // `b` moved onto `o` with the sphere's radius: its polar there.
    let lb = match rb.form {
        Form::Cylinder { .. } => Polar {
            z: zb,
            s: 1.0,
            c: 0.0,
        },
        Form::Cone { r, k } => {
            let along = (zb * (-r / k) + (rb.axes.o - o)).dot(zb);
            let q = ((along.abs() - rho) * (along.abs() + rho)).sqrt();
            if q.is_nan() || q <= 0.0 {
                return Closed::General;
            }
            Polar {
                z: zb,
                s: along / q,
                c: -rho * rho / q,
            }
        }
        Form::Sphere { .. } | Form::Torus { .. } => return Closed::General,
    };
    // The farthest a point of `a`'s extent lies from `o`.
    let reach = o.distance(ra.axes.o) + ra.reach;
    let mut found = Found::default();
    for sign in [1.0, -1.0] {
        let m = la.less(lb, sign);
        let h = la.c - lb.c * sign;
        let ml = m.length();
        if ml * reach <= tol {
            // `L_a -+ L_b` is all but constant over the extent: apart, or no plane.
            if h.abs() > tol + ml * reach {
                continue;
            }
            return Closed::General;
        }
        let n = m / ml;
        let p0 = o - n * (h / ml);
        let solved = match a {
            Surface::Cylinder(k) => section::cylinder_exact(k, ae, n, p0, tol, &mut found),
            Surface::Cone(k) => section::cone(k, ae, n, p0, tol, &mut found),
            _ => None,
        };
        if solved.is_none() {
            return Closed::General;
        }
    }
    if !found.touches.is_empty() || found.raws.iter().any(|r| r.contact == Tangent) {
        return Closed::General;
    }
    // The branch points: where the circles of contact meet, on the line of their planes.
    let (ga, gb) = (la.g(), lb.g());
    let cw = ga.cross(gb);
    let cc = cw.dot(cw);
    if cc == 0.0 {
        return Closed::General;
    }
    let y0 = (gb.cross(cw) * -la.c + cw.cross(ga) * -lb.c) / cc;
    let near = y0.length();
    let half = ((rho - near) * (rho + near)).max(0.0).sqrt();
    if near - rho > tol {
        // The circles of contact miss: two conics apart.
    } else if near > rho || 2.0 * half <= tol {
        // They touch within the tolerance: the surfaces touch along a generator there
        // (one plane runs along `a`'s), which the sections' depth rule does not measure.
        return Closed::General;
    } else {
        let along = cw / cc.sqrt();
        for side in [1.0, -1.0] {
            found.branches.push(o + y0 + along * (side * half));
        }
    }
    section::clipped(clip, found, tol)
}
