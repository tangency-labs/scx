// Written for solidcorex. Apache-2.0.
//! A corner of an edge's curve at a knot (test 8) that its two faces themselves turn (#3219).
//!
//! Where a face's net has a full knot line its normal may jump, and the crossing with another face
//! turns there by what the two normals beside the line say, however small the jump: a rim that runs
//! low over a slight crease turns by many times the crease's own angle. So the corner is judged by
//! the directions the faces give at the place where the crossing turns, and not by whether a
//! surface's check calls the line a crease.
//!
//! **The rule.** `C` is the edge's curve, `t` the knot, `a` the edge's accuracy (as in
//! [`round`](super::round), no more than the body's resolution). The faces turn the corner
//! ([`Turned::Faces`]) where
//!
//! 1. a full knot line of one face and the other face have a common place `X`, proved to be there
//!    and to lie within `r` of `C(t)`. `r` is how far beside its place a corner of this turn can
//!    stand along an arm on a curve that is within `a` of the crossing: `a` over the sine of the
//!    turn (`a` itself from a right angle up); or what the rounding of the stored numbers moves `X`
//!    by (twice that over the sine at which the line meets the face), where that is more. It is
//!    never more than the body's resolution, within which two places are one. So `r` is each knot
//!    line's own;
//! 2. on each side of the corner the crossing has an arm at `X`: the full knot lines through a
//!    small box about `X` ([`FINE`]) cut each face into sectors, in a sector of the one and a
//!    sector of the other the crossing runs along `d = n x m`, `n` and `m` the normals there, and
//!    `d` heads into both.
//!    Any line through the box may be the one that turns the crossing, and which of them does is not
//!    asked. So each is proved to have its common place with the other face within the least `r` of
//!    them all: a line that the face runs straight over lends a crease beside it neither its place
//!    nor its `r`. The sectors' own corners on the two faces are proved to lie together, and each
//!    within that least `r` of `C(t)`;
//! 3. the curve's tangent on that side is within a tenth of a degree of `d`; and the two sides have
//!    two different pairs of sectors.
//!
//! What is left of the turn is then a fifth of a degree at the most, and test 8 allows a curve one
//! degree: so nothing is said of how far the turn of a curve may stray that is within `a`.
//!
//! They do not ([`Turned::Not`]), and the corner is the edge's own fault, where no full knot line
//! comes within `r` of `C(t)`; or where each that does is proved to meet the other face nowhere
//! near, or to have its one common place further than `r` from `C(t)`, or arms there that are not
//! the curve's. Everything else is not settled ([`Turned::Open`]), and the check says so.
//!
//! **Whose each length is.** Of the corner, and the same for every line: the edge's accuracy and the
//! rounding at its place, the sine of the curve's turn, so `a` over it, and the size of the box about
//! `X` ([`Corner`]). Of one line: the sine at which it meets the other face, so the rounding over it,
//! so `r` ([`Line::near`], from [`Face::near`]); and its common place. A line's `r` is read for its own
//! common place, for the search of the two surfaces for that, and for a seam that is such a line.
//! Of the box: the least `r` of its lines, and that holds for everything proved in it.
//!
//! **Basis.** Enclosures throughout. `X` is a zero of the knot line's point less the other face's,
//! by an interval Newton step (Krawczyk's) over a box of the three parameters: a step that ends
//! inside its box proves one zero there and no other, one that ends outside proves none. Over a
//! crease the partials' hull is of both sides, which the step allows. The readings that place the
//! first box decide nothing. For a [`Turned::Not`] the box holds every parameter whose point may
//! lie within `r` of `C(t)`, found by halving the whole knot line and the whole face. Two things
//! are readings: the two sines in `r`, at the feet; and that a closed net has no crease on its
//! seam, by the normals of its two ends at the foot.
//!
//! Not asked, so that the finding stays: an edge with other than two uses, and one further from its
//! faces at `t` than it is recorded.
//!
//! **Work.** Paid before it is done, with the stop asked each time: a unit when the question is
//! put, one for each different knot looked at, and for each enclosure what the surface says its
//! partials cost there.

use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::sin;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::one_to_one::Halted;

use super::{full_lines, full_runs, near_line, pay};
use crate::knee::{Foot, feet};

/// The most a tangent may stray from its faces' direction, as a sine: a tenth of the degree that
/// test 8 allows a curve.
const MOST_STRAY: f64 = 1.745e-3;

/// The size of the box about `X` in which lines count as meeting there, as a part of `a`.
const FINE: f64 = 1.0 / 64.0;

/// The most pieces of a net one sector is read from: knots that crowd in its box are not worth
/// more.
const MOST_PIECES: usize = 16;

/// The most boxes a knot line, or a face, is halved into in search of its part near the corner.
const MOST_BOXES: usize = 1024;

/// The most Newton steps: each at least halves the box or is the last.
const MOST_STEPS: usize = 8;

const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];

/// Whose a corner is (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Turned {
    /// The two faces', proved.
    Faces,
    /// The edge's own, proved.
    Not,
    /// Neither is proved.
    Open,
}

/// The corner: where the curve is, the size of the box about `X`, and the curve's direction away
/// from the corner before it and after it. How near `X` must be is no part of it: that is each
/// line's own ([`Line::near`]).
struct Corner {
    place: Vec3<Ivl>,
    fine: f64,
    away: [Vec3<Ivl>; 2],
}

/// A face at the corner: its foot, and for its knot lines of each axis how near the corner their
/// common place with the other face must be, mm.
#[derive(Clone, Copy)]
struct Face<'a> {
    foot: Foot<'a>,
    near: [f64; 2],
}

impl<'a> Face<'a> {
    /// Its line at `knot` of `axis`.
    fn line(&self, axis: ParamAxis, knot: f64) -> Line<'a> {
        let [u, v] = self.near;
        Line {
            surface: self.foot.surface,
            axis,
            knot,
            near: if axis == ParamAxis::U { u } else { v },
        }
    }

    /// Its lines that cut `sectors`, by axis.
    fn lines(&self, sectors: &Sectors<'_>) -> [Option<Line<'a>>; 2] {
        let [u, v] = sectors.lines;
        [
            u.map(|knot| self.line(ParamAxis::U, knot)),
            v.map(|knot| self.line(ParamAxis::V, knot)),
        ]
    }
}

/// A full knot line of a surface.
#[derive(Clone, Copy)]
struct Line<'a> {
    surface: &'a Surface,
    axis: ParamAxis,
    knot: f64,
    /// `r` of the module docs: how near the corner this line's common place must be, mm.
    near: f64,
}

impl Line<'_> {
    /// The parameters of its part `over`.
    fn part(&self, over: Ivl) -> Option<Extent2d> {
        let k = self.knot;
        match self.axis {
            ParamAxis::U => Extent2d::from_bounds(k, over.lo, k, over.hi),
            ParamAxis::V => Extent2d::from_bounds(over.lo, k, over.hi, k),
        }
    }

    /// The parameters of its place `w` as ranges.
    fn at(&self, w: Ivl) -> [Ivl; 2] {
        match self.axis {
            ParamAxis::U => [Ivl::from(self.knot), w],
            ParamAxis::V => [w, Ivl::from(self.knot)],
        }
    }
}

/// A line's common places with the other surface over a box of `(w, u, v)`: `w` along the line, `u`
/// and `v` on the surface.
enum Met {
    /// One, in this box.
    At([Ivl; 3]),
    Nowhere,
    Open,
}

/// A line's answer: whose the corner is as far as this line goes, and where `X` is if near.
type Answer = (Turned, Option<Vec3<Ivl>>);

/// Whose the corner of `edge`'s curve at its knot `at` is, on a body of resolution `res`, mm
/// (module docs).
///
/// # Errors
///
/// [`Halted`], before the work that `budget` cannot pay for or once `stop` is set: no answer.
pub(crate) fn turned_by_faces(
    edge: Edge<'_>,
    at: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, Halted> {
    pay(1, budget, stop)?;
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(Turned::Not);
    };
    let Curve::Nurbs(own) = curve else {
        return Ok(Turned::Not);
    };
    let Some(([a, b], acc)) = feet(edge, at) else {
        return Ok(Turned::Not);
    };
    let lines = [
        lines_of(a.surface, budget, stop)?,
        lines_of(b.surface, budget, stop)?,
    ];
    let rounding = rounding_of_copies(curve.point(at).max_dimension()).mm();
    let slack = acc.max(rounding).min(res);
    let [(place, before), (_, after)] = [Approach::Below, Approach::Above].map(|side| {
        let (p, [d]) = own.jet_over::<Ivl, 1>(Ivl::from(at), side);
        (Vec3::from(p), Vec3::from(d))
    });
    let away = [-before, after];
    // how far beside its place a corner of this turn can stand on a curve within `slack`
    let sine = match middle(before).angle_between(middle(after)) {
        Ok(turn) => sin(turn.min(core::f64::consts::FRAC_PI_2)),
        Err(_) => 1.0,
    };
    let beside_by = slack / sine;
    let corner = Corner {
        place,
        fine: rounding.max(FINE * slack),
        away,
    };
    let near = |foot: Foot<'_>, other: Foot<'_>| {
        AXES.map(|axis| {
            let moved = 2.0 * rounding / slant(foot, other, axis);
            beside_by.max(moved).min(res)
        })
    };
    let (near_a, near_b) = (near(a, b), near(b, a));
    let a = Face {
        foot: a,
        near: near_a,
    };
    let b = Face {
        foot: b,
        near: near_b,
    };
    let ways = [(a, b, &lines[0]), (b, a, &lines[1])];
    // the lines beside the feet first: one proof is enough
    for (on, by, lines) in ways {
        for (axis, knots) in AXES.into_iter().zip(lines) {
            for knot in beside(knots, foot_on(on.foot, axis)).into_iter().flatten() {
                if turns_beside(on.line(axis, knot), [on, by], &corner, budget, stop)? {
                    return Ok(Turned::Faces);
                }
            }
        }
    }
    let mut open = false;
    let mut first: Option<Vec3<Ivl>> = None;
    for (on, by, lines) in ways {
        for (axis, knots) in AXES.into_iter().zip(lines) {
            for &knot in knots {
                let line = on.line(axis, knot);
                let (turned, place) = turns_anywhere(line, [on, by], &corner, budget, stop)?;
                match turned {
                    Turned::Faces => return Ok(Turned::Faces),
                    Turned::Open => open = true,
                    Turned::Not => {}
                }
                // the crossing may turn at two places near the corner, and the curve once for both
                if let Some(p) = place {
                    let q = *first.get_or_insert(p);
                    open = open || length(p - q).hi > 8.0 * corner.fine;
                }
            }
        }
        open = open || seam_turns(on, &corner, budget, stop)?;
    }
    Ok(if open { Turned::Open } else { Turned::Not })
}

/// The full knot lines of `surface`'s net, by axis; none without a net.
fn lines_of(surface: &Surface, budget: &mut Budget, stop: &Stop) -> Result<[Vec<f64>; 2], Halted> {
    let Some(net) = surface.net() else {
        return Ok([vec![], vec![]]);
    };
    Ok([
        full_lines(net, ParamAxis::U, budget, stop)?,
        full_lines(net, ParamAxis::V, budget, stop)?,
    ])
}

fn foot_on(foot: Foot<'_>, axis: ParamAxis) -> f64 {
    match axis {
        ParamAxis::U => foot.uv.x,
        ParamAxis::V => foot.uv.y,
    }
}

/// The sine of the angle at which the knot lines of `axis` of `on`'s surface meet `by`'s, at the
/// feet: a reading. A rounding of either surface moves their common place by that over it.
fn slant(on: Foot<'_>, by: Foot<'_>, axis: ParamAxis) -> f64 {
    let sides = [Approach::Below, Approach::Above];
    let jet = on.surface.jet::<1>(on.uv, [Approach::Below; 2]);
    let along = match axis {
        ParamAxis::U => jet.get(0, 1),
        ParamAxis::V => jet.get(1, 0),
    };
    let Some(along) = along.and_then(Vec3::normalized) else {
        return 1.0;
    };
    let sines = sides.map(|side| by.surface.normal(by.uv, [side; 2]));
    let least = (sines.into_iter().flatten())
        .map(|n| n.as_vec().dot(along.as_vec()).abs())
        .fold(1.0, f64::min);
    // (a line in the surface: as far as the caller lets it)
    least.max(f64::MIN_POSITIVE)
}

/// The last of the increasing `knots` up to `t` and the first past it.
fn beside(knots: &[f64], t: f64) -> [Option<f64>; 2] {
    let i = knots.partition_point(|&k| k <= t);
    [
        i.checked_sub(1).and_then(|i| knots.get(i)).copied(),
        knots.get(i).copied(),
    ]
}

/// Whether the crossing is proved to turn the corner where `line`, of the first of the faces,
/// meets the second, looked for from the feet.
fn turns_beside(
    line: Line<'_>,
    faces: [Face<'_>; 2],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    // a bounded number of readings
    pay(2, budget, stop)?;
    let [on, by] = faces.map(|f| f.foot);
    let Some((w, uv)) = near_line(on, by, line.axis, line.knot, corner.fine) else {
        return Ok(false);
    };
    let at = line.at(Ivl::from(w)).map(|x| x.lo);
    let Some([u, v]) = reach(line.surface, at, corner.fine) else {
        return Ok(false);
    };
    let along = if line.axis == ParamAxis::U { v } else { u };
    let Some([u, v]) = reach(by.surface, [uv.x, uv.y], corner.fine) else {
        return Ok(false);
    };
    let about = |x: f64, r: f64| Ivl::new(x - r, x + r);
    let over = [about(w, along), about(uv.x, u), about(uv.y, v)];
    let Met::At(x) = meets(line, by.surface, over, budget, stop)? else {
        return Ok(false);
    };
    Ok(judge(line, faces, x, corner, budget, stop)?.0 == Turned::Faces)
}

/// How far in each parameter of `surface` at `uv` its points within `far` reach, as its partials
/// there read, doubled.
fn reach(surface: &Surface, uv: [f64; 2], far: f64) -> Option<[f64; 2]> {
    let mut wide = [0.0_f64; 2];
    for side in [Approach::Below, Approach::Above] {
        let jet = surface.jet::<1>(Point2::new(uv[0], uv[1]), [side; 2]);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let area = su.cross(sv).length();
        for (w, other) in wide.iter_mut().zip([sv, su]) {
            *w = w.max(2.0 * far * other.length() / area);
        }
    }
    // the parameter's own rounding
    let [u, v] = uv;
    let [p, q] = wide;
    let wide = [
        p + 4.0 * f64::EPSILON * u.abs(),
        q + 4.0 * f64::EPSILON * v.abs(),
    ];
    wide.iter().all(|w| w.is_finite()).then_some(wide)
}

/// Whose the corner is as far as `line`, of the first of the faces, goes, over all of it and all of
/// the second's surface.
fn turns_anywhere(
    line: Line<'_>,
    faces: [Face<'_>; 2],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Answer, Halted> {
    let open = Ok((Turned::Open, None));
    let away = Ok((Turned::Not, None));
    let by = faces[1].foot;
    let other = match line.axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let Some(net) = line.surface.net() else {
        return open;
    };
    let ends = net.knot_vector(other).domain();
    let whole = line.part(Ivl::new(ends.min(), ends.max()));
    let along = match near_part(line.surface, whole, corner, line.near, budget, stop)? {
        Near::Nowhere => return away,
        Near::Open => return open,
        Near::In(e) if line.axis == ParamAxis::U => Ivl::new(e.min().y, e.max().y),
        Near::In(e) => Ivl::new(e.min().x, e.max().x),
    };
    let whole = whole_of(by, corner, line.near);
    let [u, v] = match near_part(by.surface, whole, corner, line.near, budget, stop)? {
        Near::Nowhere => return away,
        Near::Open => return open,
        Near::In(e) => [
            Ivl::new(e.min().x, e.max().x),
            Ivl::new(e.min().y, e.max().y),
        ],
    };
    // a zero on the rim of the box is inside a wider one
    let wider = |x: Ivl| {
        let r = 0.25 * (x.hi - x.lo) + 4.0 * f64::EPSILON * x.mag();
        Ivl::new(x.lo - r, x.hi + r)
    };
    match meets(line, by.surface, [along, u, v].map(wider), budget, stop)? {
        Met::Nowhere => away,
        Met::Open => open,
        Met::At(x) => judge(line, faces, x, corner, budget, stop),
    }
}

/// The parameters of `foot`'s surface in which its points within `far` of the corner are looked for: all of
/// them, a period about the foot. `None` where they have no end.
fn whole_of(foot: Foot<'_>, corner: &Corner, far: f64) -> Option<Extent2d> {
    let surface = foot.surface;
    let domain = surface.domain();
    let [x, y, z] = corner.place.to_array();
    let place =
        Extent3d::from_corners(Point3::new(x.lo, y.lo, z.lo), Point3::new(x.hi, y.hi, z.hi))?;
    let of = surface.foot_over(&place, far);
    let range = |d: ParamDomain, t: f64, foot: Option<Ivl>| {
        if let Some(p) = d.period() {
            return Some((t - 0.5 * p, t + 0.5 * p));
        }
        if let Some(f) = foot {
            return Some((f.lo, f.hi));
        }
        match d {
            ParamDomain::Bounded(e) => Some((e.min(), e.max())),
            _ => None,
        }
    };
    let (u0, u1) = range(domain.u, foot.uv.x, of[0])?;
    let (v0, v1) = range(domain.v, foot.uv.y, of[1])?;
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// The part of a surface near the corner.
enum Near {
    In(Extent2d),
    Nowhere,
    Open,
}

/// A box of the parameters in `whole` whose points on `surface` may lie within `far` of the
/// corner: `whole` halved, and what is proved further off left out.
fn near_part(
    surface: &Surface,
    whole: Option<Extent2d>,
    corner: &Corner,
    far: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Near, Halted> {
    let Some(whole) = whole else {
        return Ok(Near::Open);
    };
    let mut left = vec![whole];
    let mut held: Option<Extent2d> = None;
    let mut read = 0;
    while let Some(part) = left.pop() {
        read += 1;
        if read > MOST_BOXES {
            return Ok(Near::Open);
        }
        let Some(at) = place_over(surface, part, budget, stop)? else {
            return Ok(Near::Open);
        };
        if length(at - corner.place).lo > far {
            continue;
        }
        let (lo, hi) = (part.min(), part.max());
        let wide = |a: f64, b: f64| Extent2d::from_bounds(lo.x, lo.y, a, b);
        let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let halves = [
            (lo.x < mx && mx < hi.x)
                .then(|| (wide(mx, hi.y), Extent2d::from_bounds(mx, lo.y, hi.x, hi.y))),
            (lo.y < my && my < hi.y)
                .then(|| (wide(hi.x, my), Extent2d::from_bounds(lo.x, my, hi.x, hi.y))),
        ];
        let small = at.to_array().iter().all(|x| x.hi - x.lo <= far);
        // the direction in which the surface runs further, by way of the middle: a whole turn ends
        // where it begins
        let at = |x: f64, y: f64| surface.point(Point2::new(x, y));
        let mid = at(mx, my);
        let pu = at(lo.x, my).distance(mid) + mid.distance(at(hi.x, my));
        let pv = at(mx, lo.y).distance(mid) + mid.distance(at(mx, hi.y));
        let cut = match halves {
            _ if small => None,
            [Some(u), Some(v)] => Some(if pu >= pv { u } else { v }),
            [u, v] => u.or(v),
        };
        if let Some((Some(a), Some(b))) = cut {
            left.extend([a, b]);
        } else {
            held = Some(held.map_or(part, |h| h.union(part)));
        }
    }
    Ok(held.map_or(Near::Nowhere, Near::In))
}

/// Where the points of `surface` over `part` are; `None` where it has no enclosure.
fn place_over(
    surface: &Surface,
    part: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3<Ivl>>, Halted> {
    price(surface, part, budget, stop)?;
    Ok(surface.box_over(part).map(|b| {
        let (lo, hi) = (b.min(), b.max());
        Vec3::new(
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        )
    }))
}

/// Pays for one enclosure of `surface` over `part`.
fn price(
    surface: &Surface,
    part: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Halted> {
    let units = usize::try_from(surface.partials_units(part)).unwrap_or(usize::MAX);
    pay(units.max(1), budget, stop)
}

fn length(v: Vec3<Ivl>) -> Ivl {
    let [x, y, z] = v.to_array().map(Ivl::square);
    (x + y + z).sqrt()
}

/// The common places of `line` and `by` over the box `over` (module docs, the basis).
fn meets(
    line: Line<'_>,
    by: &Surface,
    mut over: [Ivl; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Met, Halted> {
    let mut proved = false;
    for _ in 0..MOST_STEPS {
        let open = Ok(if proved { Met::At(over) } else { Met::Open });
        let at = over.map(Ivl::mid);
        let [w, u, v] = at;
        let point = |x: f64, y: f64| Extent2d::from_bounds(x, y, x, y);
        let [x, y] = line.at(Ivl::from(w)).map(|x| x.lo);
        let (Some(here), Some(there), Some(on), Some(off)) = (
            point(x, y),
            point(u, v),
            line.part(over[0]),
            Extent2d::from_bounds(over[1].lo, over[2].lo, over[1].hi, over[2].hi),
        ) else {
            return open;
        };
        let Some(p) = place_over(line.surface, here, budget, stop)? else {
            return open;
        };
        let Some(q) = place_over(by, there, budget, stop)? else {
            return open;
        };
        price(line.surface, on, budget, stop)?;
        price(by, off, budget, stop)?;
        let (Some((su, sv)), Some((tu, tv))) =
            (line.surface.partials_over(on), by.partials_over(off))
        else {
            return open;
        };
        let along = if line.axis == ParamAxis::U { sv } else { su };
        let columns = [along, -tu, -tv];
        let Some(rows) = near_inverse(columns.map(middle)) else {
            return open;
        };
        // K = x - Y F(x) + (I - Y J)(box - x)
        let gap = p - q;
        let mut next = over;
        let (mut inside, mut nowhere, mut finite) = (true, false, true);
        for (i, (row, next)) in rows.iter().zip(&mut next).enumerate() {
            let mut k = -row.dot(gap);
            for (j, ((column, over), x)) in columns.iter().zip(over).zip(at).enumerate() {
                let unit = Ivl::from(if i == j { 1.0 } else { 0.0 });
                k = k + (unit - row.dot(*column)) * (over - Ivl::from(x));
                if i == j {
                    k = k + Ivl::from(x);
                }
            }
            finite &= k.lo.is_finite() && k.hi.is_finite();
            inside &= next.lo < k.lo && k.hi < next.hi;
            nowhere |= k.hi < next.lo || next.hi < k.lo;
            *next = Ivl::new(k.lo.max(next.lo), k.hi.min(next.hi).max(k.lo.max(next.lo)));
        }
        if !finite {
            return open;
        }
        if nowhere {
            return Ok(Met::Nowhere);
        }
        proved |= inside;
        let shrank = next
            .iter()
            .zip(over)
            .any(|(n, o)| n.hi - n.lo < 0.5 * (o.hi - o.lo));
        over = next;
        if !shrank {
            break;
        }
    }
    Ok(if proved { Met::At(over) } else { Met::Open })
}

fn middle(v: Vec3<Ivl>) -> Vec3 {
    let [x, y, z] = v.to_array().map(Ivl::mid);
    Vec3::new(x, y, z)
}

/// The rows of about the inverse of the matrix of the columns `a`, `b` and `c`; `None` where it
/// has none.
fn near_inverse([a, b, c]: [Vec3; 3]) -> Option<[Vec3<Ivl>; 3]> {
    let det = a.dot(b.cross(c));
    let rows = [b.cross(c), c.cross(a), a.cross(b)].map(|r| r / det);
    (rows.iter().all(|r| r.is_finite()))
        .then(|| rows.map(|r| Vec3::new(Ivl::from(r.x), Ivl::from(r.y), Ivl::from(r.z))))
}

/// Whose the corner is with the common place of `line`, of the first of the faces, and the second in
/// the box `x`, and that place if it may be near.
fn judge(
    line: Line<'_>,
    [on, by]: [Face<'_>; 2],
    x: [Ivl; 3],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Answer, Halted> {
    let [w, u, v] = x;
    let Some(part) = line.part(w) else {
        return Ok((Turned::Open, None));
    };
    let Some(place) = place_over(line.surface, part, budget, stop)? else {
        return Ok((Turned::Open, None));
    };
    let off = length(place - corner.place);
    if off.lo > line.near {
        return Ok((Turned::Not, None));
    }
    let open = Ok((Turned::Open, Some(place)));
    // (written to accept: a NaN fails)
    let near = off.hi <= line.near;
    if !near {
        return open;
    }
    let Some(mine) = sectors(line.surface, line.at(w), corner.fine, budget, stop)? else {
        return open;
    };
    let Some(its) = sectors(by.foot.surface, [u, v], corner.fine, budget, stop)? else {
        return open;
    };
    // any line in the box may be the one that turns the crossing: what is proved here holds for the
    // one of them that must be nearest
    let (ours, theirs) = (on.lines(&mine), by.lines(&its));
    let least = (ours.iter().chain(&theirs).flatten()).fold(line.near, |r, l| r.min(l.near));
    // the sectors' corners lie together, and near
    let Some(p) = place_over(line.surface, mine.corner, budget, stop)? else {
        return open;
    };
    let Some(q) = place_over(by.foot.surface, its.corner, budget, stop)? else {
        return open;
    };
    // (`X` itself is known no nearer than its box)
    let wide = (place.to_array().into_iter()).fold(0.0, |w: f64, x| w.max(x.hi - x.lo));
    let near = |p: Vec3<Ivl>| length(p - corner.place).hi <= least;
    let together = length(p - q).hi <= 4.0 * corner.fine + 2.0 * wide && near(p) && near(q);
    if !together {
        return open;
    }
    // each line, `line` among them, has its own common place, and near
    for (lines, [from, to]) in [(ours, [&mine, &its]), (theirs, [&its, &mine])] {
        for further in lines.into_iter().flatten() {
            let Some(p) = met_in_box(further, [from, to], corner, budget, stop)? else {
                return open;
            };
            if !near(p) {
                return open;
            }
        }
    }
    let sides = corner.away.map(|away| {
        let mut all = Vec::new();
        for n in &mine.all {
            for m in &its.all {
                all.push(explains(n, m, away));
            }
        }
        all
    });
    let [before, after] = &sides;
    let mut may = false;
    for (i, a) in before.iter().enumerate() {
        for (j, b) in after.iter().enumerate() {
            if i == j || *a == Some(false) || *b == Some(false) {
                continue;
            }
            if *a == Some(true) && *b == Some(true) {
                return Ok((Turned::Faces, Some(place)));
            }
            may = true;
        }
    }
    let turned = if may { Turned::Open } else { Turned::Not };
    Ok((turned, Some(place)))
}

/// The common place of `line` and the other face, where it is proved that there is one and no other
/// all over the box of the sectors of the two, the line's own first.
fn met_in_box(
    line: Line<'_>,
    [on, by]: [&Sectors<'_>; 2],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3<Ivl>>, Halted> {
    // a bounded number of readings
    pay(1, budget, stop)?;
    // wider than the sectors: a step proves a place only well inside its box
    let wider = |s: &Sectors<'_>| {
        let at = s.corner.min();
        let [u, v] = reach(s.surface, [at.x, at.y], 8.0 * corner.fine)?;
        let about = Extent2d::from_bounds(at.x - u, at.y - v, at.x + u, at.y + v)?;
        Some(about.union(s.over))
    };
    let (Some(on), Some(off)) = (wider(on), wider(by)) else {
        return Ok(None);
    };
    let [[ou, ov], [u, v]] = [on, off].map(|e| {
        let (lo, hi) = (e.min(), e.max());
        [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)]
    });
    let along = if line.axis == ParamAxis::U { ov } else { ou };
    let over = [along, u, v];
    let Met::At([w, ..]) = meets(line, by.surface, over, budget, stop)? else {
        return Ok(None);
    };
    let Some(part) = line.part(w) else {
        return Ok(None);
    };
    place_over(line.surface, part, budget, stop)
}

/// A part of a face beside the corner: the face's normal there, up to a positive factor, and
/// for each knot line it ends on, `inward`: a vector whose product with a direction in the face is
/// positive where that direction heads into it.
struct Sector {
    normal: Vec3<Ivl>,
    inward: Vec<Vec3<Ivl>>,
}

/// The sectors of a face's surface, the parameters they cover, and those where they meet: on the
/// lines between them.
struct Sectors<'a> {
    surface: &'a Surface,
    all: Vec<Sector>,
    over: Extent2d,
    corner: Extent2d,
    /// The lines, by axis.
    lines: [Option<f64>; 2],
}

/// Whether the crossing of the faces in the sectors `n` and `m` runs from the corner into both, and
/// within [`MOST_STRAY`] of `away`; `None` where the enclosures do not tell.
fn explains(n: &Sector, m: &Sector, away: Vec3<Ivl>) -> Option<bool> {
    let d = n.normal.cross(m.normal);
    let along = d.dot(away);
    let aside = length(d.cross(away));
    if aside.lo > MOST_STRAY * along.mag() {
        return Some(false);
    }
    let d = if along.lo > 0.0 {
        d
    } else if along.hi < 0.0 {
        -d
    } else {
        return None;
    };
    let mut into = (n.inward.iter().chain(&m.inward)).map(|&v| v.dot(d));
    if into.clone().any(|x| x.hi <= 0.0) {
        return Some(false);
    }
    // `along` is of one sign: `mig` is its nearer end
    let proved = aside.hi <= MOST_STRAY * along.mig() && into.all(|x| x.lo > 0.0);
    proved.then_some(true)
}

/// The sectors of `surface` about its place in the box `at`, over the box and `fine` more to every
/// side (module docs): one where no full knot line passes; `None` where they cannot be told.
fn sectors<'a>(
    surface: &'a Surface,
    at: [Ivl; 2],
    fine: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sectors<'a>>, Halted> {
    let middle = at.map(Ivl::mid);
    let Some(wide) = reach(surface, middle, fine) else {
        return Ok(None);
    };
    let mut cuts: [Vec<f64>; 2] = [vec![], vec![]];
    let mut meet = middle;
    let mut whole = at;
    let mut lines = [None; 2];
    for (((((cut, meet), line), x), w), axis) in (cuts.iter_mut().zip(&mut meet).zip(&mut lines))
        .zip(&mut whole)
        .zip(wide)
        .zip(AXES)
    {
        let (lo, hi) = (x.lo - w, x.hi + w);
        *x = Ivl::new(lo, hi);
        cut.push(lo);
        if let Some(net) = surface.net() {
            let ends = net.knot_vector(axis).domain();
            let inside = ends.min() <= lo && hi <= ends.max();
            if !inside {
                return Ok(None);
            }
            let knots = net.knots(axis);
            let met = knots.partition_point(|&k| k <= lo)..knots.partition_point(|&k| k < hi);
            let met = knots.get(met).unwrap_or_default();
            for k in full_runs(met, net.degree(axis), budget, stop)? {
                // two lines nearer to one another than the edge is known
                if cut.len() > 1 {
                    return Ok(None);
                }
                cut.push(k);
                *meet = k;
                *line = Some(k);
            }
        }
        cut.push(hi);
    }
    let [x, y] = meet;
    let [u, v] = whole;
    let (Some(corner), Some(whole)) = (
        Extent2d::from_bounds(x, y, x, y),
        Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi),
    ) else {
        return Ok(None);
    };
    let [us, vs] = &cuts;
    let mut all = Vec::new();
    for (i, u) in us.windows(2).enumerate() {
        for (j, v) in vs.windows(2).enumerate() {
            let ([u0, u1], [v0, v1]) = (u, v) else {
                return Ok(None);
            };
            let Some(over) = Extent2d::from_bounds(*u0, *v0, *u1, *v1) else {
                return Ok(None);
            };
            // the normal, and the partials
            let Some(pieces) = surface.normal_pieces(over, MOST_PIECES) else {
                return Ok(None);
            };
            pay(2 * pieces, budget, stop)?;
            let Some(normal) = surface.normal_direction_over(over) else {
                return Ok(None);
            };
            let mut inward = Vec::new();
            if us.len() > 2 || vs.len() > 2 {
                let Some((su, sv)) = surface.partials_over(over) else {
                    return Ok(None);
                };
                // of `d = p S_u + q S_v`: `p = d . (S_v x n) / n . n`, `q = d . (n x S_u) / n . n`
                if us.len() > 2 {
                    let up = sv.cross(normal);
                    inward.push(if i == 0 { -up } else { up });
                }
                if vs.len() > 2 {
                    let up = normal.cross(su);
                    inward.push(if j == 0 { -up } else { up });
                }
            }
            all.push(Sector { normal, inward });
        }
    }
    Ok(Some(Sectors {
        surface,
        all,
        over: whole,
        corner,
        lines,
    }))
}

/// Whether a closed net of `face` may crease on its seam near the corner: a reading of
/// its two ends at the foot's other parameter. A seam is a line of its axis, and as near as one.
fn seam_turns(
    face: Face<'_>,
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let foot = face.foot;
    let Some(net) = foot.surface.net() else {
        return Ok(false);
    };
    pay(4, budget, stop)?;
    let place = middle(corner.place);
    Ok(AXES.into_iter().zip(face.near).any(|(axis, near)| {
        let ends = net.knot_vector(axis).domain();
        let at = |t: f64| match axis {
            ParamAxis::U => Point2::new(t, foot.uv.y),
            ParamAxis::V => Point2::new(foot.uv.x, t),
        };
        let [p, q] = [ends.min(), ends.max()].map(|t| foot.surface.point(at(t)));
        if p.distance(q) > near || (p - Point3::ORIGIN - place).length() > 4.0 * near {
            return false;
        }
        let normal = |t: f64, side: Approach| foot.surface.normal(at(t), [side; 2]);
        let (Some(n), Some(m)) = (
            normal(ends.min(), Approach::Above),
            normal(ends.max(), Approach::Below),
        ) else {
            return true;
        };
        let turn = n.as_vec().cross(m.as_vec()).length();
        // (written to accept: a NaN turns)
        let smooth = turn <= 1e-9;
        !smooth
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::one_to_one::Halted;
    use scx_surface::{Cylinder, Surface};

    use super::{Corner, FINE, Near, near_part, sectors, whole_of};
    use crate::knee::Foot;

    /// The roof `z = -|x|` with full knot lines at `xs` between -1 and 1.
    fn roof(xs: &[f64]) -> Surface {
        let mut knots = vec![-1.0, -1.0];
        knots.extend(xs);
        knots.extend([1.0, 1.0]);
        let rows = (knots.iter().skip(1).take(xs.len() + 2))
            .flat_map(|&x| [[x, 0.0, -x.abs()], [x, 1.0, -x.abs()]])
            .collect();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(xs.len() + 2, 2, rows).unwrap();
        let along = KnotVector::new(1, knots).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(along, across, net, None).unwrap(),
        ))
    }

    /// The sectors about the roof's place at `x`, if they are told, and what they cost.
    fn ask(roof: &Surface, x: f64, budget: &mut Budget, stop: &Stop) -> Result<usize, Halted> {
        let at = [Ivl::from(x), Ivl::from(0.5)];
        let found = sectors(roof, at, 1e-6, budget, stop)?;
        Ok(found.map_or(0, |s| s.all.len()))
    }

    /// A line in the box makes two sectors, one elsewhere none; two in one box are not told apart.
    #[test]
    fn a_line_near_the_foot_cuts_its_box() {
        let count =
            |xs: &[f64], x| ask(&roof(xs), x, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(count(&[0.0], 0.0), 2);
        assert_eq!(count(&[0.0], 5e-7), 2);
        assert_eq!(count(&[0.0], 1e-5), 1);
        assert_eq!(count(&[0.0, 5e-7], 0.0), 0);
        // the box leaves the net
        assert_eq!(count(&[0.0], 1.0), 0);
    }

    /// The part of a whole cylinder near a corner is as small as the corner's slack, though a turn
    /// ends where it begins, and there is none near a place off it; paid for exactly.
    #[test]
    fn the_part_of_a_turn_near_a_corner_is_small() {
        let frame = Frame::WORLD;
        let radius = Length::from_mm(3.0);
        let rod = Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).unwrap());
        let trim = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let (trim, uv, slack) = (Curve2::Line(trim), Point2::new(1.0, 7.0), 1e-6);
        let foot = Foot {
            surface: &rod,
            uv,
            trim: &trim,
        };
        for (off, near) in [(0.0, true), (0.5e-6, true), (3e-6, false)] {
            let p = rod.point(uv) + rod.normal(uv, [Approach::Below; 2]).unwrap().as_vec() * off;
            let corner = Corner {
                place: Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)),
                fine: FINE * slack,
                away: [Vec3::new(Ivl::from(1.0), Ivl::from(0.0), Ivl::from(0.0)); 2],
            };
            let whole = whole_of(foot, &corner, slack);
            let mut free = Budget::unlimited();
            let found = near_part(&rod, whole, &corner, slack, &mut free, &Stop::new()).unwrap();
            match found {
                Near::In(e) => {
                    assert!(near && e.contains_point(uv, 0.0), "{off}: {e:?}");
                    assert!(e.x_length() < 3e-6 && e.y_length() < 6e-6, "{off}: {e:?}");
                }
                Near::Nowhere => assert!(!near, "{off}"),
                Near::Open => panic!("{off}: open"),
            }
            let short = near_part(
                &rod,
                whole,
                &corner,
                slack,
                &mut Budget::new(free.used() - 1),
                &Stop::new(),
            );
            assert!(matches!(short, Err(Halted::Exhausted(_))), "{off}");
        }
    }

    /// Paid before it is read: a unit short is a cut-off, and so is a stop, however many knots
    /// crowd in the box; those are paid for one by one, copies of one value once.
    #[test]
    fn the_box_is_paid_for() {
        let crowd = |n: u32| -> Vec<f64> { (0..n).map(|k| f64::from(k) * 1e-12).collect() };
        for (xs, least) in [(vec![0.0], 5), (crowd(100), 100), (crowd(400), 400)] {
            let roof = roof(&xs);
            let mut free = Budget::unlimited();
            let found = ask(&roof, 0.0, &mut free, &Stop::new()).unwrap();
            let used = free.used();
            assert!((least..least + 5).contains(&used), "{used}");
            assert_eq!(found, if xs.len() == 1 { 2 } else { 0 });
            let mut exact = Budget::new(used);
            assert_eq!(ask(&roof, 0.0, &mut exact, &Stop::new()).ok(), Some(found));
            let short = ask(&roof, 0.0, &mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(Halted::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&roof, 0.0, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(Halted::Stopped)), "{stopped:?}");
        }
    }
}
