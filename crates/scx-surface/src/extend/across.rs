// Written for solidcorex. Apache-2.0.
//! A bounded surface run on straight past its sides until it reaches across a box
//! ([`carry_across`]): the sheet a split takes from a spline face that ends inside the body (the
//! pin's `surface::reach::continued_across`; solidcraft#15508).
//!
//! **What is carried** is the surface over its own whole domain, not a face's trim: a hole in the
//! face, a corner cut off it or an outline inside its net does not count, as in the pin. Past an
//! outline inside the net the surface goes on as itself up to the net's end, and straight from there.
//!
//! **Which sides:** those the caller names whose row is not proved outside the box. A side it does not
//! name stays, though the strip past a side beside it makes it longer: the caller asks it again. A
//! direction in which the surface is proved to close ([`NurbsSurface::closes`]) has no side. With every
//! named side outside, the surface comes back as it was given.
//!
//! **How:** every row goes on along its end tangent ([`ContinueAs::Ruled`]). The tangent plane
//! carries on across the old side and the curvature does not. `u` sides go first and the `v` sides
//! of the longer surface after them, so a corner between two carried sides is filled by the
//! surface `P + a U + b V + a b T`, `P` the corner, `U` and `V` its tangents and `T` its twist (a
//! rational net's likewise in its homogeneous form). Over the old domain the surface is the given
//! one, but for a rational net whose end weights are not in one ratio, which may move by
//! [`Carried::source`].
//!
//! **How far:** from a 64th of the diagonal of the box holding both the surface and the box asked,
//! doubled until the side's row is proved outside that box: the `u` sides first, then the `v` sides,
//! and the `u` sides again where the corner a `v` side made brings one back. That box holds the start of every
//! ruling past an old side, and is convex, so such a ruling does not come back into it.
//!
//! **Refused by name** ([`NotCarried`]) where the carried part folds inside the box asked or meets the
//! surface or another carried part there. Outside that box neither is asked: nothing there is cut.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};

use super::{ContinueAs, extend_by_distance_at};
use crate::itself::{Itself, ItselfError, Parts, Verdict};
use crate::one_to_one::{Halted, less, paid, settled};
use crate::{Definition, Surface, SurfaceError};

/// The sides, in the order every array here is in.
const SIDES: [Boundary; 4] = [
    Boundary::UMin,
    Boundary::UMax,
    Boundary::VMin,
    Boundary::VMax,
];

/// The first distance tried is this part of the diagonal (the pin's `START_DIVISOR`).
const START: f64 = 1.0 / 64.0;

/// Halvings of a row at most in proving it outside a box (the pin's `MAX_DEPTH`).
const HALVINGS: usize = 8;

/// Parts a closed direction is cut in before the surface is asked about itself: no proof holds over a
/// whole turn, and a pair of cells a turn long is cut along its thin side over and over instead.
const ROUND: u32 = 8;

/// Pieces of the carried part read at most in proving that it does not fold.
const PIECES: usize = 1 << 14;

/// A surface run on across a box ([`carry_across`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Carried {
    /// The surface: the one given where nothing was carried, else a NURBS one.
    pub surface: Surface,
    /// How far each side was carried, measured across its middle, in the order low `u`, high `u`,
    /// low `v`, high `v`; `None` for a side left as it was.
    pub past: [Option<f64>; 4],
    /// A bound on how far the result over the old domain is from the surface's net: 0 where it is
    /// kept, else at most a quarter of the tolerance.
    pub source: f64,
    /// What the result owes, for the caller to note on its operation.
    pub owed: Vec<Owed>,
}

/// Why a surface is not carried across a box ([`carry_across`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NotCarried {
    /// The side is one point: there is no way on from it.
    ClosesToPoint(Boundary),
    /// The side does not get out of the box however far it is carried: somewhere along it the
    /// surface has no direction across.
    NeverAcross(Boundary),
    /// The side cannot be carried so far within a quarter of the tolerance.
    NotExact(Boundary),
    /// Inside the box the carried part folds, or is not proved free of folds.
    Folds,
    /// Inside the box the carried part runs into the surface or into another carried part.
    RunsIntoItself,
    /// Whether it does was not decided ([`Proofs::Prove`] only; else [`Owed::RunsBack`]).
    Undecided,
    /// The surface is held by its definition, its net a stand-in inside its own edges only: a round,
    /// a sweep, an offset, a drafted wall or a surface carried through a volume map.
    HeldByDefinition,
    /// The surface has no exact net with ends in both directions.
    NoNet,
    /// The tolerance is not above 0, or a number is not finite.
    BadInput,
}

impl core::fmt::Display for NotCarried {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::ClosesToPoint(_) => "a side inside the box is one point and cannot be carried on",
            Self::NeverAcross(_) => {
                "a side has no direction to be carried in, so it never crosses the box"
            }
            Self::NotExact(_) => "a side cannot be carried across the box within the tolerance",
            Self::Folds => "carried straight on, the surface folds inside the box",
            Self::RunsIntoItself => {
                "carried straight on, the surface runs into itself inside the box"
            }
            Self::Undecided => {
                "whether the surface carried straight on runs into itself is not proved either way"
            }
            Self::HeldByDefinition => "the surface is exact only inside its own edges",
            Self::NoNet => "the surface has no exact net with ends to carry on",
            Self::BadInput => "the box or the tolerance is not a finite size",
        })
    }
}

/// Why [`carry_across`] gives no surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarryError {
    /// The surface cannot be carried.
    Refused(NotCarried),
    /// The budget or the stop.
    Halted(Halted),
    /// A piece of the surface has no box: a defect.
    NoBox,
}

impl From<Halted> for CarryError {
    fn from(h: Halted) -> Self {
        Self::Halted(h)
    }
}

impl From<NotCarried> for CarryError {
    fn from(why: NotCarried) -> Self {
        Self::Refused(why)
    }
}

/// `surface` run on straight past each of `sides` (low `u`, high `u`, low `v`, high `v` of its domain)
/// that ends inside `across` (or on it, or within `tol` of it) until it reaches across (module docs). A plane, cylinder, cone, sphere or torus
/// has no such side, and comes back as it is. Two places nearer than `tol` count as one.
///
/// The stop is asked first. `budget` is charged for each point of a net converted, grown or halved and
/// each piece proved, before it is.
///
/// # Errors
///
/// [`CarryError::Refused`] says why it cannot be ([`NotCarried`]); [`CarryError::Halted`] where the
/// budget ran out or the stop was set.
pub fn carry_across(
    surface: &Surface,
    sides: [bool; 4],
    across: &Extent3d,
    tol: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Carried, CarryError> {
    paid(0, budget, stop)?;
    let as_it_is = || Carried {
        surface: surface.clone(),
        past: [None; 4],
        source: 0.0,
        owed: Vec::new(),
    };
    let box_asked = across
        .expanded(tol)
        .filter(|_| tol.is_finite() && tol > 0.0)
        .ok_or(NotCarried::BadInput)?;
    let Some(net) = net_of(surface, budget, stop)? else {
        return Ok(as_it_is());
    };
    let from = net.domain();
    paid(net.points().points().len(), budget, stop)?;
    let own = hull(net.points().points()).ok_or(NotCarried::NoNet)?;
    let bound = own.union(box_asked);
    let size = bound.size().length();
    let degree = net
        .degree(ParamAxis::U)
        .max(net.degree(ParamAxis::V))
        .max(1);
    // Past this the far end of a straight ruling is known to no better than the tolerance.
    #[allow(clippy::cast_precision_loss)] // a degree
    let most = 0.25 * tol / (degree as f64 * f64::EPSILON);
    let [closed_u, closed_v] = [ParamAxis::U, ParamAxis::V].map(|axis| net.closes(axis));
    let open = |side| !(if is_v(side) { closed_v } else { closed_u });
    let mut past: [Option<f64>; 4] = [None; 4];
    let (mut now, mut moved) = (Arc::clone(&net), 0.0_f64);
    loop {
        let (mut on, mut stuck) = (false, None);
        let asked = past.iter_mut().zip(SIDES).zip(sides);
        for ((slot, side), _) in asked.filter(|&((_, side), named)| named && open(side)) {
            // The `u` sides are settled before a `v` side moves: carried together, each is asked over
            // the corner the other makes longer, and both run on far past the box.
            if on && is_v(side) {
                break;
            }
            let clear_of = if slot.is_some() { &bound } else { &box_asked };
            if row_outside(&now, side, clear_of, budget, stop)? {
                continue;
            }
            if net.boundary_collapsed(side, 0.0).unwrap_or(false) {
                return Err(NotCarried::ClosesToPoint(side).into());
            }
            let next = slot.map_or(START * size, |d| 2.0 * d);
            if next > most {
                stuck = Some(side);
                break;
            }
            *slot = Some(next);
            on = true;
        }
        if let Some(side) = stuck {
            // A side beside a strip that folds passes the fold, where it has no way on: the fold is
            // the cause.
            if let ([u0, u1, _, _], true) = (past, is_v(side)) {
                let (n, _) = grown(&net, [u0, u1, None, None], budget, stop)?;
                let (s, to) = (Surface::Nurbs(Arc::clone(&n)), n.domain());
                if !unfolded(&s, less(to, from), box_asked, budget, stop)? {
                    return Err(NotCarried::Folds.into());
                }
            }
            return Err(NotCarried::NeverAcross(side).into());
        }
        if !on {
            break;
        }
        // perf: grown from the surface given at every distance, so the last net is the one a
        // single call at that distance makes.
        (now, moved) = grown(&net, past, budget, stop)?;
    }
    let mut owed = Vec::new();
    if past.iter().all(Option::is_none) {
        return Ok(as_it_is());
    }
    if moved > 0.25 * tol {
        let side = SIDES.into_iter().zip(past).find_map(|(s, p)| p.map(|_| s));
        return Err(NotCarried::NotExact(side.unwrap_or(Boundary::UMin)).into());
    }
    let surface = Surface::Nurbs(Arc::clone(&now));
    let closed = [closed_u, closed_v];
    let clear = clear_of_itself(&surface, from, closed, box_asked, tol, budget, stop)?;
    if !clear {
        if proofs == Proofs::Prove {
            return Err(NotCarried::Undecided.into());
        }
        owed.push(Owed::RunsBack);
    }
    Ok(Carried {
        surface,
        past,
        source: moved,
        owed,
    })
}

/// `net` run on straight by `past` at each side in turn, and a bound on how far it moved over its
/// own domain. The length across is measured at the middle of the given net's side. A step too
/// short to tell from none is left out: the caller doubles it.
fn grown(
    net: &Arc<NurbsSurface<3>>,
    past: [Option<f64>; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Arc<NurbsSurface<3>>, f64), CarryError> {
    let from = net.domain();
    let (mut now, mut dom, mut moved) = (Surface::Nurbs(Arc::clone(net)), from, 0.0);
    for (side, distance) in SIDES.into_iter().zip(past) {
        let Some(distance) = distance else { continue };
        if let Surface::Nurbs(n) = &now {
            paid(n.points().points().len(), budget, stop)?;
        }
        let at = if is_v(side) {
            Extent2d::from_intervals(from.x_interval(), dom.y_interval())
        } else {
            Extent2d::from_intervals(dom.x_interval(), from.y_interval())
        };
        match extend_by_distance_at(&now, dom, at, side, distance, ContinueAs::Ruled) {
            Ok(made) => {
                moved += made.source;
                (now, dom) = (made.extended.surface, made.to);
            }
            Err(SurfaceError::BelowLeastStep { .. }) => {}
            Err(_) => return Err(NotCarried::NotExact(side).into()),
        }
    }
    match now {
        Surface::Nurbs(n) => Ok((n, moved)),
        _ => Err(NotCarried::NoNet.into()),
    }
}

/// The exact net of `surface` over its whole domain; `None` for a kind with no side to carry. An
/// extrusion's or a revolution's is worked out from the net it holds, paid for by its points.
fn net_of(
    surface: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<NurbsSurface<3>>>, CarryError> {
    let p = match surface {
        Surface::Nurbs(n) => return Ok(Some(Arc::clone(n))),
        Surface::Procedural(p) => p,
        _ => return Ok(None),
    };
    if !matches!(
        p.definition(),
        Definition::Extrusion(_) | Definition::Revolution(_)
    ) {
        return Err(NotCarried::HeldByDefinition.into());
    }
    let range = |d: &ParamDomain| match *d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    };
    let d = surface.domain();
    let (Some(u), Some(v)) = (range(&d.u), range(&d.v)) else {
        return Err(NotCarried::NoNet.into());
    };
    paid(p.net().points().points().len(), budget, stop)?;
    let net = p.to_nurbs(&Extent2d::from_intervals(u, v));
    net.map(|n| Some(Arc::new(n)))
        .map_err(|_| NotCarried::NoNet.into())
}

const fn is_v(side: Boundary) -> bool {
    matches!(side, Boundary::VMin | Boundary::VMax)
}

/// The box of `points`, `None` where one is not finite.
fn hull(points: &[[f64; 3]]) -> Option<Extent3d> {
    let of = |least: fn(f64, f64) -> f64, start: f64| {
        points.iter().fold([start; 3], |m, p| {
            let [a, b, c] = m;
            let [x, y, z] = *p;
            [least(a, x), least(b, y), least(c, z)]
        })
    };
    let (lo, hi) = (of(f64::min, f64::INFINITY), of(f64::max, f64::NEG_INFINITY));
    // `min` and `max` pass over a NaN
    if points.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    Extent3d::from_corners(Point3::from_array(lo), Point3::from_array(hi))
}

/// Whether the row of `n` at `side` is proved outside `region`: the row cut in halves until the
/// box of each part's points misses it, [`HALVINGS`] times at most. `region` is wider than the box
/// it stands for by the tolerance, which covers the rounding of the halves.
fn row_outside(
    n: &NurbsSurface<3>,
    side: Boundary,
    region: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CarryError> {
    let d = n.domain();
    let (axis, t) = match side {
        Boundary::UMin => (ParamAxis::U, d.x_min()),
        Boundary::UMax => (ParamAxis::U, d.x_max()),
        Boundary::VMin => (ParamAxis::V, d.y_min()),
        Boundary::VMax => (ParamAxis::V, d.y_max()),
    };
    paid(n.points().points().len(), budget, stop)?;
    let row = n.iso(axis, t).map_err(|_| NotCarried::NoNet)?;
    let mut left: Vec<(NurbsCurve<3>, usize)> = vec![(row, 0)];
    while let Some((c, depth)) = left.pop() {
        paid(c.points().len(), budget, stop)?;
        if hull(c.points()).is_some_and(|b| b.intersect(*region).is_none()) {
            continue;
        }
        let (lo, hi) = c.knot_vector().ends();
        // an end inside is an end that no halving gets out
        if depth >= HALVINGS {
            return Ok(false);
        }
        let Ok((a, b)) = c.split(0.5 * (lo + hi)) else {
            return Ok(false);
        };
        left.extend([(a, depth + 1), (b, depth + 1)]);
    }
    Ok(true)
}

/// The part of a carried surface that is new and inside the box asked.
struct Strips<'a> {
    s: &'a Surface,
    from: Extent2d,
    to: Extent2d,
    region: Extent3d,
}

/// Whether `s` over `cell` is proved outside `region`.
fn misses(s: &Surface, cell: Extent2d, region: Extent3d) -> bool {
    s.box_over(cell)
        .is_some_and(|b| b.intersect(region).is_none())
}

/// Whether `s` over `strips` is proved free of folds inside `region`.
fn unfolded(
    s: &Surface,
    strips: Vec<Extent2d>,
    region: Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let flat = |r: Extent2d| misses(s, r, region) || regular(s, r);
    settled(s, strips, PIECES, budget, stop, flat)
}

impl Parts for Strips<'_> {
    fn known(&mut self, cell: Extent2d) -> bool {
        self.from.intersect(cell) == Some(cell)
    }

    fn off(&mut self, cell: Extent2d) -> bool {
        misses(self.s, cell, self.region)
    }

    fn inside(&mut self, cell: Extent2d) -> bool {
        self.to.intersect(cell) == Some(cell)
            && self
                .s
                .box_over(cell)
                .is_some_and(|b| self.region.intersect(b) == Some(b))
    }

    fn fresh(&mut self, cell: Extent2d) -> bool {
        self.from.intersect(cell).is_none()
    }
}

/// `cells` cut in [`ROUND`] along each direction the surface is `closed` in.
fn parted(cells: Vec<Extent2d>, closed: [bool; 2]) -> Vec<Extent2d> {
    let cut = |e: Extent1d, closed: bool| -> Vec<Extent1d> {
        let n = if closed { ROUND } else { 1 };
        let at = |i: u32| match i {
            0 => e.min(),
            i if i == n => e.max(),
            i => e.min() + e.length() * f64::from(i) / f64::from(n),
        };
        (0..n)
            .filter_map(|i| Extent1d::new(at(i), at(i + 1)))
            .collect()
    };
    let [u, v] = closed;
    let parts = |c: Extent2d| {
        let (us, vs) = (cut(c.x_interval(), u), cut(c.y_interval(), v));
        us.into_iter().flat_map(move |u| {
            let all = vs.clone().into_iter();
            all.map(move |v| Extent2d::from_intervals(u, v))
        })
    };
    cells.into_iter().flat_map(parts).collect()
}

/// Whether `s`, carried from the domain `from` to its own, is proved clear of itself inside `region`
/// but where it is the old surface: `false` is no proof either way. `closed` is where it closes.
///
/// # Errors
///
/// [`NotCarried::Folds`] where the new part is not proved free of folds there,
/// [`NotCarried::RunsIntoItself`] where it is proved to cross; halts.
fn clear_of_itself(
    s: &Surface,
    from: Extent2d,
    closed: [bool; 2],
    region: Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CarryError> {
    let to = match s {
        Surface::Nurbs(n) => n.domain(),
        _ => return Err(NotCarried::NoNet.into()),
    };
    let mut parts = Strips {
        s,
        from,
        to,
        region,
    };
    let strips = less(to, from);
    if !unfolded(s, strips.clone(), region, budget, stop)? {
        return Err(NotCarried::Folds.into());
    }
    let mut cells = strips;
    cells.push(from);
    let cells = parted(cells, closed);
    match Itself::new(s, to, tol, budget, stop)?.verdict(&cells, &mut parts, budget, stop) {
        Ok(Verdict::Clear) => Ok(true),
        Ok(Verdict::Undecided) => Ok(false),
        Ok(Verdict::Crosses) => Err(NotCarried::RunsIntoItself.into()),
        Err(ItselfError::Halted(h)) => Err(h.into()),
        Err(ItselfError::NoBox) => Err(CarryError::NoBox),
    }
}

/// Whether the normal of `s` over `r` is proved to keep to one side of the plane square to the
/// normal at the middle: it vanishes nowhere there.
fn regular(s: &Surface, r: Extent2d) -> bool {
    let (Some(all), Some(mid)) = (
        s.jet_over(r),
        Extent2d::from_bounds(r.mid().x, r.mid().y, r.mid().x, r.mid().y)
            .and_then(|m| s.jet_over(m)),
    ) else {
        return false;
    };
    let n = |su: [Ivl; 3], sv: [Ivl; 3]| {
        let ([a, b, c], [x, y, z]) = (su, sv);
        [b * z - c * y, c * x - a * z, a * y - b * x]
    };
    let [x, y, z] = n(all.su.to_array(), all.sv.to_array());
    let [p, q, r] = n(mid.su.to_array(), mid.sv.to_array()).map(|i| 0.5 * (i.lo + i.hi));
    (x.times_point(p) + y.times_point(q) + z.times_point(r)).lo > 0.0
}
