// Written for solidcorex. Apache-2.0.
//! A rail that nearly stands still on its net, written again on its own length (row `PF5548`).
//!
//! A sheet's net runs by its spine's parameter, and a rail is a row of it. Where a chamfer is
//! as deep as the rim's radius of curvature in the section's plane, the foot stands still as
//! the section turns with the rim: the row's speed is `1 - d / r` of the rim's there. On
//! `hole_rim_over_round` at 9.999, where `r = 10` at the joints with the top, it is a
//! ten-thousandth, and the row fails the curve check as a curve that stops
//! ([`scx_curve::ShapeTest::Speed`]). The rail itself is regular: only its parameter is not. So
//! its edge carries a curve fitted through the row's points by their distance along it, and
//! the use's pcurve the net's parameter by the same distance, the row's own `v` kept. The two
//! are proved to agree within the tolerance ([`crate::geom::on_surfaces`]), which is the
//! record the use carries.
//!
//! The foot rail of a piece over a wall its chain takes whole is written the same way
//! ([`floor_rail`]): not a row, but the place across the net at which each section meets the
//! floor, which a net straight across gives in closed form ([`Path`]).

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_curve::{Curve, Curve2, EndSupport, ShapeCheck, ShapeVerdict};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::{GeomError, InsertError};

/// The parts each span of the row is read at.
const PARTS: u32 = 8;

/// The most times the fits' spans are halved: from the whole rail to a part in `2^40`, past
/// which no span is as long as the tolerance.
const ROUNDS: usize = 40;

/// The part of the tolerance the fit is read within; what is left is for what lies between the
/// places read, which the proof bounds.
const SHARE: f64 = 0.4;

/// The part of the fit's aim the distance along the path is kept within: the curve is fitted to
/// the path at the places written, so what those are off their distances is a waver no span of
/// the fit follows.
const EVEN: f64 = 0.125;

/// The shortest span written, in tolerances: a span no longer than the tolerance has its control
/// points at one place for the body check, and a cubic's stand a third of it apart.
const SPAN: f64 = 4.0;

/// A rail on its own length.
pub(super) struct EvenRail {
    pub(super) curve: Curve,
    pub(super) over: Extent1d,
    pub(super) pcurve: Curve2,
    pub(super) bound: Arc<Recorded>,
}

/// What the row of a net along `v` over `along` (in the net's `u`) is to be written as.
pub(super) enum Rail {
    /// The row itself: its curve passes the curve check.
    Row,
    /// The row on its own length.
    Even(EvenRail),
    /// The row does not pass, and no fit of it is proved within the tolerance (it turns back).
    Stops,
}

/// [`Rail`] of `row`, the row of `surface` at `v`, over `along`.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn rail(
    row: &NurbsCurve<3>,
    surface: &Surface,
    v: f64,
    along: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Rail, InsertError> {
    let Ok(piece) = row.trimmed(along) else {
        return Ok(Rail::Stops);
    };
    let piece = Arc::new(piece);
    if passes(&piece, budget, cx)? {
        return Ok(Rail::Row);
    }
    let path = Path {
        row: &piece,
        v,
        to: None,
    };
    Ok(match proved(&path, surface, along, budget, cx)? {
        Some(r) => Rail::Even(r),
        None => Rail::Stops,
    })
}

/// The rail along which `surface`, a net straight across from its row `row` at `v[0]` to
/// `far` at `v[1]`, meets the floor, over `along`; with the net's `v` at `along`'s ends. The
/// floor is the plane through `o` of normal `n`; `row` lies before it and `far` on it or past
/// it. `None` where no fit of it is proved within the tolerance.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::too_many_arguments)]
pub(super) fn floor_rail(
    [row, far]: [&NurbsCurve<3>; 2],
    surface: &Surface,
    v: [f64; 2],
    (o, n): (Point3, Vec3),
    along: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(EvenRail, [f64; 2])>, InsertError> {
    let path = Path {
        row,
        v: v[0],
        to: Some(ToFloor {
            far,
            v: v[1],
            o: [o.x, o.y, o.z],
            n: [n.x, n.y, n.z],
        }),
    };
    let (Some(a), Some(b)) = (path.at(along.min()), path.at(along.max())) else {
        return Ok(None);
    };
    Ok(proved(&path, surface, along, budget, cx)?.map(|r| (r, [a.v, b.v])))
}

/// `path` over `along` by its length, proved on `surface` within the tolerance.
fn proved(
    path: &Path<'_>,
    surface: &Surface,
    along: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EvenRail>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some((curve, pcurve, over)) = by_length(path, along, tol) else {
        return Ok(None);
    };
    match crate::geom::on_surfaces(&[(surface, &pcurve)], &curve, over, tol, budget, cx.stop) {
        Ok(Some(bound)) => Ok(Some(EvenRail {
            curve,
            over,
            pcurve,
            bound,
        })),
        Err(GeomError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
        Err(GeomError::Stopped) => Err(InsertError::Stopped),
        Ok(None) | Err(_) => Ok(None),
    }
}

/// A line across a net, by the net's `u`.
struct Path<'a> {
    /// The net's row at `v`: the line itself where `to` is `None`.
    row: &'a NurbsCurve<3>,
    v: f64,
    to: Option<ToFloor<'a>>,
}

/// The rest of a [`Path`] that runs where the net's sections, straight from the path's row to
/// `far`, meet the plane through `o` of normal `n`.
struct ToFloor<'a> {
    far: &'a NurbsCurve<3>,
    v: f64,
    o: [f64; 3],
    n: [f64; 3],
}

/// A place of a [`Path`], with its rates by the net's `u`.
struct Place {
    at: [f64; 3],
    v: f64,
    speed: f64,
    v_rate: f64,
    /// The rate of the net's point by `v` there.
    across: f64,
}

impl Path<'_> {
    fn at(&self, u: f64) -> Option<Place> {
        let [p, dp] = self.row.derivs::<2>(u, Approach::Above).ok()?;
        let Some(to) = &self.to else {
            return Some(Place {
                at: p,
                v: self.v,
                speed: apart(dp, [0.0; 3]),
                v_rate: 0.0,
                across: 0.0,
            });
        };
        let [q, dq] = to.far.derivs::<2>(u, Approach::Above).ok()?;
        // the heights past the floor of the section's two ends, and their rates
        let [hp, hq] = [p, q].map(|x| dot(less(x, to.o), to.n));
        let [rp, rq] = [dp, dq].map(|x| dot(x, to.n));
        let rise = hq - hp;
        if hp >= 0.0 || rise <= 0.0 {
            return None;
        }
        // an end on the floor within rounding is the crossing itself
        let whole = -hp / rise;
        let (part, rate) = if whole < 1.0 {
            (whole, (hp * rq - rp * hq) / (rise * rise))
        } else {
            (1.0, 0.0)
        };
        let chord = less(q, p);
        let d = plus(plus(dp, less(dq, dp), part), chord, rate);
        let wide = to.v - self.v;
        Some(Place {
            at: plus(p, chord, part),
            v: if part < 1.0 {
                self.v + wide * part
            } else {
                to.v
            },
            speed: apart(d, [0.0; 3]),
            v_rate: wide * rate,
            across: apart(chord, [0.0; 3]) / wide.abs(),
        })
    }
}

/// `a + s b`.
fn plus([ax, ay, az]: [f64; 3], [bx, by, bz]: [f64; 3], s: f64) -> [f64; 3] {
    [ax + s * bx, ay + s * by, az + s * bz]
}

/// `a - b`.
fn less(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    plus(a, b, -1.0)
}

fn dot([ax, ay, az]: [f64; 3], [bx, by, bz]: [f64; 3]) -> f64 {
    ax * bx + ay * by + az * bz
}

/// Whether `curve` over `over` stops, as [`rail`] reads it.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn stops(
    curve: &Curve,
    over: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(false);
    };
    let Ok(piece) = n.trimmed(over) else {
        return Ok(true);
    };
    Ok(!passes(&Arc::new(piece), budget, cx)?)
}

/// Whether the body check takes `curve` as an edge's: no test of it proved to fail.
fn passes(
    curve: &Arc<NurbsCurve<3>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let check = ShapeCheck {
        curve: Arc::clone(curve),
        ends: [EndSupport::Free; 2],
        res: cx.doc.resolution(),
    };
    match check.run(budget, cx.stop) {
        Ok(v) => Ok(!matches!(v, ShapeVerdict::Fails { .. })),
        Err(scx_curve::PropertyError::Exhausted(e)) => Err(e.into()),
        Err(scx_curve::PropertyError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// `path` over `along` with its place in the net, both by the distance along it.
fn by_length(path: &Path<'_>, along: Extent1d, tol: f64) -> Option<(Curve, Curve2, Extent1d)> {
    let at = |u: f64| path.at(u).map(|p| p.at);
    // the path's places, and how far along it each is
    let mut us = vec![along.min()];
    let mut ends: Vec<f64> = path
        .row
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > along.min() && k < along.max())
        .collect();
    ends.dedup();
    ends.push(along.max());
    let mut from = along.min();
    for to in ends {
        us.extend((1..PARTS).map(|k| from + (to - from) * f64::from(k) / f64::from(PARTS)));
        us.push(to);
        from = to;
    }
    // each place's distance along the path, by the chord from the last one kept: a parameter,
    // so it need only rise with the path. A place no further than the shortest span from the
    // last one kept is passed over, which leaves out those the path all but stands still at,
    // and any step back it makes there, whose length forth and back is none of its own
    let aim = SHARE * tol;
    let least = SPAN * tol;
    let mut table: Vec<(f64, f64)> = Vec::with_capacity(us.len());
    let mut last = at(along.min())?;
    table.push((0.0, along.min()));
    let mut before = (0.0_f64, last);
    let mut far = 0.0_f64;
    for u in us.into_iter().skip(1) {
        let q = at(u)?;
        let step = apart(last, q);
        if step > least {
            before = (far, last);
            far += step;
            last = q;
            table.push((far, u));
        }
    }
    // the last place kept is the path's end
    let end = at(along.max())?;
    if table.len() > 1 {
        table.pop();
    }
    let far = before.0 + apart(before.1, end);
    table.push((far, along.max()));
    if table.len() < 3 {
        return None;
    }
    let place = placed(table, path, EVEN * aim)?;
    let u_at = |l: f64| place.point(l, Approach::Above).ok().map(|[u, _]| u);
    // the way the path leaves each end: to where it is a shortest span away, as its own rate
    // there may be nothing. Left free, a fit runs past the end by what its points are off, and
    // back over the next piece's rail
    let way = |from: f64, to: f64| -> Option<End<3>> {
        let (p, q) = (at(u_at(from)?)?, at(u_at(to)?)?);
        let l = apart(p, q);
        (l > 0.0).then(|| End::Tangent {
            d1: less(q, p).map(|x| x / l),
        })
    };
    let step = (SPAN * tol).min(0.5 * far);
    let (starts, ends) = (way(0.0, step)?, way(far - step, far)?);
    // the curve through the path's points there, its spans halved where it leaves them
    let mut cuts: Vec<f64> = (0..=PARTS)
        .map(|k| far * f64::from(k) / f64::from(PARTS))
        .collect();
    for _ in 0..ROUNDS {
        let points = cuts
            .iter()
            .map(|&l| at(u_at(l)?))
            .collect::<Option<Vec<_>>>()?;
        let fit = interpolate(&points, &cuts, 3, &starts, &ends)
            .ok()?
            .into_curve()
            .ok()?;
        let off = |l: f64| Some(apart(fit.point(l, Approach::Above).ok()?, at(u_at(l)?)?));
        let Some(finer) = halved(&cuts, aim, tol, off)? else {
            return Some((
                Curve::Nurbs(Arc::new(fit)),
                Curve2::Nurbs(Arc::new(place)),
                Extent1d::new(0.0, far)?,
            ));
        };
        cuts = finer;
    }
    None
}

/// The net's place `(u, v)` by the distance along `path`: [`parameter`] through `table`'s
/// places, one more put in each span where the place written at its middle leaves the path's
/// own by more than `aim`: along it, where the `u` written there divides the span otherwise
/// than its middle does, or across it, by the `v` written.
fn placed(mut table: Vec<(f64, f64)>, path: &Path<'_>, aim: f64) -> Option<NurbsCurve<2>> {
    for _ in 0..ROUNDS {
        let place = parameter(&table, path)?;
        let mut finer = Vec::with_capacity(2 * table.len());
        for w in table.windows(2) {
            let [(la, ua), (lb, ub)] = *w else { continue };
            finer.push((la, ua));
            // no place written in a span no longer than the aim is further off than it
            if lb - la <= aim {
                continue;
            }
            let [u, v] = place.point(0.5 * (la + lb), Approach::Above).ok()?;
            let (a, m, b) = (path.at(ua)?, path.at(u)?, path.at(ub)?);
            let (before, after) = (apart(a.at, m.at), apart(m.at, b.at));
            let part = before / (before + after);
            let along = (lb - la) * (part - 0.5).abs();
            let l = la + (lb - la) * part;
            if along.max((v - m.v).abs() * m.across) > aim && la < l && l < lb && ua < u && u < ub {
                finer.push((l, u));
            }
        }
        finer.push(*table.last()?);
        if finer.len() == table.len() {
            return Some(place);
        }
        table = finer;
    }
    None
}

/// The net's place `(u, v)` by the distance along `path`: through `table`'s places, `u`
/// rising all along (each span a cubic with its end slopes no more than three times the span's
/// own rise, Fritsch and Carlson's bound), `v` with the path's own rate by `u`. Between the
/// places it need not be the distance: the curve is fitted to the path at the place read off
/// here, so the two agree whatever it is.
fn parameter(table: &[(f64, f64)], path: &Path<'_>) -> Option<NurbsCurve<2>> {
    let n = table.len();
    let (first, last) = (*table.first()?, *table.last()?);
    // the rise over each span, and the slope at each place
    let rises: Vec<f64> = table
        .windows(2)
        .filter_map(|w| match w {
            [(la, ua), (lb, ub)] => Some((ub - ua) / (lb - la)),
            _ => None,
        })
        .collect();
    // the path keeps to the net's side of the row it runs to
    let keep = |v: f64| match &path.to {
        Some(to) => v.clamp(path.v.min(to.v), path.v.max(to.v)),
        None => v,
    };
    let mut points: Vec<[f64; 2]> = Vec::with_capacity(2 * n);
    let mut knots = vec![first.0; 4];
    for (i, &(l, u)) in table.iter().enumerate() {
        let before = i
            .checked_sub(1)
            .and_then(|j| Some((rises.get(j)?, table.get(j)?.0)));
        let after = rises.get(i).and_then(|r| Some((r, table.get(i + 1)?.0)));
        let least = [before, after]
            .into_iter()
            .flatten()
            .map(|(r, _)| *r)
            .fold(f64::INFINITY, f64::min);
        let own = path.at(u)?;
        let slope = if own.speed * 3.0 * least > 1.0 {
            own.speed.recip()
        } else {
            3.0 * least
        };
        let v_slope = own.v_rate * slope;
        match before {
            Some((_, a)) => {
                let w = (l - a) / 3.0;
                points.push([u - slope * w, keep(own.v - v_slope * w)]);
            }
            None => points.push([u, own.v]),
        }
        match after {
            Some((_, b)) => {
                let w = (b - l) / 3.0;
                points.push([u + slope * w, keep(own.v + v_slope * w)]);
            }
            None => points.push([u, own.v]),
        }
        if before.is_some() && after.is_some() {
            knots.extend([l, l]);
        }
    }
    knots.extend([last.0; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}

/// `cuts` with each span halved over which `off` reads more than `aim`, or `None` inside where
/// every span is within it; `None` where a span to halve is no longer than the shortest.
#[allow(clippy::option_option)]
fn halved(
    cuts: &[f64],
    aim: f64,
    tol: f64,
    off: impl Fn(f64) -> Option<f64>,
) -> Option<Option<Vec<f64>>> {
    let mut out = Vec::with_capacity(2 * cuts.len());
    let mut more = false;
    for w in cuts.windows(2) {
        let [a, b] = *w else { continue };
        out.push(a);
        let mut most = 0.0_f64;
        for k in 1..4 {
            most = most.max(off(a + (b - a) * f64::from(k) / 4.0)?);
        }
        if most > aim {
            if b - a <= SPAN * tol {
                return None;
            }
            out.push(0.5 * (a + b));
            more = true;
        }
    }
    out.push(*cuts.last()?);
    Some(more.then_some(out))
}

/// The distance between two points.
fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    let [x, y, z] = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    scx_num::fmath::hypot(scx_num::fmath::hypot(x, y), z)
}
