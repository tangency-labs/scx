// Written for solidcorex. Apache-2.0.
//! Where a rail crosses a NURBS or procedural face across a boundary edge (rows `BL7n`,
//! `PF2016`). Neither has an implicit form whose sign could be read along the rail, so the
//! crossing is a root of the square system in the rail's spine parameter and the surface's
//! own parameters,
//!
//! `F(t, a, b) = x_j(t) - S(a, b) = 0`,
//!
//! `x_j(t)` the rail's exact foot (a certified station's proved box through the support's
//! patch) and `S` the surface across, through its patch homed on one knot span (a NURBS
//! surface) or on its definition (a procedural one, an earlier round's or a drafted wall's:
//! [`Patch`] encloses the definition itself, not its net, and a procedural surface is one
//! piece, as a procedural support's stations read it):
//!
//! 1. **Seed.** The rail's foot at the middle of the trace's bracket, and its nearest point
//!    on `S` (the surface's certified inversion).
//! 2. **Newton** in `(t, a, b)` ([`newton`]), each step a station, its knot (the feet's
//!    velocity) and the two patches' first partials. Where the root lies in another knot
//!    span than the home, the home moves there and Newton runs again, at most [`REHOME`]
//!    times. A root farther than [`REACH`] bracket widths from the seed, or none, is not
//!    this exit: the candidate is passed over.
//! 3. **Screen.** A root whose point is not within [`NEAR`] edge accuracies of the
//!    candidate's edge is a crossing of the surface away from this edge: passed over, as the
//!    analytic path passes over a crossing whose foot misses its edge.
//! 4. **Proof.** Krawczyk's test about the root ([`krawczyk_region`]): `F` at the root from
//!    the station's proved box, `F'` over a box by the columns `x_j'(T)` (the rail's sweep
//!    over `T` through the support's patch) and `-S_a`, `-S_b` over `A x B`. A box whose
//!    `A x B` leaves the home span (other than past the surface's own domain, where the
//!    span's polynomial continues the surface as an analytic kind's formula does) is not
//!    tested. A box proved holds the only root of the region tested; none proved is
//!    [`TraceError::Undecided`] at that edge, never the Newton point in its place.
//!
//! The proved root's window then takes the analytic path's last two steps (the point on the
//! edge, and the first along the march).

use scx_algo::krawczyk::{Invert, Linearised, krawczyk_region, newton};
use scx_curve::Inversion;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{RailSweep, Station};
use scx_surface::patch::Patch;
use scx_surface::{Surface, SurfaceError};

use super::{Candidate, Leaver, Root};
use crate::TraceError;

/// The farthest from the bracket's middle, in bracket widths, a root is still this exit's:
/// the analytic path's window reaches back `2^WIDEN` widths (64) at most.
const REACH: f64 = 64.0;

/// The most times Newton's home span moves to the span its root lies in.
const REHOME: usize = 2;

/// How many edge accuracies from its edge a Newton root may lie and still be tested (the
/// certified point must then lie within its bound plus one).
const NEAR: f64 = 4.0;

/// `F'` over a box, by columns.
type Columns = [[Ivl; 3]; 3];

/// The certified crossing of the rail with the NURBS or procedural surface `across` of
/// candidate `c` (module docs); `None` where no root is near this edge.
pub(super) fn root(
    lv: &Leaver<'_>,
    c: &Candidate<'_>,
    across: &Surface,
    bracket: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Root>, TraceError> {
    if !matches!(across, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(None);
    }
    let undecided = TraceError::Undecided {
        edge: lv.run.edge(),
        boundary: c.edge,
    };
    let [t_in, t_out] = bracket;
    let width = (t_out - t_in).abs().max(f64::EPSILON * (1.0 + t_in.abs()));
    let t0 = 0.5 * (t_in + t_out);

    // 1. the seed
    let Some(s0) = soft(lv.station(t0, budget))? else {
        return Ok(None);
    };
    let p0 = s0.feet().get(lv.j).copied().ok_or_else(|| lv.unproved())?;
    budget.charge(1)?;
    let ab = match across.invert(p0, None, None, budget, stop) {
        Ok(inv) => inv.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Err(undecided),
    };

    // 2. Newton, the home moved to the root's span
    let mut home = ab;
    let mut y = [t0, ab.x, ab.y];
    for round in 0..=REHOME {
        // Newton's last point linearised and `F` there: where Newton stops on its own step
        // there (a singular `F'` or a step not finite), not on a failed station or the reach
        let mut last: Option<([f64; 3], [f64; 3])> = None;
        let Some(r) = newton(y, |y| {
            // a step past the reach is another crossing of the surface: stop there, the
            // point stepped from kept as Newton's last (row PF2730: at a smooth seam's double
            // root the step from a foot already on the surface runs far along the rail, and
            // is read below as that singular `F'` is, not as no root near)
            if !((y[0] - t0).abs() <= 2.0 * REACH * width) {
                return Ok(None);
            }
            last = None;
            let l = linearised(lv, across, home, y, budget)?;
            last = l.map(|(f, _)| (y, f));
            Ok::<_, TraceError>(l)
        })?
        else {
            // Newton stopped on a singular `F'`: the double root of a rail running onto the
            // surface across tangentially (a smooth seam) has one, and finding no step there
            // is no proof that no crossing is near. Where the rail's foot already lies on the
            // surface within the screen's reach, the point is taken on to the screen and the
            // proof as a Newton root is (whose singular `F'` is then undecided, read by the
            // caller across the edge's fence or iso line); elsewhere it is no root near, as
            // before. Taken as no root near everywhere, the decision turned on the partials'
            // last bits: an `F'` whose z row was 1e-15 from 0 stepped on, one exactly 0 did
            // not (row PF2414: the r1 round's rail onto the G2 face, flat to its third order,
            // its partials read tighter about a point).
            match last {
                Some((at, f)) if f.iter().all(|x| x.abs() <= NEAR * c.accuracy) => {
                    y = at;
                    break;
                }
                _ => return Ok(None),
            }
        };
        y = r;
        let at = Point2::new(r[1], r[2]);
        if same_piece(across, home, at) {
            break;
        }
        if round < REHOME {
            home = at;
        }
    }
    if !((y[0] - t0).abs() <= REACH * width) {
        return Ok(None);
    }

    // 3. the screen: a root off this edge is another crossing of the surface
    let Some((p, ..)) = point_jet(across, home, Point2::new(y[1], y[2])) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let domain = Extent1d::new(c.interval[0], c.interval[1]);
    let inv = c
        .curve
        .invert_within(p, domain.as_ref(), budget, stop)
        .map_err(|err| lv.no_foot(err, c))?;
    let near = NEAR * c.accuracy;
    let close = match inv {
        Inversion::Inside(f) => f.distance <= near,
        Inversion::Outside(_) => c.ends.iter().any(|(_, q)| (*q - p).length() <= near),
    };
    if !close {
        return Ok(None);
    }

    // 4. the proof
    let Some((_, columns)) = linearised(lv, across, home, y, budget)? else {
        return Err(undecided);
    };
    let Some(inverse) = columns.inverse_of_columns() else {
        return Err(undecided);
    };
    // `F` at the middle, taken first: the test reads it there only, and `jacobian` holds
    // the budget
    let f = value(lv, across, home, y.map(Ivl::from), budget)?;
    let proved = krawczyk_region(
        y,
        inverse,
        |_| Ok::<_, TraceError>(f),
        |x: [Ivl; 3]| jacobian(lv, across, home, x, budget).map(|j| j.map(|(cols, _)| cols)),
    )?;
    let Some(proved) = proved else {
        return Err(undecided);
    };
    let [t, ..] = proved.root;
    // the rail's sweep over the root's window, for the point's bound
    let Some((_, sweep)) = jacobian(lv, across, home, proved.root, budget)? else {
        return Err(undecided);
    };
    let Some(station) = soft(lv.station(t.mid(), budget))? else {
        return Err(undecided);
    };
    let (point, bound) = lv.reach(t, &station, &sweep)?;
    Ok(Some(Root { t, point, bound }))
}

/// `F` and its columns at the point `y`, for Newton: the station's foot and its velocity
/// through the support's partials, against the surface's point and partials there; `None`
/// where a station, a knot or a patch fails.
fn linearised(
    lv: &Leaver<'_>,
    across: &Surface,
    home: Point2,
    y: [f64; 3],
    budget: &mut Budget,
) -> Result<Linearised<3>, TraceError> {
    let Some(s) = soft(lv.station(y[0], budget))? else {
        return Ok(None);
    };
    let Some(k) = soft(lv.knot(&s, Approach::Above, budget))? else {
        return Ok(None);
    };
    let j = lv.j;
    let (Some(&uv), Some(&x)) = (s.uv().get(j), s.feet().get(j)) else {
        return Ok(None);
    };
    let vel = k.velocity();
    let (Some(&du), Some(&dv)) = (vel.get(2 * j), vel.get(2 * j + 1)) else {
        return Ok(None);
    };
    let Some((_, su, sv)) = point_jet(lv.surface, uv, uv) else {
        return Ok(None);
    };
    let Some((p, na, nb)) = point_jet(across, home, Point2::new(y[1], y[2])) else {
        return Ok(None);
    };
    let dx = su * du + sv * dv;
    let f = x - p;
    let cols = [dx, na * -1.0, nb * -1.0].map(|v| [v.x, v.y, v.z]);
    let out = ([f.x, f.y, f.z], cols);
    let finite = out
        .0
        .iter()
        .chain(out.1.iter().flatten())
        .all(|v| v.is_finite());
    Ok(finite.then_some(out))
}

/// `F` enclosed at the point box `x`: the station's proved foot less the surface's point.
fn value(
    lv: &Leaver<'_>,
    across: &Surface,
    home: Point2,
    x: [Ivl; 3],
    budget: &mut Budget,
) -> Result<Option<[Ivl; 3]>, TraceError> {
    let [t, a, b] = x;
    if t.lo != t.hi {
        return Ok(None);
    }
    let Some(s) = soft(lv.station(t.lo, budget))? else {
        return Ok(None);
    };
    let Some((u, v)) = lv.proved(&s) else {
        return Ok(None);
    };
    let Some(foot) = lv.foot_over(u, v) else {
        return Ok(None);
    };
    let Some(jet) = Patch::at(across, home).and_then(|p| p.jet1(a, b)) else {
        return Ok(None);
    };
    let f = [foot.x - jet.p.x, foot.y - jet.p.y, foot.z - jet.p.z];
    Ok(f.iter().all(|v| v.is_finite()).then_some(f))
}

/// `F'` enclosed over the box `x` (by columns), with the rail's sweep over its window;
/// `None` where `A x B` leaves the home span or a station, knot, sweep or patch fails.
fn jacobian(
    lv: &Leaver<'_>,
    across: &Surface,
    home: Point2,
    x: [Ivl; 3],
    budget: &mut Budget,
) -> Result<Option<(Columns, RailSweep)>, TraceError> {
    let [t, a, b] = x;
    if !in_home(across, home, a, b) || !(t.lo <= t.hi) {
        return Ok(None);
    }
    let Some(sweep) = sweep(lv, t, budget)? else {
        return Ok(None);
    };
    let ([u, v], [du, dv]) = (sweep.uv(), sweep.slope());
    let Some(sj) = Patch::at(lv.surface, Point2::new(u.mid(), v.mid())).and_then(|p| p.jet1(u, v))
    else {
        return Ok(None);
    };
    let Some(nj) = Patch::at(across, home).and_then(|p| p.jet1(a, b)) else {
        return Ok(None);
    };
    let dx = [
        sj.su.x * du + sj.sv.x * dv,
        sj.su.y * du + sj.sv.y * dv,
        sj.su.z * du + sj.sv.z * dv,
    ];
    let neg = |w: Vec3<Ivl>| [-w.x, -w.y, -w.z];
    let cols = [dx, neg(nj.su), neg(nj.sv)];
    Ok(cols
        .iter()
        .flatten()
        .all(|v| v.is_finite())
        .then_some((cols, sweep)))
}

/// The rail's sweep over the window `t`: knots at its ends and the sweep between (a
/// station and a knot each end, and the sweep, charged two as the analytic path's).
pub(super) fn sweep(
    lv: &Leaver<'_>,
    t: Ivl,
    budget: &mut Budget,
) -> Result<Option<RailSweep>, TraceError> {
    let ends: [Option<Station>; 2] = [
        soft(lv.station(t.lo, budget))?,
        soft(lv.station(t.hi, budget))?,
    ];
    let [Some(sa), Some(sb)] = ends else {
        return Ok(None);
    };
    let (Some(ka), Some(kb)) = (
        soft(lv.knot(&sa, Approach::Above, budget))?,
        soft(lv.knot(&sb, Approach::Below, budget))?,
    ) else {
        return Ok(None);
    };
    budget.charge(2)?;
    Ok(lv
        .blend()
        .rail_sweep(&ka, &kb, [t.lo, t.hi])
        .and_then(|s| s.get(lv.j).copied()))
}

/// A station or knot that fails is no answer at that point (`None`); the budget's and the
/// stop's stay errors.
fn soft<T>(r: Result<T, TraceError>) -> Result<Option<T>, TraceError> {
    match r {
        Ok(x) => Ok(Some(x)),
        Err(TraceError::Station { .. } | TraceError::Rail { .. }) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The point and first partials of `s` at `at` through its patch homed at `home`, at their
/// middles.
fn point_jet(s: &Surface, home: Point2, at: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = Patch::at(s, home)?.jet1(Ivl::from(at.x), Ivl::from(at.y))?;
    let mid = |w: Vec3<Ivl>| Vec3::new(w.x.mid(), w.y.mid(), w.z.mid());
    Some((j.mid(), mid(j.su), mid(j.sv)))
}

/// The knot span of each axis holding `m`.
fn spans(n: &NurbsSurface<3>, m: Point2) -> Option<[usize; 2]> {
    let su = n
        .knot_vector(ParamAxis::U)
        .span(m.x, Approach::Above)
        .ok()?;
    let sv = n
        .knot_vector(ParamAxis::V)
        .span(m.y, Approach::Above)
        .ok()?;
    Some([su, sv])
}

/// Whether `p` and `q` lie in one piece of `s`: one knot span of a NURBS surface. A
/// procedural surface is one piece: [`Patch`] reads its definition wherever it is asked, as
/// a procedural support's stations do (`scx_surface::blend`'s `in_piece`, row `PF1739`).
fn same_piece(s: &Surface, p: Point2, q: Point2) -> bool {
    match s {
        Surface::Nurbs(n) => {
            matches!((spans(n, p), spans(n, q)), (Some(a), Some(b)) if a == b)
        }
        _ => true,
    }
}

/// Whether `a x b` lies in the knot span that holds `home`, each side of the span that is the
/// domain's own end open past it (the span's polynomial is the surface's continuation
/// there, as [`Patch`] continues it; past an inner knot it is another span's polynomial,
/// not the surface). A procedural surface is one piece ([`same_piece`]).
fn in_home(s: &Surface, home: Point2, a: Ivl, b: Ivl) -> bool {
    let Surface::Nurbs(n) = s else {
        return true;
    };
    let inside = |axis: ParamAxis, m: f64, x: Ivl| {
        let kv = n.knot_vector(axis);
        let Ok(span) = kv.span(m, Approach::Above) else {
            return false;
        };
        let (k, d) = (kv.knots(), kv.domain());
        match (k.get(span), k.get(span + 1)) {
            (Some(&lo), Some(&hi)) => {
                let lo = if lo <= d.min() { f64::NEG_INFINITY } else { lo };
                let hi = if hi >= d.max() { f64::INFINITY } else { hi };
                lo <= x.lo && x.hi <= hi
            }
            _ => false,
        }
    };
    inside(ParamAxis::U, home.x, a) && inside(ParamAxis::V, home.y, b)
}
