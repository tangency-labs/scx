// Written for solidcorex. Apache-2.0.
//! Where a chamfer held from its edge turns back on itself past the edge's end (row `PF14361`).
//!
//! Held `d` from the edge, a foot `F` of the section at the edge's point `C` moves on along the edge at
//! the rate `1 - (F - C) . K`, `K` the edge's curvature vector there. Where the edge bends round the
//! foot as tightly as the foot is far from it, the rate passes zero: the foot stands still, then
//! runs back, and the strip folds over itself. On a flat that narrows to a tip that is just before
//! the edge turns round the tip.
//!
//! **Between two readings.** The search ([`first`]) halves the stretch until the rate is shown above
//! zero over all of a part, from the edge's derivatives and boxes of both feet, and reads a part's two
//! ends only where [`HALVINGS`] halvings have not shown it: the last cell is a thousandth of the stretch.
//! At a spine's end with no speed nothing is enclosed, and the last cell is an eighth
//! ([`HALVINGS_AT_A_LEAD`]). A foot that runs back and on again within one last cell can be missed, and the
//! net then runs on through it. [`refuse_folded`] refuses a net that the full check's health test flags
//! as folded. That test is sampled: it need not flag every reversal missed here.

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, RailSpan, Size};
use scx_surface::{Definition, Flaw, Surface, nurbs_health, procedural_health};

use super::{BlendFace, FaceEnd, GeomError};
use crate::flat::{Halt, pay};

/// Told of work before it is done.
pub(super) type Paid<'a> = dyn FnMut(u64) -> Result<(), Halt> + 'a;

/// How often [`first`] halves a span's stretch before it reads what is left at its ends.
const HALVINGS: u32 = 10;

/// The same at a spine's end with no speed, whose sections stand square to a direction of their own
/// ([`scx_surface::blend::Lead`]): nothing is enclosed there.
const HALVINGS_AT_A_LEAD: u32 = 3;

/// The stations read in each stretch for where the section is farthest past ([`farthest`]).
const STEPS: u32 = 8;

/// The first station from `lo` to `far`, either way along the spine, where a foot of `blend`, a
/// chamfer held from its edge, runs back; `None` where none does (module docs). `foot_box` holds
/// a foot's parameters over a part ([`foot_box`]).
///
/// # Errors
///
/// `paid`'s.
pub(super) fn first(
    blend: &Blend,
    [lo, far]: [f64; 2],
    foot_box: impl Fn(usize, [f64; 2]) -> Option<Extent2d>,
    paid: &mut Paid<'_>,
) -> Result<Option<f64>, Halt> {
    let side = if far < lo {
        Approach::Below
    } else {
        Approach::Above
    };
    let back = |t: f64, paid: &mut Paid<'_>| {
        paid(1)?;
        Ok(runs_back_at(blend, t, side))
    };
    let mut parts = vec![([lo, far], 0)];
    while let Some(([a, b], halved)) = parts.pop() {
        paid(1)?;
        let leads = [a, b].iter().any(|&t| blend.lead_at(t).is_some());
        let most = if leads { HALVINGS_AT_A_LEAD } else { HALVINGS };
        if !leads && runs_on_over(blend, [a, b], &foot_box, paid)? {
            continue;
        }
        if halved < most {
            let mid = 0.5 * (a + b);
            parts.push(([mid, b], halved + 1));
            parts.push(([a, mid], halved + 1));
            continue;
        }
        if back(b, paid)? {
            return Ok(Some(first_held([a, b], back, paid)?));
        }
        if back(a, paid)? {
            return Ok(Some(a));
        }
    }
    Ok(None)
}

/// Whether both feet are shown to run on along the edge everywhere between the stations `a` and `b`.
/// `false` where that is not shown.
fn runs_on_over(
    blend: &Blend,
    [a, b]: [f64; 2],
    foot_box: impl Fn(usize, [f64; 2]) -> Option<Extent2d>,
    paid: &mut Paid<'_>,
) -> Result<bool, Halt> {
    let edge = blend
        .spine()
        .enclose_derivs_over::<2>(Ivl::new(a.min(b), a.max(b)));
    let [d1, d2] = edge.d;
    let speed = d1.x.square() + d1.y.square() + d1.z.square();
    if !(speed.lo > 0.0) {
        return Ok(false);
    }
    // a foot `d` off, square to the edge, is nowhere past the bend's centre where `d |K| < 1`
    let turn = cross(d1, d2);
    let turn = (turn.x.square() + turn.y.square() + turn.z.square()).sqrt();
    let cube = speed * speed.sqrt();
    for (j, s) in blend.supports().iter().enumerate() {
        let held = match blend.size() {
            Size::Chords(o) => o.get(j).map(|d| d.mm().abs()),
            _ => None,
        };
        if held.is_some_and(|d| (cube - Ivl::from(d) * turn).lo > 0.0) {
            continue;
        }
        let Some(uv) = foot_box(j, [a, b]) else {
            return Ok(false);
        };
        paid(s.surface().box_work(uv) as u64)?;
        let Some(at) = s.surface().box_over(uv) else {
            return Ok(false);
        };
        let (lo, hi) = (at.min(), at.max());
        let off = Vec3::new(
            Ivl::new(lo.x, hi.x) - edge.point.x,
            Ivl::new(lo.y, hi.y) - edge.point.y,
            Ivl::new(lo.z, hi.z) - edge.point.z,
        );
        let bend = off.x * d2.x + off.y * d2.y + off.z * d2.z;
        if !((speed - bend).lo > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

fn cross(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}

/// A box of support `j`'s parameters that holds its foot between the stations `a` and `b` of `span`:
/// the rail's own control points over that part, and how far the exact foot may stand from it. In floating
/// point: how the points round is not bounded.
pub(super) fn foot_box(span: &RailSpan, j: usize, [a, b]: [f64; 2]) -> Option<Extent2d> {
    let [t0, t1] = span.t();
    let at = |t: f64| ((t - t0) / (t1 - t0)).clamp(0.0, 1.0);
    let c = *span.controls().get(j)?;
    // the control points over `[p, q]`, each the cubic's blossom
    let (p, q) = (at(a.min(b)), at(a.max(b)));
    let lerp = |x: Point2, y: Point2, s: f64| x + (y - x) * s;
    let blossom = |r: [f64; 3]| {
        let [c0, c1, c2, c3] = c;
        let [r0, r1, r2] = r;
        let [x, y, z] = [lerp(c0, c1, r0), lerp(c1, c2, r0), lerp(c2, c3, r0)];
        lerp(lerp(x, y, r1), lerp(y, z, r1), r2)
    };
    let own = Extent2d::hull([[p, p, p], [p, p, q], [p, q, q], [q, q, q]].map(blossom))?;
    let [u1, v1, u2, v2] = span.deviation();
    let (du, dv) = if j == 0 { (u1, v1) } else { (u2, v2) };
    let (lo, hi) = (own.min(), own.max());
    // a little wider, relative to each bound: no proof of the rounding above, which may cancel
    let wide = |d: f64, x: f64| d + 1e-15 * (1.0 + x.abs());
    Extent2d::from_bounds(
        lo.x - wide(du, lo.x),
        lo.y - wide(dv, lo.y),
        hi.x + wide(du, hi.x),
        hi.y + wide(dv, hi.y),
    )
}

/// Whether a foot of the section at `t` stands still or runs back, as the trace reads it
/// (`Tracer::folds`), the edge read from `side`.
fn runs_back_at(blend: &Blend, t: f64, side: Approach) -> bool {
    let j = blend.spine().jet::<2>(t, side);
    let [d1, d2] = j.d;
    let feet = (blend.supports().iter()).map(|s| s.surface().point(s.rail().point(t)));
    if let Some(l) = blend.lead_at(t) {
        let dj = l.jet::<2>(t);
        let d = dj.point - Point3::ORIGIN;
        let [e1, e2] = dj.d;
        let n2 = d.length_squared();
        let perp = |v: Vec3| v - d * (v.dot(d) / n2);
        let s = l.factor(t);
        let bend = if s == 0.0 {
            perp(e2) * (l.sense() / n2)
        } else {
            perp(e1) * (1.0 / (s * n2))
        };
        return feet
            .into_iter()
            .any(|p| !(1.0 - (p - j.point).dot(bend) > 0.0));
    }
    let speed = d1.length_squared();
    feet.into_iter()
        .any(|p| !(speed - (p - j.point).dot(d2) > 0.0))
}

/// How near two stations between `lo` and `hi` are one: the spine's resolution there.
fn one_station([lo, hi]: [f64; 2]) -> f64 {
    1e-9 * (1.0 + hi.abs().max(lo.abs()))
}

/// The first station from `lo` to `hi` that `held` holds at, by bisection: it holds at `hi`. `held` pays
/// for each reading.
pub(super) fn first_held(
    [mut lo, mut hi]: [f64; 2],
    held: impl Fn(f64, &mut Paid<'_>) -> Result<bool, Halt>,
    paid: &mut Paid<'_>,
) -> Result<f64, Halt> {
    let res = one_station([lo, hi]);
    if held(lo, paid)? {
        return Ok(lo);
    }
    while (hi - lo).abs() > res {
        let mid = 0.5 * (lo + hi);
        if held(mid, paid)? {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(hi)
}

/// The station of `stretches` where `by` is largest, and its value there: the largest of [`STEPS`]
/// stations in each, then by thirds between the two beside it. `by` pays for each reading. The largest it
/// read: one between two stations may be larger.
pub(super) fn farthest(
    stretches: &[[f64; 2]],
    by: impl Fn(f64, &mut Paid<'_>) -> Result<f64, Halt>,
    paid: &mut Paid<'_>,
) -> Result<(f64, f64), Halt> {
    let (mut top, mut beside) = ((f64::NAN, f64::NEG_INFINITY), None::<[f64; 2]>);
    let mut last = None;
    for &[a, b] in stretches {
        for k in 0..=STEPS {
            let t = if k == STEPS {
                b
            } else {
                a + (b - a) * (f64::from(k) / f64::from(STEPS))
            };
            if last == Some(t) {
                continue;
            }
            let d = by(t, paid)?;
            if d > top.1 {
                (top, beside) = ((t, d), Some([last.unwrap_or(t), t]));
            } else if let Some([_, after]) = &mut beside
                && last == Some(top.0)
            {
                *after = t;
            }
            last = Some(t);
        }
    }
    let Some([mut lo, mut hi]) = beside else {
        return Ok(top);
    };
    let res = one_station([lo, hi]);
    while (hi - lo).abs() > res {
        let third = (hi - lo) / 3.0;
        let (a, b) = (lo + third, hi - third);
        let (x, y) = (by(a, paid)?, by(b, paid)?);
        for (t, d) in [(a, x), (b, y)] {
            if d > top.1 {
                top = (t, d);
            }
        }
        if x < y {
            lo = a;
        } else {
            hi = b;
        }
    }
    Ok(top)
}

/// `made`, a strip that `turned` back before it was clear of the end faces told as that where the end
/// faces' cut has no piece between its rails: none of its sections gets past them.
///
/// # Errors
///
/// `made`'s, or [`GeomError::TurnsBack`] for [`GeomError::RibNeedsGeneral`].
pub(super) fn told(
    made: Result<BlendFace, GeomError>,
    turned: bool,
    edge: EdgeId,
) -> Result<BlendFace, GeomError> {
    made.map_err(|e| match e {
        GeomError::RibNeedsGeneral { .. } if turned => GeomError::TurnsBack { edge },
        e => e,
    })
}

/// Refuses a held chamfer's `face`, its net run on past an end, that the full check's health test flags as
/// folded: its net's control points double back. Where the strip `turned` back before it was clear of the
/// end faces, its surface may have no flaw at all, and the curves fitted to its rails and cut ribs must be
/// shown to pass the check's tests of an edge, over the whole knot spans the check reads. This judges what
/// was built: the exact chamfer may have room where its fit is refused.
///
/// perf: one reading of the net's control points for each held chamfer face run on past an end; the shape
/// tests of up to four curves only where the strip turns back there.
///
/// # Errors
///
/// [`GeomError::TurnsBack`]; a spent budget or a stop.
pub(super) fn refuse_folded(
    face: &BlendFace,
    turned: bool,
    edge: EdgeId,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    let flaws = match &face.surface {
        Surface::Nurbs(n) => {
            pay(n.points().points().len() as u64, budget, stop)?;
            nurbs_health(n).flaws
        }
        Surface::Procedural(p) => {
            let held = match p.definition() {
                Definition::Blend(b) => b.net().points().points().len(),
                _ => p.net().points().points().len(),
            };
            pay(held as u64, budget, stop)?;
            procedural_health(p).flaws
        }
        _ => Vec::new(),
    };
    if flaws.contains(&Flaw::Folds) || turned && !flaws.is_empty() {
        return Err(GeomError::TurnsBack { edge });
    }
    if !turned {
        return Ok(());
    }
    let rails = face
        .rails
        .iter()
        .filter(|r| !r.pole)
        .map(|r| (&r.curve, r.over));
    let ribs = face.ends.iter().filter_map(|e| match e {
        FaceEnd::Cut { rib, .. } => Some((&rib.curve, rib.over)),
        _ => None,
    });
    for (curve, over) in rails.chain(ribs) {
        let Curve::Nurbs(c) = curve else { continue };
        match scx_check::passes_as_an_edge(c, over, res, budget, stop) {
            Ok(true) => {}
            Ok(false) => return Err(GeomError::TurnsBack { edge }),
            Err(scx_check::CheckError::Exhausted { limit }) => {
                return Err(GeomError::Exhausted(scx_num::budget::Exhausted { limit }));
            }
            Err(_) => return Err(GeomError::Stopped),
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_curve::{Curve2, Ellipse};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::{Section, Side, Support};
    use scx_surface::{Cylinder, Plane};

    /// The steps of the rails below over a turn.
    const N: usize = 20_000;

    /// A chamfer held `d` from the whole edge of a flat cut through a shaft of radius 1: an ellipse 10 by 1.
    /// Its foot on the flat is drawn from the ellipse's own normal. The foot on the shaft is left at the
    /// edge: no reading here is of it.
    fn shaft(d: f64) -> Blend {
        let (c, s) = (0.1, 0.99_f64.sqrt());
        let mm = Length::from_mm;
        let long = Vec3::new(c, 0., s);
        let n = Vec3::new(s, 0., -c);
        let flat = Frame::new(Point3::ORIGIN, n, long).unwrap();
        let (x, y) = (flat.x().as_vec(), flat.y().as_vec());
        let round = Cylinder::new(Frame::WORLD, mm(1.), Sense::Forward).unwrap();
        let edge = Ellipse::new(flat, mm(10.), mm(1.), Sense::Forward).unwrap();
        let spine = Curve::Ellipse(edge);
        let drawn = |at: &dyn Fn(f64) -> [f64; 2]| {
            let (from, to) = (-2., 2.);
            let t = |k: usize| from + (to - from) * k as f64 / N as f64;
            let mut knots = vec![from];
            knots.extend((0..=N).map(t));
            knots.push(to);
            let points = (0..=N).map(|k| at(t(k))).collect();
            let knots = KnotVector::new(1, knots).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let on_flat = drawn(&|t| {
            let j = spine.jet::<1>(t, Approach::Above);
            let [d1] = j.d;
            let way = n.cross(d1);
            let way = way * (1. / way.length());
            // toward the ellipse's middle
            let way = if way.dot(Point3::ORIGIN - j.point) < 0. {
                -way
            } else {
                way
            };
            let f = (j.point + way * d) - Point3::ORIGIN;
            [f.dot(x), f.dot(y)]
        });
        let on_round = drawn(&|t| {
            let p = spine.point(t);
            [fmath::atan2(p.y, p.x), p.z]
        });
        Blend::new(
            [
                Support::new(
                    Arc::new(Surface::Plane(Plane::new(flat))),
                    Side::Front,
                    on_flat,
                ),
                Support::new(Arc::new(Surface::Cylinder(round)), Side::Front, on_round),
            ],
            spine,
            Size::Chords([mm(d); 2]),
            Section::Chord,
        )
        .unwrap()
    }

    #[allow(clippy::unnecessary_wraps)]
    fn free(_: u64) -> Result<(), Halt> {
        Ok(())
    }

    /// Row `PF14361`. The edge bends the tightest at its tip, to a radius of 0.1. Held 0.12 from it the foot runs
    /// back over 0.072 of the 2.1 searched, and on again: no eighth of the way shows it, and the
    /// search finds where it starts, from either side. Held 0.09 it never runs back.
    #[test]
    fn a_foot_that_runs_back_and_on_again_between_readings_is_found() {
        // radius `((99 sin^2 t + 1)^1.5) / 10`
        let start = fmath::asin(((fmath::powf(1.2, 2. / 3.) - 1.) / 99.).sqrt());
        let b = shaft(0.12);
        for over in [[-1., 1.1], [1.1, -1.]] {
            let [lo, far] = over;
            let eighth = |k: u32| lo + (far - lo) * f64::from(k) / 8.;
            assert!((0..=8).all(|k| !runs_back_at(&b, eighth(k), Approach::Above)));
            let got = first(&b, over, |_, _| None, &mut free).unwrap().unwrap();
            let want = if lo < far { -start } else { start };
            assert!((got - want).abs() < 1e-4, "{got}, not {want}");
        }
        for over in [[-1., 1.1], [1.1, -1.]] {
            assert_eq!(
                first(&shaft(0.09), over, |_, _| None, &mut free).unwrap(),
                None
            );
        }
    }

    /// The search is paid for before each part is read: with one unit less than it takes it is spent,
    /// and a stop set while it runs ends it.
    #[test]
    fn the_search_is_paid_for_and_stopped() {
        let b = shaft(0.12);
        let go = |budget: &mut Budget, stop: &Stop, at: u64| {
            let mut calls = 0;
            let mut paid = |n: u64| {
                calls += 1;
                if calls == at {
                    stop.set();
                }
                pay(n, budget, stop)
            };
            let got = first(&b, [-1., 1.1], |_, _| None, &mut paid);
            (got, calls)
        };
        let (got, units) = go(&mut Budget::unlimited(), &Stop::new(), 0);
        assert!(got.is_ok_and(|t| t.is_some()) && units < 500, "{units}");
        assert!(go(&mut Budget::new(units), &Stop::new(), 0).0.is_ok());
        let (got, _) = go(&mut Budget::new(units - 1), &Stop::new(), 0);
        assert!(matches!(got, Err(Halt::Exhausted(_))));
        let (got, calls) = go(&mut Budget::unlimited(), &Stop::new(), units / 2);
        assert!(matches!(got, Err(Halt::Stopped)) && calls == units / 2);
    }

    /// The largest value read, over two stretches either way along the spine.
    #[test]
    fn the_farthest_station_is_found_over_all_stretches() {
        for s in [1., -1.] {
            let by = |t: f64, _: &mut Paid<'_>| Ok(3. - (t * s - 1.3) * (t * s - 1.3));
            let (at, most) = farthest(&[[0., s], [s, 2. * s]], by, &mut free).unwrap();
            assert!((at - 1.3 * s).abs() < 1e-6 && (most - 3.).abs() < 1e-12);
        }
    }
}
