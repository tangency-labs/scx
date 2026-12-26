// Written for solidcorex. Apache-2.0.
//! A finished branch's runs of short spans refitted smooth (PF2150, PF2478; coordinator
//! rulings of 12-09: the compaction hook where a Branch finishes, with a smooth refit in place
//! of the pin's collapse, `intersect::trace_refit::collapse_trace`, #28389).
//!
//! A march that halves its steps into a node or a rim leaves runs of spans far shorter than
//! the edge's accuracy, where the ill-conditioned crossing direction turns the curve by
//! degrees over nanometres (26766#2: twenty-odd C0 joints of up to 4.7 degrees in the last
//! 6.4e-6 mm before a tangent node, the end tangent 23 degrees off the incoming one). Their
//! joints read in the body check as kinks (`CurveShape::Kink`), their legs as a radius under
//! the floor (`CurveShape::Radius`, `TrimShape::Sharp`, PF2251). A collapse turns a run into
//! one C0 joint and keeps its turn; here each run and its neighbourhood becomes one smooth
//! piece, once, where a branch is finished, before any consumer writes it, on a structural
//! trigger: a span under [`SHORT_SHARE`] of the domain and shorter in space than the bar, or a
//! C0 joint the body check's kink test does not pass ([`scx_curve::unsmooth_corners`], row
//! PF2836: 26766#2's E22, the field path's chords about the tight bend of a hyperbola beside a
//! saddle junction, spans of 3.4e-5 mm on a radius of about 5.7e-4 mm, each joint turning 2.7
//! to 5.4 degrees; such a joint is given one derivative, row PF3845).
//!
//! **What moves.** The 3D curve and both pcurves together
//! ([`scx_surface::trace_refit::smooth_trace`]), each run's window one Bezier piece: `C^1` to
//! the pieces kept at an inner end, free at the domain's end (a direction inside the run is
//! not one the march determined); then each such joint outside the windows given the
//! derivative that moves its legs least, only the two legs about it moving (PF3845: seam 2's knee, eighteen joints of 1
//! to 7 degrees in `1.7e-4` of parameter, which one Bezier through them moved `6.95e-6`, past
//! the bar); every member within its certified distance of its source (`e` in space for the
//! 3D curve) and within the bar. The ends' points of every member are kept to
//! the bit, so the branch's [`Ends`](super::traced::Ends), nodes and seams are unchanged.
//!
//! **The certificate.** Each pcurve's image against the curve and the curve against each
//! surface are proved again on the new curves by the certified gap searches, aimed at the
//! source's claim, or bounded by that claim grown by the members' moves (the triangle
//! inequality), whichever is less, within the bar, or the branch is left as traced. Only the
//! windows are searched (SD284): outside them every member is its source to the bit, where the
//! source's claims still hold. A crossing's claim is of the intersection, which no gap search
//! proves: the true point the old curve was within `d` of is within `d + e` of the new one
//! (the triangle inequality), and so is each surface.
//!
//! A branch is left as it is where a pcurve is not a B-spline on the 3D curve's knots (a
//! closed-form chart inverse, a fitted side), a member is rational, no window is refitted
//! within the bar, or a re-proof does not end within it.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, unsmooth_corners};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_nurbs::NurbsCurve;
use scx_nurbs::short_runs::{short_run, up};
use scx_surface::trace_refit::{Member, TraceMember, smooth_trace};
use scx_surface::{Aim, Bracket, GapError, Surface, curve_surface_gap, pcurve_edge_gap};

use super::traced::{Branch, Certificate, CurveBound, OnSurface, Reading, Traced, WallSpans};

/// The share of a branch's domain under which a span is short: the pin's
/// `COMPACT_SPAN_SHARE` (`topology::edgeuse::p3`, #28389).
pub(crate) const SHORT_SHARE: f64 = 1e-3;

/// `t` with each branch's runs of short spans collapsed (module docs), `a`, `b` the surfaces
/// its pcurves are on, `bar` (mm) what its bounds must stay within; the re-proof's gap
/// searches charge `budget` and poll `stop`. With `refused_past` (mm), the caller's need of a
/// branch where it refuses any branch past it ([`super::intersect_within`]), a crossing branch
/// whose claim is already past that is left as traced: a refit adds its move to the claim
/// (the triangle inequality, [`compact`]), so the claim stays past the need whatever the refit,
/// and the caller refuses the branch either way.
pub(super) fn compacted(
    mut t: Traced,
    [a, b]: [&Surface; 2],
    bar: f64,
    refused_past: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Traced {
    for br in &mut t.branches {
        // judged by what the pin's span test read where the march's sampled arm took the
        // spans (row PF3824, `Certificate::read`), as the caller judges it
        let judged = |d: Length| br.certificate.read.map_or(d, |r| r.curve);
        if let (Some(need), CurveBound::ToIntersection(d)) = (refused_past, br.certificate.curve)
            && (judged(d).mm().is_nan() || judged(d).mm() > need)
        {
            continue;
        }
        if let Some(c) = compact(br, [a, b], bar, budget, stop) {
            *br = c;
        }
    }
    t
}

/// The shortest parameter step over which `c` moves at most `bar` in space: `bar` over a
/// bound on its speed, the largest of `p |P_(i+1) - P_i| / (t_(i+p+1) - t_(i+1))` (a
/// polynomial B-spline's derivative is the spline of those legs, within their hull). `None`
/// where the bound is not finite and positive.
fn floor_for(c: &NurbsCurve<3>, bar: f64) -> Option<f64> {
    let k = c.knot_vector();
    let p = k.degree();
    let knots = k.knots();
    #[allow(clippy::cast_precision_loss)]
    let pf = p as f64;
    let mut speed = 0.0_f64;
    for (i, w) in c.points().windows(2).enumerate() {
        let [Some(lo), Some(hi)] = [knots.get(i + 1), knots.get(i + p + 1)] else {
            return None;
        };
        let h = hi - lo;
        let (Some(p0), Some(p1)) = (w.first(), w.get(1)) else {
            return None;
        };
        let leg = p0
            .iter()
            .zip(p1)
            .map(|(x0, x1)| (x1 - x0) * (x1 - x0))
            .sum::<f64>()
            .sqrt();
        if h > 0.0 {
            speed = speed.max(up(pf * up(leg) / h));
        } else if leg > 0.0 {
            return None;
        }
    }
    let floor = bar / up(speed);
    (floor.is_finite() && floor > 0.0).then_some(floor)
}

/// `br` with its runs of short spans collapsed, or `None` where none is (module docs).
fn compact(
    br: &Branch,
    [a, b]: [&Surface; 2],
    bar: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Branch> {
    let dom = br.curve.domain();
    // A span is short under the pin's share of the domain and only where it is shorter in
    // space than the bar (12-09 ruling): its parameter length under `floor_for`.
    let min_span = (SHORT_SHARE * (dom.max() - dom.min())).min(floor_for(&br.curve, bar)?);
    // A joint the body check's test 8 (or 6) does not pass where the trace's chords turn about
    // a bend tighter than their spacing (PF2836): given one derivative, the spans carry the
    // bend (PF3845). A joint
    // that is a corner of the curve (a knot line of a surface only continuous there) is
    // refitted only where every member stays within the bar and is proved again, as a run.
    // perf: two enclosed tangents per C0 joint of the branch (a march branch has none but at
    // creases; a field branch written as chords has one per vertex), PF2836.
    let corners = unsmooth_corners(&Curve::Nurbs(Arc::clone(&br.curve)));
    // (the structural trigger, before any copy: most branches have no short span and no
    // joint the check fails)
    if corners.is_empty() {
        short_run(br.curve.knot_vector(), min_span, f64::NEG_INFINITY)?;
    }
    let [Curve2::Nurbs(pa), Curve2::Nurbs(pb)] = &br.pcurves else {
        return None;
    };
    let cert = &br.certificate;
    // A branch whose pcurves' claims are already past the bar (a tangent contact's loose
    // residual) is left as traced: its re-proof against the bar would not end within it.
    let r = |o: OnSurface| match o {
        OnSurface::Within(w) => w.mm(),
        OnSurface::Exact => 0.0,
    };
    // Where the march's sampled arm took the spans, what the pin's span test read of them
    // decides, as the caller judges the branch (row PF3824, `Certificate::read`); the bounds
    // are carried as recorded beside it.
    let read = cert.read;
    let held = match read {
        Some(x) => x.on_surface[0].mm().max(x.on_surface[1].mm()),
        None => r(cert.on_surface[0]).max(r(cert.on_surface[1])),
    };
    if held.is_nan() || held > bar {
        return None;
    }
    let members = [
        TraceMember::Space(&br.curve),
        TraceMember::OnSurface(pa, a),
        TraceMember::OnSurface(pb, b),
    ];
    // Each run and its neighbourhood refitted smooth (12-09 ruling: a collapse keeps the run's
    // turn as one C0 joint), every member moved at most the bar; the bounds that matter are
    // proved again below on the smoothed curves, whatever the move.
    let out = smooth_trace(&members, bar, min_span, &corners).ok()??;
    let [
        Member::Space(c),
        Member::OnSurface(ua),
        Member::OnSurface(ub),
    ] = out.curves.as_slice()
    else {
        return None;
    };
    let [e, img_a, img_b] = *out.bounds.as_slice() else {
        return None;
    };
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let pcurves = [
        Curve2::Nurbs(Arc::new(ua.clone())),
        Curve2::Nurbs(Arc::new(ub.clone())),
    ];
    // The bounds proved again on the refitted curves (12-09 ruling): each pcurve's image against
    // the curve, and the curve against each surface, by the certified gap search aimed at the
    // source's claim, or by the claim grown by the moves (below). A bound that does not end
    // within the bar leaves the branch as traced.
    //
    // Only the windows are searched (SD284), soundly: each of the four gaps is the supremum
    // over the parameter of a distance that reads the members at that one parameter and the
    // fixed surfaces only (`|S(p(t)) - C(t)|`, the pcurve's image against the curve at the same
    // parameter; `dist(C(t), S)`, the curve against the whole surface). Outside `out.over`
    // every member is its source to the bit (`smooth_window`'s `over`: the window and the
    // spans its knot insertions recompute; a later window refits the curves an earlier one
    // left, so the union holds of the result), so there that distance is the source's, which
    // the branch's certificate already bounds: a pcurve's residual by its `on_surface`, the
    // curve's distance from each surface by `curve.to_surfaces()` (a crossing's true point
    // lies on both surfaces). The bound over the whole domain is then the larger of that claim
    // and the search over the windows. Where the claim is past the bar (or not a number) only a
    // search can bring the bound under it, and the whole domain is searched, as before.
    let windows = merged(&out.over);
    // the largest coordinate the searches read: the curve's
    let scale = c
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let proved = |gap: Result<Bracket, GapError>| -> Option<f64> {
        let g = gap.ok()?.upper();
        (g <= bar).then_some(g)
    };
    // Each pcurve's image against the curve, beside the searches, by the triangle inequality:
    // at one parameter the new image is within the image bound of the old one (`img`, the
    // uv move through the surface's speed), the old image within the source's claim of the old
    // curve, and that within `e` of the new curve (12-14 review: a joint's move of `6e-9`
    // re-proved by a search aimed at the bar alone loosened a `2.4e-10` claim to `2.1e-6`).
    let on_a = reproved(
        r(cert.on_surface[0]),
        read.map(|x| x.on_surface[0].mm()),
        up(e + img_a),
        &windows,
        &dom,
        [bar, scale],
        |o, aim| {
            proved(pcurve_edge_gap(
                a,
                &pcurves[0],
                &curve,
                o,
                aim,
                budget,
                stop,
            ))
        },
    )?;
    let on_b = reproved(
        r(cert.on_surface[1]),
        read.map(|x| x.on_surface[1].mm()),
        up(e + img_b),
        &windows,
        &dom,
        [bar, scale],
        |o, aim| {
            proved(pcurve_edge_gap(
                b,
                &pcurves[1],
                &curve,
                o,
                aim,
                budget,
                stop,
            ))
        },
    )?;
    // The curve against each surface: within `e` more than the source was (the triangle
    // inequality), beside the searches. A crossing's claim with no reading needs neither: the
    // true point lies on both surfaces, so the claim `d + e` below already bounds the curve's
    // distance from each (12-14 review: two searches over the whole domain per branch, where
    // the claim is past the bar, for a bound nothing reads).
    let held_to = cert.curve.to_surfaces().mm();
    let read_to = read.map(|x| x.curve.mm());
    let (to_a, to_b) = if matches!(cert.curve, CurveBound::ToIntersection(_)) && read.is_none() {
        let tri = up(held_to + e);
        ((tri, None), (tri, None))
    } else {
        let to_a = reproved(
            held_to,
            read_to,
            e,
            &windows,
            &dom,
            [bar, scale],
            |o, aim| proved(curve_surface_gap(&curve, o, a, aim, budget, stop)),
        )?;
        let to_b = reproved(
            held_to,
            read_to,
            e,
            &windows,
            &dom,
            [bar, scale],
            |o, aim| proved(curve_surface_gap(&curve, o, b, aim, budget, stop)),
        )?;
        (to_a, to_b)
    };
    let to_surfaces = to_a.0.max(to_b.0);
    // A crossing's claim is of the intersection, which no gap search proves: the true point
    // the old curve was within `d` of is within `d + e` of the compacted one (it moved at
    // most `e`), and never nearer than the compacted curve is to the surfaces.
    let grown = |d: Length| Length::from_mm(up(d.mm() + e).max(to_surfaces));
    // What the pin's span test read, carried as the bounds are (row PF3824): grown by the
    // move, and the windows' searches taken as they are of the bounds.
    let read = read.and_then(|x| {
        let to = to_a.1?.max(to_b.1?);
        let curve = match cert.curve {
            CurveBound::ToIntersection(_) => up(x.curve.mm() + e).max(to),
            CurveBound::ToSurfaces(_) => to,
        };
        Some(Reading {
            curve: Length::from_mm(curve),
            on_surface: [Length::from_mm(on_a.1?), Length::from_mm(on_b.1?)],
        })
    });
    let (on_a, on_b) = (on_a.0, on_b.0);
    let (curve_bound, away) = match cert.curve {
        CurveBound::ToIntersection(d) => (
            CurveBound::ToIntersection(grown(d)),
            cert.away.map(|w| {
                if in_balls(c, &out.over, &w.balls) {
                    w
                } else {
                    w.map(grown)
                }
            }),
        ),
        CurveBound::ToSurfaces(_) => (CurveBound::ToSurfaces(Length::from_mm(to_surfaces)), None),
    };
    let certificate = Certificate {
        curve: curve_bound,
        on_surface: [
            OnSurface::Within(Length::from_mm(on_a)),
            OnSurface::Within(Length::from_mm(on_b)),
        ],
        away,
        // The crossing of the surfaces the reads stand for, as the claim above: within `d + e`
        // of the compacted curve, `d` its certified distance from the old one, each piece's
        // box grown by `e` to hold the compacted curve's points beside it (row PF2656).
        definitions: cert.definitions.as_ref().map(|d| d.moved(e)),
        // The strip's spans no longer lie at the compacted curve's knots, so none is named;
        // the branch still runs through the strip (`Branch::contact`, PF3776).
        walls: cert.walls.as_ref().map(|_| WallSpans::from(Vec::new())),
        read,
        displaced: cert.displaced,
        at_cut: cert.at_cut,
        stretch: cert.stretch,
    };
    let Curve::Nurbs(curve) = curve else {
        return None;
    };
    Some(Branch {
        curve,
        pcurves,
        ends: br.ends,
        certificate,
    })
}

/// The parameter ranges `over`, ordered, those that overlap or meet joined, as intervals.
fn merged(over: &[[f64; 2]]) -> Vec<Extent1d> {
    let mut v = over.to_vec();
    v.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(v.len());
    for [lo, hi] in v {
        match out.last_mut() {
            Some(last) if lo <= last[1] => last[1] = last[1].max(hi),
            _ => out.push([lo, hi]),
        }
    }
    out.into_iter()
        .filter_map(|[lo, hi]| Extent1d::new(lo, hi))
        .collect()
}

/// A gap's bound over the whole domain `dom` from the `held` claim of the source and `gap`
/// (a proved search within the bar over a range to an aim, `None` otherwise) over each of
/// `windows`, where alone the curves may differ from their sources: the larger of `held` and
/// those (the argument at the call), or `held + moved` where that is less, `moved` what the
/// gap can have grown by at one parameter (the triangle inequality: the members' moves). The
/// windows are searched aimed at `held` (the source's claim is kept where they are proved
/// within it); where a search does not end within the bar, `held + moved` stands alone if it
/// is within the bar. Where `held` is past `bar` (or NaN), `gap` over `dom`, aimed at the bar.
///
/// With `read`, what the pin's span test read of the source where the march's sampled arm
/// took its spans (row PF3824, `Certificate::read`): it decides in place of `held`, and the
/// second answer is it carried alike (the larger of it and the windows' searches, or it
/// with `moved`, or the search over `dom`).
fn reproved(
    held: f64,
    read: Option<f64>,
    moved: f64,
    windows: &[Extent1d],
    dom: &Extent1d,
    [bar, scale]: [f64; 2],
    mut gap: impl FnMut(&Extent1d, Aim) -> Option<f64>,
) -> Option<(f64, Option<f64>)> {
    let judged = read.unwrap_or(held);
    if judged.is_nan() || judged > bar {
        let g = gap(dom, Aim::near(bar))?;
        return Some((g, read.map(|_| g)));
    }
    let grown = |x: f64| up(x + moved);
    // (a claim of zero is never decided by a search aimed at it: the bar's aim then; nor one
    // finer than the search's own resolution at the curve's scale)
    let aim = Aim::near_at(if judged > 0.0 { judged } else { bar }, scale);
    let w = windows
        .iter()
        .try_fold(0.0_f64, |m, w| Some(m.max(gap(w, aim)?)));
    match w {
        Some(w) => Some((
            held.max(w).min(grown(held)),
            read.map(|x| x.max(w).min(grown(x))),
        )),
        None => (grown(judged) <= bar).then(|| (grown(held), read.map(grown))),
    }
}

/// Whether `c`, over each of the parameter ranges `over`, lies in one of `balls`: every control
/// point whose basis meets the range is within the ball's radius of its centre (the curve
/// there is in the points' hull, and a ball is convex). Then a point of `c` outside every
/// ball is outside `over`, where `c` is its source to the bit, and an [`Away`](super::traced::Away)
/// claim of the source holds of it unchanged.
fn in_balls(
    c: &NurbsCurve<3>,
    over: &[[f64; 2]],
    balls: &[Option<(scx_num::vector3d::Point3, Length)>; 2],
) -> bool {
    let (ks, pts, p) = (c.knots(), c.points(), c.degree());
    over.iter().all(|&[lo, hi]| {
        let first = ks
            .iter()
            .position(|&q| q > lo)
            .map_or(pts.len(), |i| i.saturating_sub(p + 1));
        let end = ks
            .iter()
            .rposition(|&q| q < hi)
            .map_or(pts.len(), |i| (i + 1).min(pts.len()));
        let Some(near) = pts.get(first..end) else {
            return false;
        };
        balls.iter().flatten().any(|&(o, rad)| {
            near.iter().all(|q| {
                let d = [q[0] - o.x, q[1] - o.y, q[2] - o.z];
                // (each difference's rounding: a unit in the last place of the larger term)
                let size = q
                    .iter()
                    .chain(&[o.x, o.y, o.z])
                    .fold(0.0_f64, |m, x| m.max(x.abs()));
                let norm = scx_num::fmath::hypot(scx_num::fmath::hypot(d[0], d[1]), d[2]);
                up(norm + 4.0 * f64::EPSILON * size) <= rad.mm()
            })
        })
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use std::sync::Arc;

    use scx_curve::Curve2;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::short_runs::{short_run, up};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_surface::{Plane, Surface};

    use scx_num::extent1d::Extent1d;

    use super::super::traced::Traced;
    use super::super::traced::{Branch, Certificate, CurveBound, End, Ends, OnSurface, Rim};
    use super::{SHORT_SHARE, compact, compacted, merged, reproved};
    use scx_curve::{Curve, unsmooth_corners};
    use scx_surface::Aim;

    /// A cubic on `[0, 1]` along `ends` (a straight line), with double knots at `at` as the
    /// march writes them between its Hermite steps.
    fn stepped<const D: usize>(ends: [[f64; D]; 2], at: &[f64]) -> NurbsCurve<D> {
        let [p, q] = ends;
        let lerp = |s: f64| core::array::from_fn(|i| p[i] + (q[i] - p[i]) * s);
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut c = NurbsCurve::new(
            kv,
            vec![lerp(0.0), lerp(1.0 / 3.0), lerp(2.0 / 3.0), lerp(1.0)],
            None,
        )
        .unwrap();
        for &x in at {
            c = c.insert_knot(x, 2).unwrap();
        }
        c
    }

    /// The x axis where the planes `z = 0` and `y = 0` cross: its uv is `(x, 0)` on both.
    fn planes() -> [Surface; 2] {
        let xz = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        [
            Surface::Plane(Plane::new(Frame::WORLD)),
            Surface::Plane(Plane::new(xz)),
        ]
    }

    fn branch(at: &[f64]) -> Branch {
        let within = OnSurface::Within(Length::from_mm(1e-9));
        Branch {
            curve: Arc::new(stepped([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]], at)),
            pcurves: [0, 1]
                .map(|_| Curve2::Nurbs(Arc::new(stepped([[0.0, 0.0], [10.0, 0.0]], at)))),
            ends: Ends::Open {
                start: End::Rim(Rim::A),
                end: End::Rim(Rim::B),
            },
            certificate: Certificate {
                curve: CurveBound::ToIntersection(Length::from_mm(1e-9)),
                on_surface: [within, within],
                away: None,
                definitions: None,
                walls: None,
                read: None,
                displaced: false,
                at_cut: false,
                stretch: None,
            },
        }
    }

    /// A branch whose march halved its steps into both ends has each end's run of spans under
    /// the floor collapsed into one joint: no short span is left, both ends are kept to the bit,
    /// every member is within its grown certificate of its source, and the bounds stay within
    /// the bar. A branch with no short span, no room under the bar, or runs whose spans are
    /// longer in space than the bar (1e-6 here), is left as it is.
    #[test]
    fn a_branch_s_runs_of_short_spans_are_collapsed_within_its_bar() {
        let [a, b] = planes();
        let steps = [2e-6, 5e-6, 1.1e-5, 0.3, 0.6, 1.0 - 1.1e-5, 1.0 - 4e-6];
        let br = branch(&steps);
        // the line runs 10 mm over [0, 1]: the end runs are 2e-5..7e-5 mm long a span
        let bar = 1e-4;
        let n = compact(&br, [&a, &b], bar, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(n.curve.points().len() < br.curve.points().len());
        assert_eq!(
            short_run(n.curve.knot_vector(), SHORT_SHARE, f64::NEG_INFINITY),
            None
        );
        assert_eq!(n.curve.points().first(), br.curve.points().first());
        assert_eq!(n.curve.points().last(), br.curve.points().last());
        assert_eq!(n.ends, br.ends);
        let e = n.certificate.curve.to_surfaces().mm() - 1e-9;
        assert!(matches!(n.certificate.curve, CurveBound::ToIntersection(_)));
        assert!(e > 0.0 && n.certificate.curve.to_surfaces().mm() <= bar);
        for o in n.certificate.on_surface {
            let OnSurface::Within(w) = o else {
                panic!("{o:?}")
            };
            assert!(w.mm() <= bar, "{w:?}");
        }
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let side = if i == 400 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = n.curve.point(t, side).unwrap();
            let q = br.curve.point(t, side).unwrap();
            let d = (0..3)
                .map(|k| (p[k] - q[k]) * (p[k] - q[k]))
                .sum::<f64>()
                .sqrt();
            assert!(d <= e, "t {t}: {d} > {e}");
        }
        assert_eq!(
            compact(
                &branch(&[0.3, 0.6]),
                [&a, &b],
                bar,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            None
        );
        assert_eq!(
            compact(&br, [&a, &b], 1e-9, &mut Budget::unlimited(), &Stop::new()),
            None
        );
        assert_eq!(
            compact(&br, [&a, &b], 1e-6, &mut Budget::unlimited(), &Stop::new()),
            None
        );
    }

    /// A polyline as a cubic writes its chords (every inner vertex a triple knot) through
    /// `pts`, on the chord-length parameter.
    fn chords<const D: usize>(pts: &[[f64; D]]) -> NurbsCurve<D> {
        let mut t = 0.0;
        let mut knots = vec![0.0; 4];
        let mut cps = vec![pts[0]];
        for (i, w) in pts.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            let len = (0..D)
                .map(|k| (b[k] - a[k]) * (b[k] - a[k]))
                .sum::<f64>()
                .sqrt();
            if i > 0 {
                knots.extend([t; 3]);
            }
            t += len;
            for s in [1.0 / 3.0, 2.0 / 3.0] {
                cps.push(core::array::from_fn(|k| a[k] + (b[k] - a[k]) * s));
            }
            cps.push(b);
        }
        knots.extend([t; 4]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), cps, None).unwrap()
    }

    /// The x axis's chords with one vertex `lift` off it in z, at 3.001 between vertices a
    /// thousandth apart, the rest a millimetre (the field path's chords about a bend tighter
    /// than their spacing, 26766's E22); each pcurve the axis's own chords, `(x, 0)` on both
    /// planes, each claim the lift.
    fn bent(lift: f64) -> Branch {
        let xs = [0.0, 1.0, 2.0, 3.0, 3.001, 3.002, 4.0, 5.0, 6.0];
        let p3: Vec<[f64; 3]> = xs
            .iter()
            .map(|&x| [x, 0.0, if x == 3.001 { lift } else { 0.0 }])
            .collect();
        let c = chords(&p3);
        // the pcurves on the curve's knots: the axis's points at the same parameters
        let p2: Vec<[f64; 2]> = c.points().iter().map(|q| [q[0], 0.0]).collect();
        let uv = NurbsCurve::new(c.knot_vector().clone(), p2, None).unwrap();
        let claim = Length::from_mm(lift.max(1e-9));
        Branch {
            curve: Arc::new(c),
            pcurves: [0, 1].map(|_| Curve2::Nurbs(Arc::new(uv.clone()))),
            ends: Ends::Open {
                start: End::Rim(Rim::A),
                end: End::Rim(Rim::B),
            },
            certificate: Certificate {
                curve: CurveBound::ToIntersection(claim),
                on_surface: [OnSurface::Within(claim); 2],
                away: None,
                definitions: None,
                walls: None,
                read: None,
                displaced: false,
                at_cut: false,
                stretch: None,
            },
        }
    }

    /// Row PF2836: a branch's chords that turn past the body check's one degree at joints
    /// where no span is short (a lift of 2e-5 over spans of 1e-3 turns each of three joints
    /// by 1.1 to 2.3 degrees) are refitted smooth through the two spans about each such joint:
    /// no joint the check fails is left, both ends are kept to the bit, the curve moved within
    /// its grown claim, every bound within the bar. Chords that turn less (a lift of 5e-6,
    /// under 0.6 degrees) are left as they are, as is a branch whose claims are past the bar.
    #[test]
    fn chords_turning_past_the_check_s_degree_are_refitted_smooth() {
        let [a, b] = planes();
        let bar = 1e-4;
        let br = bent(2e-5);
        let turned = Curve::Nurbs(Arc::clone(&br.curve));
        assert_eq!(unsmooth_corners(&turned).len(), 3);
        let n = compact(&br, [&a, &b], bar, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(unsmooth_corners(&Curve::Nurbs(Arc::clone(&n.curve))).is_empty());
        assert_eq!(n.curve.points().first(), br.curve.points().first());
        assert_eq!(n.curve.points().last(), br.curve.points().last());
        assert_eq!(n.ends, br.ends);
        let grown = n.certificate.curve.to_surfaces().mm();
        assert!(grown >= 2e-5 && grown <= bar, "{grown}");
        for o in n.certificate.on_surface {
            let OnSurface::Within(w) = o else {
                panic!("{o:?}")
            };
            assert!(w.mm() <= bar, "{w:?}");
        }
        let e = grown - 2e-5;
        let dom = br.curve.domain();
        for i in 0..=600 {
            let t = dom.min() + (dom.max() - dom.min()) * f64::from(i) / 600.0;
            let side = if i == 600 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = n.curve.point(t, side).unwrap();
            let q = br.curve.point(t, side).unwrap();
            let d = (0..3)
                .map(|k| (p[k] - q[k]) * (p[k] - q[k]))
                .sum::<f64>()
                .sqrt();
            assert!(d <= e, "t {t}: {d} > {e}");
        }
        let gentle = bent(5e-6);
        assert!(unsmooth_corners(&Curve::Nurbs(Arc::clone(&gentle.curve))).is_empty());
        let none = |br: &Branch, bar: f64| {
            compact(br, [&a, &b], bar, &mut Budget::unlimited(), &Stop::new())
        };
        assert_eq!(none(&gentle, bar), None);
        assert_eq!(none(&br, 1e-5), None);
    }

    /// The re-proof searches only the refitted windows (SD284), overlapping or meeting windows
    /// joined, aimed at the source's claim, and takes the larger of the claim and those
    /// searches, or the claim grown by the members' move where that is less (the triangle
    /// inequality); a claim past the bar (or NaN) is searched again over the whole domain,
    /// aimed at the bar; a window that does not prove within the bar leaves the grown claim,
    /// or the bound unproved where that is past the bar. On a branch, a pcurve claim looser
    /// than its re-proof is what the refitted branch carries, and a 3D curve's claim past the
    /// bar is searched again over the domain (the branch is still refitted, its claim grown).
    #[test]
    fn the_re_proof_searches_only_the_refitted_windows() {
        let ivl = |lo, hi| Extent1d::new(lo, hi).unwrap();
        let windows = merged(&[[0.7, 0.9], [0.0, 0.1], [0.05, 0.2], [0.9, 1.0]]);
        assert_eq!(windows, vec![ivl(0.0, 0.2), ivl(0.7, 1.0)]);
        let dom = ivl(0.0, 1.0);
        let mut asked = Vec::new();
        let mut gap = |o: &Extent1d, aim: Aim| {
            asked.push((*o, aim));
            Some(o.max() * 1e-6)
        };
        let (bar, scale) = (1e-5, 1.0);
        let re = |h, r, m, gap: &mut dyn FnMut(&Extent1d, Aim) -> Option<f64>| {
            reproved(h, r, m, &windows, &dom, [bar, scale], gap)
        };
        // (a move past the bar: the searches decide)
        assert_eq!(re(5e-7, None, 1.0, &mut gap), Some((1e-6, None)));
        assert_eq!(re(3e-6, None, 1.0, &mut gap), Some((3e-6, None)));
        assert_eq!(re(2e-5, None, 1.0, &mut gap), Some((1e-6, None)));
        assert_eq!(re(f64::NAN, None, 1.0, &mut gap), Some((1e-6, None)));
        // row PF3824: a source recorded past the bar whose spans the pin's test read within it
        // is judged by the reading (only the windows searched), each carried alike; one read
        // past it too is searched whole
        assert_eq!(
            re(2e-5, Some(5e-7), 1.0, &mut gap),
            Some((2e-5, Some(1e-6)))
        );
        assert_eq!(
            re(2e-5, Some(3e-5), 1.0, &mut gap),
            Some((1e-6, Some(1e-6)))
        );
        let held = |h: f64| Aim::near_at(h, scale);
        let whole = Aim::near(bar);
        assert_eq!(
            asked,
            [
                windows.iter().map(|&w| (w, held(5e-7))).collect::<Vec<_>>(),
                windows.iter().map(|&w| (w, held(3e-6))).collect(),
                vec![(dom, whole), (dom, whole)],
                windows.iter().map(|&w| (w, held(5e-7))).collect(),
                vec![(dom, whole)]
            ]
            .concat()
        );
        assert_eq!(re(5e-7, None, 1.0, &mut |_, _| None), None);
        // PF3845 review: a move under the searches' answer bounds the gap tighter, the claim
        // grown by it; a search that does not end within the bar leaves the grown claim; a
        // claim past the bar is searched whatever the move
        let mut gap = |o: &Extent1d, _: Aim| Some(o.max() * 1e-6);
        assert_eq!(
            re(5e-7, None, 1e-7, &mut gap),
            Some((up(5e-7 + 1e-7), None))
        );
        assert_eq!(
            re(5e-7, Some(2e-7), 1e-7, &mut |_, _| None),
            Some((up(5e-7 + 1e-7), Some(up(2e-7 + 1e-7))))
        );
        assert_eq!(re(2e-5, None, 0.0, &mut gap), Some((1e-6, None)));

        let [a, b] = planes();
        let steps = [2e-6, 5e-6, 1.1e-5, 0.3, 0.6, 1.0 - 1.1e-5, 1.0 - 4e-6];
        let bar = 1e-4;
        let mut br = branch(&steps);
        br.certificate.on_surface[0] = OnSurface::Within(Length::from_mm(3e-5));
        br.certificate.curve = CurveBound::ToIntersection(Length::from_mm(2e-4));
        let n = compact(&br, [&a, &b], bar, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let OnSurface::Within(w) = n.certificate.on_surface[0] else {
            panic!("{:?}", n.certificate.on_surface[0])
        };
        assert!(w.mm() >= 3e-5 && w.mm() <= bar, "{w:?}");
        assert!(matches!(n.certificate.curve, CurveBound::ToIntersection(_)));
        assert!(n.certificate.curve.to_surfaces().mm() > 2e-4);
    }

    /// Row SD293: for a caller that refuses every branch past its need
    /// ([`super::super::intersect_within`]), a crossing branch whose claim is already past
    /// the need is left as traced (a refit only adds its move to that claim), while the same
    /// branch is refitted for every other caller, and for one whose need the claim is within.
    #[test]
    fn a_crossing_branch_already_past_a_refusing_caller_s_need_is_left_as_traced() {
        let [a, b] = planes();
        let steps = [2e-6, 5e-6, 1.1e-5, 0.3, 0.6, 1.0 - 1.1e-5, 1.0 - 4e-6];
        let bar = 1e-4;
        let mut br = branch(&steps);
        br.certificate.curve = CurveBound::ToIntersection(Length::from_mm(2e-4));
        let traced = || Traced {
            branches: vec![br.clone()],
            ..Traced::default()
        };
        let run = |need: Option<f64>| {
            compacted(
                traced(),
                [&a, &b],
                bar,
                need,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        // the refusing caller's need is the bar: the branch past it is kept to the bit
        assert_eq!(run(Some(bar)), traced());
        // any other caller, or a need the claim is within, refits it (its claim grown)
        for need in [None, Some(1e-3)] {
            let got = run(need);
            let [n] = got.branches.as_slice() else {
                panic!("{got:?}")
            };
            assert!(n.curve.points().len() < br.curve.points().len());
            assert!(n.certificate.curve.to_surfaces().mm() > 2e-4);
        }
    }
}
