// Written for solidcorex. Apache-2.0.
//! Asked edges that are NURBS curves slowing to a stop at an end, written before the blend as
//! the same curve by an even parameter: a straight one as its line (row `PF1211`), one along a
//! circle as its arc and one run by the square of the way from the end as the curve it runs
//! along (row `PF9133`).
//!
//! **What.** A NURBS edge whose first or last control point is repeated has no first
//! derivative at that end (`C'(t) = 0`): it runs on along its curve, but only its second
//! derivative says where. The blend's spine is the edge by its own parameter, and both the
//! station's plane row `(v - C).C'` and the march's steps in `t` degenerate there: the plane
//! row loses its rank, the box test over a span reaching the end sees `C'` run from zero to
//! its full length and contracts only on spans far shorter than their distance from the end,
//! and past the end the end piece's polynomial turns back along the edge (`C(t0 - h) =
//! C(t0 + h)` for a doubled point), so the blend cannot run on to an end face that leans out,
//! and whether it reaches one square to the edge is the sign of a rounding. The pin's blend
//! reads the limiting direction there (SMLib's `Evaluate` with nonzero tangents) and samples
//! its march.
//!
//! **How.** The spine is reparametrised up front, and its pcurves
//! on its faces are written again exact; nothing else of the body changes, and every id is kept.
//! The decision reads the edge alone.
//! - A straight edge (its first derivative at an end of its interval exactly zero, its control
//!   points on the line through its ends and running along it one way, [`Curve::line_within`]
//!   at no distance, positive weights) is the segment between its ends, point for point. It is
//!   written as the degree 1 NURBS line through them, which [`Curve::as_line`] reads as a line
//!   by that parameter.
//! - An edge that lies along a circle's arc between its ends is written as that arc
//!   ([`Curve::runs_along_arc`]), by its angle. Beside a face that is a net, whose exact pcurve
//!   must be a NURBS curve, it is `Q` as below, else the arc's NURBS form.
//! - Any other edge `C(t) = Q(u^2)`, `u` the share of the way from an end, is written as `Q`, of half
//!   the degree ([`NurbsCurve::run_by_square`]): the same points in the same order, with a speed
//!   at the end, going on past it as the curve does.
//!
//! Both only where the edge has no speed at an end, and where the whole distance between the edge
//! as stored and the curve written is at most the scaled zero of the edge's own size (the pin's
//! measure of two equal curves, but of the edge and not of where it lies) and the document's
//! accuracy. For `Q` that is the cut to the edge's interval, every halving and their roundings,
//! at each parameter; for an arc it is between the two as point sets, and at their ends. So the
//! roundings of the control points decide nothing, and an edge so far out that they are larger
//! than that is left as it is.
//!
//! **When not.** Another curved edge with no speed at an end is blended by its own parameter
//! ([`scx_surface::blend::Lead`], row `PF1246`). So is an edge whose new pcurves the exact writer
//! cannot give on one of its faces. Nothing else falls back.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::scaled_zero;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::proportion::CurveEnd;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::insert::InsertError;
use crate::plan::BlendAsk;
use crate::pole_fault::unfinished;

/// The curve `edge` runs along with a speed at its ends, with its interval, where the edge is a
/// NURBS curve written with none at one ([module](self)), and its faces; `None` for any other
/// edge.
fn even(body: &Brep, edge: EdgeId, doc: Document) -> Option<(EdgeShape, Vec<FaceId>)> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let faces: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .any(|l| l.uses.iter().any(|u| u.edge == edge))
        })
        .map(scx_brep::Face::id)
        .collect();
    let net = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .any(|f| matches!(f.surface(), Surface::Nurbs(_)));
    let even = evenly(n, *interval, net, doc.resolution().approx().mm())?;
    Some((even, faces))
}

/// The curve `n` runs along over `interval` ([module](self)), its form chosen for the faces
/// beside it: a `net` or none. It stands no farther from `n` than the scaled zero of the size of
/// `n`'s part there, nor than `accuracy`, wherever the part lies.
fn evenly(
    n: &Arc<NurbsCurve<3>>,
    interval: Extent1d,
    net: bool,
    accuracy: f64,
) -> Option<EdgeShape> {
    let curve = Curve::Nurbs(n.clone());
    let nurbs = |c: NurbsCurve<3>| EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(c)),
        interval,
    };
    if let Some(line) = even_line(&curve, interval) {
        return Some(nurbs(line));
    }
    let still =
        |t: f64, side| curve.jet::<1>(t, side).d[0].length() * interval.length() <= accuracy;
    if !(still(interval.min(), Approach::Above) || still(interval.max(), Approach::Below)) {
        return None;
    }
    let own = n.trimmed(interval).ok()?;
    let size = (0..3)
        .map(|k| {
            let at = |p: &[f64; 3]| p.get(k).copied().unwrap_or(f64::NAN);
            let low = own.points().iter().map(at).fold(f64::INFINITY, f64::min);
            let high = own
                .points()
                .iter()
                .map(at)
                .fold(f64::NEG_INFINITY, f64::max);
            high - low
        })
        .fold(0.0, f64::max);
    let within = scaled_zero([size]).min(accuracy);
    let arc = || even_arc(n, interval, net, within);
    let half = || even_curve(n, interval, within).map(nurbs);
    // the arc's NURBS form breaks at the circle's quarters, a hair from the end of an edge a hair
    // longer: beside a net the curve of one piece is first
    if net {
        half().or_else(arc)
    } else {
        arc().or_else(half)
    }
}

/// The degree 1 NURBS line `curve` is over `interval`, where it is straight and has no first
/// derivative at an end of it.
fn even_line(curve: &Curve, interval: Extent1d) -> Option<NurbsCurve<3>> {
    let [ta, tb] = [interval.min(), interval.max()];
    let still = |t: f64, side| curve.jet::<1>(t, side).d[0] == Vec3::ZERO;
    if !(still(ta, Approach::Above) || still(tb, Approach::Below)) {
        return None;
    }
    curve.line_within(interval, 0.0)?;
    let ends = [curve.point(ta), curve.point(tb)].map(|p| [p.x, p.y, p.z]);
    let knots = KnotVector::new(1, vec![ta, ta, tb, tb]).ok()?;
    NurbsCurve::new(knots, ends.to_vec(), None).ok()
}

/// The circle's arc `n` runs along over `over`, no point of either farther than `within` from the
/// other, where it has no speed at an end of it: none that would take it farther than that over
/// the whole interval. Written as its NURBS form beside a `net`, whose exact pcurve of it is a
/// NURBS curve; that form's distance from the circle counts in `within` too.
///
/// It is read about `n`'s own first point, since the bound's roundings are of the coordinates;
/// the roundings of moving there and back count.
fn even_arc(n: &NurbsCurve<3>, over: Extent1d, net: bool, within: f64) -> Option<EdgeShape> {
    let origin = Vec3::from(*n.points().first()?);
    let edge = moved(n, -origin)?;
    let still = |t: f64, side| edge.jet::<1>(t, side).d[0].length() * over.length() <= within;
    if !(still(over.min(), Approach::Above) || still(over.max(), Approach::Below)) {
        return None;
    }
    let (circle, interval, off) = edge.runs_along_arc(over, within)?;
    let arc = Curve::Circle(circle);
    let (local, curve, form_off) = if net {
        let form = arc.nurbs_over(interval).ok()?;
        let curve = moved(&form, origin)?;
        let form = Curve::Nurbs(Arc::new(form));
        let (_, off) = form.stays_on_circle(interval, &circle, within)?;
        (form, curve, off)
    } else {
        let f = circle.frame();
        let frame = Frame::new(f.origin() + origin, f.z().as_vec(), f.x().as_vec())?;
        let far = Circle::new(frame, circle.radius(), circle.sense()).ok()?;
        (arc, Curve::Circle(far), 0.0)
    };
    // each bound is twice a curve's distance from the arc between its ends, and does not hold
    // where those ends are: they count beside them
    let gap = |t: f64, s: f64| edge.point(t).distance(local.point(s));
    let ends = gap(over.min(), interval.min()).max(gap(over.max(), interval.max()));
    let coordinate =
        (n.points().iter().flatten()).fold(circle.radius().mm(), |m, x| m.max(x.abs()));
    // there, twice such a coordinate, and back, in three coordinates
    let moves = gamma(6) * (coordinate + circle.radius().mm());
    let whole = 0.5 * (off + form_off) + ends + moves;
    (whole <= within).then_some(EdgeShape::Curve { curve, interval })
}

/// `n` moved by `by`: its control points, each coordinate rounded once.
fn moved(n: &NurbsCurve<3>, by: Vec3) -> Option<Curve> {
    let points = n
        .points()
        .iter()
        .map(|&p| (Point3::from(p) + by).to_array());
    let weights = n.weights().map(<[f64]>::to_vec);
    let n = NurbsCurve::new(n.knot_vector().clone(), points.collect(), weights).ok()?;
    Some(Curve::Nurbs(Arc::new(n)))
}

/// The curve `n` runs along over `interval`, where it has no speed at an end and runs by the
/// square of the way from it; halved again where that one does too. The distances of all the
/// halvings are at most `within` together.
fn even_curve(n: &NurbsCurve<3>, interval: Extent1d, within: f64) -> Option<NurbsCurve<3>> {
    let halved = |c: &NurbsCurve<3>, left: f64| {
        [CurveEnd::Start, CurveEnd::End]
            .into_iter()
            .find_map(|end| c.run_by_square(interval, end, left))
            .map(|(even, off)| (even, (Ivl::from(left) - Ivl::from(off)).lo))
    };
    let (mut out, mut left) = halved(n, within)?;
    while let Some(next) = halved(&out, left) {
        (out, left) = next;
    }
    Some(out)
}

/// `body` with each asked edge that is a NURBS curve with no speed at an end written by an even
/// parameter, and its faces' pcurves of it written again exact ([module](self)). `None` where no
/// asked edge is one, or where an exact pcurve of the new curve is refused on one of its faces
/// (the body is then blended as given).
///
/// # Errors
///
/// [`InsertError::Finish`] where the draft does not finish.
pub(crate) fn straightened(
    body: &Brep,
    asks: &[BlendAsk],
    doc: Document,
) -> Result<Option<Brep>, InsertError> {
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let lines: Vec<(EdgeId, EdgeShape, Vec<FaceId>)> = picks
        .into_iter()
        .filter_map(|e| even(body, e, doc).map(|(c, f)| (e, c, f)))
        .collect();
    if lines.is_empty() {
        return Ok(None);
    }
    let faces: BTreeSet<FaceId> = lines
        .iter()
        .flat_map(|(_, _, f)| f.iter().copied())
        .collect();
    let mut draft = body.edit();
    // each face's other uses as they are, resolved before the edges change
    let Some(mut kept) = faces
        .iter()
        .map(|&f| draft.kept_uses(f, &doc).map(|k| (f, k)))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    for (e, line, _) in &lines {
        let Some(geom) = draft.edge_mut(*e) else {
            return Ok(None);
        };
        geom.shape = line.clone();
    }
    for (f, k) in &mut kept {
        for (e, _, _) in &lines {
            drop(k.take(*e));
        }
        let Some(view) = draft.face(*f) else {
            return Ok(None);
        };
        let surface = view.surface().clone();
        let loops: Vec<Vec<_>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        // the exact writer's refusal leaves the body as given (module docs)
        let Ok(written) = draft.exact_loops_kept(&surface, &loops, &doc, k) else {
            return Ok(None);
        };
        let edited = draft.edit_face(*f, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = w.bound;
                }
            }
        });
        if edited.is_none() {
            return Ok(None);
        }
    }
    let (straight, _) = draft.finish(&doc).map_err(unfinished(doc.resolution()))?;
    Ok(Some(straight))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;

    const ACCURACY: f64 = 1e-6;

    fn quartic(points: [[f64; 3]; 5]) -> Arc<NurbsCurve<3>> {
        quartic_with(points, None)
    }

    fn quartic_with(points: [[f64; 3]; 5], weights: Option<Vec<f64>>) -> Arc<NurbsCurve<3>> {
        let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
        Arc::new(NurbsCurve::new(knots, points.to_vec(), weights).unwrap())
    }

    /// `x = 12 t^2, y = 0.01 t^3 + v t` stands 0.6 um and more from every curve by `t^2`, at any
    /// height `h`: its height does not make it one. For `v = 0` it stops at its start, else it has
    /// speed at both ends.
    #[test]
    fn a_far_coordinate_makes_no_curve_a_square() {
        for h in [0.0, 34_359_738_368.0] {
            for v in [0.0, 0.001] {
                let mut points = [
                    [0.0, 0.0, h],
                    [0.0, v / 4.0, h],
                    [2.0, v / 2.0, h],
                    [6.0, 0.0025 + 3.0 * v / 4.0, h],
                    [12.0, 0.01 + v, h],
                ];
                for _ in 0..2 {
                    let n = quartic(points);
                    for net in [false, true] {
                        let got = evenly(&n, n.domain(), net, ACCURACY);
                        assert!(got.is_none(), "{h} {v} {net}: {got:?}");
                    }
                    points.reverse();
                }
            }
        }
    }

    /// `(12 t^2, 5 t^4)` is the parabola `(12 s, 5 s^2)`, from either end and a metre away.
    #[test]
    fn a_square_is_known_away_from_the_origin() {
        for h in [0.0, 1000.0] {
            let mut points = [[0.0, 0.0], [0.0, 0.0], [2.0, 0.0], [6.0, 0.0], [12.0, 5.0]]
                .map(|[x, y]| [x + h, y + h, h]);
            for end in [0.25, 0.75] {
                let n = quartic(points);
                let Some(EdgeShape::Curve { curve, interval }) =
                    evenly(&n, n.domain(), false, ACCURACY)
                else {
                    panic!("{h} {end}")
                };
                assert_eq!(interval, n.domain());
                let far = (curve.point(end) - Point3::new(3.0 + h, 0.3125 + h, h)).length();
                assert!(far < 1e-11, "{h} {end}: {far}");
                points.reverse();
            }
        }
    }

    /// A quarter circle of radius 10 run by the square of the way from an end, beside a net and
    /// not, where it is and 100 and a metre away; at 2^35 its own coordinates are too coarse.
    #[test]
    fn an_arc_is_known_away_from_the_origin() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let weights = [1.0, 1.0, (2.0 + w) / 3.0, w, 1.0];
        let (q, m) = (10.0 * w, (20.0 + 10.0 * w) / 3.0);
        let flat = [
            [10.0, 0.0],
            [10.0, 0.0],
            [m, 10.0 * w / 3.0],
            [q, q],
            [0.0, 10.0],
        ];
        for h in [0.0, 100.0, 1000.0, 34_359_738_368.0] {
            let points = std::array::from_fn(|i| {
                let ([x, y], w) = (flat[i], weights[i]);
                [x / w + h, y / w + h, h]
            });
            let n = quartic_with(points, Some(weights.to_vec()));
            for n in [n.clone(), Arc::new(n.reversed())] {
                for net in [false, true] {
                    let got = even_arc(&n, n.domain(), net, scaled_zero([10.0]));
                    let Some(EdgeShape::Curve { curve, interval }) = got else {
                        assert!(h > 1e9, "{h} {net}");
                        continue;
                    };
                    assert!(h < 1e9, "{h} {net}");
                    for i in 0..=8 {
                        let p =
                            curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                        let r = (p - Point3::new(h, h, h)).length();
                        assert!((r - 10.0).abs() < 2e-12, "{h} {net} {i}: {r}");
                    }
                }
            }
        }
    }
}
