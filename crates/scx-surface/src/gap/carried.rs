// Written for solidcorex. Apache-2.0.
//! A cubic edge beside another torus's chart of a cubic (an offset ring's cut, issue #4160).
//!
//! The cut of a ring has the pcurve `p(t) = chart⁻¹(K(t))`, the chart its torus's and `K` the cubic it was cut
//! on ([`OnChart`](scx_curve::OnChart)). The offset ring keeps `p`, so its edge `C` is fitted to `T(p(t))` on
//! the new torus `T`. The angles of `p(t)` are those of `K(t)` about the old torus: with `(x, y, z)` its
//! coordinates in the chart's frame, `rho = |(x, y)|` and `h = |(rho - R, z)|`, their cosines and sines are
//! `(x, y) / rho` and `(rho - R, z) / h`. So `T(p(t)) - C(t)` is read on one Taylor model in `t` over a piece of
//! both cubics, where the field's interval jets of the chart, each enclosed for itself, lose what the two
//! curves have in common and need thousands of pieces for one fit.
//!
//! The chart and the torus go through their quarter arcs' formulas, whose rounded constants turn and scale the
//! angles by a few units in the last place: [`super::angle_pad`] holds both.

use scx_curve::{ChartKind, Curve, Curve2, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::taylor_model::TmN;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;

use super::compose::{one_span, span_piece};
use super::{Aim, Bracket, Field, MAX_ARC_INDEX, PcurveField, Short, angle_pad, cuts_in};
use crate::{Surface, Torus};

type Model = TmN<6>;

/// The field of such an edge, its pieces bounded by [`Self::upper`].
pub(super) struct Carried<'a> {
    field: &'a PcurveField<'a>,
    torus: &'a Torus,
    /// The cubic the pcurve is the chart of.
    k: &'a NurbsCurve<3>,
    c: &'a NurbsCurve<3>,
    /// The chart's origin and axes, and its torus's major radius.
    o: [Ivl; 3],
    axes: [[Ivl; 3]; 3],
    major: Ivl,
    pad: f64,
    /// A piece bounded at or under this needs no tighter bound.
    enough: f64,
}

/// A polynomial cubic.
fn cubic(c: &Curve) -> Option<&NurbsCurve<3>> {
    match c {
        Curve::Nurbs(n) if n.degree() == 3 && !n.is_rational() => Some(n),
        _ => None,
    }
}

/// The coordinates over `[a, b]` of a cubic, in one span of it.
fn cubic_piece(c: &NurbsCurve<3>, (a, b): (f64, f64)) -> Option<[[Ivl; 3]; 4]> {
    let k = one_span(c.knots(), 3, a, b)?;
    let at = |i: usize| c.points().get(i).copied();
    let pts = span_piece(c.knots(), 3, k, at, (Ivl::from(a), Ivl::from(b)))?;
    pts.try_into().ok()
}

impl<'a> Carried<'a> {
    /// The field read so over `[lo, hi]` where its shapes are these; `None` for any other, and where `[lo, hi]`
    /// leaves the span the pcurve's reference line was made over: run on past it, the line lifts the angles by
    /// any number of turns, and the pad is for few.
    pub(super) fn new(field: &'a PcurveField<'a>, (lo, hi): (f64, f64), aim: Aim) -> Option<Self> {
        let (Surface::Torus(torus), Curve2::OnChart(on)) = (field.surface, field.pcurve) else {
            return None;
        };
        let ChartKind::Torus { major } = on.chart().kind() else {
            return None;
        };
        let over = on.over();
        if on.shift() != ParamShift::NONE || !(over.min() <= lo && hi <= over.max()) {
            return None;
        }
        let (k, c) = (cubic(on.curve())?, cubic(field.curve)?);
        // The quarter arcs of the two angles. Over its span the line stays between its ends, and the lift is
        // within half a turn of it: a turn is to spare.
        let turns = on
            .reference()
            .iter()
            .flat_map(|p| [p.x, p.y])
            .fold(1.0, |m: f64, x| m.max(x.abs() + 1.0));
        let arcs = round_up(4.0 * turns);
        if arcs.is_nan() || arcs > MAX_ARC_INDEX {
            return None;
        }
        let size = torus.major().mm().abs() + torus.minor().mm().abs();
        let f = on.chart().frame();
        let o = f.origin();
        let lift = |v: Vec3| [v.x, v.y, v.z].map(Ivl::from);
        Some(Self {
            field,
            torus,
            k,
            c,
            o: [o.x, o.y, o.z].map(Ivl::from),
            axes: [
                lift(*f.x()),
                lift(*f.y()),
                lift(*f.z() * on.chart().sense().sign()),
            ],
            major: Ivl::from(major.mm()),
            pad: round_up(4.0 * size * angle_pad(arcs)),
            enough: match aim {
                // perf: a piece within the allowance is not read by the jets too.
                Aim::Against(a) | Aim::Decide { allowance: a, .. } => a,
                Aim::Width(_) | Aim::Bound { .. } => f64::NEG_INFINITY,
            },
        })
    }

    /// The pieces' ends over `[lo, hi]`: the knots of both cubics, found by halving.
    pub(super) fn cuts(&self, lo: f64, hi: f64) -> Vec<f64> {
        let mut breaks = Vec::new();
        for knots in [self.k.knots(), self.c.knots()] {
            let from = knots.partition_point(|&k| k <= lo);
            let to = knots.partition_point(|&k| k < hi);
            breaks.extend_from_slice(knots.get(from..to).unwrap_or_default());
        }
        cuts_in(lo, hi, &breaks, |_, _| 1)
    }

    /// A bound on the gap over `[a, b]`; `None` across a knot, or where the cubic is too near the axis or the
    /// middle of the tube to be read.
    fn upper(&self, a: f64, b: f64) -> Option<f64> {
        let k = cubic_piece(self.k, (a, b))?;
        let c = cubic_piece(self.c, (a, b))?;
        let along = |[x, y, z]: [Ivl; 3]| {
            Model::from_cubic_bernstein(k.map(|[p, q, r]| {
                let [o0, o1, o2] = self.o;
                (p - o0) * x + (q - o1) * y + (r - o2) * z
            }))
        };
        let [x, y, z] = self.axes.map(along);
        let rho = (x * x + y * y).sqrt_tm();
        let off = rho.add_ivl(-self.major);
        let h = (off * off + z * z).sqrt_tm();
        if !rho.range().is_positive() || !h.range().is_positive() {
            return None;
        }
        let (by_rho, by_h) = (rho.recip(), h.recip());
        let r = Ivl::from(self.torus.minor().mm());
        let radius = (off * by_h)
            .scale(r)
            .add_ivl(Ivl::from(self.torus.major().mm()));
        let p = self
            .torus
            .axes()
            .at_in((x * by_rho, y * by_rho), radius, (z * by_h).scale(r));
        let c = [c.map(|[x, ..]| x), c.map(|[_, y, _]| y), c.map(|[.., z]| z)]
            .map(Model::from_cubic_bernstein);
        let [cx, cy, cz] = c;
        let gap = [p.x - cx, p.y - cy, p.z - cz].map(|d| d.range());
        if !gap.iter().all(|d| d.is_finite()) {
            return None;
        }
        let upper = round_up(norm3_upper(gap.map(Ivl::mag)) + self.pad);
        upper.is_finite().then_some(upper)
    }
}

impl Field for Carried<'_> {
    type Mark = Ivl;

    fn at(&self, t: f64, budget: &mut Budget, stop: &Stop) -> Result<(Bracket, Ivl), Short> {
        self.field.at(t, budget, stop)
    }

    fn over(
        &self,
        a: (f64, Ivl),
        b: (f64, Ivl),
        _: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Short> {
        stop.check().map_err(|_| Short::Stopped)?;
        // Both bounds are fixed work a piece, whose ends are charged.
        let upper = self.upper(a.0, b.0).unwrap_or(f64::INFINITY);
        if upper <= self.enough {
            return Ok(upper);
        }
        Ok(upper.min(self.field.piece(a, b)))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Chart, OnChart};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;

    use super::*;
    use crate::pcurve_edge_gap;

    fn rng(mut s: u64) -> impl FnMut() -> f64 {
        move || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let x = s ^ (s >> 31);
            (x >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    /// The bound is never under the gap seen along the piece, and close to it on most: cubics on and off the old
    /// torus, over the arcs' breaks, both senses, the new tube thinner and fatter, far from the origin.
    #[test]
    fn a_carried_cut_is_never_under_the_gap_seen() {
        let mut r = rng(5);
        let (mut told, mut close) = (0_u32, 0_u32);
        for i in 0..1_200 {
            let mut sym = || 2.0 * r() - 1.0;
            let major = scx_num::fmath::powf(10.0, 1.5 + 1.5 * sym());
            let minor = major * (0.5 + 0.4 * sym());
            let away = [0.0, 1e2, 1e4][i % 3];
            let frame = Frame::new(
                Point3::new(away * sym(), away * sym(), away * sym()),
                Vec3::new(sym(), sym(), 1.1),
                Vec3::new(1.1, sym(), 0.0),
            )
            .unwrap();
            let sense = [Sense::Forward, Sense::Reversed][i % 2];
            let ring = |r: f64| {
                let (major, r) = (Length::from_mm(major), Length::from_mm(r));
                Torus::new(frame, major, r, sense).unwrap()
            };
            let (old, new) = (ring(minor), ring(minor * (0.85 + 0.25 * sym())));
            let size = [1e-3, 1e-2, 0.05, 0.2][i % 4];
            let at = Point2::new(
                [0.0, 0.25, 0.6, 0.97][i % 4] + 0.01 * sym(),
                [0.5, 0.0, 0.3, 0.8, 1.0][i % 5] + 0.01 * sym(),
            );
            let uv = [-1.0, -0.3, 0.3, 1.0].map(|x| {
                let (u, v) = (x + 0.2 * sym(), 0.6 * x + 0.2 * sym());
                Point2::new(at.x + size * u, at.y + size * v)
            });
            let knots = || KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
            let err = minor * size * [0.0, 1e-6, 1e-2][i % 3];
            let mut beside = |s: &Torus| {
                let pts = uv.map(|p| s.point(p).to_array().map(|x| x + err * sym()));
                Curve::Nurbs(Arc::new(
                    NurbsCurve::new(knots(), pts.to_vec(), None).unwrap(),
                ))
            };
            let (k, curve) = (beside(&old), beside(&new));
            let chart: Chart = Surface::Torus(old).chart().unwrap();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let ends = [0.0, 1.0].map(|t| {
                let (p, near) = (
                    chart.inverse(k.point(t)),
                    if t == 0.0 { uv[0] } else { uv[3] },
                );
                Point2::new(p.x + (near.x - p.x).round(), p.y + (near.y - p.y).round())
            });
            let pcurve = Curve2::OnChart(Arc::new(OnChart::new(k, chart, over, ends).unwrap()));
            let surface = Surface::Torus(new);
            let field = PcurveField {
                surface: &surface,
                pcurve: &pcurve,
                curve: &curve,
                arcs: crate::gap::arcs_of(&surface),
                lift: None,
            };
            let carried = Carried::new(&field, (0.0, 1.0), Aim::Against(0.0)).unwrap();
            let Some(upper) = carried.upper(0.0, 1.0) else {
                // only a piece some 140 degrees long is too long to be read whole
                assert!(size > 0.1, "case {i}: no bound at {size}");
                continue;
            };
            told += 1;
            let slack = 1e-14 * (away + major);
            // an even walk, then finer about its worst place: a peak lies between samples
            let (mut most, mut worst, mut lo, mut hi) = (0.0_f64, 0.0_f64, 0.0_f64, 1.0_f64);
            for _ in 0..4 {
                let step = (hi - lo) / 64.0;
                for n in 0..=64 {
                    let t = (lo + step * f64::from(n)).min(1.0);
                    let d = (surface.point(pcurve.point(t)) - curve.point(t)).length();
                    if d > most {
                        (most, worst) = (d, t);
                    }
                    assert!(d <= upper + slack, "case {i} at {t}: {upper} under {d}");
                }
                (lo, hi) = ((worst - step).max(0.0), (worst + step).min(1.0));
            }
            close += u32::from(upper <= 2.0 * most + slack);
            let aim = Aim::Width(0.01 * most + slack);
            let (mut budget, stop) = (Budget::new(1 << 16), Stop::new());
            let gap = pcurve_edge_gap(&surface, &pcurve, &curve, &over, aim, &mut budget, &stop);
            let gap = gap.unwrap();
            assert!(
                gap.lower() <= most + slack && most <= gap.upper() + slack,
                "case {i}: {most} {gap:?}"
            );
        }
        assert!(told >= 900, "{told}");
        assert!(close > told / 2, "{close} of {told}");
    }

    /// Past the span of the pcurve's reference line the angles may be lifted by any number of turns, which the pad
    /// does not hold: the field is not read so there, whichever way the curves run, and up to the span's very ends
    /// it is. The gap's upper end is never under the distance evaluated.
    #[test]
    fn past_its_reference_the_lift_is_not_taken_for_a_small_one() {
        let ring = |r: f64| {
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let (major, minor) = (Length::from_mm(14.0), Length::from_mm(r));
            Torus::new(frame, major, minor, Sense::Forward).unwrap()
        };
        let (old, new) = (ring(4.0), ring(5.0));
        let at = Point2::new(0.043, 0.02);
        let still = |s: &Torus| {
            let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
            let pts = vec![s.point(at).to_array(); 4];
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
        };
        let (k, curve) = (still(&old), still(&new));
        let chart: Chart = Surface::Torus(old).chart().unwrap();
        let surface = Surface::Torus(new);
        for (span, turned) in [(3e-12, 0.14), (0.25, 0.14), (0.25, 0.0)] {
            let over = Extent1d::new(0.0, span).unwrap();
            let ends = [at, Point2::new(at.x + turned, at.y)];
            let on = OnChart::new(k.clone(), chart, over, ends).unwrap();
            for (on, curve, flip) in [
                (on.clone(), curve.clone(), 1.0),
                (on.reversed(), curve.reversed(), -1.0),
            ] {
                let pcurve = Curve2::OnChart(Arc::new(on));
                let field = PcurveField {
                    surface: &surface,
                    pcurve: &pcurve,
                    curve: &curve,
                    arcs: crate::gap::arcs_of(&surface),
                    lift: None,
                };
                let of = |to: f64| if flip > 0.0 { (0.0, to) } else { (-to, 0.0) };
                let read = |to: f64| Carried::new(&field, of(to), Aim::Against(1e-5)).is_some();
                assert!(read(span) && read(0.5 * span), "{span} {flip}");
                assert!(!read(span.next_up()) && !read(1.0), "{span} {flip}");
                for to in [span, 1.0] {
                    let (lo, hi) = of(to);
                    let ask = Extent1d::new(lo, hi).unwrap();
                    let (mut budget, stop) = (Budget::new(1 << 16), Stop::new());
                    let aim = Aim::Against(1e-5);
                    let gap =
                        pcurve_edge_gap(&surface, &pcurve, &curve, &ask, aim, &mut budget, &stop);
                    let upper = match gap {
                        Ok(b) => b.upper(),
                        Err(crate::GapError::Undecided { reached, .. }) => reached.upper(),
                        Err(e) => panic!("{e:?}"),
                    };
                    for t in [lo, 0.5 * (lo + hi), hi] {
                        let d = (surface.point(pcurve.point(t)) - curve.point(t)).length();
                        assert!(
                            d <= upper + 1e-13,
                            "{span} {flip} {to} at {t}: {upper} under {d}"
                        );
                    }
                }
            }
        }
    }
}
