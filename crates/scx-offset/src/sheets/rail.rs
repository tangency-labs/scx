// Written for solidcorex. Apache-2.0.
//! An edge's image on a procedural offset surface (row PF1107, the pin's
//! `offset_surface_rail`): the edge's pcurve carried onto the offset by the surface step's
//! [`UvMap`], and its 3D curve the certified cubic fit of `t -> S(map(p(t)))`.
//!
//! The pin approximates the trimmed uv curve on a temporary offset surface
//! (`SmCrvOnSurf::ApproximateCurve` in `EdgeuseOffset`) and keeps the uv curve as the edge's
//! trim curve. Here the fit is [`fit_within`]'s, its every span's distance from the image
//! certified at the same parameter, so the use's gap `|S(p'(t)) - C(t)|` is proved by the
//! fit, not measured again: it is recorded on the use as the fit's bound, `Certified` (a fit
//! is never exact, so its use says by how much inside the zone too, 01 §2.1). The pcurve is
//! the source's under the map, exact, its kind kept. A fit whose search ends past the aim is
//! refused by name ([`Rail::Unproven`]), never recorded.
//!
//! An offset is one derivative less smooth than its base. Across a knot where the base is only
//! once differentiable the rail turns a corner, or its speed jumps, and the chord bound the fit
//! is certified by reads a second derivative that says nothing of that. So every piece of the
//! certificate is asked whether its uv enclosure holds such a line inside
//! ([`Smoothness`], read from the base's knots through its flips), whatever the rail's
//! direction, and one that does is bounded from the width of its slopes instead, which holds a
//! jump of any size at any place in it (row PF7538).
//!
//! A NURBS revolution's offset ([`Route::Revolved`]) is a NURBS net on the source's own `uv`
//! (its map the identity): there the image is the net at the source's pcurve, the spline
//! rim's ([`spline_rim::image`](crate::spline_rim)), exact along an iso line and fitted
//! within the aim, certified, otherwise. One fit per behaviour: the edge's image on a net
//! that shares the source's `uv` is that one.
//!
//! A cone's or torus's offset is one again ([`Route::Closed`]), on the source's `uv` but for a shift:
//! there an edge that is no line or circle has the image of its pcurve on the moved surface's net,
//! its gap proved on the surface itself ([`kept_image`]).
//!
//! [`Route::Closed`]: crate::surface::Route::Closed
//! [`Route::Revolved`]: crate::surface::Route::Revolved

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs::NurbsCurve;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, Joined, fit_within};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Procedural, Smoothness, Surface, UvMap};

use crate::error::OffsetError;
use crate::spline_rim::{Why, kept_image};

/// The fit's degree: the pin's `ApproximateCurve` makes cubic rails, as [`VolumeMap`]'s
/// fitted images are.
///
/// [`VolumeMap`]: scx_surface::VolumeMap
const DEGREE: usize = 3;

/// Why an edge has no fitted image on a procedural offset ([`EdgeImage::Rail`]).
///
/// [`EdgeImage::Rail`]: super::EdgeImage::Rail
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Rail {
    /// The offset surface is neither procedural nor a cone or torus nor a NURBS net on the
    /// source's `uv`: its edges are images in closed form or none.
    NotProcedural,
    /// The pcurve has no image of its own kind under the surface step's uv map.
    Unmapped,
    /// The fit's search ended with its bound past the aim.
    Unproven {
        /// The fit's bound, past the aim.
        bound: f64,
        /// Why the search stopped.
        ended: Ended,
    },
    /// The fitter refused, ran out of budget or was stopped.
    Fit(FitError),
    /// On a NURBS net on the source's `uv` (a revolution's offset), or on a cone or torus, the image
    /// has neither its exact restriction nor a fit certified within the aim. A spent budget or a stop
    /// there is [`Self::Fit`].
    OnNet,
}

/// An edge's image on the offset: its 3D curve over the source edge's parameter, its use's
/// pcurve and that use's certified record.
pub(super) struct Image {
    /// The fitted curve, on the source edge's interval.
    pub(super) curve: Curve,
    /// The use's pcurve on the offset surface, over the same parameter.
    pub(super) pcurve: Curve2,
    /// The fit's certified gap from `S(pcurve(t))`; `None` where the curve is the surface's
    /// own restriction, on it exactly.
    pub(super) recorded: Option<Arc<Recorded>>,
}

/// `t -> S(map(p(t)))` over the edge's interval, for the fit.
struct OnOffset<'a> {
    surface: &'a Procedural,
    pcurve: &'a Curve2,
    map: [[f64; 2]; 2],
    shift: [f64; 2],
    over: Extent1d,
    breaks: Vec<f64>,
    /// The surface's bounded `u` and `v` ranges, the uv held in (`None` along a period or an
    /// open end).
    held: [Option<(f64, f64)>; 2],
    /// The lines across which the offset is not once continuously differentiable, along the rail.
    corners: Smoothness,
}

impl OnOffset<'_> {
    /// The uv at `t`, on the surface.
    fn uv<T: Trig>(&self, t: T) -> [T; 2] {
        self.carried(self.pcurve.point_over(t))
    }

    /// The source's uv `p` on the surface.
    fn carried<T: Trig>(&self, p: Point2<T>) -> [T; 2] {
        let [[a, b], [c, d]] = self.map;
        let u = p.x * T::lift(a) + p.y * T::lift(b) + T::lift(self.shift[0]);
        let v = p.x * T::lift(c) + p.y * T::lift(d) + T::lift(self.shift[1]);
        // A face's pcurve lies in the surface's domain: an enclosure that passes a bounded end
        // by its own rounding is cut back to it, so a pcurve ending on a pole's side is read
        // on the pole's band (whose inner end holds the point), not past it.
        let hold = |x: T, h: Option<(f64, f64)>| match h {
            Some((lo, hi)) if x.ends().1 >= lo && x.ends().0 <= hi => x.clip(lo, hi),
            _ => x,
        };
        [hold(u, self.held[0]), hold(v, self.held[1])]
    }

    /// A box round the rail's uv. The pcurve is read by its control hull
    /// ([`Curve2::enclose_over`]), which a rational curve's positive weights keep finite where the
    /// evaluator's quotient over the whole range is not (review 1229V). A part whose box is not
    /// finite, or is wider than one `period` where the surface repeats, is halved: the box is then
    /// at most a period wider than the rail, and the copies of the surface it meets are the
    /// rail's own turns. Every part read is one unit of the budget.
    ///
    /// # Errors
    ///
    /// [`FitError::SourceNotFinite`] where a part with no room to be halved has no such box; the
    /// budget and the stop flag.
    fn reach(
        &self,
        period: [Option<f64>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Extent2d, FitError> {
        let [pu, pv] = period;
        let fits = |x: Ivl, p: Option<f64>| x.is_finite() && p.is_none_or(|p| x.hi - x.lo <= p);
        let mut all: Option<[Ivl; 2]> = None;
        let mut todo = vec![(self.over.min(), self.over.max())];
        while let Some((a, b)) = todo.pop() {
            stop.check()?;
            budget.charge(1)?;
            let [u, v] = self.carried(self.pcurve.enclose_over(a, b));
            if fits(u, pu) && fits(v, pv) {
                all = Some(all.map_or([u, v], |[x, y]| [x.hull(u), y.hull(v)]));
                continue;
            }
            let m = a + 0.5 * (b - a);
            if !(a < m && m < b) {
                return Err(FitError::SourceNotFinite { t: a });
            }
            todo.push((m, b));
            todo.push((a, m));
        }
        all.and_then(|[u, v]| Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi))
            .ok_or_else(|| FitError::SourceNotFinite { t: self.over.min() })
    }
}

impl CurveFn<3> for OnOffset<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let [u, v] = self.uv(t);
        // Each reading on the arcs its own middle is on (row `PF1147`): the breaks hold every
        // place the uv crosses from one arc to the next ([`cut_breaks`]), so an enclosure
        // between two breaks is on one arc in each direction, the one its middle picks.
        let mid = |x: T| {
            let (a, b) = x.ends();
            0.5 * (a + b)
        };
        let q = self.surface.eval(u, v, Point2::new(mid(u), mid(v)));
        [q.x, q.y, q.z]
    }

    // The offset is one derivative less smooth than its base: across a knot where the base is
    // only once differentiable the rail turns a corner or changes speed at once (row PF7538).
    // Asked of every piece's own uv enclosure, so a crossing is never missed by its rounding.
    fn joined(&self, a: f64, b: f64) -> Joined {
        if self.corners.is_empty() {
            return Joined::Smooth;
        }
        let [u, v] = self.uv(Ivl::new(a, b));
        match self.corners.inside(u, v) {
            None => Joined::Smooth,
            Some(c) if c < 0 => Joined::Broken,
            Some(_) => Joined::Kinked,
        }
    }

    // perf: a rail on a net's offset is read by the net's Taylor form, whose excess falls as a
    // piece is halved: the basis form's halved 8 mm rims for seconds (row PF7151), and an edge
    // aslant on a thickened loft's net took it twenty times as long (row PF9436).
    fn jet(&self, a: f64, b: f64) -> Option<[Jet2; 3]> {
        let [u, v] = self.uv(Jet2::variable(Ivl::new(a, b)));
        let uv = Extent2d::from_bounds(u.f.lo, v.f.lo, u.f.hi, v.f.hi)?;
        let s = self.surface.offset_jet_over(uv)?;
        let two = Ivl::from(2.0);
        let d1 = s.su * u.d1 + s.sv * v.d1;
        let d2 = s.suu * u.d1.sqr()
            + s.suv * (two * u.d1 * v.d1)
            + s.svv * v.d1.sqr()
            + s.su * u.d2
            + s.sv * v.d2;
        let jet = |f, d1, d2| Jet2 { f, d1, d2 };
        Some([
            jet(s.p.x, d1.x, d2.x),
            jet(s.p.y, d1.y, d2.y),
            jet(s.p.z, d1.z, d2.z),
        ])
    }
}

/// The image of the edge whose use on the source face runs along `pcurve` over `over`, on
/// the procedural offset `surface` reached through `map`: the cubic within `aim` of
/// `S(map(pcurve(t)))` at every parameter, its bound certified ([`fit_within`]), and the
/// pcurve under the map.
///
/// # Errors
///
/// [`Rail`]'s causes: a surface that is not procedural, a pcurve the map does not carry in
/// its kind, a fit that ends past the aim, the fitter's own refusals, budget and stop.
pub(super) fn image(
    surface: &Surface,
    map: &UvMap,
    pcurve: &Curve2,
    over: Extent1d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Image, Rail> {
    let procedural = match surface {
        Surface::Procedural(p) => p,
        Surface::Nurbs(net) if *map == UvMap::IDENTITY => {
            let fit =
                crate::spline_rim::image(net, pcurve, over, aim, budget, stop).map_err(|why| {
                    match why {
                        Why::Spent(e) => spent(&e, budget),
                        Why::Line | Why::Fit | Why::Unproven => Rail::OnNet,
                    }
                })?;
            return Ok(Image {
                curve: fit.curve,
                pcurve: pcurve.clone(),
                recorded: fit.bound,
            });
        }
        s if super::bends(s) => {
            let moved = carried(map, pcurve, budget)
                .map_err(|e| Rail::Fit(e.into()))?
                .ok_or(Rail::Unmapped)?;
            let on = [(s, moved.clone())];
            let fit = kept_image(&on, over, (aim, aim), (budget, stop))
                .map_err(|e| spent(&e, budget))?
                .ok_or(Rail::OnNet)?;
            return Ok(Image {
                curve: fit.curve,
                pcurve: moved,
                recorded: fit.bound,
            });
        }
        _ => return Err(Rail::NotProcedural),
    };
    let moved = map.carried(pcurve).ok_or(Rail::Unmapped)?;
    let mut breaks: Vec<f64> = match pcurve {
        Curve2::Nurbs(n) => n
            .knots()
            .iter()
            .copied()
            .filter(|&k| over.min() < k && k < over.max())
            .collect(),
        _ => Vec::new(),
    };
    breaks.extend(cut_breaks(
        &moved,
        over,
        procedural.near_arcs(),
        budget,
        stop,
    )?);
    let mut source = OnOffset {
        surface: procedural,
        pcurve,
        map: map.matrix(),
        shift: map.offset(),
        over,
        breaks: Vec::new(),
        corners: Smoothness::default(),
        held: {
            let d = surface.domain();
            [d.u, d.v].map(|p| match p {
                ParamDomain::Bounded(e) => Some((e.min(), e.max())),
                _ => None,
            })
        },
    };
    let domain = surface.domain();
    let period = [domain.u.period(), domain.v.period()];
    let along = source.reach(period, budget, stop).map_err(Rail::Fit)?;
    source.corners = procedural.smoothness(along).below(1);
    breaks.extend(corner_cuts(&moved, over, &source.corners));
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    source.breaks = breaks;
    let want = FitAim {
        within: aim,
        degree: DEGREE,
        start: None,
        end: None,
    };
    let fitted = fit_within(&source, &want, budget, stop).map_err(Rail::Fit)?;
    if fitted.ended != Ended::Within {
        return Err(Rail::Unproven {
            bound: fitted.bound,
            ended: fitted.ended,
        });
    }
    let bound = Length::from_mm(fitted.bound);
    let acc = Accuracy::new(bound).ok_or(Rail::Unproven {
        bound: fitted.bound,
        ended: fitted.ended,
    })?;
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    Ok(Image {
        curve: Curve::Nurbs(Arc::new(fitted.curve)),
        pcurve: moved,
        recorded: Some(Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })),
    })
}

/// What a fit on a net ended on: the stop, else the budget.
fn spent(e: &OffsetError, budget: &Budget) -> Rail {
    Rail::Fit(match e {
        OffsetError::Stopped => Stopped.into(),
        _ => Exhausted {
            limit: budget.limit(),
        }
        .into(),
    })
}

/// `pcurve` under `map` ([`UvMap::carried`]), a NURBS pcurve by its control points: an affine map
/// keeps its knots and weights, and so its parameter. Another kind the map does not keep has none.
///
/// # Errors
///
/// [`Exhausted`]: every control point moved is one unit of the budget.
pub(crate) fn carried(
    map: &UvMap,
    pcurve: &Curve2,
    budget: &mut Budget,
) -> Result<Option<Curve2>, Exhausted> {
    let n = match pcurve {
        Curve2::Nurbs(n) if *map != UvMap::IDENTITY => n,
        _ => return Ok(map.carried(pcurve)),
    };
    budget.charge(n.points().len() as u64)?;
    let at = |p: &[f64; 2]| {
        let q = map.apply(Point2::new(p[0], p[1]));
        [q.x, q.y]
    };
    let points = n.points().iter().map(at).collect();
    let weights = n.weights().map(<[f64]>::to_vec);
    let moved = NurbsCurve::new(n.knot_vector().clone(), points, weights);
    Ok(moved.ok().map(|c| Curve2::Nurbs(Arc::new(c))))
}

/// Cuts close on each side of where a straight `moved` crosses one of the `corners`' lines, so
/// that the piece read without its second derivative is a few roundings long. None for any
/// other curve.
// perf: a bound of any partition holds ([`OnOffset`]'s `joined` asks each piece), and without
// these the search halves its way to every crossing, some twenty steps each.
fn corner_cuts(moved: &Curve2, over: Extent1d, corners: &Smoothness) -> Vec<f64> {
    let Curve2::Line(l) = moved else {
        return Vec::new();
    };
    let (o, d) = (l.origin(), l.direction());
    let mut out = Vec::new();
    for (axis, o, d) in [(ParamAxis::U, o.x, d.x), (ParamAxis::V, o.y, d.y)] {
        if d == 0.0 {
            continue;
        }
        for &(k, _) in corners.lines(axis) {
            let t = (k - o) / d;
            let near = 4.0 * tiny(t, k.abs().max(o.abs()) / d.abs());
            out.extend([t - near, t + near]);
        }
    }
    out.retain(|&t| over.min() < t && t < over.max());
    out
}

/// The parameters in `over` where `moved`, the uv the rail is read at, passes from one of the
/// surface's `arcs` to the next in either direction ([`Procedural::near_arcs`]), each found
/// to the last bits of the parameter by halving: a piece whose uv enclosure holds no break
/// strictly inside is on one arc; one that does is halved until it is a few units in the
/// last place wide, its middle the break. A touch of a break without a crossing is a break
/// too, which costs the fit a knot and nothing else. Every piece read is one unit of the
/// budget (row `PF1147`).
///
/// # Errors
///
/// [`Rail::Fit`] over the budget and the stop flag.
fn cut_breaks(
    moved: &Curve2,
    over: Extent1d,
    arcs: [Option<scx_curve::arcs::Arcs>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, Rail> {
    let mut out = Vec::new();
    // A line that holds one parameter still never crosses that direction's breaks, even one
    // it runs along (a revolve's seam at the sweep's start, row `PF5015`): its enclosure,
    // rounded outwards, would hold the break at every width, halving every piece to the last
    // bits of the parameter.
    let (still_u, still_v) = match moved {
        Curve2::Line(l) => (l.direction().x == 0.0, l.direction().y == 0.0),
        _ => (false, false),
    };
    let [au, av] = arcs;
    let arcs = [au.filter(|_| !still_u), av.filter(|_| !still_v)];
    if arcs == [None, None] {
        return Ok(out);
    }
    let mut todo = vec![(over.min(), over.max())];
    while let Some((a, b)) = todo.pop() {
        stop.check().map_err(|e| Rail::Fit(e.into()))?;
        budget.charge(1).map_err(|e| Rail::Fit(e.into()))?;
        let p = moved.point_over(Ivl::new(a, b));
        let inside = [p.x, p.y].iter().zip(arcs).any(|(x, arcs)| {
            let (lo, hi) = (x.lo, x.hi);
            arcs.is_some_and(|arcs| arcs.breaks(lo, hi).is_none_or(|b| !b.is_empty()))
        });
        if !inside {
            continue;
        }
        let m = 0.5 * (a + b);
        if b - a <= tiny(a, b) {
            out.push(m);
        } else {
            todo.push((m, b));
            todo.push((a, m));
        }
    }
    // The enclosures are rounded outwards, so a piece that only ends on a break is found to
    // hold it too: the pieces found at one break are one break, and one at an end of
    // `over` is none.
    out.sort_by(f64::total_cmp);
    let mut breaks: Vec<f64> = Vec::new();
    let mut group: Option<(f64, f64)> = None;
    for t in out.into_iter().chain([f64::INFINITY]) {
        match group {
            Some((lo, hi)) if t - hi <= 4.0 * tiny(hi, t.min(over.max())) => {
                group = Some((lo, t));
            }
            _ => {
                if let Some((lo, hi)) = group {
                    let m = 0.5 * (lo + hi);
                    let near_end = |e: f64| (m - e).abs() <= 4.0 * tiny(m, e);
                    if !(near_end(over.min()) || near_end(over.max())) {
                        breaks.push(m);
                    }
                }
                group = Some((t, t));
            }
        }
    }
    Ok(breaks)
}

/// A few units in the last place of the larger of `a` and `b` (of 1 at least).
fn tiny(a: f64, b: f64) -> f64 {
    4.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.0)
}

#[cfg(test)]
mod tests {
    //! The rail's refusals by name (the offset sheets' tests reach the defined route only
    //! through bodies; test gap of row PF1107).
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Definition, Offset, Plane, Revolution};

    /// The iso rail `v = 1/4`, and one aslant, on a bent biquadratic patch's offset by 1/2, 2000 mm out: over
    /// each piece the Taylor jet holds the curve's points, and the slopes and second differences
    /// of its chords, which are values of its derivatives in the piece. Halving a piece halves
    /// its second derivative's width at least nearly, which the basis form's does not.
    #[test]
    fn a_rail_s_jet_holds_the_curve_and_narrows_with_the_piece() {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for (i, x) in [0.0, 5.0, 11.0].into_iter().enumerate() {
            for (j, y) in [0.0, 4.0, 9.0].into_iter().enumerate() {
                let z = [[0.0, 1.0, 0.5], [2.0, 3.0, 2.0], [0.0, 1.5, 1.0]][i][j];
                pts.push([2000.0 + x, y, z]);
            }
        }
        let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
        let o = Offset::new(
            Surface::Nurbs(Arc::new(n)),
            Length::from_mm(0.5),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            1e-3,
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap();
        let surface = Procedural::new(o).unwrap();
        let map = UvMap::IDENTITY;
        for (from, along) in [((0.0, 0.25), (1.0, 0.0)), ((0.0, 0.1), (1.0, 0.7))] {
            let (o, d) = (Point2::new(from.0, from.1), Vec2::new(along.0, along.1));
            let pcurve = Curve2::Line(Line2::new(o, d).unwrap());
            let rail = OnOffset {
                surface: &surface,
                pcurve: &pcurve,
                map: map.matrix(),
                shift: map.offset(),
                over: unit(),
                breaks: Vec::new(),
                held: [Some((0.0, 1.0)); 2],
                corners: Smoothness::default(),
            };
            let widest = |j: [Jet2; 3]| j.iter().fold(0.0_f64, |m, x| m.max(x.d2.hi - x.d2.lo));
            let mut last = None;
            for h in [0.125, 0.0625, 0.03125, 0.015_625] {
                let (a, b) = (0.375, 0.375 + h);
                let j = rail.jet(a, b).unwrap();
                let at = |t: f64| rail.eval(t);
                let near = 1e-6;
                for i in 0..8_u8 {
                    let t = a + h * f64::from(i) / 8.0;
                    let s = h / 16.0;
                    let (p, q, r) = (at(t), at(t + s), at(t + 2.0 * s));
                    for c in 0..3 {
                        let holds = |i: Ivl, x: f64| i.lo - near <= x && x <= i.hi + near;
                        assert!(holds(j[c].f, p[c]), "{t}");
                        assert!(holds(j[c].d1, (q[c] - p[c]) / s), "{t}");
                        assert!(holds(j[c].d2, (r[c] - 2.0 * q[c] + p[c]) / (s * s)), "{t}");
                    }
                }
                let (own, basis) = (widest(j), widest(rail.eval(Jet2::variable(Ivl::new(a, b)))));
                assert!(own < basis, "{h}: {own} against {basis}");
                if let Some(last) = last {
                    assert!(own < 0.75 * last, "{h}: {own} after {last}");
                }
                last = Some(own);
            }
        }
    }

    /// A quadratic pcurve with an acceleration of its own, across an inner knot line of a bicubic net each
    /// way (`u = 1/2`, then `v = 1/2`), offset by 1/2: a piece that holds a crossing, or none, holds the
    /// curve's points and its chords' slopes and second differences. The second derivative needs the
    /// pcurve's acceleration: without `S_u u'' + S_v v''` it leaves the jet of a short piece.
    #[test]
    fn a_curved_rail_s_jet_holds_the_curve_across_an_inner_knot() {
        let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for (i, x) in [0.0, 2.0, 5.0, 9.0, 11.0].into_iter().enumerate() {
            for (j, y) in [0.0, 1.5, 4.0, 7.0, 9.0].into_iter().enumerate() {
                let bump = [0.0, 0.5, 2.0, 1.0, 0.0];
                pts.push([x, y, bump[i] + 0.7 * bump[j]]);
            }
        }
        let n = NurbsSurface::new(k(), k(), Net::new(5, 5, pts).unwrap(), None).unwrap();
        let o = Offset::new(
            Surface::Nurbs(Arc::new(n)),
            Length::from_mm(0.5),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            1e-3,
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap();
        let surface = Procedural::new(o).unwrap();
        // u = 0.1 + 1.2 t - 0.4 t^2, v = 0.2 + 0.3 t + 0.45 t^2
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![[0.1, 0.2], [0.7, 0.35], [0.9, 0.95]];
        let pcurve = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, poles, None).unwrap()));
        let (accel_u, accel_v) = (-0.8, 0.9);
        let map = UvMap::IDENTITY;
        let rail = OnOffset {
            surface: &surface,
            pcurve: &pcurve,
            map: map.matrix(),
            shift: map.offset(),
            over: unit(),
            breaks: Vec::new(),
            held: [Some((0.0, 1.0)); 2],
            corners: Smoothness::default(),
        };
        let at = |t: f64| rail.eval(t);
        let on = |u: f64, v: f64| {
            let q = surface.eval(u, v, Point2::new(u, v));
            [q.x, q.y, q.z]
        };
        let u_knot = (1.2 - (1.44_f64 - 1.6 * 0.4).sqrt()) / 0.8;
        let v_knot = (-0.3 + (0.09_f64 + 1.8 * 0.3).sqrt()) / 0.9;
        assert!((pcurve.point(u_knot).x - 0.5).abs() < 1e-12);
        assert!((pcurve.point(v_knot).y - 0.5).abs() < 1e-12);
        let near = 1e-6;
        let holds = |i: Ivl, x: f64| i.lo - near <= x && x <= i.hi + near;
        for (mid, crossed) in [(u_knot, true), (v_knot, true), (0.2, false), (0.8, false)] {
            for h in [0.06, 0.03, 0.015, 0.0075] {
                // the crossing inside, off the middle
                let (a, b) = (mid - 0.4 * h, mid + 0.6 * h);
                let j = rail.jet(a, b).unwrap();
                let s = h / 16.0;
                for i in 0..=14_u8 {
                    let t = a + s * f64::from(i);
                    let (p, q, r) = (at(t), at(t + s), at(t + 2.0 * s));
                    for c in 0..3 {
                        assert!(holds(j[c].f, p[c]), "{mid} {h} {t}");
                        assert!(holds(j[c].d1, (q[c] - p[c]) / s), "{mid} {h} {t}");
                        let bend = (r[c] - 2.0 * q[c] + p[c]) / (s * s);
                        assert!(holds(j[c].d2, bend), "{mid} {h} {t}: {bend}");
                    }
                }
                if crossed || h > 0.01 {
                    continue;
                }
                let (p, q, r) = (at(mid - s), at(mid), at(mid + s));
                let (w, e) = (pcurve.point(mid), 1e-5);
                let [u0, u1, v0, v1] = [
                    on(w.x - e, w.y),
                    on(w.x + e, w.y),
                    on(w.x, w.y - e),
                    on(w.x, w.y + e),
                ];
                let out = (0..3).any(|c| {
                    let bend = (r[c] - 2.0 * q[c] + p[c]) / (s * s);
                    let own = (u1[c] - u0[c]) * accel_u + (v1[c] - v0[c]) * accel_v;
                    !holds(j[c].d2, bend - own / (2.0 * e))
                });
                assert!(out, "{mid} {h}");
            }
        }
    }

    /// The sheet `(l u, l v, c max(0, u - k)^2)`, whose curvature jumps at `u = k`, offset by
    /// `d`: a procedural surface on the same uv, on `-u` where `flip`.
    fn bent_at(k: f64, [l, c, d]: [f64; 3], flip: bool) -> Surface {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, k, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let half = 0.5 * l;
        let xs = [0.0, half * k, half * (1.0 + k), l];
        let zs = [0.0, 0.0, 0.0, c * (1.0 - k) * (1.0 - k)];
        let pts = xs
            .into_iter()
            .zip(zs)
            .flat_map(|(x, z)| [[x, 0.0, z], [x, l, z]])
            .collect();
        let n = NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap();
        let o = Offset::new(
            Surface::Nurbs(Arc::new(n)),
            Length::from_mm(d),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            1e-3,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let s = Surface::Procedural(Arc::new(Procedural::new(o).unwrap()));
        if flip { s.reversed(ParamAxis::U).0 } else { s }
    }

    /// That offset's point worked out by hand: the normal is `(-s, 0, 1)` over its length, `s`
    /// the sheet's slope.
    fn bent_truth(k: f64, [l, c, d]: [f64; 3], u: f64, v: f64) -> Point3 {
        let past = (u - k).max(0.0);
        let s = 2.0 * c * past / l;
        let w = d / (1.0 + s * s).sqrt();
        Point3::new(l * u - s * w, l * v, c * past * past + w)
    }

    /// PF7538: a rail across a knot where the base is only C1. The offset's speed along `u`
    /// jumps there (from 1 to 1/2 on the first sheet, from 10 to 8 on the second), and the
    /// rail's stated bound holds its distance from the offset at the knot, on each side of it
    /// and between, at every place of the knot: along the iso line both ways, aslant, along a
    /// curve, and on the offset run the other way.
    #[test]
    fn a_rail_s_bound_holds_across_a_jump_of_the_base_s_curvature() {
        let line = |a: (f64, f64), b: (f64, f64)| {
            let (o, d) = (Point2::new(a.0, a.1), Vec2::new(b.0 - a.0, b.1 - a.1));
            Curve2::Line(Line2::new(o, d).unwrap())
        };
        let curve = |turn: f64| {
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let pts = vec![[0.0, 0.2], [0.6 * turn, 0.9], [turn, 0.3]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()))
        };
        let mut wrong = Vec::new();
        for sheet in [[1.0, 0.5, 0.5], [10.0, 10.0, 1.0]] {
            for k in [0.01, 0.1, 0.3, 1.0 / 3.0, 0.5, 0.61, 0.9, 0.99] {
                for (name, flip, pcurve) in [
                    ("iso", false, line((0.0, 0.5), (1.0, 0.5))),
                    ("back", false, line((1.0, 0.5), (0.0, 0.5))),
                    ("aslant", false, line((0.0, 0.2), (1.0, 0.7))),
                    ("curved", false, curve(1.0)),
                    ("flipped", true, line((0.0, 0.5), (-1.0, 0.5))),
                    ("flipped curved", true, curve(-1.0)),
                ] {
                    let surface = bent_at(k, sheet, flip);
                    let uv = |t: f64| {
                        let p = pcurve.point(t);
                        (if flip { -p.x } else { p.x }, p.y)
                    };
                    // where the rail crosses the knot
                    let (mut lo, mut hi) = (0.0, 1.0);
                    let up = uv(1.0).0 > uv(0.0).0;
                    for _ in 0..60 {
                        let m = 0.5 * (lo + hi);
                        if (uv(m).0 < k) == up {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    for aim in [3e-2, 1e-2, 1e-3, 1e-5] {
                        let made = image(
                            &surface,
                            &UvMap::IDENTITY,
                            &pcurve,
                            unit(),
                            aim,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap();
                        let bound = made.recorded.as_ref().unwrap().acc.length().mm();
                        let even = (0..=4000_u32).map(|i| f64::from(i) / 4000.0);
                        let near = (-1000..=1000_i32).map(|i| lo + f64::from(i) * 2e-6);
                        let (mut most, mut at) = (0.0, 0.0);
                        for t in even.chain(near).filter(|t| (0.0..=1.0).contains(t)) {
                            let (u, v) = uv(t);
                            let far = bent_truth(k, sheet, u, v).distance(made.curve.point(t));
                            if far > most {
                                (most, at) = (far, t);
                            }
                        }
                        assert!(bound <= aim, "{name} k {k}, aim {aim}: {bound}");
                        if most > bound + 1e-13 {
                            wrong.push(format!(
                                "{name} of {} at k {k:.4}, aim {aim:e}: {most:e} at {at}, stated {bound:e}",
                                sheet[0]
                            ));
                        }
                    }
                }
            }
        }
        assert!(
            wrong.is_empty(),
            "{} wrong:\n{}",
            wrong.len(),
            wrong.join("\n")
        );
    }

    /// The line at x = 2 from z = 0 to z = 1 revolved about z: a procedural cylinder, `u`
    /// the turn, `v` the height.
    fn revolved() -> Surface {
        let g =
            Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap());
        let r = Revolution::new(
            &g,
            Extent1d::new(0.0, 1.0).unwrap(),
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        Surface::Procedural(Arc::new(
            Procedural::new(Definition::Revolution(r)).unwrap(),
        ))
    }

    /// The pcurve along the turn at height `h`, over `u` in [0, 1].
    fn across(h: f64) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(0.0, h), Vec2::new(1.0, 0.0)).unwrap())
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    /// The image a thickened sheet's layer takes of the rail: a stop and a spent budget are told, and only a
    /// surface with no rail has none.
    #[test]
    fn a_stopped_or_spent_rail_is_not_a_missing_image() {
        let along = |s: &Surface, p: &Curve2, budget: u64, stop: &Stop| {
            let (map, budget) = (&UvMap::IDENTITY, &mut Budget::new(budget));
            crate::sheets::rail_image(s, map, p, unit(), 1e-6, budget, stop)
        };
        let made = |s: &Surface, budget: u64, stop: &Stop| along(s, &across(0.5), budget, stop);
        let (clear, stop) = (Stop::new(), Stop::new());
        stop.set();
        let s = revolved();
        assert!(made(&s, u64::MAX, &clear).unwrap().is_some());
        assert!(matches!(made(&s, 0, &clear), Err(OffsetError::Exhausted)));
        assert!(matches!(
            made(&s, u64::MAX, &stop),
            Err(OffsetError::Stopped)
        ));
        let flat = Surface::Plane(Plane::new(Frame::WORLD));
        assert!(made(&flat, u64::MAX, &clear).unwrap().is_none());

        // the same on its net, along a line and along a bent pcurve, which is fitted
        let Surface::Procedural(p) = &s else {
            panic!("a revolution is procedural")
        };
        let net = Surface::Nurbs(Arc::clone(p.shared_net()));
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.5], [0.5, 0.7], [1.0, 0.5]];
        let bent = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        for p in [&across(0.5), &bent] {
            assert!(along(&net, p, u64::MAX, &clear).unwrap().is_some());
            let short = along(&net, p, 0, &clear);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{p:?}");
        }
        let stopped = along(&net, &bent, u64::MAX, &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    fn run(s: &Surface, map: &UvMap, p: &Curve2) -> Result<Image, Rail> {
        image(
            s,
            map,
            p,
            unit(),
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// A plane has closed-form images: no rail. A pcurve of a kind the map does not carry
    /// (a circle under a shift, which `mapped` keeps only for lines and angle lines) is
    /// `Unmapped`, before any fit is spent.
    #[test]
    fn a_plane_and_an_unmapped_pcurve_are_refused_by_name() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        assert_eq!(
            run(&plane, &UvMap::IDENTITY, &across(0.5)).err(),
            Some(Rail::NotProcedural)
        );
        let circle = Curve2::Circle(
            scx_curve::Circle2::new(
                scx_num::frame::Frame2::new(Point2::new(0.5, 0.5), Vec2::new(1.0, 0.0)).unwrap(),
                Length::from_mm(0.25),
                scx_num::frame::Sense::Forward,
            )
            .unwrap(),
        );
        assert_eq!(
            run(&revolved(), &UvMap::shifting(0.0, 0.1), &circle).err(),
            Some(Rail::Unmapped)
        );
    }

    /// Review 1229V: a short rational pcurve on one quarter of the turn, whose weights enclosed over
    /// the whole range by the evaluator hold zero. The rail is built, within its bound, as it is
    /// without weights.
    #[test]
    fn a_rail_along_a_rational_curve_is_built() {
        let s = revolved();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.1, 0.1], [0.12, 0.5], [0.14, 0.9]];
        for weights in [None, Some(vec![1.0, 0.75, 1.0])] {
            let n = NurbsCurve::new(kv.clone(), pts.clone(), weights.clone()).unwrap();
            let p = Curve2::Nurbs(Arc::new(n));
            let made = run(&s, &UvMap::IDENTITY, &p).unwrap();
            let bound = made.recorded.as_ref().unwrap().acc.length().mm();
            if weights.is_some() {
                assert!((6.03e-7..6.04e-7).contains(&bound), "{bound}");
            }
            for i in 0..=1000 {
                let t = f64::from(i) / 1000.0;
                let far = s.point(p.point(t)).distance(made.curve.point(t));
                assert!(far <= bound, "t {t}: {far} past {bound}");
            }
        }
    }

    /// The same with a middle point a million turns off, at a weight that keeps the rail within a
    /// quarter of the turn: the box read for the surface's lines is the rail's, not the control
    /// points', and few parts are read for it.
    #[test]
    fn a_rail_s_reach_is_its_own_not_its_control_points() {
        let s = revolved();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.1, 0.1], [1e6, 0.5], [0.14, 0.9]];
        let n = NurbsCurve::new(kv, pts, Some(vec![1.0, 1e-7, 1.0])).unwrap();
        let p = Curve2::Nurbs(Arc::new(n));
        let Surface::Procedural(q) = &s else {
            unreachable!()
        };
        let map = UvMap::IDENTITY;
        let rail = OnOffset {
            surface: q,
            pcurve: &p,
            map: map.matrix(),
            shift: map.offset(),
            over: unit(),
            breaks: Vec::new(),
            held: [None, Some((0.0, 1.0))],
            corners: Smoothness::default(),
        };
        let mut budget = Budget::new(200);
        let r = rail
            .reach([Some(1.0), None], &mut budget, &Stop::new())
            .unwrap();
        // u is below 0.14 + 0.1, as 2t(1 - t) <= (1 - t)^2 + t^2, and the box a turn wider at most
        assert!(r.x_min() >= -1.0 && r.x_max() <= 1.2, "{r:?}");
        for i in 0..=100 {
            let u = p.point(f64::from(i) / 100.0).x;
            assert!(r.x_min() <= u && u <= r.x_max(), "{u}");
        }
    }

    /// PF1147: a rail once round a revolution reads each point on its own quarter arc. The
    /// rail's fit is within its bound of the surface's point at every parameter, on all four
    /// arcs (one fixed `near` read three of them on the wrong arc's formula), and the
    /// rail's breaks hold the three quarter turns inside.
    #[test]
    fn a_rail_once_round_a_revolution_is_on_it_at_every_quarter() {
        let s = revolved();
        let p = across(0.5);
        let made = run(&s, &UvMap::IDENTITY, &p).unwrap();
        let bound = made.recorded.as_ref().unwrap().acc.length().mm();
        assert!(bound <= 1e-6, "{bound}");
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let want = s.point(Point2::new(t, 0.5));
            let got = made.curve.point(t);
            assert!(want.distance(got) <= bound, "t {t}: {}", want.distance(got));
        }
        let Surface::Procedural(q) = &s else {
            unreachable!()
        };
        let cuts = cut_breaks(
            &p,
            unit(),
            q.near_arcs(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(cuts.len(), 3, "{cuts:?}");
        for (c, want) in cuts.iter().zip([0.25, 0.5, 0.75]) {
            assert!((c - want).abs() <= 1e-15, "{c}");
        }
    }
}
