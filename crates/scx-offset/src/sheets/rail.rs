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
//! A NURBS revolution's offset ([`Route::Revolved`]) is a NURBS net on the source's own `uv`
//! (its map the identity): there the image is the net at the source's pcurve, the spline
//! rim's ([`spline_rim::image`](crate::spline_rim)), exact along an iso line and fitted
//! within the aim, certified, otherwise. One fit per behaviour: the edge's image on a net
//! that shares the source's `uv` is that one.
//!
//! [`Route::Revolved`]: crate::surface::Route::Revolved

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_surface::{Procedural, Surface, UvMap};

use crate::smooth::mapped;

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
    /// The offset surface is neither procedural nor a NURBS net on the source's `uv`: its
    /// edges are images in closed form or none.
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
    /// On a NURBS net on the source's `uv` (a revolution's offset), the image has neither its
    /// exact restriction nor a fit certified within the aim.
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
}

impl CurveFn<3> for OnOffset<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let p = self.pcurve.point_over(t);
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
        let (u, v) = (hold(u, self.held[0]), hold(v, self.held[1]));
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
            let fit = crate::spline_rim::image(net, pcurve, over, aim, budget, stop)
                .map_err(|_| Rail::OnNet)?;
            return Ok(Image {
                curve: fit.curve,
                pcurve: pcurve.clone(),
                recorded: fit.bound,
            });
        }
        _ => return Err(Rail::NotProcedural),
    };
    let moved = mapped(pcurve, map).ok_or(Rail::Unmapped)?;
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
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let source = OnOffset {
        surface: procedural,
        pcurve,
        map: map.matrix(),
        shift: map.offset(),
        over,
        breaks,
        held: {
            let d = surface.domain();
            [d.u, d.v].map(|p| match p {
                ParamDomain::Bounded(e) => Some((e.min(), e.max())),
                _ => None,
            })
        },
    };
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
    use scx_curve::Line;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Definition, Plane, Revolution};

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
        Curve2::Line(scx_curve::Line2::new(Point2::new(0.0, h), Vec2::new(1.0, 0.0)).unwrap())
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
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

    /// PF1147: a rail once round a revolution reads each point on its own quarter arc. The
    /// rail's fit is within its bound of the surface's point at every parameter, on all four
    /// arcs (one fixed `near` read three of them on the wrong arc's formula), and the
    /// rail's breaks hold the three quarter turns inside.
    #[test]
    fn a_rail_once_round_a_revolution_is_on_it_at_every_quarter() {
        let s = revolved();
        let p = across(0.5);
        let made = run(&s, &UvMap::IDENTITY, &p).unwrap();
        let bound = made.recorded.as_ref().unwrap().acc.reveal_length().mm();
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
