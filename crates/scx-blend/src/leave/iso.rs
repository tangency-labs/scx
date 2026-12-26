// Written for solidcorex. Apache-2.0.
//! A smooth seam on a NURBS support read as an iso line of the support (row `PF1230`).
//!
//! Where a rail on an earlier round's net (or any NURBS support) reaches the round's G1 seam
//! onto a NURBS face, the face across is tangent to the support along the edge: the square
//! system of [`super::patch`] has a double root there and is undecided, and a NURBS support
//! has no implicit fence ([`super::fence`]). The seam is often the net's own rim, or another
//! line of constant `u` or `v`: the edge's pcurve on the support's face is that iso line.
//! Then the rail's foot crosses the edge where its own parameter crosses the line's value, a
//! one-dimensional root along the rail: `g = u - u0` (or `v - v0`), read from each
//! station's proved box and, for its slope, from the rail's sweep. The proved box holds the
//! exact foot's parameters and the sweep its rate, so the sign change and the strict slope
//! are proofs; the crossing's point is then checked to lie on the edge's own span to its
//! accuracy, as every crossing is ([`super::Leaver::offer`]).
//!
//! Only where the support's parameters are the face's: the face's own NURBS surface, or the
//! exact net of a procedural blend face ([`crate::geom::exact_net`]), whose points are the
//! net's at the same `uv`. An iso line is exact on the support whatever the use's recorded
//! bound (row `PF2075`): that bound is `|S(p(t)) - C(t)|`, the edge's own curve against the
//! pcurve's image, inside the body's resolution, and the crossing read on the line is still
//! held to the edge's span within that bound and the edge's accuracy
//! ([`super::Leaver::offer`]).

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_curve::{AngleAxis, Curve2};
use scx_num::budget::{Budget, Exhausted};
use scx_num::interval::Ivl;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::Candidate;

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, where the
/// support `support` is the face's surface in the face's own parameters (module docs);
/// `None` otherwise.
pub(super) fn iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<(usize, f64)> {
    iso_read(body, face, (support, continued), c, iso_of)
}

/// [`iso`], where the pcurve may also be a still angle line ([`iso_or_still_of`]): asked by
/// the NURBS-across undecided pass and the analytic seam pass of [`super::leaves_read`] (row
/// PF4523, the T-4956 round's rail on the ball's net; pt-341ca86fce90dddb needs both). The
/// seam reader keeps the exact lines alone. At the analytic seam pass a still line's crossing
/// at the run's own end is the rail's end, not a leave (pt-302f65e06b019e6a's joint).
pub(super) fn iso_or_still(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<(usize, f64)> {
    iso_read(body, face, (support, continued), c, iso_or_still_of)
}

/// [`iso`] with the pcurve read by `read`.
fn iso_read(
    body: &Brep,
    face: FaceId,
    support: (&Surface, bool),
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, support, c.edge, read).or_else(|| {
        // row PF9615: on the face's closed net unrolled the same line, where it is one round the
        // net: every copy has the face's own parameters across the direction it was unrolled in
        let round = unrolled_of(body, face, support.0)?;
        pcurve_iso(body, face, c, read).filter(|&(axis, _)| axis != round)
    })
}

/// The axis (0 for u, 1 for v) along which `support` is `face`'s closed net unrolled
/// ([`crate::unroll::unrolled`]); `None` where it is not.
// perf: the net unrolled again, only for an edge no other reading has a line for
fn unrolled_of(body: &Brep, face: FaceId, support: &Surface) -> Option<usize> {
    let (Surface::Nurbs(net), Surface::Nurbs(own)) = (support, body.face(face)?.surface()) else {
        return None;
    };
    let (axis, length) = crate::unroll::closed_axis(own)?;
    let copies = crate::unroll::unrolled(own, axis, length)?;
    (copies == **net).then_some(usize::from(axis == ParamAxis::V))
}

/// The iso line `(axis, value)` that `edge`'s pcurve on `face` is, where the support
/// `support` is the face's surface in the face's own parameters ([`iso`] for an edge, not a
/// candidate): a rail's leave across `edge` then crosses that line of its support (row
/// PF5616, a tangent end's station). `None` otherwise.
pub(crate) fn edge_iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    edge: EdgeId,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, (support, false), edge, iso_of)
}

/// [`edge_iso`] in the face's own parameters, where the pcurve may also be a still angle line
/// ([`iso_or_still_of`]): the cut of a turned net is one (row `PF8771`).
pub(crate) fn edge_iso_or_still(body: &Brep, face: FaceId, edge: EdgeId) -> Option<(usize, f64)> {
    edge_pcurve_iso(body, face, edge, iso_or_still_of)
}

/// [`edge_iso`], where `continued` says whether a procedural support is the face's sweep
/// carried past its domain ([`crate::Run::continued`]).
pub(crate) fn edge_iso_on(
    body: &Brep,
    face: FaceId,
    support: (&Surface, bool),
    edge: EdgeId,
) -> Option<(usize, f64)> {
    edge_iso_read(body, face, support, edge, iso_of)
}

fn edge_iso_read(
    body: &Brep,
    face: FaceId,
    support: (&Surface, bool),
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    if !same_parameters(body, face, support) {
        return None;
    }
    edge_pcurve_iso(body, face, edge, read)
}

/// Whether the support `support` is `face`'s surface in the face's own parameters; with
/// `continued`, a procedural support is the face's sweep carried past its domain by its
/// definition (`crate::Run::continued`, row `PF5771`) and a NURBS one its net ruled past it
/// (`crate::Run::ruled`), the same parameters over a wider domain.
fn same_parameters(body: &Brep, face: FaceId, (support, continued): (&Surface, bool)) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    match (support, f.surface()) {
        (Surface::Nurbs(net), Surface::Nurbs(own)) => continued || own == net,
        (Surface::Nurbs(net), Surface::Procedural(p)) => p.exact_net().is_some_and(|n| n == &**net),
        // row PF5601: a procedural support read on its own definition (a draft wall with no
        // exact net), the face's own surface: its feet's parameters are the face's
        (Surface::Procedural(s), Surface::Procedural(own)) => continued || s == own,
        _ => false,
    }
}

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, in the
/// face's own parameters, the pcurve read by `read`; `None` where it is none, or where the
/// edge has two uses on the face (a seam).
pub(super) fn pcurve_iso(
    body: &Brep,
    face: FaceId,
    c: &Candidate<'_>,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    edge_pcurve_iso(body, face, c.edge, read)
}

fn edge_pcurve_iso(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    read: fn(&Curve2) -> Option<(usize, f64)>,
) -> Option<(usize, f64)> {
    let f = body.face(face)?;
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing: listed as such already
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(read(curve)?);
        }
    }
    found
}

/// A pcurve read as the graph of one parameter over the other: a fit's nearly iso line (row
/// `PF5771`: the twisted notch's bottom round, its rail on the screw-symmetric wall a line of
/// constant profile parameter, recorded as a cubic whose points differ in their last bits), or
/// a seam slanted across a cylinder or cone (row `PF6367`: a round's rail on a twisted sweep's
/// arc wall, a helix but for its fit). The other parameter is proved monotone along it, so the
/// pcurve is `held = f(other)` over [`Band::span`], and a foot crosses the edge where its held
/// parameter crosses `f` of its other, however far `held` runs: the sign is the graph's side,
/// never the hull's (t2 1218zzGM: a rail inside the hull can cross the graph three times, or
/// once far from where it enters the hull; 1218zzFY: one beside the graph inside its hull
/// changes no sign).
#[derive(Clone, Debug)]
pub(super) struct Band {
    /// The parameter held, `0` or `1`.
    pub axis: usize,
    /// The values of the other parameter the finite pcurve certainly takes: those between its
    /// two ends (it is continuous), each end enclosed.
    pub span: Ivl,
    /// The pcurve.
    curve: Curve2,
    /// Its interval.
    interval: [f64; 2],
    /// Whether the other parameter rises along it (else it falls), proved over its interval.
    rising: bool,
    /// The surface's period along the parameter held, where it turns ([`Band::turned`]).
    period: Option<f64>,
}

/// How many halvings [`Band::held_over`] and [`Band::held_at`] take of the pcurve's interval:
/// past the doubles' resolution of any interval in `[0, 1]`'s order.
const GRAPH_HALVINGS: usize = 64;

/// How many pieces [`Band::turning`] reads a pcurve's height rate over, at most: a rail's fit
/// has tens of spans, each decided whole where the edge climbs.
const GRAPH_PIECES: usize = 1024;

impl Band {
    /// The graph of `curve` over its `interval`: `None` where neither parameter is held
    /// ([`band_of`]), its ends are not finite, or its other parameter is not proved strictly
    /// monotone along it (its rate enclosed away from zero).
    pub(super) fn of(curve: &Curve2, interval: [f64; 2]) -> Option<Self> {
        let axis = band_of(curve)?;
        // monotone where its control points' other parameter steps one strict way (a
        // polynomial B-spline's derivative is a positive sum of those steps)
        let Curve2::Nurbs(n) = curve else {
            return None;
        };
        if n.weights().is_some() {
            return None;
        }
        let other_of = |q: &[f64; 2]| q.get(1 - axis).copied();
        let steps: Option<Vec<f64>> = n
            .points()
            .windows(2)
            .map(|w| Some(other_of(w.get(1)?)? - other_of(w.first()?)?))
            .collect();
        let steps = steps?;
        let rising = if steps.iter().all(|&d| d > 0.0) {
            true
        } else if steps.iter().all(|&d| d < 0.0) {
            false
        } else {
            return None;
        };
        Self::between(curve, interval, axis, rising, None)
    }

    /// Row `PF6367`: the graph of a pcurve `curve` on a cylinder or cone made from its edge's
    /// 3-D curve ([`Curve2::OnChart`]), the angle held (it turns with the surface's `period`)
    /// over the height along the axis: `None` for another kind of pcurve, or where the height
    /// is not proved strictly monotone, its rate enclosed away from zero over each of at most
    /// [`GRAPH_PIECES`] pieces, halved where one does not say.
    fn turning(curve: &Curve2, interval: [f64; 2], period: f64) -> Option<Self> {
        if !matches!(curve, Curve2::OnChart(_)) {
            return None;
        }
        let [s0, s1] = interval;
        let mut rising = None;
        let mut left = vec![(s0, s1)];
        let mut read = 0;
        while let Some((a, b)) = left.pop() {
            read += 1;
            if read > GRAPH_PIECES || !(a < b) {
                return None;
            }
            let rate = curve.enclose_jet_over(a, b).d[0].y;
            let up = rate.lo > 0.0;
            if up || rate.hi < 0.0 {
                if rising.is_some_and(|r| r != up) {
                    return None;
                }
                rising = Some(up);
                continue;
            }
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                return None;
            }
            left.extend([(a, m), (m, b)]);
        }
        Self::between(curve, interval, 0, rising?, Some(period))
    }

    /// The graph with its other parameter `rising` or falling along it, its span read at its
    /// ends.
    fn between(
        curve: &Curve2,
        [s0, s1]: [f64; 2],
        axis: usize,
        rising: bool,
        period: Option<f64>,
    ) -> Option<Self> {
        let pick = |p: scx_num::vector2d::Point2<Ivl>| if axis == 0 { p.y } else { p.x };
        let (a, b) = (
            pick(curve.point_over(Ivl::from(s0))),
            pick(curve.point_over(Ivl::from(s1))),
        );
        let (lo, hi) = if a.mid() <= b.mid() { (a, b) } else { (b, a) };
        (s0 < s1 && lo.hi < hi.lo).then(|| Self {
            axis,
            span: Ivl::new(lo.hi, hi.lo),
            curve: curve.clone(),
            interval: [s0, s1],
            rising,
            period,
        })
    }

    /// The side `w` of the graph, a foot's held parameter less the graph's, turned by whole
    /// periods to within half of one of it: the foot's angle and the pcurve's may be counted
    /// from different turns.
    fn turned(&self, w: Ivl) -> Ivl {
        match self.period {
            Some(p) => {
                let turns = (w.mid() / p).round();
                if turns == 0.0 {
                    w
                } else {
                    w - Ivl::from(p) * Ivl::from(turns)
                }
            }
            None => w,
        }
    }

    /// Whether a foot whose other parameter is enclosed by `other` has a point of the finite
    /// pcurve with that parameter: `other` lies in [`Band::span`].
    pub(super) fn spans(&self, other: Ivl) -> bool {
        self.span.lo <= other.lo && other.hi <= self.span.hi
    }

    /// The pcurve's other parameter at `s`, enclosed.
    fn other_at(&self, s: f64) -> Ivl {
        let p = self.curve.point_over(Ivl::from(s));
        if self.axis == 0 { p.y } else { p.x }
    }

    /// The graph `f` and its rate `f'` (held over other) enclosed over the other parameter's
    /// values `other`: the pcurve over the stretch of its interval whose other parameter
    /// lies in `other` (found by halving, from outside), its held parameter and the ratio of
    /// the two rates there. `None` where `other` is not within [`Band::span`] (no point of
    /// the pcurve has it) or the rates are not enclosed.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] where the halvings exhaust `budget`.
    pub(super) fn held_over(
        &self,
        other: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<(Ivl, Ivl)>, Exhausted> {
        if !self.spans(other) {
            return Ok(None);
        }
        budget.charge(2)?;
        // before: every point up to `s` has its other parameter short of `other`, in the
        // pcurve's direction; after: every point from `s` on is past it
        let before = |s: f64| {
            let o = self.other_at(s);
            if self.rising {
                o.hi < other.lo
            } else {
                o.lo > other.hi
            }
        };
        let after = |s: f64| {
            let o = self.other_at(s);
            if self.rising {
                o.lo > other.hi
            } else {
                o.hi < other.lo
            }
        };
        let [s0, s1] = self.interval;
        let (mut a, mut b) = (s0, s1);
        for _ in 0..GRAPH_HALVINGS {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                break;
            }
            if before(m) {
                a = m;
            } else {
                b = m;
            }
        }
        let lo = a;
        let (mut a, mut b) = (lo, s1);
        for _ in 0..GRAPH_HALVINGS {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                break;
            }
            if after(m) {
                b = m;
            } else {
                a = m;
            }
        }
        let jet = self
            .curve
            .jet_over::<Ivl, 1>(Ivl::new(lo, b), Approach::Above);
        let (p, d) = (jet.point, jet.d[0]);
        let (held, run, rate) = if self.axis == 0 {
            (p.x, d.y, d.x)
        } else {
            (p.y, d.x, d.y)
        };
        if run.lo <= 0.0 && run.hi >= 0.0 {
            return Ok(None);
        }
        let slope = rate / run;
        Ok((held.is_finite() && slope.is_finite()).then_some((held, slope)))
    }

    /// The graph `f` at the other parameter's value `other` in `f64`, by halving the pcurve's
    /// interval on its rounded points: the Sample arm's reading ([`super::sampled`]). `None`
    /// where `other` is past the pcurve's ends.
    pub(super) fn held_at(&self, other: f64) -> Option<f64> {
        let [s0, s1] = self.interval;
        let point = |s: f64| self.curve.point_over(s);
        let pick = |p: scx_num::vector2d::Point2<f64>| {
            if self.axis == 0 {
                (p.x, p.y)
            } else {
                (p.y, p.x)
            }
        };
        let ((_, o0), (_, o1)) = (pick(point(s0)), pick(point(s1)));
        if !(o0.min(o1) <= other && other <= o0.max(o1)) {
            return None;
        }
        let (mut a, mut b) = (s0, s1);
        for _ in 0..GRAPH_HALVINGS {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
                break;
            }
            let (_, o) = pick(point(m));
            if (o < other) == self.rising {
                a = m;
            } else {
                b = m;
            }
        }
        let (held, _) = pick(point(0.5 * (a + b)));
        held.is_finite().then_some(held)
    }

    /// A foot's side of the pcurve in `f64`, its held parameter `held` less the graph at its
    /// other parameter `other` ([`Band::held_at`]).
    pub(super) fn side_at(&self, held: f64, other: f64) -> Option<f64> {
        let w = held - self.held_at(other)?;
        Some(self.period.map_or(w, |p| w - p * (w / p).round()))
    }

    /// The held parameter less the graph over the foot's box `u` by `v`, enclosed: the
    /// foot's side of the pcurve. `None` where the box's other parameter is not within the
    /// span.
    ///
    /// # Errors
    ///
    /// As [`Band::held_over`].
    pub(super) fn value_over(
        &self,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, Exhausted> {
        let (held, other) = if self.axis == 0 { (u, v) } else { (v, u) };
        Ok(self
            .held_over(other, budget)?
            .map(|(f, _)| self.turned(held - f))
            .filter(|w| w.is_finite()))
    }

    /// Its rate along the rail over the sweep's box `u` by `v` with the parameters' rates
    /// `du`, `dv` there, enclosed: `held' - f'(other) other'`.
    ///
    /// # Errors
    ///
    /// As [`Band::held_over`].
    pub(super) fn slope_over(
        &self,
        [u, v]: [Ivl; 2],
        [du, dv]: [Ivl; 2],
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, Exhausted> {
        let (other, dh, dother) = if self.axis == 0 {
            (v, du, dv)
        } else {
            (u, dv, du)
        };
        Ok(self
            .held_over(other, budget)?
            .map(|(_, f)| dh - f * dother)
            .filter(|w| w.is_finite()))
    }
}

/// The edge's pcurve on `face` read as a graph ([`Band`]): a NURBS curve's ([`Band::of`]) where
/// [`iso`] reads the support in the face's own parameters, or on a cylinder or cone that is
/// the face's surface a slanted edge's ([`Band::turning`]). `None` where it is no such curve.
pub(super) fn iso_band(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
    continued: bool,
) -> Option<Band> {
    let f = body.face(face)?;
    let turns =
        matches!(support, Surface::Cylinder(_) | Surface::Cone(_)) && support == f.surface();
    if !turns && !same_parameters(body, face, (support, continued)) {
        return None;
    }
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != c.edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing, as [`pcurve_iso`]
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let interval = [interval.min(), interval.max()];
            found = Some(if turns {
                Band::turning(curve, interval, support.domain().u.period()?)?
            } else {
                Band::of(curve, interval)?
            });
        }
    }
    found
}

/// The parameter of `curve`'s control points with the narrower hull: a NURBS curve with
/// positive weights lies in the hull.
fn band_of(curve: &Curve2) -> Option<usize> {
    let Curve2::Nurbs(n) = curve else {
        return None;
    };
    if n.weights().is_some_and(|w| w.iter().any(|&x| !(x > 0.0))) {
        return None;
    }
    let width = |axis: usize| {
        let (lo, hi) = n
            .points()
            .iter()
            .filter_map(|q| q.get(axis).copied())
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        hi - lo
    };
    let (a, b) = (width(0), width(1));
    (a.is_finite() && b.is_finite()).then_some(usize::from(a > b))
}

/// The parameter and value that `curve` holds constant, where it is a line of constant `u`
/// or `v` exactly.
pub(crate) fn iso_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            if d.x == 0.0 && d.y != 0.0 {
                Some((0, o.x))
            } else if d.y == 0.0 && d.x != 0.0 {
                Some((1, o.y))
            } else {
                None
            }
        }
        Curve2::Nurbs(n) => {
            let pts = n.points();
            let first = pts.first()?;
            (0..2).find_map(|axis| {
                let at = first.get(axis).copied()?;
                pts.iter()
                    .all(|q| q.get(axis).copied() == Some(at))
                    .then_some((axis, at))
            })
        }
        _ => None,
    }
}

/// [`iso_of`], or a line in angle and height whose height does not move: the other
/// coordinate is `other` exactly over the whole line.
pub(super) fn iso_or_still_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::AngleLine(l) if l.rate() == 0.0 => match l.axis() {
            AngleAxis::U => Some((1, l.other())),
            AngleAxis::V => Some((0, l.other())),
        },
        _ => iso_of(curve),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};

    #[test]
    fn a_line_of_constant_u_or_v_is_an_iso_line_and_a_slanted_one_is_not() {
        let line = |o: (f64, f64), d: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
        };
        assert_eq!(iso_of(&line((0.25, 3.0), (0.0, -2.0))), Some((0, 0.25)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 0.0))), Some((1, 1.0)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 1e-300))), None);
    }

    /// A circle's pcurve on a surface of revolution, the angle running and the height still,
    /// is the iso line of the height; one whose height moves with the angle is not.
    #[test]
    fn an_angle_line_whose_height_is_still_is_an_iso_line() {
        let arcs = scx_curve::arcs::Arcs::turn(1.0);
        let angle = |axis, rate| {
            Curve2::AngleLine(
                scx_curve::AngleLine2::new(
                    arcs,
                    axis,
                    0.0,
                    scx_num::frame::Sense::Forward,
                    0.75,
                    rate,
                )
                .unwrap(),
            )
        };
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.0)), Some((1, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::V, 0.0)), Some((0, 0.75)));
        assert_eq!(iso_or_still_of(&angle(AngleAxis::U, 0.5)), None);
        // the exact reading alone keeps it out
        assert_eq!(iso_of(&angle(AngleAxis::U, 0.0)), None);
    }

    /// Row `PF5771`: a cubic whose control points hold `v` within its last bits (the twisted
    /// notch's wall-to-round seam) is read as holding `v`; a slanted one as holding the
    /// parameter of the narrower hull.
    #[test]
    fn a_cubic_holds_the_parameter_its_control_points_move_least_in() {
        let knots =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cubic = |pts: Vec<[f64; 2]>| {
            Curve2::Nurbs(std::sync::Arc::new(
                scx_nurbs::NurbsCurve::new(knots.clone(), pts, None).unwrap(),
            ))
        };
        let v = 0.136_452_356_050_144_33;
        let near = cubic(vec![
            [0.0, v],
            [0.1, v - 6e-17],
            [0.2, v - 8e-16],
            [0.27, v],
        ]);
        assert_eq!(iso_of(&near), None);
        assert_eq!(band_of(&near), Some(1));
        let slanted = cubic(vec![[0.0, 0.0], [0.1, 0.4], [0.2, 0.8], [0.3, 1.2]]);
        assert_eq!(band_of(&slanted), Some(0));
    }

    /// Rows `PF5771` (t2 1218zzFY), `PF6367`: a slanted seam's crossing is the graph's side
    /// changing, never the hull of its held parameter. t2's parallel miss: beside the seam
    /// `(s, 4s)` recorded as a cubic, the rail `(t, 4t + 0.2)` stays inside the seam's hull,
    /// all of `u` in `[0, 1]`, and on one side of it: 0.05 short in `u` all along. A rail
    /// across it changes sides where they meet, `(t, 4 - 4t)` at 1/2. A foot is the pcurve's
    /// only where its other parameter lies between the pcurve's ends.
    #[test]
    fn a_slanted_seam_is_crossed_where_its_graph_is() {
        let seam = Band::of(
            &super::super::tests::pcurve_through([
                [0.0, 0.0],
                [1.0 / 3.0, 4.0 / 3.0],
                [2.0 / 3.0, 8.0 / 3.0],
                [1.0, 4.0],
            ]),
            [0.0, 1.0],
        )
        .unwrap();
        assert_eq!(seam.axis, 0);
        let mut budget = Budget::unlimited();
        let mut side = |u: f64, v: f64| {
            let w = seam
                .value_over(Ivl::from(u), Ivl::from(v), &mut budget)
                .unwrap()
                .unwrap();
            assert!((w.mid() - seam.side_at(u, v).unwrap()).abs() < 1e-12);
            w
        };
        for t in [0.01, 0.3, 0.6, 0.94] {
            let w = side(t, 4.0 * t + 0.2);
            assert!(w.hi < -0.049 && w.lo > -0.051, "{w:?}");
        }
        assert!(side(0.4, 2.4).hi < 0.0);
        assert!(side(0.6, 1.6).lo > 0.0);
        assert!(seam.spans(Ivl::new(0.1, 0.1 + 1e-9)));
        assert!(!seam.spans(Ivl::new(4.3, 4.3 + 1e-9)));
    }
}
