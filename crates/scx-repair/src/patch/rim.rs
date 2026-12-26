// Written for solidcorex. Apache-2.0.
//! A patch sheet's side on the body's own edge (row PF6637): the edge keeps its curve, its
//! parameter and its id, and the patch's face is held to it by a pcurve in the edge's own
//! parameter, as the pin's fill is "bounded by the body's own edges" (`kernel::fill`'s
//! `patch_body` and `quilt_body`: each piece of an edge on the edge's own curve record).
//!
//! A sheet's side is an iso line of its face, and the maker made it from the edge's NURBS
//! form, so the side's parameter is a map of the edge's that is known in closed form but for
//! its constants:
//!
//! - a line's or a NURBS curve's is affine, or (a rational side put in standard form, its end
//!   weights 1) linear rational: a straight pcurve, with weights where it is rational;
//! - a circle's or an ellipse's, over one rational quadratic span, is linear rational in
//!   `tan(t / 2)`: `offset + scale tan((t - middle) / 2)`, an [`AngleLine2`] on one arc.
//!
//! The constants are read from the side at the edge's ends and middle. The form is taken where
//! it runs the side at the edge's quarter points too, decided before anything is proved; a
//! side of several spans (an arc past a quarter turn that is one side) has no such form and its
//! pcurve is fitted ([`spline_pcurve`]), to half the zone, as every fitted use is. Either way
//! the largest distance of the face from the edge, `|S(p(t)) - C(t)|`, is certified: a straight
//! pcurve's by [`pcurve_edge_gap`], a fit's by the fit, and an arc's as the side's distance from
//! the arc written on the side's own parameter by the same map, which is the arc exactly
//! ([`scx_nurbs::deviation::distance_within`], two rational curves; as
//! [`scx_surface::pcurve_of`] certifies a circle on a net's row).
//!
//! The pin's pcurves here are always straight lines: its arc edges carry a NURBS form and run
//! in that form's parameter; an arc here runs in its angle.

use std::sync::Arc;

use scx_brep::PcurveWriteError;
use scx_brep::{EdgeId, FitCause};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Curve, Curve2, CurveError, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Aim, GapError, PcurveAim, PcurveFitError, Short, Surface, pcurve_edge_gap, spline_pcurve,
};

/// A side of a patch sheet as its face runs it.
pub(super) struct SheetSide<'a> {
    /// The face's surface.
    pub surface: &'a Surface,
    /// The side's curve and the interval the sheet's edge runs over.
    pub curve: &'a Curve,
    pub interval: Extent1d,
    /// Its pcurve on `surface`, over `interval`.
    pub pcurve: &'a Curve2,
}

/// Why a side has no pcurve on the edge.
pub(super) enum Off {
    /// The caller's stop.
    Stopped,
    /// The caller's budget ran out.
    Exhausted,
    /// The fit's own refusal.
    Pcurve(PcurveWriteError),
}

/// The pcurve on `side`'s face of the edge `edge`, `curve` over `over`, in the edge's
/// parameter, `ends` its points at the edge's two ends; with its certified distance from the
/// edge (millimetres). A search the budget ended before that distance was known to be within
/// `within` or past it is [`Off::Exhausted`].
pub(super) fn pcurve_on(
    (edge, curve, over): (EdgeId, &Curve, Extent1d),
    side: &SheetSide<'_>,
    ends: [Point2; 2],
    within: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve2, f64), Off> {
    let zone = res.zone().mm();
    if let Some((pc, known)) =
        closed_form(curve, over, side, ends, res.approx().mm(), budget, stop)?
    {
        if let Some(gap) = known {
            return Ok((pc, gap));
        }
        let gap = pcurve_edge_gap(
            side.surface,
            &pc,
            curve,
            &over,
            Aim::Width(zone / 64.0),
            budget,
            stop,
        );
        return match gap {
            Ok(g) => Ok((pc, g.upper())),
            // A search the budget or precision ended still leaves a certified bracket.
            Err(GapError::Undecided { reached, why }) if super::serves(&reached, why, within) => {
                Ok((pc, reached.upper()))
            }
            Err(_) if stop.is_set() => Err(Off::Stopped),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => Err(Off::Exhausted),
            Err(cause) => Err(Off::Pcurve(PcurveWriteError::Gap { edge, cause })),
        };
    }
    match spline_pcurve(
        curve,
        side.surface,
        over,
        PcurveAim::within(zone / 2.0),
        res,
        budget,
        stop,
    ) {
        Ok(fit) => Ok((fit.curve(), fit.bound)),
        Err(PcurveFitError::Stopped) => Err(Off::Stopped),
        Err(PcurveFitError::Exhausted(_)) => Err(Off::Exhausted),
        Err(e) => Err(Off::Pcurve(PcurveWriteError::Fit {
            edge,
            cause: FitCause::from_fit(&e),
        })),
    }
}

/// The side's pcurve in the edge's parameter where it has a closed form (module docs), its
/// constants read at the ends and the middle; `None` where the form misses the side by more
/// than `tol` at a quarter point, or the side is no iso line. An arc's comes with its certified
/// distance.
///
/// The caller's stop and a spent budget are errors, never a side with no closed form: the fit
/// would start on neither.
fn closed_form(
    curve: &Curve,
    over: Extent1d,
    side: &SheetSide<'_>,
    [from, to]: [Point2; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve2, Option<f64>)>, Off> {
    let (axis, a, b, other) = if from.x == to.x {
        (AngleAxis::V, from.y, to.y, from.x)
    } else if from.y == to.y {
        (AngleAxis::U, from.x, to.x, from.y)
    } else {
        return Ok(None);
    };
    let (t0, t1) = (over.min(), over.max());
    let at = |f: f64| t0 + (t1 - t0) * f;
    let holds = |pc: &Curve2, f: f64| {
        let q = pc.point(at(f));
        (side.surface.point(q) - curve.point(at(f))).length() <= tol
    };
    let everywhere = |pc: &Curve2| [0.25, 0.5, 0.75].iter().all(|&f| holds(pc, f));
    let centre = match curve {
        Curve::Circle(c) => Some(c.frame().origin()),
        Curve::Ellipse(e) => Some(e.frame().origin()),
        _ => None,
    };
    if centre.is_none() {
        let dir = (to - from) / (t1 - t0);
        if let Ok(line) = Line2::new(from - dir * t0, dir).map(Curve2::Line)
            && everywhere(&line)
        {
            return Ok(Some((line, None)));
        }
    }
    // Where the side stands at the edge's middle.
    let p = curve.point(at(0.5));
    let inversion = match side
        .curve
        .invert_within(p, Some(&side.interval), budget, stop)
    {
        Ok(inversion) => inversion,
        Err(CurveError::Stopped) => return Err(Off::Stopped),
        Err(CurveError::Exhausted(_)) => return Err(Off::Exhausted),
        Err(_) => return Ok(None),
    };
    let foot = side.curve.foot_within(&side.interval, p, inversion);
    let q = side.pcurve.point(foot.at);
    let m = if axis == AngleAxis::V { q.y } else { q.x };
    // The share of the way the side has run there.
    let share = (m - a) / (b - a);
    if !(share > 0.0 && share < 1.0) {
        return Ok(None);
    }
    let found = if let Some(centre) = centre {
        let ends = SideEnds {
            axis,
            a,
            m,
            b,
            share,
            other,
        };
        arc_form(curve, centre, over, side, &ends, everywhere)
    } else {
        rational_form(over, [from, to], share).filter(|(pc, _)| everywhere(pc))
    };
    Ok(found)
}

/// Where a side runs on its face: the iso line `other` along `axis`, from `a` past `m` at the
/// edge's middle, `share` of the way, to `b`.
struct SideEnds {
    axis: AngleAxis,
    a: f64,
    m: f64,
    b: f64,
    share: f64,
    other: f64,
}

/// [`closed_form`] of an arc about `centre`, with its certified distance.
fn arc_form(
    curve: &Curve,
    centre: Point3,
    over: Extent1d,
    side: &SheetSide<'_>,
    &SideEnds {
        axis,
        a,
        m,
        b,
        share,
        other,
    }: &SideEnds,
    everywhere: impl Fn(&Curve2) -> bool,
) -> Option<(Curve2, Option<f64>)> {
    let (t0, t1) = (over.min(), over.max());
    let at = |f: f64| t0 + (t1 - t0) * f;
    // With `x = t - tm`, `T = tan(h / 2)` at the half extent `h` and `n = tan(mu / 2)` for
    // the arc's middle `tm + mu`, the map is `m + k (tan((x - mu) / 2) + n)`, whose rises
    // to the ends are `k T (1 + n^2) / (1 +- n T)`: their ratio gives `n`, then `k`.
    let h = 0.5 * (t1 - t0);
    let big = fmath::tan(0.5 * h);
    let (up, down) = (b - m, m - a);
    let nt = (down - up) / (down + up);
    let n = nt / big;
    let k = up * (1.0 + nt) / (big * (1.0 + n * n));
    let middle = at(0.5) + 2.0 * fmath::atan(n);
    // The equivalent quarter arc's span ([`Arcs::mobius`]).
    let arcs = Arcs::mobius(2.0 * k.abs() * fmath::tan(core::f64::consts::FRAC_PI_8)).ok()?;
    let (start, sense) = if k > 0.0 {
        (-middle, Sense::Forward)
    } else {
        (middle, Sense::Reversed)
    };
    let line = AngleLine2::on_arc(arcs, m + k * n, axis, start, sense, other).ok()?;
    let pc = Curve2::AngleLine(line);
    if !everywhere(&pc) {
        return None;
    }
    // The arc on the side's parameter: its standard form's weights `1, cos h, 1` under the
    // map that puts the middle at `share`.
    let (c, r) = (fmath::cos(h), (1.0 - share) / share);
    let mut net = vec![
        curve.point(t0),
        centre + (curve.point(at(0.5)) - centre) / c,
        curve.point(t1),
    ];
    let mut weights = vec![1.0, r * c, r * r];
    if a > b {
        net.reverse();
        weights.reverse();
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).ok()?;
    let points = net.into_iter().map(|p| [p.x, p.y, p.z]).collect();
    let arc = NurbsCurve::new(knots, points, Some(weights)).ok()?;
    let Surface::Nurbs(net) = side.surface else {
        return None;
    };
    let fixed = match axis {
        AngleAxis::U => ParamAxis::V,
        AngleAxis::V => ParamAxis::U,
    };
    let row = net.iso(fixed, other).ok()?;
    let gap = scx_nurbs::deviation::distance_within(&row, &arc, [lo, hi]).ok()?;
    Some((pc, Some(gap)))
}

/// [`closed_form`] of a side whose standard form's weights differ, from `from` to `to`.
fn rational_form(
    over: Extent1d,
    [from, to]: [Point2; 2],
    share: f64,
) -> Option<(Curve2, Option<f64>)> {
    let (t0, t1) = (over.min(), over.max());
    // Half way along the edge the weighted mean of the ends is `share` of the way.
    let knots = KnotVector::new(1, vec![t0, t0, t1, t1]).ok()?;
    let line = NurbsCurve::new(
        knots,
        vec![[from.x, from.y], [to.x, to.y]],
        Some(vec![2.0 * (1.0 - share), 2.0 * share]),
    );
    let pc = Curve2::Nurbs(Arc::new(line.ok()?));
    Some((pc, None))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use core::f64::consts::FRAC_PI_2;

    use scx_curve::Circle;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A quarter circle's side on a quarter cylinder: a closed form, but the caller's stop and
    /// a spent budget come out as themselves, not as a side to fit.
    #[test]
    fn a_stop_and_a_spent_budget_are_not_a_side_with_no_closed_form() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(circle);
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let corners = [[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]];
        let round = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = corners
            .iter()
            .flat_map(|&[x, y]| [0.0, 8.0].map(|z| [x, y, z]));
        let net = Net::new(3, 2, points.collect()).unwrap();
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        let wall = NurbsSurface::new(round.clone(), up, net, Some(weights)).unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        let row = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
        let row = NurbsCurve::new(round, row, Some(vec![1.0, w, 1.0])).unwrap();
        let row = Curve::Nurbs(Arc::new(row));
        let (from, to) = (Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
        let pcurve = Curve2::Line(Line2::new(from, to - from).unwrap());
        let side = SheetSide {
            surface: &wall,
            curve: &row,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
            pcurve: &pcurve,
        };
        let over = Extent1d::new(0.0, FRAC_PI_2).unwrap();
        let ask = |mut budget: Budget, stop: &Stop| {
            closed_form(&circle, over, &side, [from, to], 1e-7, &mut budget, stop)
        };
        let Ok(Some((Curve2::AngleLine(_), Some(gap)))) = ask(Budget::unlimited(), &Stop::new())
        else {
            panic!("the arc's own angle");
        };
        assert!(gap < 1e-9, "{gap}");
        assert!(matches!(
            ask(Budget::new(0), &Stop::new()),
            Err(Off::Exhausted)
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(ask(Budget::unlimited(), &stop), Err(Off::Stopped)));
    }
}
