// Written for solidcorex. Apache-2.0.
//! Which way an edge runs along the curve made of its file's ([`run`], row PF9324). An edge is
//! bounded by its vertices and [`super::curve`] makes the basis of a `TRIMMED_CURVE`, but a
//! trimmed curve whose `sense_agreement` is false runs against its basis, and `same_sense` is
//! said of the trimmed curve (ISO 10303-42): on a closed basis the two senses together say which
//! of the two arcs between the vertices the edge is. The trims say it a second time.

use std::borrow::Cow;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_p21::part42::geom::{self, Trim, TrimPreference};

use super::point;

/// How an edge runs along the curve made of the one its file gives it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Run {
    /// Whether from its start to its end it runs the way of the curve that is made.
    pub same: bool,
    /// What its curve's trims say of that.
    pub trims: Trims,
}

/// What the trims of an edge's curve say of the arc its two senses name.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Trims {
    /// The arc's middle is on the piece they cut, or there is nothing to tell: no trims, a
    /// curve that does not close, an edge that is the whole of one.
    Agree,
    /// It is not. `other`: the edge is the other arc.
    Disagree { other: bool },
    /// Where they cut cannot be read, on a curve that runs against its basis: the senses alone
    /// say the arc.
    Unread,
}

/// Whether `c` runs as the curve [`super::curve`] makes of it: each `TRIMMED_CURVE` against its
/// basis turns it.
pub(crate) fn runs_as_made(mut c: &geom::Curve) -> bool {
    let mut same = true;
    loop {
        c = match c {
            geom::Curve::SurfaceCurve { curve_3d, .. } => curve_3d,
            geom::Curve::Trimmed { basis, sense, .. } => {
                same ^= !sense;
                basis
            }
            geom::Curve::Replica { parent, .. } => parent,
            _ => return same,
        };
    }
}

/// How the edge from `ends[0]` to `ends[1]` with this `same_sense` on `c` runs along `made`,
/// what [`super::edge_curve`] makes of `c`; `near` (mm) is how close the ends of a closed curve
/// are.
///
/// The senses decide. Where the trims cut the other arc, one of the two is written wrong, and
/// the file does not say which: on a curve against its basis the trims are believed (a
/// `same_sense` said of the basis gives that), on one along it the senses. Either is the arc
/// `same_sense` names on the basis. The trims only choose between the two arcs, by the arcs'
/// middles; whether they hold the whole edge is not asked.
///
/// # Errors
///
/// [`CurveError::Stopped`] and [`CurveError::Exhausted`]: the arc is then not known.
pub(crate) fn run(
    c: &geom::Curve,
    made: &Curve,
    ends: [Point3; 2],
    same_sense: bool,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Run, CurveError> {
    let turned = !runs_as_made(c);
    let same = same_sense != turned;
    let agreed = Run {
        same,
        trims: Trims::Agree,
    };
    let chain = Chain::of(c);
    if !chain.trimmed() || ends[0] == ends[1] {
        return Ok(agreed);
    }
    let closed = match made.domain() {
        ParamDomain::Periodic { .. } => true,
        ParamDomain::Bounded(over) => {
            (made.point(over.min()) - made.point(over.max())).length() <= near
        }
        _ => false,
    };
    if !closed {
        return Ok(agreed);
    }
    let Some((cut, [a, b])) = chain.cut(made, turned, ends, budget, stop)? else {
        // Along the basis the senses' arc is the one whatever the trims say.
        let trims = if turned { Trims::Unread } else { Trims::Agree };
        return Ok(Run { same, trims });
    };
    // The arc up the curve from the one vertex to the other, by the senses, and the rest. The
    // middle of each tells which the trims cut, with nothing to measure against: the two are
    // half a turn apart.
    let (from, to) = if same { (a, b) } else { (b, a) };
    if cut.holds_middle(from, to) {
        return Ok(agreed);
    }
    let other = turned && cut.holds_middle(to, from);
    Ok(Run {
        same: same != other,
        trims: Trims::Disagree { other },
    })
}

/// A trim within this part of a turn of the other is at it, and the piece the whole turn.
const ONE_POINT: f64 = 1e-9;

/// A piece of a closed curve: from `from` up the parameter for `length`.
struct Cut {
    from: f64,
    length: f64,
    period: f64,
}

impl Cut {
    fn new(from: f64, to: f64, period: f64) -> Self {
        let length = (to - from).rem_euclid(period);
        // From a point round to it is the whole turn.
        let whole = length <= ONE_POINT * period;
        Self {
            from,
            length: if whole { period } else { length },
            period,
        }
    }

    /// Whether the middle of the arc from `from` up to `to` is on the piece.
    fn holds_middle(&self, from: f64, to: f64) -> bool {
        let middle = from + 0.5 * (to - from).rem_euclid(self.period);
        (middle - self.from).rem_euclid(self.period) <= self.length
    }
}

/// A curve as its file wraps it: the curve under every trim, replica and surface curve, and the
/// trims and replicas round it, the outermost first.
struct Chain<'c> {
    base: &'c geom::Curve,
    round: Vec<&'c geom::Curve>,
}

impl<'c> Chain<'c> {
    fn of(mut base: &'c geom::Curve) -> Self {
        let mut round = Vec::new();
        loop {
            base = match base {
                geom::Curve::SurfaceCurve { curve_3d, .. } => curve_3d,
                geom::Curve::Trimmed { basis, .. } => {
                    round.push(base);
                    basis
                }
                geom::Curve::Replica { parent, .. } => {
                    round.push(base);
                    parent
                }
                _ => return Self { base, round },
            };
        }
    }

    fn trimmed(&self) -> bool {
        let is = |c: &&geom::Curve| matches!(c, geom::Curve::Trimmed { .. });
        self.round.iter().any(is)
    }

    /// On the base curve, the piece the outermost trims cut, `turned` where the whole runs down
    /// it, and the parameters of `ends`, points of the whole. `None` where a trim, a replica's
    /// map or a foot cannot be read.
    fn cut(
        &self,
        made: &Curve,
        turned: bool,
        ends: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Cut, [f64; 2])>, CurveError> {
        let moved = |c: &&geom::Curve| matches!(c, geom::Curve::Replica { .. });
        let base = if self.round.iter().any(moved) {
            match super::curve(self.base) {
                Ok(c) => Cow::Owned(c),
                Err(_) => return Ok(None),
            }
        } else {
            Cow::Borrowed(made)
        };
        let period = match base.domain() {
            ParamDomain::Bounded(over) => over.length(),
            other => match other.period() {
                Some(period) => period,
                None => return Ok(None),
            },
        };
        let mut on = On {
            base: &base,
            back: Vec::new(),
            start: 0.0,
            up: true,
            budget,
            stop,
        };
        let mut cut = None;
        for c in self.round.iter().rev() {
            match c {
                geom::Curve::Trimmed {
                    trim_1,
                    trim_2,
                    sense,
                    preference,
                    ..
                } => {
                    let first = on.end(trim_1, *preference)?;
                    let last = on.end(trim_2, *preference)?;
                    let (Some(first), Some(last)) = (first, last) else {
                        return Ok(None);
                    };
                    let (from, to) = if turned { (last, first) } else { (first, last) };
                    cut = Some(Cut::new(from, to, period));
                    // A trimmed curve counts from its first trim on, the way it runs.
                    on.start = first;
                    on.up = on.up == *sense;
                }
                geom::Curve::Replica { transformation, .. } => {
                    let map = crate::products::operator(transformation);
                    let Some(back) = map.and_then(|m| m.inverse()) else {
                        return Ok(None);
                    };
                    on.back.push(back);
                }
                _ => {}
            }
        }
        let feet = (on.foot(ends[0])?, on.foot(ends[1])?);
        Ok(match (cut, feet) {
            (Some(cut), (Some(a), Some(b))) => Some((cut, [a, b])),
            _ => None,
        })
    }
}

/// A curve of a [`Chain`] as it lies on the base curve, from the base outwards.
struct On<'a> {
    base: &'a Curve,
    /// The maps of the replicas so far, each back to its parent, the innermost first.
    back: Vec<Affine>,
    /// The base's parameter where the curve's own is zero.
    start: f64,
    /// Whether the curve's own parameter runs up the base's.
    up: bool,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl On<'_> {
    /// The base's parameter at `p`, a point of the curve in the curve's own place.
    fn foot(&mut self, p: Point3) -> Result<Option<f64>, CurveError> {
        let p = self.back.iter().rev().fold(p, |p, back| back.apply(p));
        match self.base.invert_within(p, None, self.budget, self.stop) {
            Ok(found) => Ok(Some(found.foot().at)),
            Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => Err(e),
            Err(_) => Ok(None),
        }
    }

    /// The base's parameter at a trim of the curve: its number where that is all there is or
    /// what the file prefers, else its point.
    fn end(&mut self, trims: &[Trim], by: TrimPreference) -> Result<Option<f64>, CurveError> {
        let number = trims.iter().find_map(|t| match t {
            Trim::Parameter(t) => Some(*t),
            Trim::Point(_) => None,
        });
        let at = trims.iter().find_map(|t| match t {
            Trim::Point(p) => Some(point(*p)),
            Trim::Parameter(_) => None,
        });
        match (number, at) {
            (Some(t), at) if at.is_none() || by == TrimPreference::Parameter => {
                let t = self.start + if self.up { t } else { -t };
                Ok(Some(t).filter(|t| t.is_finite()))
            }
            (_, Some(p)) => self.foot(p),
            _ => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_p21::part42::geom::Placement;

    use super::*;

    fn trimmed(basis: geom::Curve, trims: [Trim; 2], sense: bool) -> geom::Curve {
        geom::Curve::Trimmed {
            basis: Arc::new(basis),
            trim_1: vec![trims[0]],
            trim_2: vec![trims[1]],
            sense,
            preference: TrimPreference::Unspecified,
        }
    }

    fn asked(c: &geom::Curve, ends: [Point3; 2], stop: &Stop) -> Result<Run, CurveError> {
        let (made, _) = super::super::edge_curve(c).unwrap();
        run(c, &made, ends, true, 1e-6, &mut Budget::unlimited(), stop)
    }

    /// A trim whose place is no number: said where the curve runs against its basis, and the
    /// edge is then the senses'.
    #[test]
    fn trims_that_cannot_be_read_are_said() {
        for sense in [true, false] {
            let circle = geom::Curve::Circle {
                position: Placement {
                    origin: [0.0; 3],
                    axis: None,
                    ref_direction: None,
                },
                radius: 2.0,
            };
            let trims = [Trim::Parameter(0.0), Trim::Parameter(f64::INFINITY)];
            let ends = [Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)];
            let got = asked(&trimmed(circle, trims, sense), ends, &Stop::new()).unwrap();
            let trims = if sense { Trims::Agree } else { Trims::Unread };
            assert_eq!(got, Run { same: sense, trims });
        }
    }

    /// A stop while a spline's feet are sought is no answer about the arc.
    #[test]
    fn a_stop_is_passed_on() {
        let corners = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0; 3]];
        let trims = [corners[1], corners[2]].map(Trim::Point);
        let c = trimmed(geom::Curve::Polyline(corners.to_vec()), trims, false);
        let ends = [corners[2], corners[1]].map(point);
        let stop = Stop::new();
        assert!(asked(&c, ends, &stop).is_ok());
        stop.set();
        assert_eq!(asked(&c, ends, &stop), Err(CurveError::Stopped));
    }
}
