// Written for solidcorex. Apache-2.0.
//! A section of a loft given as curves that lie on no body, read by arc length as a chain of
//! edges is ([`ChainLine`](super::ChainLine)).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::frames::is_smooth_joint;

use super::error::{SheetBlendError, SheetBlendRefusal, refused};
use super::frames::Stretch;
use crate::blend::{MIN_STATIONS, SectionFrame};
use crate::patch::PatchSide;

/// A corner of a section: a joint of its curves where they do not run on smoothly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionCorner {
    /// The arc length from the section's start.
    pub along: f64,
    /// The point.
    pub at: Point3,
}

/// Curves that run on from one another, read by arc length.
#[derive(Debug, Clone)]
pub struct SectionLine {
    /// The curves, in order.
    on: Vec<Stretch>,
    /// The arc length at each curve's start, then the total.
    starts: Vec<f64>,
    res: Resolution,
}

impl SectionLine {
    /// Reads `curves`, each turned to run on from the one before (the first to run into the
    /// second), as a chain of edges is.
    ///
    /// # Errors
    ///
    /// [`SheetBlendRefusal::NoChain`] for no curve; [`SheetBlendRefusal::NotFinite`] for an end
    /// that is not finite, or a curve no longer than the zone;
    /// [`SheetBlendRefusal::NotChained`] for a curve that does not run on within the zone from
    /// the one before.
    pub fn new(curves: &[PatchSide], res: Resolution) -> Result<Self, SheetBlendError> {
        let zone = res.zone().mm();
        let ends = |s: &PatchSide| -> Result<[Point3; 2], SheetBlendError> {
            let p = [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t));
            if p.iter().all(|p| p.is_finite()) {
                Ok(p)
            } else {
                Err(refused(SheetBlendRefusal::NotFinite))
            }
        };
        let first = curves.first().ok_or(refused(SheetBlendRefusal::NoChain))?;
        // the first runs into the second: its end is the nearer to an end of the second
        let mut backwards = match curves.get(1) {
            None => false,
            Some(second) => {
                let ([a0, a1], [b0, b1]) = (ends(first)?, ends(second)?);
                let near = |p: Point3| p.distance(b0).min(p.distance(b1));
                near(a0) < near(a1)
            }
        };
        let mut last: Option<Point3> = None;
        let mut on = Vec::with_capacity(curves.len());
        let mut starts = vec![0.0];
        let mut total = 0.0;
        for (at, side) in curves.iter().enumerate() {
            let [lo, hi] = ends(side)?;
            if let Some(end) = last {
                backwards = hi.distance(end) < lo.distance(end);
            }
            let (from, to) = if backwards { (hi, lo) } else { (lo, hi) };
            if last.is_some_and(|end| end.distance(from) > zone) {
                return Err(refused(SheetBlendRefusal::NotChained { at }));
            }
            last = Some(to);
            let stretch = Stretch::new(side.curve.clone(), side.interval, backwards);
            let length = stretch.length();
            if !(length.is_finite() && length > zone) {
                return Err(refused(SheetBlendRefusal::NotFinite));
            }
            total += length;
            starts.push(total);
            on.push(stretch);
        }
        Ok(Self { on, starts, res })
    }

    /// The section run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let on: Vec<Stretch> = (self.on.iter().rev())
            .map(|s| Stretch::new(s.curve.clone(), s.interval, !s.backwards))
            .collect();
        let mut starts = vec![0.0];
        let mut total = 0.0;
        for s in &on {
            total += s.length();
            starts.push(total);
        }
        Self {
            on,
            starts,
            res: self.res,
        }
    }

    /// The arc length from the start at which each curve starts, then the whole length.
    #[must_use]
    pub fn starts(&self) -> &[f64] {
        &self.starts
    }

    /// The arc length.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.starts.last().copied().unwrap_or(0.0)
    }

    /// The first and the last point.
    #[must_use]
    pub fn ends(&self) -> [Point3; 2] {
        [self.point(0.0), self.point(self.length())]
    }

    /// `along`, or the end of a curve within the zone of it along the section.
    #[must_use]
    pub fn settled(&self, along: f64) -> f64 {
        let zone = self.res.zone().mm();
        let near = |s: &&f64| (along - **s).abs() <= zone;
        self.starts.iter().find(near).copied().unwrap_or(along)
    }

    /// The curve that `along` lies on (at a joint the one after it) and the parameter there.
    fn seat(&self, along: f64) -> (Option<&Stretch>, f64) {
        let after = self.starts.partition_point(|&s| s <= along);
        let k = after.saturating_sub(1).min(self.on.len() - 1);
        let start = self.starts.get(k).copied().unwrap_or(0.0);
        let Some(s) = self.on.get(k) else {
            return (None, 0.0);
        };
        let t = if along <= start {
            s.chain_start()
        } else if along >= self.length() {
            s.chain_end()
        } else {
            s.parameter_at(along - start)
        };
        (Some(s), t)
    }

    /// The point `along` the section, held to its ends.
    #[must_use]
    pub fn point(&self, along: f64) -> Point3 {
        let (s, t) = self.seat(along);
        s.map_or(Point3::new(0.0, 0.0, 0.0), |s| s.curve.point(t))
    }

    /// The corners it turns, in order: joints of its curves whose tangents are not one
    /// direction ([`is_smooth_joint`] over its length). A corner inside one curve is no joint.
    #[must_use]
    pub fn corners(&self) -> Vec<SectionCorner> {
        let mut out = Vec::new();
        for (w, &along) in self.on.windows(2).zip(self.starts.iter().skip(1)) {
            let [a, b] = w else { continue };
            let t = b.chain_start();
            let ways = (
                a.heading(a.chain_end()).normalized(),
                b.heading(t).normalized(),
            );
            if let (Some(u), Some(v)) = ways
                && !is_smooth_joint(u, v, self.length(), self.res)
            {
                out.push(SectionCorner {
                    along,
                    at: b.curve.point(t),
                });
            }
        }
        out
    }

    /// The frames of a section held in position alone, at `count` stations of even arc length
    /// from `from` to `to`, both included.
    ///
    /// # Errors
    ///
    /// [`SheetBlendRefusal::Stations`] for fewer than two stations.
    pub fn frames(
        &self,
        from: f64,
        to: f64,
        count: usize,
    ) -> Result<Vec<SectionFrame>, SheetBlendError> {
        if count < MIN_STATIONS {
            return Err(refused(SheetBlendRefusal::Stations { count }));
        }
        Ok((0..count)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)] // a count of stations
                let share = i as f64 / (count - 1) as f64;
                // the ends as they were given: two runs that meet there have one point
                let along = if i == 0 {
                    from
                } else if i + 1 == count {
                    to
                } else {
                    from + (to - from) * share
                };
                SectionFrame::at(self.point(along))
            })
            .collect())
    }

    /// The pieces of the section's curves from `from` to `to`, each its curve and the interval
    /// of it. An end within the zone of a joint is that joint ([`SectionLine::settled`]).
    #[must_use]
    pub fn pieces(&self, from: f64, to: f64) -> Vec<(&Curve, Extent1d)> {
        let (from, to) = (self.settled(from), self.settled(to));
        let mut out = Vec::new();
        for (s, w) in self.on.iter().zip(self.starts.windows(2)) {
            let &[start, stop] = w else { continue };
            if stop <= from || start >= to {
                continue;
            }
            let a = if start >= from {
                s.chain_start()
            } else {
                s.parameter_at(from - start)
            };
            let b = if stop <= to {
                s.chain_end()
            } else {
                s.parameter_at(to - start)
            };
            out.extend(Extent1d::new(a.min(b), a.max(b)).map(|over| (&s.curve, over)));
        }
        out
    }
}
