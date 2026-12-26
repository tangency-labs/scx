// Written for solidcorex. Apache-2.0.
//! The rest of a spindle torus's apple or lemon round a patch of it (row PF9292). Its spline is known
//! to close at two poles by the torus's own numbers ([`Spindle`]). No other spline is taken so: how
//! wide its ends are is lost to rounding far from the origin, where an open one measures as closed.
//!
//! As on a ball or a ring, a loop there bounds the regions on both its sides, and the face that is
//! the rest round a patch reads as the patch where nothing settles its side. The pin settles it for
//! a revolution whose profile's height goes one way (`complete_revolved_outside`), which an apple's
//! does not: its arc rises past the poles and comes back. Here the side is read in the surface's own
//! `u` and `v`, which no distance from the origin rounds away.

use scx_brep::EdgeId;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::{Surface, TorusPart};

use super::beside::one_ring;
use super::{Lifted, Work, poles, seam_curve, widest_free};
use crate::assemble::{Assembler, Result};
use crate::import::{BuildError, Note, Waits};

/// The part of a spindle torus a face is on, as the numbers its file gives the torus by.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Spindle {
    pub(crate) frame: Frame,
    pub(crate) major: Length,
    pub(crate) minor: Length,
    pub(crate) part: TorusPart,
}

impl Spindle {
    /// Whether the two are one surface as numbers, wherever each starts round its axis: their
    /// centres, axes (either way along) and radii together within `reach`. Their splines differ where
    /// the starts do. The radii are signed, so one surface as numbers has one normal too.
    pub(super) fn is(&self, other: &Self, reach: f64) -> bool {
        let ring = |s: &Self| (s.frame, s.major, s.minor);
        self.part == other.part && one_ring(ring(self), ring(other), reach)
    }

    /// Whether the part closes at two poles more than `reach` apart: a horn torus's are one point.
    pub(super) fn closed(&self, reach: f64) -> bool {
        let (major, minor) = (self.major.mm(), self.minor.mm());
        let half = ((minor - major) * (minor + major)).max(0.0).sqrt();
        2.0 * half > reach
    }
}

impl Assembler<'_> {
    /// The `u` of the meridian that is the outer bound of face `fi`, on the spline of a
    /// spindle torus's part ([`Spindle::closed`], `u` going round), when it is the outside of its loops `nat` (about the
    /// natural normal, none winding round; `lifted` each one's pcurves): every loop is clockwise by
    /// its certified area ([`Self::region`]), and the faces beside it settle its way round
    /// ([`Self::patch_beside`]) and are not the rest of the same surface themselves. `None` leaves the
    /// face as read, or turned over to be what its loop encloses where the rest would look the
    /// wrong way ([`Self::rest_looks_wrong`]).
    ///
    /// The meridian goes through the middle of the widest stretch of `u` the loops' samples leave,
    /// and is proved to pass every edge by more than four times the allowance (the pin's margin).
    ///
    /// # Errors
    ///
    /// [`Waits::Seamless`] for such a face with no meridian proved clear of its loops: read as what
    /// they enclose, it would lie on the patches beside it. [`Waits::Contradicted`] where the
    /// faces beside it contradict each other about that.
    pub(super) fn spline_outside(
        &mut self,
        fi: usize,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Result<Option<f64>> {
        let reach = self.allowance();
        let (Some(period), Some(f)) = (surface.domain().u.period(), self.faces.get(fi)) else {
            return Ok(None);
        };
        let entity = f.entity;
        let Some(part) = self.spindles.get(&entity).copied() else {
            return Ok(None);
        };
        if !part.closed(reach) {
            return Ok(None);
        }
        if nat.is_empty() || !self.all_clockwise(surface, nat, work)? {
            return Ok(None);
        }
        let mine: Vec<(EdgeId, Sense)> = f.loops.iter().flatten().copied().collect();
        if !self.patch_beside(fi, &mine, work)? {
            return Ok(None);
        }
        for kin in self.kin_on_surface(fi, &mine) {
            if self.all_clockwise(&kin.surface, &kin.loops, work)? {
                return Ok(None);
            }
        }
        match self.rest_looks_wrong(fi, surface, &part, work)? {
            Some(true) => {
                self.turn_over(fi)?;
                return Ok(None);
            }
            Some(false) => {}
            None => self.notes.push(Note::RestUnsettled { face: entity }),
        }
        let wait = BuildError::Pending {
            entity,
            waits: Waits::Seamless,
        };
        let spans: Vec<(f64, f64)> = lifted
            .iter()
            .map(|l| {
                let us = l.uses.iter().flat_map(|u| &u.pts).map(|p| p.x / period);
                let (lo, hi) = us.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                    (a.min(x), b.max(x))
                });
                let start = lo.rem_euclid(1.0);
                (start, start + (hi - lo))
            })
            .collect();
        let ([south, north], true) = (
            &poles(surface)[..],
            spans.iter().all(|(lo, hi)| hi - lo < 1.0),
        ) else {
            return Err(wait);
        };
        let Some(u) = widest_free(&spans, 0.0).map(|turn| turn * period) else {
            return Err(wait);
        };
        let ends = [south.v, north.v].map(|v| Point2 { x: u, y: v });
        let Some((curve, over)) = seam_curve(surface, ends[0], ends[1]) else {
            return Err(wait);
        };
        let gap = Length::from_mm(4.0 * reach);
        for &(e, _) in &mine {
            let Some(x) = self.edge_in(e) else {
                return Err(wait);
            };
            work.charge(1)?;
            let apart = curve.proved_apart(over, &x.curve, x.interval, gap, work.stop);
            if !apart.map_err(|_| BuildError::Cancelled)? {
                return Err(wait);
            }
        }
        Ok(Some(u))
    }
}
