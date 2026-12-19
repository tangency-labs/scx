// Written for solidcorex. Apache-2.0.
//! The Sample arm of the decision site `LeaveCross` (row PF3955, Owed 214): where a rail
//! leaves its face, solved as the pin's rail classification finds it
//! (`solidcore::query::face::p2::curve_on_classify_cached`, through `classify_rail`): in
//! `f64`, no proof.
//!
//! - The rail's foot at `t` is [`Blend::feet_settled_from`]'s (the certified station's
//!   Newton root without its proof, run on while the system falls), its rate along the
//!   rail [`Blend::feet_jet`]'s.
//! - An analytic face across (or a fence, or an iso line) is crossed in the window the
//!   certified path brackets: its ends' signs are proved, as they decide which boundaries
//!   the rail crosses at all (a rail running in the surface across, a smooth seam's double
//!   root, proves no sign change, and the `f64` feet would show one from rounding). Only the
//!   narrowing is sampled: regula falsi on the form's value at the `f64` feet (the Illinois
//!   step, a bisection where a step gains less than half) to a few ulps of `t`, in place of
//!   halving to a proved slope and interval Newton on certified stations and knots.
//! - A NURBS or procedural face across is crossed at the root Newton finds of the square
//!   system ([`super::patch`]) from the rail's `f64` feet and their rate; Krawczyk's test
//!   about that root is kept, as it decides where the crossing is a smooth seam's double
//!   root (read across the edge's fence), and a proved root's point and bound are the
//!   certified ones.
//!
//! A sampled crossing's bound is measured, not proved: the farthest the foot moves over
//! the root's window. The candidates, fences, seams, the screen and the first along the
//! march are the certified path's own code ([`super::leave_read`]). The proof owed is the
//! certified narrowing (a proved slope, interval Newton on certified stations), which scx
//! has under Prove: a re-run under `Proofs::Prove` settles it.

use core::convert::Infallible;

use scx_algo::krawczyk::Linearised;
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::FeetNear;

use super::patch::{point_jet, soft};
use super::{Candidate, Gauge, Leave, Leaver, Root, leave_read, seed, up};
use crate::{Run, TraceError};

/// The most steps narrowing a window: each Illinois step at least halves it within two, so
/// this is far past what a root of `f64` takes.
const STEPS: u32 = 128;

/// The Sample arm of [`super::leave_fenced`]: its read with each crossing narrowed at the
/// rail's `f64` feet, the leave recorded owing the site ([`Leave::owed`]); it does not fail
/// (`Infallible`), its errors are the read's.
// the fork's arm returns a `Result`; the read's errors are the leave's, not the fork's
#[allow(clippy::too_many_arguments, clippy::unnecessary_wraps)]
pub(super) fn leave(
    licence: &Licence<'_>,
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    flags: (bool, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Leave, TraceError>>, Infallible> {
    let owed = licence.site().owed();
    let read = leave_read(
        body,
        run,
        j,
        end,
        bracket,
        flags,
        Some(licence),
        budget,
        stop,
    );
    Ok(licence.unproved(read.map(|l| Leave {
        owed: Some(owed),
        ..l
    })))
}

impl Leaver<'_, '_> {
    /// The rail's feet at `t` without a proof (Newton from the run's spans, run on while the
    /// station's system still falls, as the pin's solve iterates to its residual:
    /// [`Blend::feet_settled_from`]), charged as a station.
    pub(super) fn feet(
        &self,
        _licence: &Licence<'_>,
        t: f64,
        budget: &mut Budget,
    ) -> Result<FeetNear, TraceError> {
        budget.charge(1)?;
        self.blend()
            .feet_settled_from(t, seed(self.run.spans(), t))
            .map_err(|cause| TraceError::Station {
                edge: self.run.edge(),
                cause,
            })
    }

    /// `F` and its columns at `y` ([`super::patch`]'s system) from the rail's feet and
    /// their rate along it in `f64`; `None` where the feet or a patch fail.
    pub(super) fn linearised_sampled(
        &self,
        licence: &Licence<'_>,
        across: &Surface,
        home: Point2,
        y: [f64; 3],
        budget: &mut Budget,
    ) -> Result<Linearised<3>, TraceError> {
        // the feet settled first, the jet's Newton then started on them
        let Some(settled) = soft(self.feet(licence, y[0], budget))? else {
            return Ok(None);
        };
        let jet = self
            .blend()
            .feet_jet(y[0], settled.uv, Approach::Above)
            .map_err(|cause| TraceError::Station {
                edge: self.run.edge(),
                cause,
            });
        let Some((uvs, rates)) = soft(jet)? else {
            return Ok(None);
        };
        let j = self.j;
        let (Some(&u), Some(&v), Some(&du), Some(&dv)) = (
            uvs.get(2 * j),
            uvs.get(2 * j + 1),
            rates.get(2 * j),
            rates.get(2 * j + 1),
        ) else {
            return Ok(None);
        };
        let uv = Point2::new(u, v);
        let Some((x, su, sv)) = point_jet(self.surface, uv, uv) else {
            return Ok(None);
        };
        let Some((p, na, nb)) = point_jet(across, home, Point2::new(y[1], y[2])) else {
            return Ok(None);
        };
        let dx = su * du + sv * dv;
        let f = x - p;
        let cols = [dx, na * -1.0, nb * -1.0].map(|w| [w.x, w.y, w.z]);
        let out = ([f.x, f.y, f.z], cols);
        let finite = out
            .0
            .iter()
            .chain(out.1.iter().flatten())
            .all(|w| w.is_finite());
        Ok(finite.then_some(out))
    }

    /// `g` at the feet `f`: the form's value at the rail's foot, or the foot's parameter less
    /// the iso line's; `None` where not finite.
    fn value_sampled(&self, _licence: &Licence<'_>, gauge: Gauge<'_>, f: &FeetNear) -> Option<f64> {
        let g = match gauge {
            Gauge::Form(form) => {
                let p = f.feet.get(self.j)?;
                form.value(Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)))
                    .mid()
            }
            Gauge::Iso { axis, at } => {
                let uv = f.uv.get(self.j)?;
                (if axis == 0 { uv.x } else { uv.y }) - at.mid()
            }
        };
        g.is_finite().then_some(g)
    }

    /// Row PF4311: whether `gauge` changes sign between the rail's `f64` feet at `ta` and
    /// `tb` (each read nonzero), where the proved boxes leave its sign undecided over the
    /// widest window: the pin's rail classification reads the crossing so
    /// (`curve_on_classify_cached`), and F21's round of 130 leaves the chamfer F53 over its
    /// smooth seam with the next chamfer where the station's proved box is wider than the
    /// window (its `u` within 3.2e-4 about a crossing the trace bracketed to 4.5e-6).
    pub(super) fn crosses_sampled(
        &self,
        licence: &Licence<'_>,
        gauge: Gauge<'_>,
        [ta, tb]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let Some(a) = soft(self.feet(licence, ta, budget))? else {
            return Ok(false);
        };
        let Some(b) = soft(self.feet(licence, tb, budget))? else {
            return Ok(false);
        };
        Ok(
            match (
                self.value_sampled(licence, gauge, &a),
                self.value_sampled(licence, gauge, &b),
            ) {
                (Some(ga), Some(gb)) => ga != 0.0 && gb != 0.0 && (ga > 0.0) != (gb > 0.0),
                _ => false,
            },
        )
    }

    /// The crossing of `g` between the feet `a` and `b`, whose signs differ: regula falsi
    /// with the Illinois step (a bisection where the window did not halve over the last
    /// step), to a few ulps of `t` or a foot where `g` is zero. Its point is the foot at the
    /// last step, its bound the farther of the window's end feet from it.
    pub(super) fn root_sampled(
        &self,
        licence: &Licence<'_>,
        c: &Candidate<'_>,
        gauge: Gauge<'_>,
        [ta, tb]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Root, TraceError> {
        let grazing = TraceError::Grazing {
            edge: self.run.edge(),
            boundary: c.edge,
        };
        let mut a = self.feet(licence, ta, budget)?;
        let mut b = self.feet(licence, tb, budget)?;
        let mid = |f: &FeetNear| self.value_sampled(licence, gauge, f);
        let mut ga = mid(&a).ok_or(grazing)?;
        let mut gb = mid(&b).ok_or(grazing)?;
        // the bracket's signs are proved opposite; at `f64` feet an end within rounding of
        // the crossing may read zero or the other side, where the end itself is the root
        if (ga > 0.0) == (gb > 0.0) || ga == 0.0 || gb == 0.0 {
            let (f, o) = if ga.abs() <= gb.abs() { (a, b) } else { (b, a) };
            let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
            let other = o.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
            return Ok(Root {
                t: Ivl::new(ta.min(tb), ta.max(tb)),
                point,
                bound: up((other - point).length()),
            });
        }
        // which end the last step kept (-1 `a`, 1 `b`), for the Illinois halving
        let mut kept = 0_i8;
        let mut halve = false;
        let mut last: Option<FeetNear> = None;
        for _ in 0..STEPS {
            let w = b.t - a.t;
            if !(w > 4.0 * f64::EPSILON * (1.0 + a.t.abs().max(b.t.abs()))) {
                break;
            }
            let falsi = (a.t * gb - b.t * ga) / (gb - ga);
            let t = if !halve && a.t < falsi && falsi < b.t {
                falsi
            } else {
                0.5 * (a.t + b.t)
            };
            let f = self.feet(licence, t, budget)?;
            let g = mid(&f).ok_or(grazing)?;
            if g == 0.0 {
                let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
                return Ok(Root {
                    t: Ivl::from(t),
                    point,
                    bound: 0.0,
                });
            }
            if (g > 0.0) == (ga > 0.0) {
                a = f;
                ga = g;
                if kept == -1 {
                    gb *= 0.5;
                }
                kept = -1;
            } else {
                b = f;
                gb = g;
                if kept == 1 {
                    ga *= 0.5;
                }
                kept = 1;
            }
            halve = b.t - a.t > 0.5 * w;
            last = Some(f);
        }
        let f = last.unwrap_or(a);
        let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
        let far = [a, b]
            .iter()
            .filter_map(|e| e.feet.get(self.j))
            .fold(0.0_f64, |m, q| m.max((*q - point).length()));
        Ok(Root {
            t: Ivl::new(a.t, b.t),
            point,
            bound: up(far),
        })
    }
}
