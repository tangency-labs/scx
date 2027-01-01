// Written for solidcorex. Apache-2.0.
//! The revolution net (ruled 12-06, "exact rational rounds, amended"; the pin's exact round
//! of class `Circle`, `net_kind` revolution, and its leader map): a circular round of constant
//! radius on a circle spine about its supports' common axis is its section turned about the
//! axis ([`super::super::exact::Revolved`]), so its net is that section revolved, exactly:
//! the rational quadratic arcs of the angle ([`Arcs::bezier`], the pin's NURBS-compatible
//! quarter arcs) along `u` times the section's exact arcs down `v`. A ring, horn or spindle
//! torus alike, a few spans for the whole turn where the Hermite net needs thousands. A
//! conic section of constant radius or two constant offsets in the same class (row `SD32`,
//! the pin's exact conic on a circle spine, `fillet_exact`) is revolved the same way: its
//! section is the one quadratic from foot to foot with its apex where their tangents meet.
//!
//! **The leader map.** The net's `u` is not the spine's angle `t`: it is the arcs parameter of
//! it, `u = arcs.parameter(t)` and `t = arcs.angle(u)` ([`Leader::Arcs`], the pin's
//! `LeaderMap` between the net and its leader), the tangent of a half angle per quarter. A
//! reader that asks the net at a spine parameter asks it at `u(t)`.
//!
//! **Its form.** Each quarter (or the part of one inside the run) is one span: its arc's
//! three control values `(c_i, s_i, w_i)` turn each section control point `(rho_j, h_j)`
//! with weight `w_j` to `o + h_j a + rho_j (c_i x + s_i y)` with weight `w_i w_j`, which is
//! exact because the point is affine in the arc's homogeneous point. The quadratic span is
//! raised to the cubic one exactly (`H_0`, `(H_0 + 2 H_1) / 3`, `(2 H_1 + H_2) / 3`, `H_2` in
//! homogeneous form), so the net has the Hermite net's form: degree 3 in `u` with interior
//! knots of multiplicity 3, one row per control point, and every reader of its rows reads it.
//!
//! **An end a hair past a quarter** (row `PF9133`) opens no span of its own where the arc before
//! it, run on to it, stays the circle to a rounding of the angle ([`Arcs::bezier_past`],
//! [`ABOUT`]). The rows of a span `1e-13` rad long are `1e-12` mm apart, a few roundings of their
//! coordinates, so its tangent is that rounding: it turned at the quarter by degrees, and the
//! check read a crease ([`crate::health`], test 4) on a patch whose points are the circle's.
//!
//! **Its certificate.** The net is the revolved section in the reals, so a span's bound is
//! its control data's rounding alone: each stored homogeneous coordinate is the exact one's
//! within `gamma(n)` of the sum of its terms' magnitudes, `n` the operations that made it
//! (the section's apex, the arc's control value, the turn, the weight's product, the
//! elevation; a run-on arc's angle, off by at most what [`Arcs::bezier_past`] gives, moves the
//! point by that times its distance from the axis besides), and with `dX`, `dw` those bounds, `R` the control points' reach from the origin
//! and `w~` the least weight, the net is within `(max dX + R max dw) / w~` of the exact
//! revolution at every `(u, v)` of the span (the Hermite certificate's step 5). The
//! revolution is the blend's surface to the rounding [`super::super::exact`] classes it at.

use core::f64::consts::TAU;

use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;

use super::{Blend, BlendNet, Hom, How, Laid, Layout, NetError, NetFit, SpanProof, WIDE};
use crate::blend::exact::{Conic, Revolved, revolved};
use crate::to_nurbs::ABOUT;

/// How a net's `u` runs along its blend's spine (module docs, "The leader map").
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Leader {
    /// `u` is the spine parameter `t`: the Hermite net.
    Spine,
    /// `u` is the arcs parameter of the spine's angle `t`: the revolution net.
    Arcs(Arcs),
}

impl Leader {
    /// The net's `u` at the spine parameter `t`.
    #[must_use]
    pub fn u(self, t: f64) -> f64 {
        match self {
            Self::Spine => t,
            Self::Arcs(a) => a.parameter(t),
        }
    }

    /// The spine parameter at the net's `u`.
    #[must_use]
    pub fn t(self, u: f64) -> f64 {
        match self {
            Self::Spine => u,
            Self::Arcs(a) => a.angle(u),
        }
    }
}

/// Whose revolution net is built ([`Blend::revolved_by`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Writer {
    /// Today's, the one every new net is.
    Now,
    /// The one before row `PF9133`, for reading its records only: an end past a quarter by more
    /// than the rounding [`Arcs::bezier`] allows had a span of its own, and what an end within
    /// that rounding runs on by was not counted in the bound.
    SpanPastQuarter,
}

/// The operations a stored homogeneous coordinate is the exact one's rounding by (module
/// docs, "Its certificate"): the section's apex (6), the arc's control value (4), the turn
/// (4), the weight's product (1) and the elevation (3).
const OPS: usize = 18;

/// [`OPS`] for a conic section (row `SD32`): its apex where the tangents meet for unequal
/// offsets takes 8 in place of 6, and its middle weight `rho / (1 - rho)` 2 more.
const OPS_CONIC: usize = 22;

impl Blend {
    /// The revolution net of a circular round of constant radius on a circle spine about its
    /// supports' common axis, over `along` (spine parameters), each span certified within its
    /// rounding (module docs); `None` for every other blend, whose net is
    /// [`Blend::to_nurbs`]'s. Decided from the definition and the run, before anything is
    /// built ([`Blend::revolves`]): a section of half a turn (no one arc between its feet) is
    /// no revolution net either.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] for a run not finite or with no width, a tolerance not finite
    /// and positive, or a span whose rounding passes the tolerance; [`NetError::Net`] on
    /// overflow.
    pub fn to_nurbs_revolved(
        &self,
        along: Extent1d,
        tolerance: f64,
    ) -> Result<Option<BlendNet>, NetError> {
        self.revolved_by(along, tolerance, Writer::Now)
    }

    /// The revolution net as `writer` builds it: [`Blend::to_nurbs_revolved`]'s, or for a record
    /// alone an older one's, by its own arcs and its own certificate.
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs_revolved`], against that writer's bound.
    pub(super) fn revolved_by(
        &self,
        along: Extent1d,
        tolerance: f64,
        writer: Writer,
    ) -> Result<Option<BlendNet>, NetError> {
        super::check(self, along, tolerance, NetFit::Exact)?;
        let Some((rev, layout, section)) = self.revolution(along) else {
            return Ok(None);
        };
        let arcs = Arcs::turn(TAU);
        let leader = Leader::Arcs(arcs);
        let (u0, u1) = (leader.u(along.min()), leader.u(along.max()));
        let (knots, ctrl, off) = match writer {
            Writer::Now => arcs.bezier_past(u0, u1, ABOUT),
            Writer::SpanPastQuarter => {
                let (knots, ctrl) = arcs.bezier(u0, u1);
                (knots, ctrl, 0.0)
            }
        };
        let slid = off * (section.iter()).fold(0.0_f64, |m, (q, _)| m.max(q.x.abs()));
        // `lo` three times, each break twice, `hi` three times: the spans' ends in order
        let mut ends: Vec<f64> = knots.iter().copied().skip(2).step_by(2).collect();
        ends.dedup();
        let mut done = Vec::with_capacity(ends.len().saturating_sub(1));
        // span `k` reads the arc's control values `2k ..= 2k + 2`
        for (w, c) in ends.windows(2).zip(ctrl.windows(3).step_by(2)) {
            let (&[ua, ub], &[c0, c1, c2]) = (w, c) else {
                return Err(NetError::Refused);
            };
            let arc = [c0, c1, c2];
            let (rows, rounded) = span_rows(&rev, &section, arc);
            let bound = rounded + slid;
            if !(bound <= tolerance) {
                return Err(NetError::Refused);
            }
            done.push(Laid {
                t: [ua, ub],
                rows,
                proof: SpanProof::Certified { bound },
            });
        }
        super::build_led(
            self,
            along,
            tolerance,
            layout,
            &done,
            How::Certified,
            leader,
            super::FRESH,
        )
        .map(Some)
    }
}

impl Blend {
    /// Whether the blend's certified exact net over `along` is its revolution net
    /// ([`Blend::to_nurbs_revolved`]), led by the arcs map ([`Leader::Arcs`]): decided from
    /// the definition and the run alone, so a net read back is led as the one built.
    #[must_use]
    pub fn revolves(&self, along: Extent1d) -> bool {
        self.revolution(along).is_some()
    }

    /// Whether this circular round, its section turned about its supports' common axis
    /// ([`Blend::revolves`]), stays wholly on one side of that axis at its own radius, at `radius`
    /// about the same centre circle, and so at every radius between: moved from the one to the
    /// other along its normals, no point of it passes the axis and the round does not fold there.
    /// `false` for a round that reaches the axis or lies on both sides of it, for a `radius` not
    /// above zero, and for a blend that is no such revolution.
    ///
    /// A point of the section stands `centre + r cos` from the axis, `cos` that of its direction
    /// from the ball's centre, which the move keeps: it is linear in `r` and in `cos`, so the two
    /// radii at the arc's least and largest `cos` tell for all between.
    #[must_use]
    pub fn keeps_off_axis(&self, radius: Length) -> bool {
        revolved(self).is_some_and(|r| r.conic.is_none() && off_axis(&r, radius.mm()))
    }

    /// The revolved section with its form and control points, where the blend is in the
    /// class and its section is not half a turn. A run past one turn (a face run on past
    /// its ends, row PF1008) takes the quarter arcs on round the turn again, as the Hermite
    /// net's run past a turn repeats its stations: the arcs map is monotonic in the spine's
    /// angle on every copy of the turn, and each quarter is one span.
    fn revolution(&self, along: Extent1d) -> Option<(Revolved, Layout, Controls)> {
        let rev = revolved(self)?;
        let (layout, section) = section(&rev)?;
        let arcs = Arcs::turn(TAU);
        let (u0, u1) = (arcs.parameter(along.min()), arcs.parameter(along.max()));
        (u0 < u1).then_some((rev, layout, section))
    }
}

/// [`Blend::keeps_off_axis`] of the ball's arc `r`, moved to the radius `to`.
pub(super) fn off_axis(r: &Revolved, to: f64) -> bool {
    let [a, b] = r.feet.map(|f| f - r.centre);
    // where the chord between the feet passes the centre's height, the shorter arc passes the
    // direction square to the axis on that side
    let across = if a.y * b.y > 0.0 {
        0.0
    } else if a.y == b.y {
        return false;
    } else {
        (a.x * b.y - b.x * a.y) / (b.y - a.y)
    };
    let least = if across < 0.0 {
        -r.radius
    } else {
        a.x.min(b.x)
    } / r.radius;
    let most = if across > 0.0 { r.radius } else { a.x.max(b.x) } / r.radius;
    let stands = [r.radius, to].map(|x| [r.centre.x + x * least, r.centre.x + x * most]);
    let all = |side: f64| stands.iter().flatten().all(|x| side * x > r.tol);
    to > 0.0 && (all(1.0) || all(-1.0))
}

/// A section's control points in the meridian, `(rho, h)` with their weights.
type Controls = Vec<(Point2, f64)>;

/// The section at the spine's angle `0` in the meridian: its form down `v` and its control
/// points `(rho, h, w)` (Euclidean, with weights), support 0's foot first; one arc to
/// [`WIDE`], two past it, as the Hermite net's sections. `None` for a section of half a turn.
fn section(r: &Revolved) -> Option<(Layout, Controls)> {
    if let Some(conic) = r.conic {
        return conic_section(r, conic);
    }
    let (c, rad) = (r.centre, r.radius);
    let [f0, f1] = r.feet;
    let (a, b) = (f0 - c, f1 - c);
    let tip = |a: Vec2, b: Vec2| {
        let m = a + b;
        let mm = m.dot(m);
        (mm > 0.0).then(|| (c + m * (2.0 * rad * rad / mm), mm.sqrt() / (2.0 * rad)))
    };
    let m = a + b;
    if m.length() <= r.tol {
        return None;
    }
    let (p, w) = tip(a, b)?;
    if w >= WIDE {
        return Some((Layout::Arc, vec![(f0, 1.0), (p, w), (f1, 1.0)]));
    }
    let mid = m * (rad / m.length());
    let (p0, w0) = tip(a, mid)?;
    let (p1, w1) = tip(mid, b)?;
    Some((
        Layout::TwoArcs,
        vec![(f0, 1.0), (p0, w0), (c + mid, 1.0), (p1, w1), (f1, 1.0)],
    ))
}

/// A conic section in the meridian (row `SD32`): the quadratic from foot 0 to foot 1 with
/// its apex where the feet's tangents meet and the middle weight `k`, as the section
/// generator makes it at every station ([`super::super::Blend::section_at`]): for equal
/// offsets the apex `c + 2 r^2 m / |m|^2` from `m = a + b` (the ball's arc's), for unequal
/// ones `c + a + t ((b - a) . b) / (t . b)` with `t` square to `a`; one quadratic whatever the
/// angle. `None` where the generator refuses (no wedge: the radii coincide or are opposite).
fn conic_section(r: &Revolved, conic: Conic) -> Option<(Layout, Controls)> {
    let c = r.centre;
    let [f0, f1] = r.feet;
    let (a, b) = (f0 - c, f1 - c);
    let apex = if conic.apart {
        let cos = a.dot(b) / (a.dot(a) * b.dot(b)).sqrt();
        let half = (0.5 * (1.0 + cos)).sqrt();
        if !(half > 1.0e-12 && half < 1.0 - 1.0e-15) {
            return None;
        }
        let t = Vec2::new(-a.y, a.x);
        let along = (b - a).dot(b) / t.dot(b);
        c + a + t * along
    } else {
        let m = a + b;
        let mm = m.dot(m);
        let half = mm.sqrt() / (2.0 * r.radius);
        if !(half > 1.0e-12 && half < 1.0 - 1.0e-15) {
            return None;
        }
        c + m * (2.0 * r.radius * r.radius / mm)
    };
    let layout = Layout::Conic {
        k: conic.k,
        apart: conic.apart,
    };
    let finite = |q: Point2| q.x.is_finite() && q.y.is_finite();
    (finite(apex) && conic.k.is_finite() && conic.k > 0.0)
        .then(|| (layout, vec![(f0, 1.0), (apex, conic.k), (f1, 1.0)]))
}

/// One span's four rows of homogeneous control points (the quadratic arc `arc` turning the
/// section, raised to cubic) and its rounding bound (module docs).
fn span_rows(
    r: &Revolved,
    section: &[(Point2, f64)],
    arc: [(f64, f64, f64); 3],
) -> (Vec<Vec<Hom<f64>>>, f64) {
    let g = gamma(if r.conic.is_some() { OPS_CONIC } else { OPS });
    let mut d_x = 0.0_f64;
    let mut d_w = 0.0_f64;
    let mut reach = 0.0_f64;
    let mut least = f64::INFINITY;
    let o = r.o - Point3::ORIGIN;
    let quad: [Vec<Hom<f64>>; 3] = arc.map(|(c, s, wu)| {
        section
            .iter()
            .map(|&(q, wv)| {
                let p = r.turned(q, c, s);
                let w = wu * wv;
                // the magnitudes of the terms that made each coordinate
                let size = o.max_dimension() + q.y.abs() + q.x.abs() * (c.abs() + s.abs());
                d_x = d_x.max(g * size * w);
                d_w = d_w.max(g * w);
                reach = reach.max((p - Point3::ORIGIN).max_dimension());
                least = least.min(w);
                [p.x * w, p.y * w, p.z * w, w]
            })
            .collect()
    });
    let [h0, h1, h2] = &quad;
    let mix = |x: &[Hom<f64>], y: &[Hom<f64>]| -> Vec<Hom<f64>> {
        x.iter()
            .zip(y)
            .map(|(p, q)| {
                let mut m = [0.0; 4];
                for ((m, a), b) in m.iter_mut().zip(p).zip(q) {
                    *m = (a + 2.0 * b) / 3.0;
                }
                m
            })
            .collect()
    };
    let rows = vec![h0.clone(), mix(h0, h1), mix(h2, h1), h2.clone()];
    // the elevated rows' weights are convex combinations of the quadratic's: no less
    let bound = (d_x + reach * d_w) / least;
    (rows, bound)
}
