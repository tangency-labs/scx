// Written for solidcorex. Apache-2.0.
//! The walled net (the pin's `blend::fillet_section::wall_plane`, #27558; row `PF2149`): a
//! round of one radius between a plane and a wall that is a profile in the plane extruded
//! along the plane's normal ([`Blend::extrusion_round`], row `PF1126`), built on the
//! profile's own parameter. Here the profile is the spine.
//!
//! **Its rows.** The ball's section at the spine's `t` lies in the spine's normal plane, and
//! its rows are known in closed form ([`super::square`]). The apex is the spine `c(t)`. The
//! wall foot is `c + a r n`. The plane foot is the offset `c + b r N` of the spine in the
//! plane, with `N = n x c' / |c'|`. The arc's weights are `[1, sqrt(2) / 2, 1]` (a quarter
//! turn). The plane foot is not polynomial, so it is fitted as one compact quintic B-spline
//! with a proved bound ([`Curve::planar_offset_by`] with [`OffsetMethod::Hermite`], the pin's
//! `fit_planar_offset`). The fit takes [`FIT_SHARE`] of the tolerance, the pin's share. The
//! apex is the spine embedded on the fit's knots ([`scx_nurbs::NurbsCurve::embed`], the pin's
//! `profile_on_knots`), and the wall foot is that apex moved. So the net is quintic along
//! `u`, against the Hermite net's cubic. It is stored as every net is: in Bézier form along
//! `u`, each inner span end a knot `degree` times (ruled 12-08, degree-generic readers). That
//! gives more rows than the pin's compact net, which keeps the refit's knots once.
//!
//! **Its certificate** (the pin's `closed_form_distance`). It is used both at build and on
//! reading back ([`BlendNet::from_parts`], the pin's `recertify_in_frame` hook). Each span
//! is one Bézier piece over `[s0, s1]` of a piece of the spine. Every point of the net is a
//! convex combination of its three rows, by the arc's weights at `v`. So at every `(t, v)`
//! the net is within the largest of the three rows' distances from the exact rows at the
//! same `t`, plus a weight's rounding:
//!
//! - the apex row against the spine's piece restricted to the span and raised to the net's
//!   degree (both polynomial on the span, so their control points bound the gap);
//! - the wall row against the same, moved by `a r n`;
//! - the plane row against the exact offset, by the fit's own certificate
//!   ([`offset_hermite::certify_offset_piece`]), plus the row's height off the plane.
//!
//! Each reference is computed in `f64`, so each comparison adds [`REF_OPS`] roundings of the
//! reach. That is the restriction, the elevation and the frame's dot products, as the
//! revolution net counts its own ([`super::revolve`]).
//!
//! **Routing.** The walled net is chosen up front, from the definition and the run
//! ([`Blend::walled`]): a constant circular round between a plane and an extruded NURBS wall
//! with a polynomial NURBS spine, where the run lies within the spine's domain. A fit that
//! is not proved (an offset that folds, too many spans) is refused by name
//! ([`NetError::Offset`]) under the certified fit. The pin builds the walled net whatever
//! "Certify geometry" says, so the sampled fit routes here too (row PF4609); there a refusal
//! (the fit, a span not proved) takes the pin's fallback, the traced (Hermite) net, owing
//! [`Owed::PinRetry`] (RD81). The net keeps its plane foot as the fit gave it
//! ([`BlendNet::walled_foot`](super::BlendNet::walled_foot)): the pin's plane rail, its
//! knots once.

use std::sync::Arc;

use scx_curve::offset_hermite::{self, P2, Piece};
use scx_curve::{Curve, OffsetMethod};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{bezier_spans, elevate};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::square::ExtrusionRound;
use super::{
    Blend, BlendNet, Hom, How, Laid, Layout, NetError, NetFit, SpanProof, Spend, station, walk,
};

/// The share of the tolerance the plane foot's fit may take (the pin's `FIT_SHARE`): the
/// pin's net must stay within a tenth of its tolerance to answer for its definition, and
/// the rest is the rows' rounding.
const FIT_SHARE: f64 = 0.09;

/// The walled net's degree along `u`: the fit's ([`offset_hermite::FIT_DEGREE`]).
pub(super) const DEGREE: usize = offset_hermite::FIT_DEGREE;

/// The roundings of the reach in one reference row point (module docs): the spine's Bézier
/// pieces (knot insertion, about `3 p` per point for degree `p` up to 5, so 15), the
/// restriction (two de Casteljau splits, `2 p`, so 10), the elevation (3), the frame's dot
/// products (4) and the stored point's division by its weight (1).
const REF_OPS: usize = 33;

/// The walled round of a blend (module docs): the closed form, the spine (polynomial
/// NURBS) and its Bézier pieces in the plane's frame.
pub(super) struct Walled {
    sq: ExtrusionRound,
    spine: Arc<NurbsCurve<3>>,
    /// The frame: an origin on the plane and two unit axes in it, `ey = n x ex`.
    o: Vec3,
    ex: Vec3,
    ey: Vec3,
}

impl Blend {
    /// The walled round of the blend over `along` (module docs, "Routing"): `None` for every
    /// other blend or run. Read from the definition and the run alone, before anything is
    /// built, so a net read back is routed as the one built.
    pub(super) fn walled(&self, along: Extent1d) -> Option<Walled> {
        let sq = self.extrusion_round()?;
        let Some(Curve::Nurbs(spine)) = self.spine().single() else {
            return None;
        };
        let dom = spine.domain();
        let inside = along.min() >= dom.min() && along.max() <= dom.max();
        if spine.weights().is_some() || spine.degree() > DEGREE || !inside {
            return None;
        }
        let n = sq.normal();
        // the plane's first axis: the world axis least along the normal, made square to it
        let axis = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if n.y.abs() <= n.z.abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let ex = n.cross(axis).cross(n).normalized()?.as_vec();
        let ey = n.cross(ex);
        let &[x, y, z] = spine.points().first()?;
        Some(Walled {
            sq,
            spine: spine.clone(),
            o: Vec3::new(x, y, z),
            ex,
            ey,
        })
    }

    /// The walled net of a constant round between a plane and a wall extruded from its
    /// profile, over `along` (spine parameters), each span certified (module docs); `None`
    /// for every other blend or run ([`Blend::walled`]), whose net is [`Blend::to_nurbs`]'s.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] for a run or tolerance refused; [`NetError::Station`] where the
    /// run's middle has no station; [`NetError::Offset`] where the plane foot's fit is not
    /// proved; [`NetError::NotProved`] where a span's certificate passes the tolerance;
    /// [`NetError::Net`] on overflow.
    pub fn to_nurbs_walled(
        &self,
        along: Extent1d,
        tolerance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BlendNet>, NetError> {
        super::check(self, along, tolerance, NetFit::Exact)?;
        let Some(w) = self.walled(along) else {
            return Ok(None);
        };
        // the corner the ball sits in, read at the run's middle station
        let mid = station::solve(self, along.mid()).map_err(NetError::Station)?;
        let Some(corner) = w.sq.corner(self, mid.t(), mid.centre() - Point3::ORIGIN) else {
            return Ok(None);
        };
        let [a, b] = corner;
        let r = w.sq.radius();
        let unit = w.sq.normal().normalized().ok_or(NetError::Refused)?;
        // the plane foot `c + b r N`, `N = n x c'`: the offset along `c' x n` by `-b r`
        let fit = Curve::Nurbs(w.spine.clone())
            .planar_offset_by(
                along,
                unit,
                -b * r,
                FIT_SHARE * tolerance,
                OffsetMethod::Hermite,
                budget,
                stop,
            )
            .map_err(NetError::Offset)?;
        let Curve::Nurbs(foot) = fit.curve else {
            return Err(NetError::Refused);
        };
        let form = Curve::Nurbs(w.spine.clone())
            .nurbs_form(along)
            .map_err(NetError::Offset)?;
        // the spine on the fit's knots: embedded where its knot vector lies in theirs, else
        // (a profile smoother at its joints than its knots say, as a fitted profile kept in
        // Bézier form is) by its pieces' blossoms, as the pin's `profile_on_knots` reads it;
        // either way each span's apex row is bounded against the spine's own piece below
        let apex = match form.curve.embed(foot.knot_vector()) {
            Ok(apex) => apex,
            Err(_) => on_knots(&form.curve, foot.knot_vector()).ok_or(NetError::Refused)?,
        };
        let by = w.sq.normal() * (a * r);
        let wall: Vec<[f64; 3]> = apex
            .points()
            .iter()
            .map(|&[x, y, z]| [x + by.x, y + by.y, z + by.z])
            .collect();
        let wall = NurbsCurve::new(apex.knot_vector().clone(), wall, None)
            .map_err(|_| NetError::Refused)?;
        let spans = [&*foot, &apex, &wall].map(bezier_spans);
        let [Some(fs), Some(aps), Some(ws)] = spans else {
            return Err(NetError::Refused);
        };
        let ends: Vec<f64> = foot.knot_vector().breakpoints().map(|(u, _)| u).collect();
        if fs.len() != aps.len() || fs.len() != ws.len() || ends.len() != fs.len() + 1 {
            return Err(NetError::Refused);
        }
        let pieces = w
            .pieces(&mut |_| stop.check().map_err(NetError::from))?
            .ok_or(NetError::Refused)?;
        let mut done = Vec::with_capacity(fs.len());
        for (i, ((f, p), q)) in fs.iter().zip(&aps).zip(&ws).enumerate() {
            stop.check()?;
            let (Some(&s0), Some(&s1)) = (ends.get(i), ends.get(i + 1)) else {
                return Err(NetError::Refused);
            };
            let rows: Vec<Vec<Hom<f64>>> = f
                .iter()
                .zip(p)
                .zip(q)
                .map(|((&(f, _), &(p, _)), &(q, _))| w.section(f, p, q))
                .collect();
            let bound = w
                .span_bound(&pieces, [s0, s1], &rows, corner, [-b * r, tolerance])
                .filter(|&d| d <= tolerance)
                .ok_or(NetError::NotProved {
                    t: [s0, s1],
                    bound: f64::INFINITY,
                })?;
            done.push(Laid {
                t: [s0, s1],
                rows,
                proof: SpanProof::Certified { bound },
            });
        }
        let mut net = super::build_led(
            self,
            along,
            tolerance,
            Layout::Arc,
            &done,
            How::Certified,
            super::Leader::Spine,
            super::FRESH,
        )?;
        // the fit's refit took the pin's second budget, or kept its dense fit (RD80)
        net.owed = fit.owed.filter(|o| *o == Owed::PinRetry);
        // the plane foot as the fit gave it, compact: the pin's plane rail
        net.foot = super::Foot(Some(foot));
        Ok(Some(net))
    }
}

/// The polynomial curve `c` on the knot vector `to` (clamped on its domain, of a degree at
/// least its own) by the blossoms of its Bézier pieces raised to `to`'s degree, each control
/// point the blossom at `degree` consecutive knots of `to` (the pin's `profile_on_knots`).
/// Exact up to rounding where `c` lies in the spline space of `to` (a curve smoother at its
/// knots than its knot vector holds it), a curve near it otherwise: the caller bounds it.
/// `None` for knots that leave `c`'s pieces, or a degree `to` cannot hold.
fn on_knots(c: &NurbsCurve<3>, to: &KnotVector) -> Option<NurbsCurve<3>> {
    let (p, q) = (to.degree(), c.degree());
    let rise = p.checked_sub(q)?;
    let ends: Vec<f64> = c.knot_vector().breakpoints().map(|(u, _)| u).collect();
    let pieces = bezier_spans(c)?
        .iter()
        .zip(ends.iter().zip(ends.iter().skip(1)))
        .map(|(span, (&a, &b))| {
            let pts: Vec<[f64; 3]> = span.iter().map(|&(x, _)| x).collect();
            Some((a, b, elevate(&pts, rise).ok()?))
        })
        .collect::<Option<Vec<_>>>()?;
    if pieces.len() + 1 != ends.len() {
        return None;
    }
    let k = to.knots();
    let n = k.len().checked_sub(p + 1)?;
    let mut points = Vec::with_capacity(n);
    for i in 0..n {
        let args = k.get(i + 1..=i + p)?;
        // a span of some length among those the point's basis function covers
        let (a, b) = (i..=i + p)
            .filter_map(|l| Some((*k.get(l)?, *k.get(l + 1)?)))
            .find(|(a, b)| b > a)?;
        let mid = 0.5 * (a + b);
        let (pa, pb, cps) = pieces.iter().find(|pc| pc.0 <= mid && mid <= pc.1)?;
        points.push(blossom(cps, *pa, *pb, args));
    }
    NurbsCurve::new(to.clone(), points, None).ok()
}

/// The blossom of the Bézier `c` on `[a, b]` at the arguments `u` (as many as its degree).
fn blossom(c: &[[f64; 3]], a: f64, b: f64, u: &[f64]) -> [f64; 3] {
    let mut cur = c.to_vec();
    for &uk in u {
        let s = (uk - a) / (b - a);
        cur = cur
            .iter()
            .zip(cur.iter().skip(1))
            .map(|(&[px, py, pz], &[qx, qy, qz])| {
                [px + s * (qx - px), py + s * (qy - py), pz + s * (qz - pz)]
            })
            .collect();
    }
    cur.first().copied().unwrap_or([f64::NAN; 3])
}

impl Walled {
    /// The spine's Bézier pieces in the plane's frame, `pay` asked for the numbers they are cut
    /// with before they are ([`offset_hermite::pieces_paid`]).
    fn pieces<E>(
        &self,
        pay: &mut dyn FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<Vec<Piece>>, E> {
        let flat: Vec<P2> = self.spine.points().iter().map(|&p| self.to2(p)).collect();
        match NurbsCurve::new(self.spine.knot_vector().clone(), flat, None) {
            Ok(plane) => offset_hermite::pieces_paid(&plane, pay),
            Err(_) => Ok(None),
        }
    }

    /// A point's coordinates in the plane's frame, and its height off the plane.
    fn to2(&self, [x, y, z]: [f64; 3]) -> P2 {
        let d = Vec3::new(x, y, z) - self.o;
        [d.dot(self.ex), d.dot(self.ey)]
    }

    fn height(&self, [x, y, z]: [f64; 3]) -> f64 {
        (Vec3::new(x, y, z) - self.o).dot(self.sq.normal())
    }

    /// One row of the net down `v`: the feet and the apex, on the arc's weights, the plane's
    /// foot first where the plane is support 0 (as [`ExtrusionRound`]'s controls).
    fn section(&self, foot: [f64; 3], apex: [f64; 3], wall: [f64; 3]) -> Vec<Hom<f64>> {
        let w = WEIGHT;
        let (f1, f2) = if self.sq.wall() == 1 {
            (foot, wall)
        } else {
            (wall, foot)
        };
        let [x, y, z] = apex;
        vec![
            [f1[0], f1[1], f1[2], 1.0],
            [x * w, y * w, z * w, w],
            [f2[0], f2[1], f2[2], 1.0],
        ]
    }

    /// The certified distance of the span `[s0, s1]` holding `rows` from the blend (module
    /// docs, "Its certificate"), the ball in `corner`, the plane foot the offset by `d` in
    /// the frame, the fit's certificate split while over `aim`; `None` where the rows are not
    /// this net's form or not proved.
    fn span_bound(
        &self,
        pieces: &[Piece],
        [s0, s1]: [f64; 2],
        rows: &[Vec<Hom<f64>>],
        [a, _]: [f64; 2],
        [d, aim]: [f64; 2],
    ) -> Option<f64> {
        let mid = 0.5 * (s0 + s1);
        // the first that holds `mid`: they follow one another
        let at = pieces.partition_point(|p| {
            #[cfg(test)]
            super::super::walk::seen::one();
            p.b < mid
        });
        let pc = pieces.get(at).filter(|p| p.a <= mid && mid <= p.b)?;
        // the fit holds every knot of the spine, so a span lies in one piece
        if !(s0 >= pc.a && s1 <= pc.b && s1 > s0) {
            return None;
        }
        let len = pc.b - pc.a;
        let bz = offset_hermite::restrict(&pc.cps, (s0 - pc.a) / len, (s1 - pc.a) / len)?;
        let up = (DEGREE + 1).checked_sub(bz.len())?;
        let exact = if up == 0 {
            bz.clone()
        } else {
            elevate(&bz, up).ok()?
        };
        if rows.len() != exact.len() {
            return None;
        }
        let (jf, jw) = if self.sq.wall() == 1 { (0, 2) } else { (2, 0) };
        let height = a * self.sq.radius();
        let mut fz = Vec::with_capacity(rows.len());
        let (mut gap, mut off, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (row, e) in rows.iter().zip(&exact) {
            let (Some(f), Some(c), Some(wl)) = (row.get(jf), row.get(1), row.get(jw)) else {
                return None;
            };
            if row.len() != 3 || f[3] != 1.0 || wl[3] != 1.0 || c[3] != WEIGHT {
                return None;
            }
            let apex = [c[0] / c[3], c[1] / c[3], c[2] / c[3]];
            for (p, h) in [(apex, 0.0), ([wl[0], wl[1], wl[2]], height)] {
                let q = self.to2(p);
                let dz = self.height(p) - h;
                gap = gap.max(hypot(hypot(q[0] - e[0], q[1] - e[1]), dz));
            }
            let foot = [f[0], f[1], f[2]];
            off = off.max(self.height(foot).abs());
            fz.push(self.to2(foot));
            for p in [foot, apex] {
                reach = reach.max(p.iter().fold(0.0_f64, |m, v| m.max(v.abs())));
            }
        }
        reach += self.o.x.abs().max(self.o.y.abs()).max(self.o.z.abs()) + self.sq.radius();
        let cert = offset_hermite::certify_offset_piece(&bz, &fz, d, aim)?;
        // the apex weight's rounding: at most 2 ulps of a weight, times the arc's reach 2r
        // over the least `W` (above a half)
        let weight = gamma(2) * 4.0 * self.sq.radius();
        let bound = gap.max(cert + off) + gamma(REF_OPS) * reach + weight;
        bound.is_finite().then_some(bound)
    }
}

/// The quarter turn's middle weight, `sqrt(2) / 2`, as stored.
const WEIGHT: f64 = core::f64::consts::FRAC_1_SQRT_2;

impl BlendNet {
    /// Each span's certified bound on a walled net read back (module docs), with its
    /// allowance; `None` where the net is not one ([`Blend::walled`]).
    pub(super) fn walled_proved(
        &self,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Option<Vec<Option<f64>>>, NetError> {
        // the spine is copied and laid in the plane, then cut
        walk(&mut spend, self.blend.spine().numbers())?;
        let Some(w) = self.blend.walled(self.along) else {
            return Ok(None);
        };
        let Some(pieces) = w.pieces(&mut |n| walk(&mut spend, n))? else {
            return Ok(None);
        };
        if let Some(spend) = spend.as_deref_mut() {
            spend.pay()?;
        }
        let mid = station::solve(&self.blend, self.along.mid()).map_err(NetError::Station)?;
        let centre = mid.centre() - Point3::ORIGIN;
        let Some(corner) = w.sq.corner(&self.blend, mid.t(), centre) else {
            return Ok(None);
        };
        let d = -corner[1] * w.sq.radius();
        self.laid()
            .map(|span| {
                if !matches!(span.proof, SpanProof::Certified { .. }) {
                    return Ok(None);
                }
                if let Some(spend) = spend.as_deref_mut() {
                    spend.pay()?;
                }
                let allow = self
                    .fit
                    .allowance(self.tolerance, self.along, span.t[0], span.t[1]);
                match w.span_bound(&pieces, span.t, &span.rows, corner, [d, allow]) {
                    Some(b) if b <= allow => Ok(Some(b)),
                    b => Err(NetError::NotProved {
                        t: span.t,
                        bound: b.unwrap_or(f64::INFINITY),
                    }),
                }
            })
            .collect::<Result<_, _>>()
            .map(Some)
    }
}
