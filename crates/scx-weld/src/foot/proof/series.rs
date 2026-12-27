// Written for solidcorex. Apache-2.0.
//! The feet's Taylor series along the joint (row `FB-b`, the pin's `feet_series` and
//! `foot_series_over`, #15129): what the certified nets ([`super::super::net`]) bound their
//! Hermite remainders and their ends' rates with.
//!
//! Over a stretch `[ta, tb]` of the joint each side is cut into pieces as the proof cuts it
//! ([`Joint::side_work`]: no longer than [`PIECE_OF_LEG`] of the smaller leg), each piece's
//! foot proved ([`Joint::prove_piece`]), and then the coefficients of the foot's parameters
//! solved order by order from the foot's equations as series ([`foot_series_over`]), in
//! intervals over the piece's box. The foot's point is composed from them and the pieces'
//! enclosures hulled. A piece whose series are not enclosed is halved, at most
//! [`PROOF_HALVINGS`] times.
//!
//! The pin reads every support through its NURBS form. Here a sphere or a torus is read
//! through its form as the proof reads it ([`super::nurbs_form`]), a NURBS support through
//! itself, and a plane, a cylinder or a cone through its own formula in a ring of partials
//! to order 4 ([`Surface::jet4_over`]). A foot's box across a knot line of a NURBS support
//! is not enclosed (its partials are only as smooth as its knots allow there); an analytic
//! support's form is smooth across its own breaks (the surface is), so its parts' hull
//! holds the true partials of the side the foot is on.

use scx_algo::krawczyk::Invert;
use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::SurfaceJet;
use scx_num::series::{Ser, Trunc, VSer};
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::super::{Joint, Station, Support};
use super::{
    MAX_PIECES, PIECE_OF_LEG, PROOF_HALVINGS, PiecePath, Toe, extent, form_jet, jet1, point_of,
};
use crate::error::{BeadDefect, BeadError};

/// The highest power of the joint's parameter [`Joint::feet_series`] encloses: the cubic
/// Hermite remainder of a section's rows over a span takes their fourth derivative (the
/// pin's `FEET_SERIES_ORDER`).
pub(in crate::foot) const FEET_SERIES_ORDER: usize = 4;

/// A foot's Taylor coefficients in the joint's parameter, `a_k = a⁽ᵏ⁾ / k!` for
/// `k <= FEET_SERIES_ORDER`, each enclosed over a stretch (the pin's `FootSeries`).
pub(in crate::foot) type FootSeries = [Vec3<Ivl>; FEET_SERIES_ORDER + 1];

/// The joint's point and its derivatives to order [`FEET_SERIES_ORDER`] + 1 over a stretch:
/// `[e, e′, …]`.
pub(in crate::foot) type JointDerivs = [Vec3<Ivl>; FEET_SERIES_ORDER + 2];

/// What one piece of a side gave.
#[allow(clippy::large_enum_variant)] // one per piece, consumed at once
enum PieceSeries {
    /// Its foot's series.
    Made(FootSeries),
    /// Not proved or not enclosed: the piece is halved.
    Halve,
    /// The foot's box runs across a knot line of a NURBS support: the stretch is not
    /// enclosed.
    AcrossKnot,
}

/// `|v|` over an enclosure: the root of the sum of its components' largest squares (the
/// pin's `ivl_norm`).
pub(in crate::foot) fn ivl_norm(v: Vec3<Ivl>) -> f64 {
    let m = [v.x.mag(), v.y.mag(), v.z.mag()];
    (m.iter().map(|c| c * c).sum::<f64>()).sqrt() * (1.0 + 4.0 * f64::EPSILON)
}

/// The partials to order 4 of support `sup` over `u × v`: through its NURBS form where it
/// has one ([`super::nurbs_form`]), else its surface's own ([`Surface::jet4_over`]).
fn partials4(sup: &Support<'_>, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
    match &sup.form {
        Some(n) => form_jet::<4>(n, &sup.domain, u, v),
        None => sup.surface.jet4_over(extent(u, v)?),
    }
}

/// Whether the box `x` runs across a knot line of a NURBS `surface` inside its domain,
/// where the surface's polynomial changes. The pin asks of every knot, the domain's ends
/// too, so a foot at a face's end (a bead along the whole edge) is never enclosed there;
/// past an end the polynomial is the end span's own, smooth, and only the rounding of
/// the foot's box reaches it.
fn across_knot(surface: &Surface, x: [Ivl; 2]) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let crosses = |iv: Ivl, axis| {
        let k = n.knot_vector(axis);
        let (lo, hi) = (k.domain().min(), k.domain().max());
        k.breakpoints()
            .any(|(b, _)| lo < b && b < hi && iv.lo < b && b < iv.hi)
    };
    let [u, v] = x;
    crosses(u, ParamAxis::U) || crosses(v, ParamAxis::V)
}

impl Joint<'_> {
    /// The joint's point and derivatives over `t` ([`JointDerivs`]).
    pub(in crate::foot) fn joint_derivs(&self, t: Ivl) -> JointDerivs {
        let j = self
            .curve
            .enclose_derivs_over::<{ FEET_SERIES_ORDER + 1 }>(t);
        let mut out = [j.point.to_vec(); FEET_SERIES_ORDER + 2];
        for (o, d) in out.iter_mut().skip(1).zip(j.d) {
            *o = d;
        }
        out
    }

    /// Side `i`'s toe at a station `s` at `t`.
    fn toe_of(t: f64, s: &Station, i: usize) -> Option<Toe> {
        Some(Toe {
            t,
            root: s.root,
            tangent: s.tangent,
            foot: *s.feet.get(i)?,
            uv: *s.uv.get(i)?,
            root_uv: *s.root_uv.get(i)?,
        })
    }

    /// Each foot's Taylor coefficients in the joint's parameter ([`FootSeries`]) for every
    /// `t` of `[ta, tb]` with the legs `legs` (the pin's `feet_series`): each side cut into
    /// pieces as the proof cuts it, each piece's foot proved and its series solved
    /// ([`foot_series_over`]), the pieces' enclosures hulled. An end given its station
    /// takes its toes from it; else they are solved from the other end's. `None` where a
    /// piece stays unproved after its halvings, a toe is not made, the stretch runs across
    /// a break of the joint, a foot's box runs across a knot line of a NURBS support, or a
    /// support has no form to enclose (a procedural surface).
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(in crate::foot) fn feet_series(
        &self,
        legs: [f64; 2],
        a: (f64, Option<&Station>),
        b: (f64, Option<&Station>),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[FootSeries; 2]>, BeadError> {
        let (ta, tb) = (a.0, b.0);
        let (lo, hi) = (ta.min(tb), ta.max(tb));
        if !(hi - lo > 0.0 && (hi - lo).is_finite())
            || self.breaks.iter().any(|&x| lo < x && x < hi)
        {
            return Ok(None);
        }
        let reach = legs.iter().fold(f64::INFINITY, |m, z| m.min(*z)) * PIECE_OF_LEG;
        let mut out: [Option<FootSeries>; 2] = [None, None];
        for (i, slot) in out.iter_mut().enumerate() {
            let (Some(sup), Some(&z)) = (self.supports.get(i), legs.get(i)) else {
                return Err(BeadError::Defect(BeadDefect::Net));
            };
            if sup.form.is_none()
                && !sup.surface.is_analytic()
                && !matches!(sup.surface, Surface::Nurbs(_))
            {
                return Ok(None);
            }
            // the ends' toes: a station's own, else solved from the other end's
            let given = [a, b].map(|(t, s)| s.and_then(|s| Self::toe_of(t, s, i)));
            let [ga, gb] = given;
            let first = match ga {
                Some(toe) => toe,
                None => match self.side_toe(i, ta, z, gb.as_ref(), budget, cx)? {
                    Ok(toe) => toe,
                    Err(_) => return Ok(None),
                },
            };
            let last = match gb {
                Some(toe) => toe,
                None => match self.side_toe(i, tb, z, Some(&first), budget, cx)? {
                    Ok(toe) => toe,
                    Err(_) => return Ok(None),
                },
            };
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let count = (first.root.distance(last.root) / reach)
                .ceil()
                .clamp(1.0, MAX_PIECES) as usize;
            let mut work: Vec<(Toe, Toe, usize)> = Vec::with_capacity(count);
            let mut from = first;
            for j in 1..=count {
                let to = if j == count {
                    last
                } else {
                    let t = ta + (tb - ta) * j as f64 / count as f64;
                    match self.side_toe(i, t, z, Some(&from), budget, cx)? {
                        Ok(toe) => toe,
                        Err(_) => return Ok(None),
                    }
                };
                work.push((from, to, 0));
                from = to;
            }
            work.reverse();
            while let Some((pa, pb, depth)) = work.pop() {
                cx.stop.check()?;
                budget.charge(1)?;
                let made = match self.prove_piece(i, &pa, &pb, Ivl::from(z)) {
                    Some(path) => self.piece_series(sup, &pa, &pb, &path),
                    None => PieceSeries::Halve,
                };
                match made {
                    PieceSeries::Made(s) => {
                        *slot = Some(match slot.take() {
                            None => s,
                            Some(old) => {
                                let mut joined = old;
                                for (o, n) in joined.iter_mut().zip(s) {
                                    *o = Vec3::new(o.x.hull(n.x), o.y.hull(n.y), o.z.hull(n.z));
                                }
                                joined
                            }
                        });
                    }
                    PieceSeries::AcrossKnot => return Ok(None),
                    PieceSeries::Halve => {
                        if depth >= PROOF_HALVINGS {
                            return Ok(None);
                        }
                        let m = 0.5 * (pa.t + pb.t);
                        let Ok(mid) = self.side_toe(i, m, z, Some(&pa), budget, cx)? else {
                            return Ok(None);
                        };
                        work.push((mid, pb, depth + 1));
                        work.push((pa, mid, depth + 1));
                    }
                }
            }
        }
        Ok(match out {
            [Some(s1), Some(s2)] => Some([s1, s2]),
            _ => None,
        })
    }

    /// The series of the foot on `sup` over the piece `a..b` proved on `path`: the piece's
    /// box of the foot's parameters and `w = S − e` over it in its centred form (as
    /// [`Joint::prove_piece`] encloses it, at the proved correction), then
    /// [`foot_series_over`].
    fn piece_series(&self, sup: &Support<'_>, a: &Toe, b: &Toe, path: &PiecePath) -> PieceSeries {
        let (lo, hi) = (a.t.min(b.t), a.t.max(b.t));
        let tm = 0.5 * (lo + hi);
        let t = Ivl::new(lo, hi);
        let dt = t - Ivl::from(tm);
        let em = self
            .curve
            .enclose_derivs_over::<0>(Ivl::from(tm))
            .point
            .to_vec();
        let d = self.joint_derivs(t);
        let [s0, s1] = path.slope.map(Ivl::from);
        let [m0, m1] = path.mid.map(Ivl::from);
        let [d0, d1] = path.held;
        let x = [m0 + d0 + s0 * dt, m1 + d1 + s1 * dt];
        // an analytic kind is smooth across its own breaks
        if !sup.surface.is_analytic() && across_knot(sup.surface, x) {
            return PieceSeries::AcrossKnot;
        }
        let made = (|| {
            let here = point_of(sup, m0 + d0, m1 + d1)?;
            let [_, e1, ..] = d;
            let p1 = jet1(sup, x[0], x[1])?;
            let rate = p1.su * s0 + p1.sv * s1 - e1;
            let w0 = here - em + rate * dt;
            let p = partials4(sup, x[0], x[1])?;
            foot_series_over(&p, &d, w0)
        })();
        made.map_or(PieceSeries::Halve, PieceSeries::Made)
    }
}

/// A foot's [`FootSeries`] over a piece (the pin's `foot_series_over`), `p` the support's
/// partials to order 4 over a proved box of the foot's parameters for every `t` of the
/// piece, `d` the joint's derivatives over it and `w0` an enclosure of `w = S − e` there
/// (the centred one of the piece's proof: `w` over the box would count the toe's and the
/// root's travel twice, and with it the linear part would not be proved invertible): the
/// parameters' coefficients `x_k` (`k >= 1`) solved from `J x_k = −r_k`, `r_k` the
/// equations' `k`th coefficient with `x_k` left 0 and `J` their linear part, enclosed by
/// `x_k ∈ −C r_k + (I − C J) x_k` with `C` the inverse of `J`'s middle and `‖x_k‖ <= ‖C
/// r_k‖ / (1 − q)`, `q = ‖I − C J‖ < 1`; then the foot's point `S(x(t))` composed (`Σ P_ab
/// Δu^a Δv^b / a! b!` over the partials). Each coefficient holds the true one at every `t`
/// of the piece, the foot there being in the box. `None` where a coefficient is not finite
/// or `q` is not proved below 1.
pub(in crate::foot) fn foot_series_over(
    p: &SurfaceJet<[Ivl; 3], 4>,
    d: &JointDerivs,
    w0: Vec3<Ivl>,
) -> Option<FootSeries> {
    const N: usize = FEET_SERIES_ORDER;
    let tr = Trunc::new(N, 0).ok()?;
    let zero = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
    let at = |a: usize, b: usize| p.get(a, b).map(|[x, y, z]| Vec3::new(x, y, z));
    // the joint e and its rate e′ as series: e_k = D_k / k!, e′_k = D_(k+1) / k!
    let mut e = VSer::constant(zero);
    let mut de = VSer::constant(zero);
    let mut fact = 1.0_f64;
    for kk in 0..=N {
        if kk > 0 {
            fact *= kk as f64;
        }
        let (dk, dk1) = (*d.get(kk)?, *d.get(kk + 1)?);
        let f = Ivl::from(1.0) / Ivl::from(fact);
        for (ser, v) in [(&mut e, dk), (&mut de, dk1)] {
            for (c, vj) in ser.a.iter_mut().zip([v.x, v.y, v.z]) {
                c.set(kk, 0, vj * f);
            }
        }
    }
    let mut partial = [[zero; N + 1]; N + 1];
    for (a, row) in partial.iter_mut().enumerate() {
        for (b, o) in row.iter_mut().enumerate().take(N - a + 1) {
            *o = at(a, b)?;
        }
    }
    // S(x0 + Δ) to order N, Δ = (du, dv) without constant terms, from the partials on the box
    let compose = |du: &Ser<Ivl>, dv: &Ser<Ivl>| -> VSer<Ivl> {
        let mut pu = vec![Ser::constant(Ivl::from(1.0))];
        let mut pv = vec![Ser::constant(Ivl::from(1.0))];
        for a in 1..=N {
            if let (Some(lu), Some(lv)) = (pu.last().cloned(), pv.last().cloned()) {
                pu.push(lu.mul_valued(du, a - 1, 1, tr));
                pv.push(lv.mul_valued(dv, a - 1, 1, tr));
            }
        }
        let mut s = VSer::constant(zero);
        let mut fa = 1.0_f64;
        for (a, pua) in pu.iter().enumerate() {
            if a > 0 {
                fa *= a as f64;
            }
            let mut fb = 1.0_f64;
            for (b, pvb) in pv.iter().enumerate().take(N - a + 1) {
                if b > 0 {
                    fb *= b as f64;
                }
                let mono = pua.mul_valued(pvb, a, b, tr);
                let f = Ivl::from(1.0) / Ivl::from(fa * fb);
                let c = partial
                    .get(a)
                    .and_then(|row| row.get(b))
                    .copied()
                    .unwrap_or(zero);
                for (o, cj) in s.a.iter_mut().zip([c.x, c.y, c.z]) {
                    o.add_scaled(&mono, cj * f, tr);
                }
            }
        }
        s
    };
    let e1 = *d.get(1)?;
    let (su, sv) = (at(1, 0)?, at(0, 1)?);
    let two = Ivl::from(2.0);
    // the linear part by columns (in x_u, then x_v), and its middle's inverse by rows
    let j = [
        [su.dot(e1), two * w0.dot(su)],
        [sv.dot(e1), two * w0.dot(sv)],
    ];
    let c = j.map(|col| col.map(Ivl::mid)).inverse_of_columns()?;
    // I − C J, by rows, and q its row norm
    let mut m = [[Ivl::from(0.0); 2]; 2];
    let mut q = 0.0_f64;
    for (row, (mi, ci)) in m.iter_mut().zip(c).enumerate() {
        let mut sum = 0.0_f64;
        for (col, (mij, jc)) in mi.iter_mut().zip(j).enumerate() {
            let cj = Ivl::from(ci[0]) * jc[0] + Ivl::from(ci[1]) * jc[1];
            let id = if row == col { 1.0 } else { 0.0 };
            *mij = Ivl::from(id) - cj;
            sum += mij.mag();
        }
        q = q.max(sum);
    }
    // rounded up: the sum of magnitudes, and 1 − q below
    let q = round_up(q * (1.0 + 4.0 * f64::EPSILON));
    if !(q.is_finite() && q < 1.0) {
        return None;
    }
    let mut du = Ser::constant(Ivl::from(0.0));
    let mut dv = Ser::constant(Ivl::from(0.0));
    for kk in 1..=N {
        let mut w = compose(&du, &dv).sub(&e, tr);
        // w's constant term the centred one
        for (c, v) in w.a.iter_mut().zip([w0.x, w0.y, w0.z]) {
            c.set(0, 0, v);
        }
        let r = [w.dot(&de, tr).at(kk, 0), w.dot(&w, tr).at(kk, 0)];
        let cr = c.map(|ci| Ivl::from(ci[0]) * r[0] + Ivl::from(ci[1]) * r[1]);
        let size = cr.iter().fold(0.0_f64, |a, x| a.max(x.mag()));
        let rho = (Ivl::from(size) / (Ivl::from(1.0) - Ivl::from(q))).hi;
        if !rho.is_finite() {
            return None;
        }
        let ball = Ivl::new(-rho, rho);
        let ([cr0, cr1], [m0, m1]) = (cr, m);
        du.set(kk, 0, Ivl::from(0.0) - cr0 + m0[0] * ball + m0[1] * ball);
        dv.set(kk, 0, Ivl::from(0.0) - cr1 + m1[0] * ball + m1[1] * ball);
    }
    let s = compose(&du, &dv);
    let mut out = [zero; N + 1];
    let [sx, sy, sz] = &s.a;
    for (kk, o) in out.iter_mut().enumerate() {
        *o = Vec3::new(sx.at(kk, 0), sy.at(kk, 0), sz.at(kk, 0));
    }
    out.iter()
        .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
        .then_some(out)
}
