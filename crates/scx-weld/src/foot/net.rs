// Written for solidcorex. Apache-2.0.
//! The crown's certified nets (row `FB-b`, the pin's `chord_net`, `arc_net`,
//! `arc_rows_series` and `arc_rows_at`, #15129).
//!
//! Over the stations of a segment the crown is the cubic Hermite net through the section's
//! rows and their rates, each station a knot of multiplicity 3. Each span's rows are
//! bounded from the feet's Taylor series ([`Joint::feet_series`]): the Hermite remainder
//! `h⁴/16 · max |r_4|` over the span, plus the stations' rows' and rates' distance from
//! their series' enclosures, the rates read over a sliver at each end ([`RATE_PIECE`]). The
//! chord's net is linear across, between its sides; the arc's has its five rows in
//! homogeneous form, its weights bounded as its points are. The net is then within its bound
//! of the true section: **certified**, where the interpolated net ([`super::net_through_rows`])
//! is checked at the midpoints between the stations only.

// `!(x <= y)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::series::{Ser, Trunc, VSer};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::proof::{FEET_SERIES_ORDER, FootSeries, JointDerivs, ivl_norm};
use super::{Joint, Station};
use crate::error::{BeadDefect, BeadError};

/// The share of a span [`Joint::chord_net`] reads each end's rate over (one-sided: a station
/// on a break of the joint ends two spans whose rates differ; the pin's `RATE_PIECE`).
const RATE_PIECE: f64 = 1e-6;

/// The rounding [`Joint::chord_net`] adds to its bound, relative to `1 +` the net's largest
/// coordinate: the control points' few operations and the net's evaluation, far below it
/// (the pin's `NET_ROUNDING`).
const NET_ROUNDING: f64 = 1e-10;

/// What a certified net gave (the pin's `Chord`): the net, its sides and its bound; or the
/// bound of the first span past the tolerance (the net is not made; more stations narrow
/// it); or nothing, a span's series not enclosed (the net is interpolated instead).
#[allow(clippy::large_enum_variant)] // one made per round of stations, never stored
pub(super) enum Chord {
    Net(NurbsSurface<3>, [NurbsCurve<3>; 2], f64),
    Over(f64),
    NotEnclosed,
}

/// The middle of an enclosure, and its largest distance from it (the pin's `ivl_mid`).
fn ivl_mid(v: Vec3<Ivl>) -> (Vec3, f64) {
    let mid = Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
    let r = [v.x, v.y, v.z]
        .iter()
        .zip([mid.x, mid.y, mid.z])
        .map(|(c, m)| (c.hi - m).max(m - c.lo))
        .map(|d| d * d)
        .sum::<f64>()
        .sqrt();
    (mid, r * (1.0 + 4.0 * f64::EPSILON))
}

/// The largest distance of a point of an enclosure from `p` (the pin's `ivl_off`).
fn ivl_off(v: Vec3<Ivl>, p: Vec3) -> f64 {
    [(v.x, p.x), (v.y, p.y), (v.z, p.z)]
        .iter()
        .map(|(c, x)| (c.hi - x).abs().max((x - c.lo).abs()))
        .map(|d| d * d)
        .sum::<f64>()
        .sqrt()
        * (1.0 + 4.0 * f64::EPSILON)
}

/// `h⁴`.
fn pow4(h: f64) -> f64 {
    let h2 = h * h;
    h2 * h2
}

/// The u knots of a net through stations `ts`: cubic, each inner station of multiplicity 3,
/// the ends 4.
fn station_knots(ts: &[f64]) -> Result<KnotVector, BeadError> {
    let mut knots = Vec::with_capacity(3 * ts.len() + 2);
    for (j, &t) in ts.iter().enumerate() {
        let m = if j == 0 || j + 1 == ts.len() { 4 } else { 3 };
        knots.extend(std::iter::repeat_n(t, m));
    }
    KnotVector::new(3, knots).map_err(|_| BeadError::Defect(BeadDefect::Net))
}

/// The stations' spans, each with its ends' parameters.
fn spans<'s>(
    ts: &'s [f64],
    solved: &'s [Station],
) -> impl Iterator<Item = ((f64, &'s Station), (f64, &'s Station))> {
    ts.windows(2)
        .zip(solved.windows(2))
        .filter_map(|(t, s)| match (t, s) {
            (&[ta, tb], [a, b]) => Some(((ta, a), (tb, b))),
            _ => None,
        })
}

impl Joint<'_> {
    /// The series over a span `a..b` and over a sliver of it at each end: `[whole, start,
    /// end]`, or `None` where one is not enclosed.
    fn span_series(
        &self,
        legs: [f64; 2],
        (ta, a): (f64, &Station),
        (tb, b): (f64, &Station),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[[FootSeries; 2]; 3]>, BeadError> {
        let sliver = RATE_PIECE * (tb - ta);
        let whole = self.feet_series(legs, (ta, Some(a)), (tb, Some(b)), budget, cx)?;
        let Some(whole) = whole else {
            return Ok(None);
        };
        let start = self.feet_series(legs, (ta, Some(a)), (ta + sliver, None), budget, cx)?;
        let Some(start) = start else {
            return Ok(None);
        };
        let end = self.feet_series(legs, (tb - sliver, None), (tb, Some(b)), budget, cx)?;
        Ok(end.map(|end| [whole, start, end]))
    }

    /// The chord's crown certified over the stations `solved` at `ts` (in order along the
    /// joint, legs `legs`; the pin's `chord_net`): on each span `[t_i, t_(i+1)]`, length
    /// `h`, each side of the net is the cubic Hermite through the stations' feet with each
    /// end's rate, the middle of its foot's first coefficient over a sliver of the span at
    /// that end; the net is linear across between its sides, as the chord is between its
    /// feet, so it is within the larger side's bound of the true section. A side's bound on
    /// the span is the Hermite remainder `h⁴/384 · max |a⁗| = h⁴/16 · max |a_4|` plus the
    /// net's distance from the Hermite of the true feet and rates (at each end the foot's
    /// distance from its series' enclosure plus `h/3` times the rate's distance from its
    /// own) plus [`NET_ROUNDING`]. The stations sit at the joint's breaks, so no span runs
    /// across one.
    ///
    /// # Errors
    ///
    /// Budget and stop; a net that cannot be made.
    pub(super) fn chord_net(
        &self,
        legs: [f64; 2],
        ts: &[f64],
        solved: &[Station],
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let net = || BeadError::Defect(BeadDefect::Net);
        let mut sides: [Vec<Point3>; 2] = [Vec::new(), Vec::new()];
        let mut bound = 0.0_f64;
        let mut size = 0.0_f64;
        for ((ta, a), (tb, b)) in spans(ts, solved) {
            let h = tb - ta;
            let Some([whole, start, end]) = self.span_series(legs, (ta, a), (tb, b), budget, cx)?
            else {
                return Ok(Chord::NotEnclosed);
            };
            for (i, side) in sides.iter_mut().enumerate() {
                let (Some(w), Some(s0), Some(s1), Some(&fa), Some(&fb)) = (
                    whole.get(i),
                    start.get(i),
                    end.get(i),
                    a.feet.get(i),
                    b.feet.get(i),
                ) else {
                    return Err(net());
                };
                let (Some(&a4), Some(&p0), Some(&r0), Some(&p1), Some(&r1)) = (
                    w.get(FEET_SERIES_ORDER),
                    s0.first(),
                    s0.get(1),
                    s1.first(),
                    s1.get(1),
                ) else {
                    return Err(net());
                };
                let (rate_a, da) = ivl_mid(r0);
                let (rate_b, db) = ivl_mid(r1);
                let ends = (ivl_off(p0, fa.to_vec()) + h / 3.0 * da)
                    .max(ivl_off(p1, fb.to_vec()) + h / 3.0 * db);
                let hermite = pow4(h) / 16.0 * ivl_norm(a4);
                bound = bound.max(hermite + ends);
                if !(bound <= tol) {
                    return Ok(Chord::Over(bound));
                }
                if side.is_empty() {
                    side.push(fa);
                }
                side.push(fa + rate_a * (h / 3.0));
                side.push(fb - rate_b * (h / 3.0));
                side.push(fb);
                size = size.max(fa.max_dimension()).max(fb.max_dimension());
            }
        }
        let [s1, s2] = &sides;
        if s1.len() < 4 || s1.len() != s2.len() {
            return Ok(Chord::NotEnclosed);
        }
        let bound = bound + NET_ROUNDING * (1.0 + size);
        let u = station_knots(ts)?;
        let curve = |points: &[Point3]| {
            NurbsCurve::new(
                u.clone(),
                points.iter().map(|p| p.to_array()).collect(),
                None,
            )
            .map_err(|_| net())
        };
        let mut points = Vec::with_capacity(2 * s1.len());
        for (p, q) in s1.iter().zip(s2) {
            points.push(p.to_array());
            points.push(q.to_array());
        }
        let count = s1.len();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| net())?;
        let surface = NurbsSurface::from_homogeneous(
            u.clone(),
            v,
            Net::new(count, 2, points).map_err(|_| net())?,
            Net::new(count, 2, vec![1.0; 2 * count]).map_err(|_| net())?,
        )
        .map_err(|_| net())?;
        Ok(Chord::Net(surface, [curve(s1)?, curve(s2)?], bound))
    }

    /// The arc's crown certified over the stations `solved` at `ts` (legs `legs`, the
    /// sagitta `sagitta`; the pin's `arc_net`), as [`Joint::chord_net`] certifies the
    /// chord's, on its five rows in homogeneous form about each span's first root `c₀`
    /// ([`arc_rows_series`]): each row's point and weight the cubic Hermite through the
    /// stations' rows and their one-sided rates; on a span, with `E_p` and `E_w` the largest
    /// of the rows' point and weight bounds (each the Hermite remainder `h⁴/16 · max |r_4|`,
    /// plus the stations' rows' and rates' distance from their enclosures), the net is
    /// within `(E_p + |S − c₀| E_w) / W` of the true section, `W` the least weight (the rows'
    /// least less `E_w`), `|S − c₀|` the largest row's reach (the arc lies in its rows'
    /// hull), plus [`NET_ROUNDING`]. The net: u cubic (as the chord's), v the arc's two
    /// rational quadratic pieces. [`Chord::Over`] at the first span past `tol`, or with an
    /// infinite bound where a span is too long for its rows' enclosure (a weight or a length
    /// not proved positive); [`Chord::NotEnclosed`] where a span's series are not enclosed
    /// or its side is not decided.
    ///
    /// # Errors
    ///
    /// Budget and stop; a net that cannot be made.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn arc_net(
        &self,
        legs: [f64; 2],
        ts: &[f64],
        solved: &[Station],
        sagitta: f64,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Chord, BeadError> {
        let net = || BeadError::Defect(BeadDefect::Net);
        // per row: the net's homogeneous control points and weights along u
        let mut rows: [(Vec<[f64; 3]>, Vec<f64>); 5] = Default::default();
        let mut bound = 0.0_f64;
        let mut size = 0.0_f64;
        for ((ta, a), (tb, b)) in spans(ts, solved) {
            let h = tb - ta;
            let sliver = RATE_PIECE * h;
            let (Some(at_a), Some(at_b)) = (
                arc_rows_at(a.feet, a.tangent, a.root, sagitta),
                arc_rows_at(b.feet, b.tangent, b.root, sagitta),
            ) else {
                return Ok(Chord::NotEnclosed);
            };
            let side = at_a.2;
            if at_b.2 != side {
                return Ok(Chord::NotEnclosed);
            }
            let about = a.root;
            let Some(feet) = self.span_series(legs, (ta, a), (tb, b), budget, cx)? else {
                return Ok(Chord::NotEnclosed);
            };
            let mut series = Vec::with_capacity(3);
            for (f, (lo, hi)) in feet
                .iter()
                .zip([(ta, tb), (ta, ta + sliver), (tb - sliver, tb)])
            {
                let d = self.joint_derivs(Ivl::new(lo, hi));
                // a span too long for its rows' enclosure: more stations
                let Some(r) = arc_rows_series(f, &d, side, sagitta, about) else {
                    return Ok(Chord::Over(f64::INFINITY));
                };
                series.push(r);
            }
            let Ok([whole, start, end]) = <[[RowSeries; 5]; 3]>::try_from(series) else {
                return Err(net());
            };
            let pt = |v: &VSer<Ivl>, kk: usize| {
                let [x, y, z] = &v.a;
                Vec3::new(x.at(kk, 0), y.at(kk, 0), z.at(kk, 0))
            };
            let (mut e_p, mut e_w, mut reach, mut w_min) =
                (0.0_f64, 0.0_f64, 0.0_f64, f64::INFINITY);
            let ends = [(&start, &at_a), (&end, &at_b)];
            // each row's Hermite control points in homogeneous form about c₀: (point, weight)
            let zero = Vec3::new(0.0, 0.0, 0.0);
            let mut controls = [[(zero, 0.0); 4]; 5];
            for (j, ((wp, ww), control)) in whole.iter().zip(controls.iter_mut()).enumerate() {
                // the Hermite remainder of the row's point and weight
                let hp = pow4(h) / 16.0 * ivl_norm(pt(wp, FEET_SERIES_ORDER));
                let hw = pow4(h) / 16.0 * ww.at(FEET_SERIES_ORDER, 0).mag();
                let p0 = pt(wp, 0);
                let w0 = ww.at(0, 0);
                if !w0.is_positive() {
                    return Ok(Chord::Over(f64::INFINITY));
                }
                w_min = w_min.min(w0.lo);
                reach = reach.max(ivl_norm(p0) / w0.lo);
                let mut off_p = 0.0_f64;
                let mut off_w = 0.0_f64;
                let mut ends_hw = [(zero, 0.0, zero, 0.0); 2];
                for ((rows_end, at), e) in ends.iter().zip(ends_hw.iter_mut()) {
                    let (Some((sp, sw)), Some(&p), Some(&wt)) =
                        (rows_end.get(j), at.0.get(j), at.1.get(j))
                    else {
                        return Err(net());
                    };
                    // the station's row in homogeneous form about c₀
                    let ph = (p - about) * wt;
                    let (rate_p, dp) = ivl_mid(pt(sp, 1));
                    let rw = sw.at(1, 0);
                    let (rate_w, dw) = (rw.mid(), (rw.hi - rw.mid()).max(rw.mid() - rw.lo));
                    off_p = off_p.max(ivl_off(pt(sp, 0), ph) + h / 3.0 * dp);
                    let w_enc = sw.at(0, 0);
                    off_w =
                        off_w.max((w_enc.hi - wt).abs().max((wt - w_enc.lo).abs()) + h / 3.0 * dw);
                    *e = (ph, wt, rate_p, rate_w);
                }
                e_p = e_p.max(hp + off_p);
                e_w = e_w.max(hw + off_w);
                let [(pa, wa, ra, rwa), (pb, wb, rb, rwb)] = ends_hw;
                *control = [
                    (pa, wa),
                    (pa + ra * (h / 3.0), wa + rwa * (h / 3.0)),
                    (pb - rb * (h / 3.0), wb - rwb * (h / 3.0)),
                    (pb, wb),
                ];
            }
            let least = w_min - e_w;
            if !(least > 0.0) {
                return Ok(Chord::Over(f64::INFINITY));
            }
            bound = bound.max((e_p + reach * e_w) / least);
            if !(bound <= tol) {
                return Ok(Chord::Over(bound));
            }
            size = size.max(about.max_dimension() + reach);
            for ((points, weights), control) in rows.iter_mut().zip(&controls) {
                let skip = usize::from(!points.is_empty());
                for &(ph, wt) in control.iter().skip(skip) {
                    if !(wt > 0.0) {
                        return Ok(Chord::Over(f64::INFINITY));
                    }
                    // the homogeneous point (c₀ + ph / w) w
                    let q = about.to_vec() * wt + ph;
                    points.push([q.x, q.y, q.z]);
                    weights.push(wt);
                }
            }
        }
        let bound = bound + NET_ROUNDING * (1.0 + size);
        let count = rows.first().map_or(0, |r| r.0.len());
        if count < 4 {
            return Ok(Chord::NotEnclosed);
        }
        let mut points = Vec::with_capacity(5 * count);
        let mut weights = Vec::with_capacity(5 * count);
        for i in 0..count {
            for (p, w) in &rows {
                let (Some(&pi), Some(&wi)) = (p.get(i), w.get(i)) else {
                    return Err(net());
                };
                points.push(pi);
                weights.push(wi);
            }
        }
        let u = station_knots(ts)?;
        // the sides: the first and last rows, weights 1
        let side = |r: &(Vec<[f64; 3]>, Vec<f64>)| {
            let pts =
                r.0.iter()
                    .zip(&r.1)
                    .map(|(&[x, y, z], &w)| [x / w, y / w, z / w])
                    .collect();
            NurbsCurve::new(u.clone(), pts, None).map_err(|_| net())
        };
        let (Some(first), Some(last)) = (rows.first(), rows.last()) else {
            return Err(net());
        };
        let sides = [side(first)?, side(last)?];
        let v =
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).map_err(|_| net())?;
        let surface = NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(count, 5, points).map_err(|_| net())?,
            Net::new(count, 5, weights).map_err(|_| net())?,
        )
        .map_err(|_| net())?;
        Ok(Chord::Net(surface, sides, bound))
    }
}

/// One row of a section, as series in the joint's parameter about a point `c₀`: its point
/// less `c₀`, times its weight, and its weight (the pin's `RowSeries`).
type RowSeries = (VSer<Ivl>, Ser<Ivl>);

/// The arc's five rows (foot, corner, apex, corner, foot, weights `[1, w, 1, w, 1]`) as
/// series over a stretch, from the feet's series `feet` and the joint's derivatives `d`
/// over it, about `about`, for the sagitta `sagitta` on the side `side` (`±1`: the sign of
/// `(e′ × c)·(m − e)` there; the pin's `arc_rows_series`). In their algebraic form: with `c =
/// b − a` and `L = |c|`, the apex is `m + side · h (e′ × c) / |e′ × c|` (`m` the chord's
/// middle), the corners are the apex `∓ c (1/4 + h²/L²)` (where the arc's tangents at its
/// ends meet the one at its apex, at `R tan(φ)` from it, `tan φ = 2|h|/L`), and `w = cos φ =
/// 1/√(1 + 4h²/L²)`. `None` where `L` or `|e′ × c|` is not proved positive.
fn arc_rows_series(
    feet: &[FootSeries; 2],
    d: &JointDerivs,
    side: f64,
    sagitta: f64,
    about: Point3,
) -> Option<[RowSeries; 5]> {
    const N: usize = FEET_SERIES_ORDER;
    let tr = Trunc::new(N, 0).ok()?;
    let zero = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
    let one = || Ser::constant(Ivl::from(1.0));
    let of = |f: &FootSeries| {
        let mut v = VSer::constant(zero);
        for (kk, c) in f.iter().enumerate() {
            let at = if kk == 0 {
                [
                    c.x - Ivl::from(about.x),
                    c.y - Ivl::from(about.y),
                    c.z - Ivl::from(about.z),
                ]
            } else {
                [c.x, c.y, c.z]
            };
            for (comp, x) in v.a.iter_mut().zip(at) {
                comp.set(kk, 0, x);
            }
        }
        v
    };
    let [fa, fb] = feet;
    let (a, b) = (of(fa), of(fb));
    // the joint's rate: e′_k = D_(k+1) / k!
    let mut de = VSer::constant(zero);
    let mut fact = 1.0_f64;
    for kk in 0..=N {
        if kk > 0 {
            fact *= kk as f64;
        }
        let dk = *d.get(kk + 1)?;
        let f = Ivl::from(1.0) / Ivl::from(fact);
        for (comp, x) in de.a.iter_mut().zip([dk.x, dk.y, dk.z]) {
            comp.set(kk, 0, x * f);
        }
    }
    let c = b.sub(&a, tr);
    let l2 = c.dot(&c, tr);
    let u = de.cross(&c, tr);
    let uu = u.dot(&u, tr);
    if !(l2.at(0, 0).is_positive() && uu.at(0, 0).is_positive()) {
        return None;
    }
    let inv_l = l2.inv_sqrt(tr).ok()?;
    let toward = u.times(&uu.inv_sqrt(tr).ok()?, tr);
    let half = Ser::constant(Ivl::from(0.5));
    let apex = a.add(&b, tr).times(&half, tr).add(
        &toward.times(&Ser::constant(Ivl::from(side * sagitta)), tr),
        tr,
    );
    let h2 = Ivl::from(sagitta) * Ivl::from(sagitta);
    let r = inv_l.mul(&inv_l, tr).scale(h2, tr);
    let q = Ser::constant(Ivl::from(0.25)).add(&r, tr);
    let w = one()
        .add(&r.scale(Ivl::from(4.0), tr), tr)
        .inv_sqrt(tr)
        .ok()?;
    let cq = c.times(&q, tr);
    let p1 = apex.sub(&cq, tr).times(&w, tr);
    let p3 = apex.add(&cq, tr).times(&w, tr);
    Some([
        (a, one()),
        (p1, w.clone()),
        (apex, one()),
        (p3, w),
        (b, one()),
    ])
}

/// The arc's five rows at one station, as [`arc_rows_series`] makes them (its constant
/// terms), from the feet, the joint's direction `along` and the root `root`; and the side
/// `±1` (`None` where the chord or `along × c` vanishes; the pin's `arc_rows_at`).
fn arc_rows_at(
    [fa, fb]: [Point3; 2],
    along: Vec3,
    root: Point3,
    sagitta: f64,
) -> Option<([Point3; 5], [f64; 5], f64)> {
    let c = fb - fa;
    let l2 = c.dot(c);
    let m = fa + c * 0.5;
    let toward = along.cross(c).normalized()?.as_vec();
    let side = if toward.dot(m - root) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    if !(l2 > 0.0) {
        return None;
    }
    let apex = m + toward * (side * sagitta);
    let r = sagitta * sagitta / l2;
    let q = 0.25 + r;
    let w = 1.0 / (1.0 + 4.0 * r).sqrt();
    Some((
        [fa, apex - c * q, apex, apex + c * q, fb],
        [1.0, w, 1.0, w, 1.0],
        side,
    ))
}

#[cfg(test)]
mod tests;
