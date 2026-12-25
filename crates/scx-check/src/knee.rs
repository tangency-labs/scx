// Written for solidcorex. Apache-2.0.
//! A true knee (PF2147, ruled 12-08 option (B), as a proof): a radius reading of tests 13
//! (a UV trim, [`TrimFault::Sharp`](crate::TrimFault::Sharp)) or 14 (an edge's curve,
//! `ShapeTest::Radius`) below the pin's scale tolerance is passed over where the turn is the
//! definition's, not a fit's: where two surfaces cross nearly tangent, their true crossing
//! turns as tightly as `|k1 - k2| / sin(angle)` (a hyperbola's knee: a round ending on a
//! cylinder `1e-4` rad from tangent turns at about `minor * 1e-4`). The pin's tolerance
//! (`bounded_scale`, a ten-thousandth of the curve's size per parameter) cannot tell that knee
//! from noise; the edge's certificate and the surfaces' closed forms can.
//!
//! A reading at the edge's parameter `t` is a true knee only when all of these hold:
//!
//! 1. the edge's recorded accuracy `a` is [`Basis::Certified`] with
//!    [`Claim::CurveToIntersection`]: the edge is proved within `a` of the crossing of its
//!    faces' surfaces. Or it is [`Basis::Decided`] (a crossing a sampled decision traced
//!    under `Proofs::Sample`, such as a blend's rib cut, row PF3784): `a` is then the
//!    sampled march's own bound, not a proof, and the knee is read on it as on a certified
//!    one; the check lists the edge as unchecked
//!    ([`Findings::unchecked`](crate::Findings::unchecked)), so the body is not proved
//!    either way. Or it is [`Basis::Sampled`] owing [`Owed::TracedSpan`] (a crossing the
//!    Boolean's refit took by the pin's sampled span test, row PF3845, ruling 12-13): `a` is
//!    the branch's largest sampled deviation, read as a decided one's; a knee passed on it
//!    lists the edge as unchecked owing that proof ([`sampled_knees`]), never as checked;
//! 2. the edge has exactly two uses, on two faces, each with a pcurve, and the faces' points at
//!    `t` lie within `a` (plus the use's own recorded bound) of the edge's point there. A trim
//!    may run on past its edge's end, and its readings cover the whole trim, as the pin's do:
//!    a reading there is read on the same run-on, and only within the knee's own length
//!    `1 / k` of the edge's end;
//! 3. the crossing's curvature `k` there, from the two surfaces' normals and normal
//!    curvatures ([`scx_surface::meet_curvature`]), has `8 a k < 1`: the accuracy is far below
//!    the true radius;
//! 4. the reading's image radius `r` on the surface (the trim's image's at its reading; for
//!    the edge's curve, its least radius on the span holding the failure, [`least_radius`])
//!    agrees with it: `|1 / r - k| <= 8 a k^2`. This is the sag bound: a curve kept within
//!    `a` of another over an arc of the knee's own length `1 / k` differs from it in mean
//!    curvature by at most `8 a k^2`.
//!
//! Otherwise the reading stands, as before. A fit's kink on a certified intersection reads a
//! small radius where the true one is large, so `|1 / r - k|` is far above `8 a k^2` and it
//! still fails.
//!
//! **Basis.** Conditions 1 to 3 are the certificate and closed forms, rounding aside. The
//! comparison in 4 is read at the reading's one parameter, as the readings themselves are (the
//! trims' readings are sampled, owed `TrimShape`). Each pass is recorded as a [`Knee`] in
//! [`Findings::knees`](crate::Findings::knees).
//!
//! **Work.** Only a reading below the tolerance asks; the first condition is a field read, so
//! an edge that is not a certified intersection costs nothing more.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::cert::{Basis, Claim, Owed};
use scx_nurbs::Approach;
use scx_surface::meet_curvature;

/// A radius reading passed over as the definition's own knee (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Knee {
    /// The edge.
    pub edge: EdgeId,
    /// The face whose trim was read (test 13), `None` for the edge's curve (test 14).
    pub face: Option<FaceId>,
    /// The edge's parameter.
    pub at: f64,
    /// The image radius read there, mm.
    pub reading: f64,
    /// The true crossing's radius there, `1 / k`, mm.
    pub radius: f64,
}

/// Whether an edge recorded on `basis` is a crossing of its two faces whose knee [`true_knee`]
/// may pass over: a certified crossing, a decided one, or a traced span's. A constructor that
/// would cut such a knee off as its own edge (row PF4052) leaves it to the check.
pub fn reads_knees(basis: &Basis) -> bool {
    // of several debts the leading one speaks
    match basis.lead() {
        Basis::Certified(cert) => cert.claim == Claim::CurveToIntersection,
        Basis::Decided { .. }
        | Basis::Sampled {
            owed: Owed::TracedSpan,
        } => true,
        Basis::Measured
        | Basis::Unproven(_)
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Several(_) => false,
    }
}

/// The true crossing's radius at `t` where a reading of image radius `reading` there is the
/// definition's knee (module docs); `None` where it is not: where `edge` is not a certified
/// crossing of its two faces, the accuracy is not far below the true radius, or the reading
/// disagrees with it.
#[must_use]
pub fn true_knee(edge: Edge<'_>, t: f64, reading: f64) -> Option<f64> {
    let acc = edge.accuracy()?;
    if !reads_knees(&acc.basis) {
        return None;
    }
    let a = acc.acc.length().mm();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    // a trim may run on past its edge's end, and the trims' readings cover the whole trim (as
    // the pin's); past the end the feet are read on the same run-on (below)
    let p = curve.point(t);
    let mut feet = Vec::with_capacity(2);
    for u in edge.uses() {
        let UseGeom::Pcurve { curve: trim, .. } = u.geom() else {
            return None;
        };
        let uv = trim.point(t);
        let surface = u.face().surface();
        let slack = a + u.bound().map_or(0.0, |b| b.acc.length().mm());
        // a NaN distance is refused too
        let off = surface.point(uv).distance(p);
        if !matches!(
            off.partial_cmp(&slack),
            Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
        ) {
            return None;
        }
        feet.push((u.face().id(), surface, uv));
    }
    let [(fa, sa, ua), (fb, sb, ub)] = feet[..] else {
        return None;
    };
    if fa == fb {
        return None;
    }
    let k = meet_curvature(sa, ua, sb, ub, [Approach::Below; 2])?;
    // past the edge's end, only within the knee's own length of it: the same knee run on
    let near = (interval.min()..=interval.max()).contains(&t)
        || curve
            .point(t.clamp(interval.min(), interval.max()))
            .distance(p)
            <= 1.0 / k;
    let agrees = near && 8.0 * a * k < 1.0 && (1.0 / reading - k).abs() <= 8.0 * a * k * k;
    agrees.then(|| 1.0 / k)
}

/// The radius of curvature of the image of the UV trim's point and derivatives `uv`, `d1`, `d2`
/// on `surface`, mm (infinite where it does not turn).
pub(crate) fn image_radius(
    surface: &scx_surface::Surface,
    uv: [f64; 2],
    d1: [f64; 2],
    d2: [f64; 2],
) -> Option<f64> {
    let jet = surface.jet::<2>(
        scx_num::vector2d::Point2::new(uv[0], uv[1]),
        [Approach::Below; 2],
    );
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    let c1 = su * d1[0] + sv * d1[1];
    let c2 = suu * (d1[0] * d1[0])
        + suv * (2.0 * d1[0] * d1[1])
        + svv * (d1[1] * d1[1])
        + su * d2[0]
        + sv * d2[1];
    Some(radius3(c1, c2))
}

/// `|c'|^3 / |c' x c''|`.
pub(crate) fn radius3(c1: scx_num::vector3d::Vec3, c2: scx_num::vector3d::Vec3) -> f64 {
    let cross = c1.cross(c2).length();
    let speed = c1.length();
    if cross > 0.0 {
        speed * speed * speed / cross
    } else {
        f64::INFINITY
    }
}

/// The least radius of curvature of `curve` read on the span holding `t` (between the distinct
/// knots about it): at `t`, at each end and at [`SAMPLES`](crate::trims::SAMPLES) points
/// inside, each from its span's side; with its parameter. A test 14 failure's parameter is
/// where the radius crosses the tolerance, the edge of the stretch below it, so the knee is
/// read where the span turns tightest, sampled as the trims' readings are.
pub(crate) fn least_radius(curve: &Curve, t: f64) -> Option<(f64, f64)> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    let dom = c.domain();
    let lo = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k <= t)
        .fold(dom.min(), f64::max);
    let hi = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > t)
        .fold(dom.max(), f64::min);
    let v = |d: [f64; 3]| scx_num::vector3d::Vec3::new(d[0], d[1], d[2]);
    let n = crate::trims::SAMPLES + 1;
    let at = |s: f64, side: Approach| -> Option<(f64, f64)> {
        let [_, d1, d2] = c.derivs::<3>(s, side).ok()?;
        Some((radius3(v(d1), v(d2)), s))
    };
    let mut least = at(t, Approach::Above)?;
    for j in 0..=n {
        // usize to f64: a sample count, exact
        #[allow(clippy::cast_precision_loss)]
        let s = lo + (hi - lo) * (j as f64 / n as f64);
        let side = if j == n {
            Approach::Below
        } else {
            Approach::Above
        };
        if let Some(r) = at(s, side)
            && r.0 < least.0
        {
            least = r;
        }
    }
    Some(least)
}

/// The edges among `knees` whose record is [`Basis::Sampled`] owing [`Owed::TracedSpan`],
/// each with that proof: a knee passed on a sampled record (condition 1) leaves the edge
/// unchecked ([`Findings::unchecked`](crate::Findings::unchecked)), its debt in sight.
#[must_use]
pub(crate) fn sampled_knees(body: &Brep, knees: &[Knee]) -> Vec<(Entity, Owed)> {
    let mut out: Vec<(Entity, Owed)> = knees
        .iter()
        .filter_map(|k| {
            let rec = body.edge(k.edge)?.accuracy()?;
            matches!(
                rec.basis.lead(),
                Basis::Sampled {
                    owed: Owed::TracedSpan
                }
            )
            .then_some((Entity::Edge(k.edge), Owed::TracedSpan))
        })
        .collect();
    out.sort();
    out.dedup();
    out
}
