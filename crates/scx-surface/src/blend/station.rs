// Written for solidcorex. Apache-2.0.
//! The station's system and its certified solve (the parent module's docs).

use core::convert::Infallible;
use std::sync::OnceLock;

use scx_algo::krawczyk::{
    Invert, KRAWCZYK_STEPS, Settle, contraction, krawczyk_region, krawczyk_region_refined, newton,
    newton_until, plus_c_times, scaled_contraction, start_minus_y,
};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

use super::breaks;
use super::corrected::Wall;
use super::rail::{KnotCrossing, KnotLine};
use super::{Blend, FeetNear, Measure, Size, Station, StationError, Support};
use crate::Surface;
use crate::patch::Jet;
use crate::procedural::dual::D1;

mod chord;

/// Both directions' pieces from above: a foot on a knot line takes the piece above it, as
/// [`Patch::at`] picks its home.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One support's foot: its point, its partials, the unit normal towards the ball and that
/// normal's partials.
struct Foot<T> {
    p: Vec3<T>,
    su: Vec3<T>,
    sv: Vec3<T>,
    m: Vec3<T>,
    mu: Vec3<T>,
    mv: Vec3<T>,
}

/// The foot of the jet `j`, the ball on the side `sign` of it: `m = sign n / |n|` with
/// `n = S_u x S_v`, and `m_u = sign (n_u - n (n . n_u) / (n . n)) / |n|`, likewise in `v`.
fn foot<T: Trig>(j: &Jet<T>, sign: f64) -> Foot<T> {
    let n = j.su.cross(j.sv);
    let nu = j.suu.cross(j.sv) + j.su.cross(j.suv);
    let nv = j.suv.cross(j.sv) + j.su.cross(j.svv);
    let nn = n.dot(n);
    let k = T::lift(sign) / nn.sqrt();
    Foot {
        p: j.p,
        su: j.su,
        sv: j.sv,
        m: n * k,
        mu: (nu - n * (n.dot(nu) / nn)) * k,
        mv: (nv - n * (n.dot(nv) / nn)) * k,
    }
}

/// The system's value, its Jacobian by columns (in `u1, v1, u2, v2`), and the two offset
/// points (each the centre at a root) with the radius.
struct Value<T> {
    f: [T; 4],
    columns: [[T; 4]; 4],
    centres: [Vec3<T>; 2],
    radii: [T; 2],
}

/// A size at one spine parameter (or over a run of them), in the system's scalar: the two
/// offsets, or a chord width the radius follows from.
#[derive(Clone, Copy)]
pub(super) enum SizeAt<T> {
    /// How far the centre stands off each support.
    Radii(T, T),
    /// The distance between the feet.
    Width(T),
    /// A chamfer's setbacks along each support, the offsets following the feet's normals
    /// ([`Size::Setbacks`]).
    Setbacks(T, T),
    /// A chamfer's straight distances from the spine's point to each foot, in the station's
    /// plane ([`Size::Chords`]).
    Chords(T, T),
}

/// `size` at `t`: a law evaluated in `t`'s ring (a point, an interval of spine parameters,
/// or a series over one), every other size lifted.
pub(super) fn size_at<T: Ranged>(size: &Size, t: T) -> SizeAt<T> {
    match *size {
        Size::Constant(l) => SizeAt::Radii(T::lift(l.mm()), T::lift(l.mm())),
        Size::ChordWidth(w) => SizeAt::Width(T::lift(w.mm())),
        Size::Offsets([l1, l2]) => SizeAt::Radii(T::lift(l1.mm()), T::lift(l2.mm())),
        Size::Setbacks([d1, d2]) => SizeAt::Setbacks(T::lift(d1.mm()), T::lift(d2.mm())),
        Size::Chords([d1, d2]) => SizeAt::Chords(T::lift(d1.mm()), T::lift(d2.mm())),
        Size::Law(ref law) => {
            let v = law.at(t);
            match law.measure() {
                Measure::Radius => SizeAt::Radii(v, v),
                Measure::ChordWidth => SizeAt::Width(v),
            }
        }
    }
}

/// The station's system (the parent module's docs) at the feet `a` and `b`, the size
/// `size` there, the spine's point `c` and derivative `d`.
fn system<T: Trig>(a: &Foot<T>, b: &Foot<T>, size: SizeAt<T>, c: Vec3<T>, d: Vec3<T>) -> Value<T> {
    let zero = T::lift(0.0);
    let o = Vec3::new(zero, zero, zero);
    if let SizeAt::Chords(d1, d2) = size {
        return chords(a, b, [d1, d2], c, d);
    }
    // the change of m_1 - m_2 along each unknown
    let dm = [a.mu, a.mv, -b.mu, -b.mv];
    // each support's offset and their changes along each unknown
    let (r1, r2, dr1, dr2) = match size {
        SizeAt::Radii(r1, r2) => (r1, r2, [zero; 4], [zero; 4]),
        SizeAt::Width(w) => {
            // r = w / |m_1 - m_2|, r_k = -r (dm . dm_k) / (dm . dm)
            let gap = a.m - b.m;
            let q = gap.dot(gap);
            let r = w / q.sqrt();
            let dr = dm.map(|k| -(r * gap.dot(k)) / q);
            (r, r, dr, dr)
        }
        // the feet alone ([`chords`], above)
        SizeAt::Chords(..) => (zero, zero, [zero; 4], [zero; 4]),
        SizeAt::Setbacks(d1, d2) => {
            // q = m_1 . m_2, s^2 = 1 - q^2: r_1 = (d_2 + d_1 q) / s, r_2 = (d_1 + d_2 q) / s,
            // and r_1' = q' r_2 / s^2, r_2' = q' r_1 / s^2
            let q = a.m.dot(b.m);
            let s2 = T::lift(1.0) - q * q;
            let s = s2.sqrt();
            let (r1, r2) = ((d2 + d1 * q) / s, (d1 + d2 * q) / s);
            let dq = [a.mu.dot(b.m), a.mv.dot(b.m), a.m.dot(b.mu), a.m.dot(b.mv)];
            (r1, r2, dq.map(|k| k * r2 / s2), dq.map(|k| k * r1 / s2))
        }
    };
    let v1 = a.p + a.m * r1;
    let v2 = b.p + b.m * r2;
    let own1 = [a.su + a.mu * r1, a.sv + a.mv * r1, o, o];
    let own2 = [o, o, b.su + b.mu * r2, b.sv + b.mv * r2];
    let columns = core::array::from_fn(|k| {
        let (o1, o2) = (pick(&own1, k, o), pick(&own2, k, o));
        let d1 = o1 + a.m * pick(&dr1, k, zero);
        let d2 = o2 + b.m * pick(&dr2, k, zero);
        let g = d1 - d2;
        [g.x, g.y, g.z, d1.dot(d)]
    });
    let g = v1 - v2;
    Value {
        f: [g.x, g.y, g.z, (v1 - c).dot(d)],
        columns,
        centres: [v1, v2],
        radii: [r1, r2],
    }
}

/// The station's system of a chamfer held by its feet's straight distances `ds` from the
/// spine's point `c` ([`Size::Chords`]): each foot `F_k` in the station's plane,
/// `(F_k - c) . D = 0`, and `ds[k]` from `c`, `(|F_k - c|^2 - d_k^2) / 2 = 0`, each pair in its
/// own foot's two parameters. Both offset points are the spine's point and the offsets the
/// distances: a chord reads only the feet.
fn chords<T: Trig>(a: &Foot<T>, b: &Foot<T>, ds: [T; 2], c: Vec3<T>, d: Vec3<T>) -> Value<T> {
    let zero = T::lift(0.0);
    let half = T::lift(0.5);
    let [d1, d2] = ds;
    let (e1, e2) = (a.p - c, b.p - c);
    let f = [
        e1.dot(d),
        (e1.dot(e1) - d1 * d1) * half,
        e2.dot(d),
        (e2.dot(e2) - d2 * d2) * half,
    ];
    let columns = [
        [a.su.dot(d), e1.dot(a.su), zero, zero],
        [a.sv.dot(d), e1.dot(a.sv), zero, zero],
        [zero, zero, b.su.dot(d), e2.dot(b.su)],
        [zero, zero, b.sv.dot(d), e2.dot(b.sv)],
    ];
    Value {
        f,
        columns,
        centres: [c, c],
        radii: [d1, d2],
    }
}

/// Gauss-Legendre's eight nodes and weights on `[0, 1]`.
const GAUSS8: [(f64, f64); 8] = [
    (0.019_855_071_751_231_856, 0.050_614_268_145_188_13),
    (0.101_666_761_293_186_63, 0.111_190_517_226_687_24),
    (0.237_233_795_041_835_5, 0.156_853_322_938_943_64),
    (0.408_282_678_752_175_1, 0.181_341_891_689_180_99),
    (0.591_717_321_247_824_9, 0.181_341_891_689_180_99),
    (0.762_766_204_958_164_5, 0.156_853_322_938_943_64),
    (0.898_333_238_706_813_4, 0.111_190_517_226_687_24),
    (0.980_144_928_248_768_2, 0.050_614_268_145_188_13),
];

/// The length along the section of `s` by the station's plane (through `c`, square to `d`)
/// from `from`, a point of that section, to the foot at `uv` (row `PF5145`, Brett's ruling
/// D59). The section is read as a graph over the chord `e = F - from`: at each of
/// [`GAUSS8`]'s nodes `tau` its point `P` solves `(P - c) . d = 0`, `(P - from) . e = tau
/// |e|^2` on `s` by Newton, seeded from the foot's end by the last node's tangent, and the
/// length is the sum of the weighted speeds `|S_u u' + S_v v'|`, `(u', v')` from the same
/// system's Jacobian. A plane's section is its chord (`// perf:` the same length, no solve).
/// `None` where a jet is missing or the system is singular (the section turns square to its
/// chord, past any chamfer's bend). Sampled: the quadrature has no enclosure
/// (`Owed::ChamferAlong`).
pub(super) fn section_arc(s: &Surface, c: Vec3, d: Vec3, from: Vec3, uv: Point2) -> Option<f64> {
    let jet = |uv: Point2| {
        let j = s.jet::<1>(uv, ABOVE);
        Some((j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?))
    };
    let (f, _, _) = jet(uv)?;
    let ee = (f - from).dot(f - from);
    if matches!(s, Surface::Plane(_)) || ee == 0.0 {
        return Some(ee.sqrt());
    }
    let mut len = 0.0;
    let mut weights = GAUSS8.iter().rev().map(|&(_, w)| w);
    let nodes = GAUSS8.iter().rev().map(|&(node, _)| node);
    walk_section(s, (c, d), from, uv, nodes, |_, along| {
        len += weights.next().unwrap_or(0.0) * along.length();
    })?;
    len.is_finite().then_some(len)
}

/// The section [`section_arc`] measures, read at each of `nodes` in turn, the first nearest the
/// foot: `see` takes its point `P(tau)` and `dP/dtau`. The parameters of the last node's point;
/// `None` as [`section_arc`].
fn walk_section(
    s: &Surface,
    (c, d): (Vec3, Vec3),
    from: Vec3,
    uv: Point2,
    nodes: impl IntoIterator<Item = f64>,
    mut see: impl FnMut(Vec3, Vec3),
) -> Option<Point2> {
    let jet = |uv: Point2| {
        let j = s.jet::<1>(uv, ABOVE);
        Some((j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?))
    };
    let e = jet(uv)?.0 - from;
    let ee = e.dot(e);
    // the system at `uv` for the node `tau`: its value and its Jacobian's inverse
    let at = |uv: Point2, tau: f64| {
        let (p, su, sv) = jet(uv)?;
        let g = [(p - c).dot(d), (p - from).dot(e) - tau * ee];
        let (a, b, cc, dd) = (su.dot(d), sv.dot(d), su.dot(e), sv.dot(e));
        let det = a * dd - b * cc;
        (det != 0.0 && det.is_finite()).then_some((
            g,
            [dd / det, -b / det, -cc / det, a / det],
            p,
            su,
            sv,
        ))
    };
    let mut x = uv;
    let mut tau = 1.0;
    for node in nodes {
        // predictor along the section's tangent, then Newton onto the node's point
        let (_, inv, ..) = at(x, tau)?;
        let step = (node - tau) * ee;
        x = Point2::new(x.x + inv[1] * step, x.y + inv[3] * step);
        tau = node;
        for _ in 0..8 {
            let (g, inv, ..) = at(x, tau)?;
            let du = inv[0] * g[0] + inv[1] * g[1];
            let dv = inv[2] * g[0] + inv[3] * g[1];
            x = Point2::new(x.x - du, x.y - dv);
            if du.abs() + dv.abs() <= f64::EPSILON * (1.0 + x.x.abs() + x.y.abs()) {
                break;
            }
        }
        let (_, inv, p, su, sv) = at(x, tau)?;
        see(p, su * (inv[1] * ee) + sv * (inv[3] * ee));
    }
    Some(x)
}

/// `size` read at the feet `uv` at spine parameter `t` (row `PF5145`, Brett's ruling D59): a
/// chamfer held from the edge ([`Size::Chords`]) holds each foot its distance along its face's
/// section from the spine's point `c` (the plane square to `d`), so in the station's system, which
/// holds the feet's straight distances from `c`, each is `d_k - (L_k - |F_k - c|)` with `L_k` the
/// section's length to the foot at `uv` ([`section_arc`]): at a root `L_k = d_k`. On a straight
/// section `L_k` is the chord and the distance `d_k`. Read at `uv` in `f64` (the station's Newton
/// iterate, or the middle of a box or a series), as the pin samples: `Owed::ChamferAlong`. Other
/// sizes as they are. `Err(k)` where support `k`'s section has no length at `uv` (no point there,
/// or [`section_arc`] / [`led_arc`] refuses): the station refuses ([`StationError::NoSection`]); it
/// never reads the chord instead.
fn held_at<T: Ring>(
    blend: &Blend,
    size: SizeAt<T>,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
) -> Result<SizeAt<T>, usize> {
    let SizeAt::Chords(d1, d2) = size else {
        return Ok(size);
    };
    let [(s1, _), (s2, _)] = held_lengths(blend, t, c, d, uv)?;
    Ok(SizeAt::Chords(d1 - T::lift(s1), d2 - T::lift(s2)))
}

/// What [`held_at`] takes off each chord at the feet `uv`, `L_k - |F_k - c|`, with `L_k`'s
/// gradient in the foot's point `F_k` ([`arc_slope`]): Newton's Jacobian holds the held
/// distances' change with the feet (row `PF5609`), so a start well along the run, or well along
/// a bending section, comes in at Newton's rate where a Jacobian holding them fixed diverged.
fn held_lengths(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
) -> Result<[(f64, Vec3); 2], usize> {
    let [s1, s2] = blend.supports();
    let short = |k: usize, s: &Support, uv: Point2| -> Result<(f64, Vec3), usize> {
        let f = s.surface().jet::<0>(uv, ABOVE).get(0, 0).ok_or(k)?;
        let length = match s.lead_at(t) {
            None => section_arc(s.surface(), c, d, c, uv).zip(arc_slope(s.surface(), d, c, uv)),
            Some(lead) => led_arc(lead, s.surface(), c, d, uv),
        };
        length.map(|(l, g)| (l - (f - c).length(), g)).ok_or(k)
    };
    let [k1, k2] = uv;
    Ok([short(0, s1, k1)?, short(1, s2, k2)?])
}

/// The gradient in the foot's point `F` (at `uv` on `s`) of [`section_arc`]'s length from
/// `from` in the plane square to `d`: the length grows by `t . dP` as the section's end `P`
/// moves along it (`t` its unit tangent there, forward along the chord `e = F - from`), and
/// `P`, held in the plane and at `(P - from) . e = |e|^2`, moves by `dP = t (e . dF) / (e . t)`
/// where `P = F` (the root, where it is exact; off it the step's first order): `e / (e . t)`.
/// A plane's length is its chord, whose gradient is `e / |e|`. `None` where a jet is missing or
/// the section runs square to its chord (`e . t = 0`, as [`section_arc`]).
fn arc_slope(s: &Surface, d: Vec3, from: Vec3, uv: Point2) -> Option<Vec3> {
    let j = s.jet::<1>(uv, ABOVE);
    let (f, su, sv) = (j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?);
    let e = f - from;
    let ee = e.dot(e);
    if ee == 0.0 {
        return Some(Vec3::new(0.0, 0.0, 0.0));
    }
    if matches!(s, Surface::Plane(_)) {
        return Some(e * (1.0 / ee.sqrt()));
    }
    // `t` up to its length and sense: `e . t` is `|e . tangent| / |tangent|`
    let tangent = su.cross(sv).cross(d);
    let et = e.dot(tangent).abs();
    let g = e * (tangent.length() / et);
    (et != 0.0 && vec_finite(g)).then_some(g)
}

/// The length along the section from the spine's point `c` over the face rolled off (`lead`) to its
/// seam and on over `s` to the foot at `uv` (row `PF5145`): the seam's point `X` in the plane
/// through `c` square to `d` (the sign change of `(C(s) - c) . d` among sixteen samples of the
/// seam's span nearest the foot, or a sample where it is zero, then Newton), its `uv` on the
/// surface rolled off (Newton from the lead's seed, no search), and [`section_arc`] on each side of
/// it, the second signed: negative for a foot on `s` read back short of the seam (away from `c`'s
/// side of `X` along the chord `X - c`). `None` where no sample changes sign or is zero, or a solve
/// fails.
fn led_arc(
    lead: &super::RolledOff,
    s: &Surface,
    c: Vec3,
    d: Vec3,
    uv: Point2,
) -> Option<(f64, Vec3)> {
    let f = s.jet::<0>(uv, ABOVE).get(0, 0)?;
    // a lead past a joint ([`super::RolledOff::past`]) whose station plane meets the seam
    // nowhere in its span (the station at the joint itself, its plane through the vertex)
    // has no section on the face rolled off: the section is the support's own from the
    // spine's point
    let Some(x) = seam_point(lead, c, d, f) else {
        return if lead.past.is_some() {
            section_arc(s, c, d, c, uv).zip(arc_slope(s, d, c, uv))
        } else {
            None
        };
    };
    let mut budget = scx_num::budget::Budget::unlimited();
    let stop = scx_num::budget::Stop::new();
    let x_uv = lead
        .surface
        .point_near(x, lead.seed, &mut budget, &stop)
        .ok()??;
    let slope = led_slope(&lead.surface, x_uv, s, uv, d, (x, x - Point3::ORIGIN - c))?;
    let x = x - Point3::ORIGIN;
    let before = section_arc(&lead.surface, c, d, c, x_uv)?;
    let after = section_arc(s, c, d, x, uv)?;
    // `before` reads only the spine's point and the seam's: the foot moves `after` alone
    // signed: a foot short of the seam (the surface rolled onto read on back past it, as a
    // support is) shortens the length, so the length runs on through the seam with no fold
    // where the seam and the faces' boundary differ within the tolerance
    let ahead = (f - x).dot(x - c) >= 0.0;
    Some(if ahead {
        (before + after, slope)
    } else {
        (before - after, slope)
    })
}

/// The point where the plane through `c` square to `d` meets the seam of `lead`, the one nearest
/// the foot `f` where there are several ([`led_arc`]). `None` where it meets the seam nowhere in
/// its span.
fn seam_point(lead: &super::RolledOff, c: Vec3, d: Vec3, f: Vec3) -> Option<Point3> {
    let g = |t: f64| {
        let j = lead.seam.jet::<1>(t, Approach::Above);
        (
            (j.point - Point3::ORIGIN - c).dot(d),
            j.d[0].dot(d),
            j.point,
        )
    };
    let [a, b] = lead.span;
    let n = 16;
    let at = |k: usize| a + (b - a) * (k as f64) / (n as f64);
    let mut best: Option<(f64, f64, f64)> = None;
    for k in 0..n {
        let (t0, t1) = (at(k), at(k + 1));
        let ((g0, _, p0), (g1, _, p1)) = (g(t0), g(t1));
        // row PF5563: a sample in the plane is the crossing itself, an interval of no width.
        // Read by signs alone (`0.0`'s is `+`) the interval ending there was missed and the
        // one starting there taken, whose bisection read the zero at its start as the far
        // side's sign and ran to its other end, a seam point off the plane (the leaning
        // wall's round link at lean 1.5: its foot 0.038 past its length along)
        let crossing = if g0 == 0.0 {
            Some((t0, t0, p0, p0))
        } else if g1 == 0.0 {
            Some((t1, t1, p1, p1))
        } else if (g0 < 0.0) != (g1 < 0.0) {
            Some((t0, t1, p0, p1))
        } else {
            None
        };
        if let Some((t0, t1, p0, p1)) = crossing {
            // the crossing nearest the foot: the plane may meet the seam more than once
            let far = ((p0 - Point3::ORIGIN + (p1 - Point3::ORIGIN)) * 0.5 - f).length();
            if best.is_none_or(|(_, _, m)| far < m) {
                best = Some((t0, t1, far));
            }
        }
    }
    let (mut lo, mut hi, _) = best?;
    let mut t = 0.5 * (lo + hi);
    let g_lo = g(lo).0;
    for _ in 0..60 {
        let (v, dv, _) = g(t);
        if v == 0.0 {
            break;
        }
        if (v > 0.0) == (g_lo > 0.0) {
            lo = t;
        } else {
            hi = t;
        }
        let next = t - v / dv;
        t = if dv != 0.0 && next > lo.min(hi) && next < lo.max(hi) {
            next
        } else {
            0.5 * (lo + hi)
        };
        if (hi - lo).abs() <= f64::EPSILON * (1.0 + t.abs()) {
            break;
        }
    }
    Some(g(t).2)
}

/// The gradient in the foot's point `F` (at `uv` on `s`) of [`led_arc`]'s signed second leg,
/// the section of `s` from the seam's point `X` (at `x_uv` on the surface rolled off, `lead`)
/// to the foot (row PF5622). [`arc_slope`] from `X` reads it as `e / (e . t)` with `e = F - X`,
/// `t` the section's unit tangent at the foot: the chord's own direction, which at a foot on or
/// within the rounding of the seam (a rolled-on piece's first station is the run's at its
/// crossing) is no direction at all: `e = 0` gave a zero slope and a singular Jacobian, and a
/// chord of a few ulps one at random (F20 of hell.sc under `Proofs::Sample`: the piece rolled
/// onto the plane F2 at t 13.9305 was refused as `Undecided` with this Jacobian, built with the
/// one held fixed). The chord is read here from the section's two end tangents instead,
/// `m = t_X + t_F`, `t_X` the section's unit tangent at the seam (the faces meet smoothly
/// there, so the lead's tangent is `s`'s), forward away from the spine's point: the chord of a
/// circular arc bisects its end tangents (exact for a circle and a line, so for a plane; else
/// off by the change of the section's curvature over the leg), and the slope `m / (m . t_F)` is
/// the signed leg's, forward on both sides of the seam, continuous through it. Both tangents
/// must be read along one traversal (t2 1218zzA0: `t_F` sensed by its dot with `t_X` turned
/// back past a quarter turn, a plane rolled onto a unit cylinder at 1.58 rad stood 1.8e-3 off
/// its held length): `s`'s own section tangent `n x d` keeps its sense along the section (its
/// normal is continuous on `s`), so it is sensed once, at the seam's point `X` on `s`, against
/// the lead's forward tangent there, and `t_F` is that same field at the foot. `None` where a
/// jet is missing, `X` has no point on `s` near the foot's `uv`, the sense at the seam is
/// undetermined (`s`'s tangent there square to the lead's) or the section turns square to its
/// leg.
fn led_slope(
    lead: &Surface,
    x_uv: Point2,
    s: &Surface,
    uv: Point2,
    d: Vec3,
    (x, out): (Point3, Vec3),
) -> Option<Vec3> {
    // the section's unit tangent `n x d` on `surface` at `uv` (in the plane square to `d`), in
    // the sense of the surface's own normal
    let tangent = |surface: &Surface, uv: Point2| {
        let j = surface.jet::<1>(uv, ABOVE);
        let t = j.get(1, 0)?.cross(j.get(0, 1)?).cross(d);
        let len = t.length();
        let t = t * (1.0 / len);
        (len > 0.0 && vec_finite(t)).then_some(t)
    };
    let at_x = tangent(lead, x_uv)?;
    let at_x = if at_x.dot(out) < 0.0 { -at_x } else { at_x };
    // `s`'s own sense at the seam, read once against the lead's forward tangent there
    let mut budget = scx_num::budget::Budget::unlimited();
    let stop = scx_num::budget::Stop::new();
    let x_on_s = s.point_near(x, uv, &mut budget, &stop).ok()??;
    let sense = tangent(s, x_on_s)?.dot(at_x);
    if !(sense != 0.0 && sense.is_finite()) {
        return None;
    }
    let at_f = tangent(s, uv)? * sense.signum();
    let m = at_x + at_f;
    let mt = m.dot(at_f);
    let g = m * (1.0 / mt);
    (mt > 0.0 && vec_finite(g)).then_some(g)
}

/// [`held_at`] at the spine's parameter `t` (the middle of a series' span).
pub(super) fn held_near<T: Ring>(
    blend: &Blend,
    size: SizeAt<T>,
    t: f64,
    uv: [Point2; 2],
) -> Result<SizeAt<T>, usize> {
    if !matches!(size, SizeAt::Chords(..)) {
        return Ok(size);
    }
    let (c, d) = heading(blend, t);
    held_at(blend, size, t, c, d, uv)
}

/// `xs[k]`, or `or` past the end (never, for the four unknowns).
fn pick<T: Copy>(xs: &[T; 4], k: usize, or: T) -> T {
    xs.get(k).copied().unwrap_or(or)
}

fn finite<T: Ranged>(x: T) -> bool {
    let (lo, hi) = x.ends();
    lo.is_finite() && hi.is_finite()
}

fn vec_finite<T: Ranged>(v: Vec3<T>) -> bool {
    finite(v.x) && finite(v.y) && finite(v.z)
}

fn value_finite<T: Ranged>(v: &Value<T>) -> bool {
    v.f.iter().all(|&x| finite(x)) && v.columns.iter().flatten().all(|&x| finite(x))
}

/// A surface's jet at `uv` in `f64`, `None` where a partial is missing.
fn jet_at(s: &Surface, uv: Point2) -> Option<Jet<f64>> {
    let j = s.jet::<2>(uv, ABOVE);
    Some(Jet {
        p: j.get(0, 0)?,
        su: j.get(1, 0)?,
        sv: j.get(0, 1)?,
        suu: j.get(2, 0)?,
        suv: j.get(1, 1)?,
        svv: j.get(0, 2)?,
    })
}

/// How far feet are off a station, in the model's unit whatever the spine's speed (row `PF7364`):
/// the largest of the system's entries `f` there, each as a distance. [`system`] is as it
/// is solved: its plane's entry, `(F - c) . d`, is a distance times the length of `d`, and a
/// chord's entry, `(|F - c|^2 - h^2) / 2` in [`chords`], the distance `|F - c| - h` times the
/// mean of the two, `h` one of `radii` and not negative ([`other_root`]). Newton's steps are
/// free of both factors; a tolerance is not. Its stops watch the system's own entries. An
/// estimate, in `f64`. `None` where `d` has no direction (zero or not finite: no plane to be off)
/// or an entry's distance is not finite.
fn left(size: &Size, f: [f64; 4], radii: [f64; 2], d: Vec3) -> Option<f64> {
    let [f0, f1, f2, f3] = f;
    let [h1, h2] = radii;
    // over the largest component first: the squares of a very fast or slow `d` leave the range
    let most = d.x.abs().max(d.y.abs()).max(d.z.abs());
    if !(most > 0.0 && vec_finite(d)) {
        return None;
    }
    let rest = Vec3::new(d.x / most, d.y / most, d.z / most).length();
    let plane = |f: f64| f / most / rest;
    let chord = |f: f64, h: f64| {
        let sum = (h * h + 2.0 * f).max(0.0).sqrt() + h;
        // both lengths are zero: no distance between them
        if sum == 0.0 { 0.0 } else { 2.0 * f / sum }
    };
    let entries = if matches!(size, Size::Chords(_)) {
        [plane(f0), chord(f1, h1), plane(f2), chord(f3, h2)]
    } else {
        [f0, f1, f2, plane(f3)]
    };
    entries
        .iter()
        .all(|x| x.is_finite())
        .then(|| entries.iter().fold(0.0_f64, |m, x| m.max(x.abs())))
}

/// Whether feet solve a held chamfer's system by its other root (row `PF7364`): [`chords`] squares
/// the straight distance `h = d - L + |F - c|` each foot is held at ([`held_at`]), so `|F - c| = -h`
/// solves it too, and there the section's length `L` is `d + 2 |F - c|`, not the held `d`. `radii`
/// are the two `h`; no root of any other size.
fn other_root<T: Ranged>(size: &Size, radii: [T; 2]) -> bool {
    matches!(size, Size::Chords(_)) && radii.iter().any(|h| h.ends().0 < 0.0)
}

/// The pair of points of `x = [u1, v1, u2, v2]`.
fn uvs(x: [f64; 4]) -> [Point2; 2] {
    let [u1, v1, u2, v2] = x;
    [Point2::new(u1, v1), Point2::new(u2, v2)]
}

/// The feet at the parameters `uv` (no solve, so off the station's root too): each
/// support's point, its unit normal towards the ball, and its offset point and offset at
/// `t` (research 80, `BL52d`: the sections of a closing piece). `None` where a jet or the
/// spine's derivative is missing or a value is not finite.
pub(super) fn feet_at(blend: &Blend, t: f64, uv: [Point2; 2]) -> Option<Placed> {
    let [s1, s2] = blend.supports();
    let [u1, u2] = uv;
    let a = foot(&jet_at(s1.surface(), u1)?, s1.side().sign());
    let b = foot(&jet_at(s2.surface(), u2)?, s2.side().sign());
    let (c, d) = heading(blend, t);
    let held = held_at(blend, size_at(blend.size(), t), t, c, d, uv).ok()?;
    let v = system(&a, &b, held, c, d);
    let [c1, c2] = v.centres;
    let all = [a.p, b.p, a.m, b.m, c1, c2];
    (all.iter().all(|&x| vec_finite(x)) && v.radii.iter().all(|&r| finite(r))).then_some(Placed {
        p: [a.p, b.p],
        m: [a.m, b.m],
        centres: v.centres,
        radii: v.radii,
    })
}

/// The feet [`feet_at`] reads.
pub(super) struct Placed {
    /// The points.
    pub(super) p: [Vec3; 2],
    /// The unit normals towards the ball.
    pub(super) m: [Vec3; 2],
    /// The offset points.
    pub(super) centres: [Vec3; 2],
    /// The offsets.
    pub(super) radii: [f64; 2],
}

/// The station of `blend` at `t` (the parent module's docs), seeded at the rails.
pub(super) fn solve(blend: &Blend, t: f64) -> Result<Station, StationError> {
    let [s1, s2] = blend.supports();
    let [r1, r2] = [s1.rail().point(t), s2.rail().point(t)];
    solve_from(blend, t, [r1.x, r1.y, r2.x, r2.y])
}

/// [`solve`] as the pin's sampled fit solves a station (`blend::fillet_solver`, in `f64`):
/// Newton's root seeded at the rails, with no proof ([`feet_from`]). For the sampled arms
/// only, whose results are marked sampled by their own sites (row `PF3856`).
pub(super) fn sampled(blend: &Blend, t: f64) -> Result<FeetNear, StationError> {
    let [s1, s2] = blend.supports();
    let [r1, r2] = [s1.rail().point(t), s2.rail().point(t)];
    feet_from(blend, t, [r1.x, r1.y, r2.x, r2.y])
}

/// Newton's root of the station's system at `t`, started at the feet's parameters `start`;
/// `c` and `d` are the spine's point and derivative there.
fn root_near(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    (c, d): (Vec3, Vec3),
    settle: Settle,
) -> Result<[f64; 4], StationError> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    // row PF5145: a chamfer held from the edge reads its held distances at each iterate
    // ([`held_at`]); its Newton settles at its residual, as the pin's plane solve iterates (row
    // `PF3837`), not at the first step that does not shrink (a knot 1.3e-3 short of the root on
    // the leaning wall's run on past its end, when the Jacobian still held the distances fixed;
    // row PF5609 put their change in it, [`held_columns`])
    let settle = if matches!(size, Size::Chords(_)) {
        Settle::Residual
    } else {
        settle
    };
    let mut no_foot = None;
    let mut no_section = None;
    let Ok(root) = newton_until(start, settle, |x| {
        let mut feet = [None, None];
        let each = surfaces.iter().zip(signs).zip(uvs(x));
        for (k, (out, ((s, sign), uv))) in feet.iter_mut().zip(each).enumerate() {
            let f = jet_at(s, uv).map(|j| foot(&j, sign));
            match f {
                Some(f) if vec_finite(f.m) && vec_finite(f.mu) && vec_finite(f.mv) => {
                    *out = Some(f);
                }
                _ => {
                    no_foot = Some(k);
                    return Ok::<_, Infallible>(None);
                }
            }
        }
        let [Some(a), Some(b)] = feet else {
            return Ok(None);
        };
        let at = size_at(size, t);
        let SizeAt::Chords(d1, d2) = at else {
            let v = system(&a, &b, at, c, d);
            return Ok(value_finite(&v).then_some((v.f, v.columns)));
        };
        let [(short1, g1), (short2, g2)] = match held_lengths(blend, t, c, d, uvs(x)) {
            Ok(held) => held,
            Err(k) => {
                no_section = Some(k);
                return Ok(None);
            }
        };
        let (h1, h2) = (d1 - short1, d2 - short2);
        let mut v = system(&a, &b, SizeAt::Chords(h1, h2), c, d);
        held_columns(&mut v.columns, [(&a, h1, g1, 0), (&b, h2, g2, 2)], c);
        Ok(value_finite(&v).then_some((v.f, v.columns)))
    });
    if let Some(support) = no_foot {
        return Err(StationError::NoFoot { t, support });
    }
    if let Some(support) = no_section {
        return Err(StationError::NoSection { t, support });
    }
    root.ok_or(StationError::Undecided { t, residual: None })
}

/// The held distances' change with the feet in [`chords`]' Jacobian `columns` (row `PF5609`):
/// for each foot (its jet, its held distance `h = d - L + |e|`, `L`'s gradient `g` in the foot's
/// point and the foot's first unknown), the distance's row `(|e|^2 - h^2) / 2` gains
/// `-h dh = h (g - e / |e|) . dF` with `e = F - c`. Without it Newton held the distances fixed
/// over a step and diverged from starts 0.02 or more along the run.
fn held_columns(columns: &mut [[f64; 4]; 4], feet: [(&Foot<f64>, f64, Vec3, usize); 2], c: Vec3) {
    for (foot, h, g, k) in feet {
        let e = foot.p - c;
        let ee = e.dot(e);
        if ee == 0.0 {
            // the foot on the spine: `L` and `|e|` both start there, no change to add
            continue;
        }
        let w = (g - e * (1.0 / ee.sqrt())) * h;
        for (j, s) in [(k, foot.su), (k + 1, foot.sv)] {
            if let Some(entry) = columns.get_mut(j).and_then(|col| col.get_mut(k + 1)) {
                *entry += w.dot(s);
            }
        }
    }
}

/// The feet, the ball's centre and the system's value at the feet's parameters `x`.
fn value_at(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    c: Vec3,
    d: Vec3,
) -> Option<([Point3; 2], Point3, Value<f64>)> {
    let [s1, s2] = blend.supports();
    let [h1, h2] = uvs(x);
    let a = foot(&jet_at(s1.surface(), h1)?, s1.side().sign());
    let b = foot(&jet_at(s2.surface(), h2)?, s2.side().sign());
    let held = held_at(blend, size_at(blend.size(), t), t, c, d, [h1, h2]).ok()?;
    let v = system(&a, &b, held, c, d);
    let [v1, v2] = v.centres;
    let centre = Point3::ORIGIN + (v1 + v2) * 0.5;
    Some(([Point3::ORIGIN + a.p, Point3::ORIGIN + b.p], centre, v))
}

/// [`solve_from`] without its proof: the same root's feet and centre, and what is left of
/// the system there.
pub(super) fn feet_from(blend: &Blend, t: f64, start: [f64; 4]) -> Result<FeetNear, StationError> {
    feet_until(blend, t, start, Settle::Step)
}

/// [`feet_from`] with Newton run on while its system still falls ([`Settle::Residual`]), as
/// the pin's plane solve iterates to its residual (row `PF3837`): from a start where Newton's
/// second step is longer than its first it goes on toward the root, where [`feet_from`]
/// stops after one step.
pub(super) fn feet_settled_from(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
) -> Result<FeetNear, StationError> {
    feet_until(blend, t, start, Settle::Residual)
}

/// [`feet_from`], Newton settled by `settle`.
fn feet_until(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    settle: Settle,
) -> Result<FeetNear, StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let (c, d) = heading(blend, t);
    let x = root_near(blend, t, start, (c, d), settle)?;
    let undecided = StationError::Undecided { t, residual: None };
    let (feet, centre, v) = value_at(blend, t, x, c, d).ok_or(undecided)?;
    if !value_finite(&v) || other_root(blend.size(), v.radii) {
        return Err(undecided);
    }
    let residual = left(blend.size(), v.f, v.radii, d).ok_or(undecided)?;
    Ok(FeetNear {
        t,
        uv: uvs(x),
        feet,
        centre,
        offsets: v.radii,
        residual,
    })
}

/// The station of `blend` at `t`, Newton started at the feet's parameters `start`
/// (`u1, v1, u2, v2`) in place of the rails' points: the trace seeds each station from the
/// rail it is building (row BL6).
pub(super) fn solve_from(blend: &Blend, t: f64, start: [f64; 4]) -> Result<Station, StationError> {
    proved_from(blend, t, start, false).map(|(st, _)| st)
}

/// [`solve_from`], with what [`over_met`] at the station's own parameter, the spine read from
/// above, about the station's feet answers: the station's proof is that test, run on the
/// same boxes in the same order, so its box, region and Jacobian at the root are the ones
/// [`over_met`] would find, bit for bit; it refuses [`Miss::KnotLine`] where one of those
/// boxes met a NURBS support's interior knot line and [`Miss::NoBox`] where the system at the
/// root is not finite, as [`over_met`] does (row SD3, a rail knot read at a station the march
/// has just proved does not prove it again).
pub(super) fn solve_over(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
) -> Result<(Station, Result<Over, Miss>), StationError> {
    proved_from(blend, t, start, true).map(|(st, over)| (st, over.unwrap_or(Err(Miss::NoBox))))
}

// For the cylinder's rational arc let T = c Y - s X and N = T x Z.
// Its angle increases, so the signed normal is sign N / |N|.
// N x dN/dphi = (c² + s²) det(X,Y,Z) Z. Differentiate the unit
// normal as ((N x N') x N) / |N|³, then collect the coefficient of
// the rim tangent before multiplying by that tangent. This preserves
// cancellation at a focal radius without assuming an orthonormal frame.
fn offset_tangent(
    cylinder: &crate::Cylinder,
    near: f64,
    sign: f64,
    radius: Ivl,
    u: Ivl,
) -> Option<Vec3<Ivl>> {
    let arc = cylinder.arcs();
    let piece = arc.piece(near, Approach::Above);
    let (c, s) = arc.cos_sin(D1::u(u), piece);
    let speed = c.v * s.du - s.v * c.du;
    if !speed.is_finite() || speed.lo <= 0. {
        return None;
    }
    // cos_sin rotates the unit pair by one fixed rounded midpoint
    // pair on this arc. Its squared length is constant, not exactly 1.
    let (cm, sm) = arc.cos_sin(Ivl::from(u.mid()), piece);
    let rho2 = cm.sqr() + sm.sqr();
    let f = cylinder.axes();
    let [x, y, z] = [f.x, f.y, f.z].map(|v| v.map(Ivl::from));
    let (a, b) = (x.cross(z), y.cross(z));
    let one = Ivl::from(1.);
    let nn = rho2 + (a.dot(a) - one) * s.v.sqr() + (b.dot(b) - one) * c.v.sqr()
        - Ivl::from(2.) * a.dot(b) * s.v * c.v;
    if !nn.is_finite() || nn.lo <= 0. {
        return None;
    }
    let k = Ivl::from(sign) * radius * rho2 * x.dot(b) / (nn * nn.sqrt());
    let v = x * c.du + y * s.du;
    let axial = x.dot(z) * c.du + y.dot(z) * s.du;
    Some(v * (Ivl::from(cylinder.radius().mm()) + k * z.dot(z)) - z * (k * axial))
}

// A rail's step is sized from the natural interval Jacobian on a
// short probe. It must not grow because an individual stationary
// root can be proved more tightly. Refine only the inclusion test
// at a point, on a box whose natural Krawczyk image protrudes.
// A box that already certifies the station keeps exactly its image,
// including the enclosure used to predict the next rail step.
fn station_columns(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    lines: Lines,
    x: [f64; 4],
    y: [Ivl; 4],
    columns: &mut [[Ivl; 4]; 4],
) -> bool {
    let supports = blend.supports().each_ref();
    let surfaces = supports.map(Support::surface);
    if ts.lo != ts.hi || !surfaces.iter().any(|s| matches!(s, Surface::Cylinder(_))) {
        return false;
    }
    let SizeAt::Radii(ra, rb) = size_at(blend.size(), ts) else {
        return false;
    };
    let [h1, h2] = homes_on(x, lines);
    let (_, d) = heading_over(blend, ts, side);
    let signs = supports.map(|s| s.side().sign());
    let [u, _, s, _] = y;
    let mut changed = false;
    let [first, _, second, _] = columns;
    let args = [
        (surfaces[0], h1.at.x, signs[0], ra, u, first, true),
        (surfaces[1], h2.at.x, signs[1], rb, s, second, false),
    ];
    for (surface, near, sign, r, u, col, leading) in args {
        let Surface::Cylinder(c) = surface else {
            continue;
        };
        if u.lo == u.hi || sign * c.sense().sign() >= 0. {
            continue;
        }
        let Some(a) = offset_tangent(c, near, sign, r, u) else {
            continue;
        };
        let b = if leading {
            [a.x, a.y, a.z, a.dot(d)]
        } else {
            [-a.x, -a.y, -a.z, Ivl::from(0.)]
        };
        for (old, new) in col.iter_mut().zip(b) {
            if new.is_finite() {
                let lo = old.lo.max(new.lo);
                let hi = old.hi.min(new.hi);
                debug_assert!(lo <= hi, "offset tangent enclosures disagree");
                if lo <= hi && (lo > old.lo || hi < old.hi) {
                    changed = true;
                    *old = Ivl::new(lo, hi);
                }
            }
        }
    }
    changed
}

/// [`solve_from`]; where `read_over`, with [`solve_over`]'s answer.
fn proved_from(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    read_over: bool,
) -> Result<(Station, Option<Result<Over, Miss>>), StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();

    // the spine at t: in f64 for Newton, enclosed for the proof
    let (c, d) = heading(blend, t);
    let (ci, di) = heading_over(blend, Ivl::from(t), Approach::Above);

    let x = root_near(blend, t, start, (c, d), Settle::Step)?;

    // row PF5145: a chamfer held from the edge read at Newton's feet
    let at_t = held_at(blend, size_at(size, Ivl::from(t)), t, c, d, uvs(x))
        .map_err(|support| StationError::NoSection { t, support })?;
    // the proof: each support's patch homed at Newton's foot, enclosed over boxes
    let [h1, h2] = uvs(x);
    let (Some(p1), Some(p2)) = (s1.wall(h1, ABOVE), s2.wall(h2, ABOVE)) else {
        return Err(StationError::Undecided { t, residual: None });
    };
    // where `read_over`, whether every box the proof read lies in its supports' home pieces,
    // as [`over_met`]'s system asks of each box before it reads it
    let out_of_piece = OnceLock::new();
    let over = |y: [Ivl; 4]| -> Option<Value<Ivl>> {
        let [u1, v1, u2, v2] = y;
        if read_over && !(in_piece(surfaces[0], h1, u1, v1) && in_piece(surfaces[1], h2, u2, v2)) {
            out_of_piece.set(()).ok();
        }
        let a = foot(&p1.jet(u1, v1)?, signs[0]);
        let b = foot(&p2.jet(u2, v2)?, signs[1]);
        let v = system(&a, &b, at_t, ci, di);
        value_finite(&v).then_some(v)
    };
    let at_x = over(x.map(Ivl::from));
    if at_x.is_none() {
        // a support not enclosed at its foot is refused by its name, not as a root Newton
        // missed (read only on this refusal, so a proved station pays nothing for it)
        for (support, (patch, h)) in [(&p1, h1), (&p2, h2)].into_iter().enumerate() {
            if patch.jet(Ivl::from(h.x), Ivl::from(h.y)).is_none() {
                return Err(StationError::NotEnclosed { t, support });
            }
        }
    }
    if at_x.as_ref().is_some_and(|v| other_root(size, v.radii)) {
        return Err(StationError::Undecided { t, residual: None });
    }
    // the system's own entries, enclosed: a bound, in their units and not a distance
    let residual = at_x
        .as_ref()
        .map(|v| v.f.iter().fold(0.0_f64, |m, f| m.max(f.mag())));
    let undecided = StationError::Undecided { t, residual };
    let Some(c_inv) = point_columns(at_x.as_ref()).and_then(|j| j.inverse_of_columns()) else {
        return Err(undecided);
    };
    let Some(Value { f, .. }) = at_x else {
        return Err(undecided);
    };
    let Ok(proof) = krawczyk_region_refined(
        x,
        c_inv,
        |_| Ok::<_, Infallible>(Some(f)),
        |y| Ok(over(y).map(|v| v.columns)),
        |y, columns| {
            station_columns(
                blend,
                Ivl::from(t),
                Approach::Above,
                OFF_LINES,
                x,
                y,
                columns,
            )
        },
    );
    let Some(proof) = proof else {
        return Err(undecided);
    };

    // the value at Newton's root, and the bound over the proved box
    let Some((feet, centre, v)) = value_at(blend, t, x, c, d) else {
        return Err(undecided);
    };
    let Some((boxed, at_root)) = proved_points(&p1, &p2, signs, at_t, ci, di, proof.root) else {
        return Err(undecided);
    };
    let bound = [
        reach(boxed[0], centre),
        reach(boxed[1], centre),
        reach(boxed[2], feet[0]),
        reach(boxed[3], feet[1]),
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);
    let [r1, r2] = v.radii;
    if !(bound.is_finite() && r1.is_finite() && r2.is_finite()) {
        return Err(undecided);
    }
    let Some(residual) = left(size, v.f, v.radii, d) else {
        return Err(undecided);
    };
    let station = Station {
        t,
        uv: [h1, h2],
        feet,
        centre,
        radius: r1,
        offsets: [r1, r2],
        proved: proof.root,
        bound,
        residual,
    };
    // [`over_met`]'s ending: the system read once more at the root, in piece and finite
    let read = read_over.then(|| {
        let [u1, v1, u2, v2] = proof.root;
        if out_of_piece.get().is_some()
            || !in_piece(surfaces[0], h1, u1, v1)
            || !in_piece(surfaces[1], h2, u2, v2)
        {
            return Err(Miss::KnotLine);
        }
        if !value_finite(&at_root) {
            return Err(Miss::NoBox);
        }
        Ok(Over {
            root: proof.root,
            region: proof.region,
            columns: at_root.columns,
        })
    });
    Ok((station, read))
}

/// The spine's point at `t` and the direction its station's plane is square to there: `C'`,
/// or on a still end's span `D = C' / |t - t0|` ([`Blend::lead_at`], row `PF1246`), the same
/// plane read without the rounding `C'`'s direction carries near `t0`.
fn heading(blend: &Blend, t: f64) -> (Vec3, Vec3) {
    let sj = blend.spine().jet::<1>(t, Approach::Above);
    let d = match blend.lead_at(t) {
        Some(l) => l.jet::<1>(t).point - Point3::ORIGIN,
        None => pick1(&sj.d),
    };
    (sj.point - Point3::ORIGIN, d)
}

/// [`heading`] enclosed over `ts` ([`spine_over`]), `D` where a still end's span holds all
/// of `ts`.
fn heading_over(blend: &Blend, ts: Ivl, side: Approach) -> (Vec3<Ivl>, Vec3<Ivl>) {
    let si = spine_over::<1>(blend, ts, side);
    let ci = Vec3::new(si.point.x, si.point.y, si.point.z);
    let di = match blend.lead_over(ts) {
        Some(l) => {
            let p = l.over::<1>(ts, side).point;
            Vec3::new(p.x, p.y, p.z)
        }
        None => pick1(&si.d),
    };
    (ci, di)
}

/// The derivative of a first-order jet.
fn pick1<T: Copy>(d: &[Vec3<T>; 1]) -> Vec3<T> {
    let [d] = *d;
    d
}

/// The middles of the Jacobian enclosed at a point, the preconditioner's matrix.
fn point_columns(v: Option<&Value<Ivl>>) -> Option<[[f64; 4]; 4]> {
    v.map(|v| v.columns.map(|c| c.map(Ivl::mid)))
}

/// The two offset points and the two feet over the proved box `root`, each an enclosure
/// holding the exact one, and the system's value there.
fn proved_points(
    p1: &Wall<'_>,
    p2: &Wall<'_>,
    signs: [f64; 2],
    size: SizeAt<Ivl>,
    c: Vec3<Ivl>,
    d: Vec3<Ivl>,
    root: [Ivl; 4],
) -> Option<([Vec3<Ivl>; 4], Value<Ivl>)> {
    let [u1, v1, u2, v2] = root;
    let a = foot(&p1.jet(u1, v1)?, signs[0]);
    let b = foot(&p2.jet(u2, v2)?, signs[1]);
    let v = system(&a, &b, size, c, d);
    let [c1, c2] = v.centres;
    let out = [c1, c2, a.p, b.p];
    out.iter().all(|&x| vec_finite(x)).then_some((out, v))
}

/// Whether the station's system at the spine parameter `t` reads the spine the same from
/// below as from above: everywhere but at a knot of the spine where it turns, so a rail
/// knot read from below there may take [`solve_over`]'s answer, which reads it from above.
pub(super) fn reads_alike(blend: &Blend, t: f64) -> bool {
    let ts = Ivl::from(t);
    heading_over(blend, ts, Approach::Below) == heading_over(blend, ts, Approach::Above)
}

/// The feet's parameters over a run of spine parameters: a box proved to hold, for every
/// `t` in `ts`, the only root of the station's system in the box Krawczyk's test ran on,
/// and the system's Jacobian (columns) enclosed over that box and `ts`.
pub(super) struct Over {
    pub(super) root: [Ivl; 4],
    /// The box the test ran on: `root`'s system has no other root in it, for any `t` of the
    /// run, so a station proved inside it is on the run's branch.
    pub(super) region: [Ivl; 4],
    pub(super) columns: [[Ivl; 4]; 4],
}

/// The station's system over `ts` (an interval of spine parameters) about `x`, the feet's
/// parameters at a point of `ts` (a station's): Krawczyk's test with the spine enclosed
/// over `ts`, at a point that of the piece on `side` ([`spine_over`]), each support's patch
/// homed at `x`. `None` where the test fails, or where a NURBS support's knot line meets the
/// box (the home piece's polynomial would be read past its end).
pub(super) fn over(blend: &Blend, ts: Ivl, side: Approach, x: [f64; 4]) -> Option<Over> {
    over_met(blend, ts, side, x).ok()
}

/// Why [`over_met`] or [`over_box_met`] found no box: the cause a refusal names (research
/// 80, `BL8n` decision 5).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Miss {
    /// A box the test tried met a NURBS support's interior knot line.
    KnotLine,
    /// The test failed for another reason.
    NoBox,
}

/// [`over`], naming why it failed: [`Miss::KnotLine`] where a box the test tried met a
/// NURBS support's interior knot line (the test ends there, as on any box its system has
/// no enclosure for).
pub(super) fn over_met(blend: &Blend, ts: Ivl, side: Approach, x: [f64; 4]) -> Result<Over, Miss> {
    over_met_on(blend, ts, side, x, OFF_LINES)
}

/// [`over_met`] with the feet on `lines` read on their sides ([`homes_on`]).
pub(super) fn over_met_on(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Result<Over, Miss> {
    let value = system_over_on(blend, ts, side, x, lines).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = point_columns(Some(&at_x))
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let proof = krawczyk_region_refined(
        x,
        c_inv,
        |_| Ok(Some(at_x.f)),
        |y| Ok(value(y)?.map(|v| v.columns)),
        |y, columns| station_columns(blend, ts, side, lines, x, y, columns),
    )?
    .ok_or(Miss::NoBox)?;
    let columns = value(proof.root)?.ok_or(Miss::NoBox)?.columns;
    Ok(Over {
        root: proof.root,
        region: proof.region,
        columns,
    })
}

/// How far the exact feet of the station at `t` stand from Newton's feet `x`, proved: per
/// unknown an interval holding `foot - x`. Krawczyk's test ([`plus_c_times`] on
/// [`start_minus_y`]) in the feet's own offsets from `x`, each support's patch homed at `x`:
/// the box `x + [-r, r]` with `r` twice Newton's step at `x` (the system's value there
/// enclosed, so its residual and its evaluation's rounding both), widened at most
/// [`KRAWCZYK_STEPS`] times to twice the larger of a radius and `K`'s reach. The offsets
/// are never added back to `x`: a coordinate of `5e5` rounds each sum to `2^-34`, and the
/// test then needs a box sixteen of those wide, more than a foot standing `2^-30` (eight
/// units in its last place) inside a knot span (t2 1218zzDE, row PF5616), where the
/// offsets tell it from the knot to the system's own accuracy. [`over_met`]'s first box,
/// `1e-12 (1 + |x|)` wider, does not either. `None` where the test fails, or a box meets a
/// NURBS support's knot line (the home piece's polynomial would be read past its end): the
/// foot is then not told from that line.
///
/// Each foot is read on the piece `lines` holds it on, continued across that line (row
/// PF5616: [`super::Blend::feet_sides`] compares each piece's root with the knot).
pub(super) fn offsets_on(blend: &Blend, t: f64, x: [f64; 4], lines: Lines) -> Option<[Ivl; 4]> {
    let value = system_over_on(blend, Ivl::from(t), Approach::Above, x, lines)?;
    offsets_in(&value, x).map(|(k, _)| k)
}

/// The exact feet at the point `t`, the spine read from `side`, each foot on `lines` read
/// on its side: [`offsets_on`]'s offsets from Newton's `x` (one piece, no hull), added
/// back to `x` rounded outward, as an [`Over`] of the one parameter `t` (row PF5616, t2
/// 1218zzDV): `root` the box proved to hold the station's only root in `region` (the box the
/// test ran on), `columns` the system's Jacobian over `root`. What the one-sided derivative
/// of the station's equations ([`super::net::feet_coefficients_on`], `J x' = -F_t`) is read
/// from on the requested spine side and support pieces. `None` where the test fails, or a
/// box meets a knot line `lines` does not read the foot past.
pub(super) fn over_point(
    blend: &Blend,
    t: f64,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Option<Over> {
    let value = system_over_on(blend, Ivl::from(t), side, x, lines)?;
    let (k, radius) = offsets_in(&value, x)?;
    let root: [Ivl; 4] = core::array::from_fn(|i| Ivl::from(at(x, i)) + at_ivl(k, i));
    let region: [Ivl; 4] = core::array::from_fn(|i| {
        let r = radius.get(i).copied().unwrap_or(f64::INFINITY);
        Ivl::from(at(x, i)) + Ivl::new(-r, r)
    });
    let columns = value(root).ok()??.columns;
    Some(Over {
        root,
        region,
        columns,
    })
}

/// Krawczyk's test in the feet's offsets from `x` ([`offsets_on`]) on the system `value`:
/// the offsets' enclosure and the radius of the box the test proved it in.
fn offsets_in(value: &impl Fn([Ivl; 4]) -> Tried, x: [f64; 4]) -> Option<([Ivl; 4], [f64; 4])> {
    let here = value(x.map(Ivl::from)).ok()??;
    let c = point_columns(Some(&here))?.inverse_of_columns()?;
    // `-C f(x)`: Newton's step, enclosed
    let step = start_minus_y([Ivl::from(0.0); 4], &c, &here.f);
    if step.iter().all(|s| s.lo == 0.0 && s.hi == 0.0) {
        // the system is exactly zero at `x`: the feet are `x`
        return Some(([Ivl::from(0.0); 4], [0.0; 4]));
    }
    let mut radius: [f64; 4] = core::array::from_fn(|i| round_up(2.0 * at_ivl(step, i).mag()));
    for _ in 0..KRAWCZYK_STEPS {
        if radius.iter().any(|r| !r.is_finite()) {
            return None;
        }
        let delta: [Ivl; 4] = radius.map(|r| Ivl::new(-r, r));
        let y: [Ivl; 4] = core::array::from_fn(|i| Ivl::from(at(x, i)) + at_ivl(delta, i));
        let rows = rows_of(&value(y).ok()??.columns);
        let (cm, _) = contraction(&c, &rows);
        let k = plus_c_times(step, &cm, &delta);
        if k.iter().zip(&radius).all(|(k, &r)| -r < k.lo && k.hi < r) {
            return Some((k, radius));
        }
        for (r, ki) in radius.iter_mut().zip(&k) {
            *r = round_up(2.0 * ki.mag().max(*r));
        }
    }
    None
}

fn at_ivl(v: [Ivl; 4], i: usize) -> Ivl {
    v.get(i).copied().unwrap_or_else(Ivl::whole)
}

/// Where each foot of a station stands on a knot line of its NURBS support and which piece
/// it is read on there (the pin's `sm_FeetOnKnots`, row PF4559): per support, per axis
/// (`u`, `v`), the line's knot and the side, `None` off a line. [`OFF_LINES`] reads every
/// foot from its own piece, from above at a line, as [`in_piece`] does.
pub(super) type Lines = [[Option<(Approach, f64)>; 2]; 2];

/// [`Lines`] with no foot on a line.
pub(super) const OFF_LINES: Lines = [[None; 2]; 2];

/// A support's patch home: the point, the side its knot spans are taken from where it lies
/// on a knot line ([`Patch::at_from`]), and along which axes it stands on a line its piece
/// is read on past ([`breaks::leaves_piece_on`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Home {
    pub(super) at: Point2,
    pub(super) sides: [Approach; 2],
    pub(super) on_line: [bool; 2],
}

impl Home {
    /// The patch of `s` homed here, its corrected wall held ([`Support::wall`]).
    pub(super) fn patch(self, s: &Support) -> Option<Wall<'_>> {
        s.wall(self.at, self.sides)
    }

    /// Whether the box `u x v` lies in this home's piece of `s` ([`in_piece`]), read on past
    /// the line it stands on.
    pub(super) fn holds(self, s: &Surface, u: Ivl, v: Ivl) -> bool {
        !breaks::leaves_piece_on(s, self.at, Point2::new(u.lo, v.lo), self.on_line)
            && !breaks::leaves_piece_on(s, self.at, Point2::new(u.hi, v.hi), self.on_line)
    }
}

/// The two supports' homes for the feet's parameters `x`, each foot on a line of `lines`
/// moved onto it and read on its side.
pub(super) fn homes_on(x: [f64; 4], lines: Lines) -> [Home; 2] {
    let [p, q] = uvs(x);
    let [l1, l2] = lines;
    [(p, l1), (q, l2)].map(|(at, l)| {
        let [lu, lv] = l;
        let pick = |c: f64, line: Option<(Approach, f64)>| line.map_or(c, |(_, k)| k);
        let side = |line: Option<(Approach, f64)>| line.map_or(Approach::Above, |(a, _)| a);
        Home {
            at: Point2::new(pick(at.x, lu), pick(at.y, lv)),
            sides: [side(lu), side(lv)],
            on_line: [lu.is_some(), lv.is_some()],
        }
    })
}

/// How near a foot's coordinate stands to the knot `k` to stand on its line: the pin's
/// margin, `sm_FeetOnKnots`'s `1e-9 (1 + |k|)`.
pub(super) fn on_knot(k: f64) -> f64 {
    1.0e-9 * (1.0 + k.abs())
}

/// Which feet of the station `x` stand on a knot line of their support, and the side each is
/// read on (the pin's `sm_FeetOnKnots`, c5b6bb7): a coordinate within the pin's margin
/// `1e-9 (1 + |k|)` of an interior knot `k` where the support's partials to `order` differ on
/// the line's two sides (it is `C^(p - multiplicity)` there) is taken on the piece it moves
/// into as `t` grows (the sign of `rate`'s, the feet's derivative along `t`, read only where
/// some foot is on such a line), or with `approach` [`Approach::Below`] the one it comes
/// from. [`OFF_LINES`] where no foot is, or `rate` gives nothing.
pub(super) fn feet_on_lines(
    blend: &Blend,
    x: [f64; 4],
    approach: Approach,
    order: usize,
    rate: impl FnOnce() -> Option<[f64; 4]>,
) -> Lines {
    let mut on = Vec::new();
    for (s, support) in blend.supports().iter().enumerate() {
        let Surface::Nurbs(n) = support.surface() else {
            continue;
        };
        for (c, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
            let q = 2 * s + c;
            let Some(xq) = x.get(q).copied() else {
                continue;
            };
            let kv = n.knot_vector(axis);
            let dom = kv.domain();
            let all = kv.knots();
            let near = all
                .iter()
                .copied()
                .find(|&k| k > dom.min() && k < dom.max() && (xq - k).abs() <= on_knot(k));
            let Some(k) = near else {
                continue;
            };
            let mult = all.iter().filter(|&&kj| kj == k).count();
            if order + mult > kv.degree() {
                on.push((s, c, q, k));
            }
        }
    }
    if on.is_empty() {
        return OFF_LINES;
    }
    let Some(dx) = rate() else {
        return OFF_LINES;
    };
    let mut lines = OFF_LINES;
    for (s, c, q, k) in on {
        let up = (dx.get(q).copied().unwrap_or(0.0) >= 0.0) == (approach == Approach::Above);
        let side = if up { Approach::Above } else { Approach::Below };
        if let Some(slot) = lines.get_mut(s).and_then(|l| l.get_mut(c)) {
            *slot = Some((side, k));
        }
    }
    lines
}

/// Whether the box `u x v` lies in the piece of `s` that holds `home`: always for an
/// analytic kind (its home formula is a parametrisation of the whole surface, and the
/// station's system is geometric), within the home knot span for a NURBS surface. Past the
/// domain's end the end span's polynomial is the surface (research 80, `BL8n` decision 1, as
/// `BL7n`'s decision 2 reads a face across): a support continues there as an analytic
/// formula does, so a rail can be traced past a face that fills its patch and be seen to
/// leave it. Only an interior knot bounds a piece.
pub(super) fn in_piece(s: &Surface, home: Point2, u: Ivl, v: Ivl) -> bool {
    !breaks::leaves_piece(s, home, Point2::new(u.lo, v.lo))
        && !breaks::leaves_piece(s, home, Point2::new(u.hi, v.hi))
}

/// The farthest any point of the enclosure `b` lies from `p`, rounded up.
pub(super) fn reach(b: Vec3<Ivl>, p: Point3) -> f64 {
    let e = |i: Ivl, x: f64| {
        let d = i - Ivl::from(x);
        Ivl::from(d.mag())
    };
    Vec3::new(e(b.x, p.x), e(b.y, p.y), e(b.z, p.z)).norm().hi
}

/// The nearest any point of the enclosure `b` may lie to `p`, rounded down: every point of it
/// is at least this far off.
pub(super) fn clearance(b: Vec3<Ivl>, p: Point3) -> f64 {
    let e = |i: Ivl, x: f64| {
        let d = i - Ivl::from(x);
        Ivl::from(d.mig())
    };
    Vec3::new(e(b.x, p.x), e(b.y, p.y), e(b.z, p.z)).norm().lo
}

/// The system's value on a box: `Ok(None)` where it has no enclosure there, `Err` where the
/// box left a support's home piece.
type Tried = Result<Option<Value<Ivl>>, Miss>;

/// The spine's point and first `N` derivatives over `ts`: over an interval, those of every
/// piece it meets; at a point, the piece's on `side` (a NURBS spine's derivatives may jump at
/// a knot). The trace reads the spine past its ends where the round runs out past a vertex,
/// and its stations there are on the end piece continued, so an interval wholly past an end
/// takes the end piece continued too ([`scx_curve::Curve::enclose_derivs_continued`]). The
/// interval evaluator there is many times the continued piece's variation: row `PF1756`, a
/// twisted sweep's rational helical rim read up to 0.031 past an end of its 0.524 range,
/// where it is the whole line; row `PF1906`, a slot wall's fitted cubic edge on a spindle
/// read 0.02 past its end, where the second derivative's box was 34 wide (the third's 0.007)
/// and the rail's series there was unenclosed at every step size.
pub(super) fn spine_over<const N: usize>(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
) -> CurveJet<N, Ivl> {
    let spine = blend.spine();
    if ts.lo == ts.hi {
        spine.jet_over::<N>(ts, side)
    } else {
        spine.enclose_derivs_continued::<N>(ts)
    }
}

/// The station's system over `ts` about `x`, each support's patch homed at `x`: the
/// function [`over`] proves on, for [`over_box`] and [`contraction_over`].
fn system_over(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    x: [f64; 4],
) -> Option<impl Fn([Ivl; 4]) -> Tried + '_> {
    system_over_on(blend, ts, side, x, OFF_LINES)
}

/// The station's system's Jacobian (by columns) at the point `x` and `t`, the spine read from
/// `side`, the feet on `lines` read on their sides: `None` where it is not finite there.
pub(super) fn columns_at(
    blend: &Blend,
    t: f64,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Option<[[Ivl; 4]; 4]> {
    let value = system_over_on(blend, Ivl::from(t), side, x, lines)?;
    value(x.map(Ivl::from)).ok()?.map(|v| v.columns)
}

/// Newton's root, from the feet's parameters `x`, of the station's system as [`columns_at`]
/// reads it at a point (the supports' patches homed at `x`, `lines` read on their sides),
/// settled at its residual ([`Settle::Residual`]): the point the series about a point is
/// read at, a root of the same system the series solves (row PF5247). `None` where the
/// system is not finite on the way or Newton does not settle.
///
/// A station found by [`feet_from`] is a root of the system read through the supports' own
/// evaluation, which past a support's domain (a foot past the last knot of a closed loft's
/// sections, as at the seam of a round on a bent tube's end circle) is not the patch's
/// continued piece: there the two roots stood 3.6e-7 apart in `u` and the series read at
/// the first was off by 2e-4 of its size.
pub(super) fn point_root_on(
    blend: &Blend,
    t: f64,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Option<[f64; 4]> {
    let value = system_over_on(blend, Ivl::from(t), side, x, lines)?;
    newton_until(x, Settle::Residual, |y| {
        let v = value(y.map(Ivl::from)).ok().flatten();
        Ok::<_, Infallible>(v.map(|v| (v.f.map(Ivl::mid), v.columns.map(|c| c.map(Ivl::mid)))))
    })
    .ok()
    .flatten()
}

/// The feet at `t`, a station of the run `ov` was proved over about `x` (every foot in its own
/// piece), enclosed from one value of the system at `near`, moved into `ov`'s box: with `p` that
/// point, `C` the inverse of the middle of `ov`'s Jacobian `M` and `r` the root,
/// `r = p - C F(p) + (I - C M)(r - p)`, and `|r - p| <= |C F(p)| / (1 - q)` ([`solved`]).
/// `None` where `q` is not below 1 or the system has no value there.
pub(super) fn root_by(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    ov: &Over,
    near: [f64; 4],
) -> Option<[Ivl; 4]> {
    let p: [f64; 4] = core::array::from_fn(|i| {
        let r = at_ivl(ov.root, i);
        at(near, i).max(r.lo).min(r.hi)
    });
    let f = system_over(blend, Ivl::from(t), Approach::Below, x)?(p.map(Ivl::from))
        .ok()??
        .f;
    let c_inv = ov.columns.map(|c| c.map(Ivl::mid)).inverse_of_columns()?;
    let scales = foot_scales(&ov.columns)?;
    let (cm, _) = contraction(&c_inv, &rows_of(&ov.columns));
    let step = start_minus_y([Ivl::from(0.0); 4], &c_inv, &f);
    let by = solved(step, scaled_contraction(&cm, &scales), scales)?;
    let start = core::array::from_fn(|i| Ivl::from(at(p, i)) + at_ivl(step, i));
    let r = plus_c_times(start, &cm, &by.map(|b| Ivl::new(-b, b)));
    r.iter().all(|r| r.is_finite()).then_some(r)
}

/// A bound on each unknown of `d = step + E d`, `q` the norm of `E` that measures the unknowns
/// by `scales`: `|step| / (1 - q)` in it. `None` where `q` is not below 1.
fn solved(step: [Ivl; 4], q: f64, scales: [f64; 4]) -> Option<[f64; 4]> {
    if q.is_nan() || q >= 1.0 {
        return None;
    }
    let shares = core::array::from_fn(|i| {
        let d = scales.get(i).copied().unwrap_or(f64::NAN);
        (Ivl::from(at_ivl(step, i).mag()) / Ivl::from(d)).hi
    });
    let most = Ivl::from(greatest(shares)?) / (Ivl::from(1.0) - Ivl::from(q));
    Some(scales.map(|d| (most * Ivl::from(d)).hi))
}

/// Whether the station's system read on `pieces` (the lines, the point each foot's home is
/// taken at, and the box of its feet over `ts`; [`homes_on`]), each on its own side of the
/// lines and joined over them, is proved to have at most one root for each `t` of `ts` in the
/// hull of the boxes. The pieces' equations must agree on the lines.
///
/// Between two points of the hull the joined system changes by `M D`, `D` their difference and
/// `M` a mean of the pieces' Jacobians, so in the hull `M` of them all. With `C` the inverse of
/// its middle, `D = (I - C M) D` where the system has one value at both, and `D` is nought
/// where `I - C M` has a norm below one in the scale of [`foot_scales`]. `false` where that is
/// not proved, or the hull leaves the pieces.
pub(super) fn one_root(blend: &Blend, ts: Ivl, pieces: &[(Lines, [f64; 4], [Ivl; 4])]) -> bool {
    let proved = || -> Option<bool> {
        let (_, _, first) = pieces.first()?;
        let hull = (pieces.iter()).fold(*first, |h, (.., root)| {
            core::array::from_fn(|i| at_ivl(h, i).hull(at_ivl(*root, i)))
        });
        let mut all: Option<[[Ivl; 4]; 4]> = None;
        for (lines, x, _) in pieces {
            let columns = system_over_on(blend, ts, Approach::Above, *x, *lines)?(hull)
                .ok()??
                .columns;
            all = Some(match all {
                None => columns,
                Some(mut all) => {
                    for (a, c) in all.iter_mut().flatten().zip(columns.iter().flatten()) {
                        *a = a.hull(*c);
                    }
                    all
                }
            });
        }
        let columns = all?;
        let c_inv = columns.map(|c| c.map(Ivl::mid)).inverse_of_columns()?;
        let scales = foot_scales(&columns)?;
        let (cm, _) = contraction(&c_inv, &rows_of(&columns));
        Some(scaled_contraction(&cm, &scales) < 1.0)
    };
    proved().unwrap_or(false)
}

/// How far the ball moves, its centre and both feet, between two feet's parameters at the one
/// `t` of `ts`, each somewhere in its box: an upper bound in mm, the feet on `lines`
/// ([`homes_on`] at `x`). `None` where the boxes' hull leaves the pieces.
pub(super) fn moved_between(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    lines: Lines,
    [from, to]: [[Ivl; 4]; 2],
) -> Option<f64> {
    let hull: [Ivl; 4] = core::array::from_fn(|i| at_ivl(from, i).hull(at_ivl(to, i)));
    let columns = system_over_on(blend, ts, Approach::Above, x, lines)?(hull)
        .ok()??
        .columns;
    let by = core::array::from_fn(|i| (at_ivl(from, i) - at_ivl(to, i)).mag());
    moved_within(blend, x, lines, hull, &columns, by)
}

/// How far the centre and both feet move where the feet's parameters move by at most `by`
/// within `hull`, on whose pieces (`lines`, [`homes_on`] at `x`) `columns` is the system's
/// Jacobian: its first three rows are the offset points' partials. The two offset points are
/// one centre at a root, and at least one of them stays on one piece on the way, so the greater
/// of their moves bounds the centre's.
fn moved_within(
    blend: &Blend,
    x: [f64; 4],
    lines: Lines,
    hull: [Ivl; 4],
    columns: &[[Ivl; 4]; 4],
    by: [f64; 4],
) -> Option<f64> {
    let [s1, s2] = blend.supports();
    let [h1, h2] = homes_on(x, lines);
    let [u1, v1, u2, v2] = hull;
    let [b0, b1, b2, b3] = by.map(Ivl::from);
    let [c0, c1, c2, c3] = columns.map(|[x, y, z, _]| Vec3::new(x, y, z).norm());
    let a = h1.patch(s1)?.jet(u1, v1)?;
    let b = h2.patch(s2)?.jet(u2, v2)?;
    greatest([
        (c0 * b0 + c1 * b1).hi,
        (c2 * b2 + c3 * b3).hi,
        (a.su.norm() * b0 + a.sv.norm() * b1).hi,
        (b.su.norm() * b2 + b.sv.norm() * b3).hi,
    ])
}

/// How far the ball, its centre and both feet, stands on the corrected wall from where it
/// stands on the stored one ([`super::corrected`], row PF6407), at one `t` of `ts`: an upper
/// bound in mm, `ov` the box proved over `ts` about `x` on `lines`. It holds both walls' feet,
/// each support being read there widened to both. Nought where no point is moved.
///
/// Along the way from one wall to the other, `S + s (S* - S)` with `s` in `[0, 1]`, the
/// system at one point changes at the rate the dual numbers over `s` give: the point's move, and
/// the size times its normal's, whatever the size's kind. The feet's parameters `d` then have
/// `M d = -rate`, `M` a mean of the Jacobians in the box, and the centre and feet move by theirs
/// and by the wall's own.
pub(super) fn beside(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
    ov: &Over,
) -> Option<f64> {
    let [s1, s2] = blend.supports();
    let [h1, h2] = homes_on(x, lines);
    let [u1, v1, u2, v2] = ov.root;
    let (w1, w2) = (h1.patch(s1)?, h2.patch(s2)?);
    let (d1, d2) = (w1.apart(u1, v1).ok()?, w2.apart(u2, v2).ok()?);
    if d1.is_none() && d2.is_none() {
        return Some(0.0);
    }
    let zero = Ivl::from(0.0);
    let scalar = |v: Ivl, du: Ivl| D1 { v, du, dv: zero };
    let vector = |v: Vec3<Ivl>, d: Vec3<Ivl>| {
        Vec3::new(scalar(v.x, d.x), scalar(v.y, d.y), scalar(v.z, d.z))
    };
    let still = Vec3::new(zero, zero, zero);
    let on = |w: &Wall<'_>, d: Option<&Jet>, u: Ivl, v: Ivl, sign: f64| -> Option<Foot<D1<Ivl>>> {
        let j = w.jet(u, v)?;
        let rate = |of: fn(&Jet) -> Vec3<Ivl>| vector(of(&j), d.map_or(still, of));
        let j = Jet {
            p: rate(|j| j.p),
            su: rate(|j| j.su),
            sv: rate(|j| j.sv),
            suu: rate(|j| j.suu),
            suv: rate(|j| j.suv),
            svv: rate(|j| j.svv),
        };
        Some(foot(&j, sign))
    };
    let a = on(&w1, d1.as_ref(), u1, v1, s1.side().sign())?;
    let b = on(&w2, d2.as_ref(), u2, v2, s2.side().sign())?;
    let (cm, dm) = heading(blend, ts.mid());
    let held = held_at(blend, size_at(blend.size(), ts), ts.mid(), cm, dm, uvs(x)).ok()?;
    let fixed = |r: Ivl| scalar(r, zero);
    let held = match held {
        SizeAt::Radii(p, q) => SizeAt::Radii(fixed(p), fixed(q)),
        SizeAt::Chords(p, q) => SizeAt::Chords(fixed(p), fixed(q)),
        SizeAt::Setbacks(p, q) => SizeAt::Setbacks(fixed(p), fixed(q)),
        SizeAt::Width(p) => SizeAt::Width(fixed(p)),
    };
    let (c, d) = heading_over(blend, ts, side);
    let v = system(&a, &b, held, vector(c, still), vector(d, still));
    let c_inv = ov.columns.map(|c| c.map(Ivl::mid)).inverse_of_columns()?;
    let scales = foot_scales(&ov.columns)?;
    let (cm, _) = contraction(&c_inv, &rows_of(&ov.columns));
    let step = start_minus_y([zero; 4], &c_inv, &v.f.map(|f| f.du));
    let by = solved(step, scaled_contraction(&cm, &scales), scales)?;
    let along = moved_within(blend, x, lines, ov.root, &ov.columns, by)?;
    let [c1, c2] = v.centres;
    let own = greatest([c1, c2, a.p, b.p].map(|p| Vec3::new(p.x.du, p.y.du, p.z.du).norm().hi))?;
    let off = (Ivl::from(along) + Ivl::from(own)).hi;
    off.is_finite().then_some(off)
}

/// The greatest of four bounds; `None` where one is not finite.
fn greatest(v: [f64; 4]) -> Option<f64> {
    (v.iter().all(|x| x.is_finite())).then(|| v.into_iter().fold(0.0, f64::max))
}

/// [`system_over`] with the feet on `lines` read on their sides ([`homes_on`]).
fn system_over_on(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Option<impl Fn([Ivl; 4]) -> Tried + '_> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let (ci, di) = heading_over(blend, ts, side);
    let [h1, h2] = homes_on(x, lines);
    let (p1, p2) = (h1.patch(s1)?, h2.patch(s2)?);
    // row PF5145: a chamfer held from the edge read at the box's middle
    let (cm, dm) = heading(blend, ts.mid());
    let held = held_at(blend, size_at(size, ts), ts.mid(), cm, dm, uvs(x)).ok()?;
    Some(move |y: [Ivl; 4]| -> Tried {
        let [u1, v1, u2, v2] = y;
        if !(h1.holds(surfaces[0], u1, v1) && h2.holds(surfaces[1], u2, v2)) {
            return Err(Miss::KnotLine);
        }
        let (Some(a), Some(b)) = (p1.jet(u1, v1), p2.jet(u2, v2)) else {
            return Ok(None);
        };
        let v = system(&foot(&a, signs[0]), &foot(&b, signs[1]), held, ci, di);
        Ok(value_finite(&v).then_some(v))
    })
}

/// A bound on the two offset points' distance `|v1 - v2|` along a straight run of feet
/// (research 80, `BL52c`): the feet's parameters `mid + s d` for every `s` in `steps`, over
/// the spine run `ts`, each support's patch homed at `home`. `mid` encloses the run's middle
/// and `y` the whole run. The centred form along the run, `g(mid) + (J(y) d) steps` with
/// `g = v1 - v2`, keeps that every unknown moves with the same `s`: a box's own enclosure
/// would let each foot move apart and bound only by the box's width. The distance is zero
/// where the run holds a station, and bounds how far each of its pairs of feet stands from
/// a ball tangent to both supports. [`Miss::KnotLine`] where `y` leaves a home piece,
/// [`Miss::NoBox`] where the system has no enclosure there.
pub(super) fn gap_along(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    mid: [Ivl; 4],
    y: [Ivl; 4],
    d: [Ivl; 4],
    steps: Ivl,
) -> Result<f64, Miss> {
    let value = system_over(blend, ts, Approach::Above, home).ok_or(Miss::NoBox)?;
    let [c1, c2] = value(mid)?.ok_or(Miss::NoBox)?.centres;
    // past a home arc's end the surface's own parameter is not the arc's: the run is read on
    // the arc where its points are, and what they moved by is owed
    let mut read = y;
    let mut moved = [0.0_f64; 4];
    for ((r, m), h) in read
        .iter_mut()
        .zip(&mut moved)
        .zip(breaks::homes(blend, home))
    {
        if let Some(h) = h {
            let (x, _) = h.read(*r).ok_or(Miss::NoBox)?;
            *m = (Ivl::from(x.hi) - Ivl::from(r.hi))
                .hi
                .max((Ivl::from(r.lo) - Ivl::from(x.lo)).hi)
                .max(0.0);
            if x == *r {
                *m = 0.0;
            }
            *r = x;
        }
    }
    let columns = value(read)?.ok_or(Miss::NoBox)?.columns;
    let zero = Ivl::from(0.0);
    let mut slope = Vec3::new(zero, zero, zero);
    for (col, dk) in columns.iter().zip(d) {
        let [x, y, z, _] = *col;
        slope = slope + Vec3::new(x, y, z) * dk;
    }
    let mut gap = reach(c1 - c2 + slope * steps, Point3::ORIGIN);
    for (col, m) in columns.iter().zip(moved) {
        if m > 0.0 {
            let [x, y, z, _] = *col;
            gap = (Ivl::from(gap) + Vec3::new(x, y, z).norm() * Ivl::from(m)).hi;
        }
    }
    if gap.is_finite() {
        Ok(gap)
    } else {
        Err(Miss::NoBox)
    }
}

/// The box about `x` of radii `radius`.
fn boxed(x: [f64; 4], radius: [f64; 4]) -> [Ivl; 4] {
    core::array::from_fn(|i| {
        let (m, r) = (at(x, i), at(radius, i));
        Ivl::new(m - r, m + r)
    })
}

fn at(v: [f64; 4], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

/// The Jacobian's rows from its columns.
fn rows_of(columns: &[[Ivl; 4]; 4]) -> [[Ivl; 4]; 4] {
    core::array::from_fn(|r| {
        core::array::from_fn(|c| {
            columns
                .get(c)
                .and_then(|col| col.get(r))
                .copied()
                .unwrap_or_else(Ivl::whole)
        })
    })
}

/// [`over`] with the first box given: Krawczyk's test over `ts` on the box about `x` of
/// radii `radius`, widened (only the components where `K` pokes out, by the rule of
/// `krawczyk_region`'s second widening) for at most [`BOX_STEPS`] steps. A span knows the
/// box its feet sweep (its end stations' proved boxes), where Newton's step at its middle
/// does not: the step there is the Hermite middle's error, far smaller than the sweep, and
/// a search grown from it by 1.5 a step does not reach the sweep in its steps.
pub(super) fn over_box(blend: &Blend, ts: Ivl, x: [f64; 4], radius: [f64; 4]) -> Option<Over> {
    over_box_met(blend, ts, x, radius).ok()
}

/// Row `PF2590` (c): the ball's centre (the first support's offset point) enclosed at every
/// `t` of `ts` on the branch through `x`, with the box Krawczyk's test ran on (the system has
/// one root in it at each `t`); `None` where [`over_box`] does not prove the box.
pub(super) fn centre_over(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Option<(Vec3<Ivl>, [Ivl; 4])> {
    let (ov, centre) = box_and_centre(blend, ts, x, radius).ok()?;
    Some((centre, ov.region))
}

/// The station's system over `ts` on the box `y`, each support's patch homed at `home` (a
/// point of `y`), as the box test's answer about a box that need not be proved to hold a
/// root: `y` itself and the Jacobian enclosed over it. The series about it
/// ([`super::net::feet_coefficients`]) encloses the feet's rates at every point of `y` from
/// the jets over `y` alone. `None` where the system has no finite value on `y` or `y` leaves
/// a home piece.
pub(super) fn at_box(blend: &Blend, ts: Ivl, home: [f64; 4], y: [Ivl; 4]) -> Option<Over> {
    let value = system_over(blend, ts, Approach::Above, home)?;
    let columns = value(y).ok()??.columns;
    Some(Over {
        root: y,
        region: y,
        columns,
    })
}

/// [`over_box`], naming why it failed as [`over_met`] does.
pub(super) fn over_box_met(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Result<Over, Miss> {
    box_and_centre(blend, ts, x, radius).map(|(ov, _)| ov)
}

/// The final system evaluation at the enclosed root gives both the
/// Jacobian and the first support's offset point. Keep the point for
/// [`centre_over`] so it need not build and evaluate the same system again.
fn box_and_centre(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Result<(Over, Vec3<Ivl>), Miss> {
    let value = system_over(blend, ts, Approach::Above, x).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = point_columns(Some(&at_x))
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let start = centred_start(blend, ts, x, &c_inv, at_x.f).ok_or(Miss::NoBox)?;
    let mut radius = radius;
    for _ in 0..BOX_STEPS {
        if !radius.iter().all(|r| r.is_finite()) {
            return Err(Miss::NoBox);
        }
        let y = boxed(x, radius);
        let rows = rows_of(&value(y)?.ok_or(Miss::NoBox)?.columns);
        let (cm, _) = contraction(&c_inv, &rows);
        let delta: [Ivl; 4] = core::array::from_fn(|i| {
            y.get(i).copied().unwrap_or_else(Ivl::whole) - Ivl::from(at(x, i))
        });
        let k = plus_c_times(start, &cm, &delta);
        let out: [bool; 4] = core::array::from_fn(|i| match (k.get(i), y.get(i)) {
            (Some(a), Some(b)) => !(a.lo > b.lo && a.hi < b.hi),
            _ => true,
        });
        if !out.contains(&true) {
            let root: [Ivl; 4] = core::array::from_fn(|i| match (k.get(i), y.get(i)) {
                (Some(a), Some(b)) => Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi)),
                _ => Ivl::whole(),
            });
            let v = value(root)?.ok_or(Miss::NoBox)?;
            let [centre, _] = v.centres;
            let ov = Over {
                root,
                region: y,
                columns: v.columns,
            };
            return Ok((ov, centre));
        }
        for (i, r) in radius.iter_mut().enumerate() {
            if out.get(i) == Some(&true) {
                let (ki, m) = (k.get(i).copied().unwrap_or_else(Ivl::whole), at(x, i));
                let reach = (ki.lo - m).abs().max((ki.hi - m).abs());
                *r = 1.5 * reach.max(*r) + 1e-12 * (1.0 + m.abs());
            }
        }
    }
    Err(Miss::NoBox)
}

/// Krawczyk's first sum `x - C F(x, ts)` over the run `ts`, the tighter of two enclosures:
/// `F` with the spine enclosed over `ts` (`wide`), and the centred form
/// `F(x, t_m) + (C F_t(x, ts)) (ts - t_m)`, `t_m` the middle. The centred form multiplies
/// by the preconditioner before the run's width, so the feet's motion along the spine,
/// `-C F_t`, about the true rate, enters once; enclosing the spine's point and tangent over
/// the run apart loses that the two move together, and where the system is ill-conditioned
/// (a ball nearly as wide as the rim it rounds) `C` magnifies the loss many times.
fn centred_start(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    c_inv: &[[f64; 4]; 4],
    wide: [Ivl; 4],
) -> Option<[Ivl; 4]> {
    let mid = x.map(Ivl::from);
    let wide = start_minus_y(mid, c_inv, &wide);
    let tm = ts.mid();
    let at_mid = system_over(blend, Ivl::from(tm), Approach::Above, x)?(mid)
        .ok()??
        .f;
    let slope = super::net::system_slope(blend, ts, x)?;
    let dt = ts - Ivl::from(tm);
    let rate = start_minus_y([Ivl::from(0.0); 4], c_inv, &slope);
    let centred = start_minus_y(mid, c_inv, &at_mid);
    Some(core::array::from_fn(|i| {
        let get = |v: &[Ivl; 4]| v.get(i).copied().unwrap_or_else(Ivl::whole);
        let (w, c, r) = (get(&wide), get(&centred), get(&rate));
        let c = c + r * dt;
        let (lo, hi) = (w.lo.max(c.lo), w.hi.min(c.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { c }
    }))
}

/// Krawczyk's contraction `||I - C F'||` for the system over `ts` on the box about `x` of
/// radii `radius`, `C` the inverse of `F'` at `x`: below 1 where the test on that box can
/// pass. Two norms of it: the lesser of the rows' sums and the rows' sums with each unknown
/// measured as the distance it moves its foot ([`foot_scales`]), which does not depend on
/// the units the supports' parameters are in and whose growth sizes the trace's steps; and
/// the rows' sums alone.
/// [`Miss::KnotLine`] where the box met a NURBS support's interior knot line (research 80,
/// `BL45`).
pub(super) fn contraction_over(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
) -> Result<[f64; 2], Miss> {
    let value = system_over(blend, ts, Approach::Above, x).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?;
    let scales = at_x.as_ref().and_then(|v| foot_scales(&v.columns));
    let c_inv = point_columns(at_x.as_ref())
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let rows = rows_of(&value(boxed(x, radius))?.ok_or(Miss::NoBox)?.columns);
    let (cm, plain) = contraction(&c_inv, &rows);
    let q = scales.map_or(plain, |d| plain.min(scaled_contraction(&cm, &d)));
    if q.is_finite() {
        Ok([q, plain])
    } else {
        Err(Miss::NoBox)
    }
}

/// The weights of a norm that does not depend on the supports' parameters' units, as
/// [`scaled_contraction`] and [`scx_algo::krawczyk::radii_in`] take them (`|x|_d = max_i
/// |x_i| / d_i`): `d_i` is the reciprocal of how far unknown `i` moves its support's offset
/// point per unit, from the system's Jacobian by columns (its first three rows are the two
/// offset points' difference). `None` where one is not positive and finite.
pub(super) fn foot_scales(columns: &[[Ivl; 4]; 4]) -> Option<[f64; 4]> {
    let d = columns.map(|[x, y, z, _]| {
        let [x, y, z] = [x.mid(), y.mid(), z.mid()];
        1.0 / Vec3::new(x, y, z).length()
    });
    d.iter().all(|&v| v > 0.0 && v.is_finite()).then_some(d)
}

/// The steps [`over_box`] widens for, as `krawczyk_region`'s.
const BOX_STEPS: usize = 8;

// ------------------------------------------------------------------- across a knot line

impl KnotLine {
    /// The feet's unknown the line pins, of `u1, v1, u2, v2`.
    pub(super) fn index(self) -> usize {
        let d = match self.axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        2 * self.support + d
    }

    /// The feet's parameters from the pinned system's unknowns `y = [t, the other three]`:
    /// `t`, and the four with the knot put back in its place.
    fn feet<T: Copy>(self, y: [T; 4], knot: T) -> (T, [T; 4]) {
        let [t, a, b, c] = y;
        let x = match self.index() {
            0 => [knot, a, b, c],
            1 => [a, knot, b, c],
            2 => [a, b, knot, c],
            _ => [a, b, c, knot],
        };
        (t, x)
    }

    /// The pinned system's unknowns from `t` and the feet's parameters.
    fn unknowns<T: Copy>(self, t: T, x: [T; 4]) -> [T; 4] {
        let [a, b, c, d] = x;
        match self.index() {
            0 => [t, b, c, d],
            1 => [t, a, c, d],
            2 => [t, a, b, d],
            _ => [t, a, b, c],
        }
    }
}

/// A foot in the dual numbers over `t`, held fixed (its partials along `t` zero).
fn fixed(f: &Foot<Ivl>) -> Foot<D1<Ivl>> {
    let c = |v: Ivl| D1 {
        v,
        du: Ivl::from(0.0),
        dv: Ivl::from(0.0),
    };
    let l = |v: Vec3<Ivl>| Vec3::new(c(v.x), c(v.y), c(v.z));
    Foot {
        p: l(f.p),
        su: l(f.su),
        sv: l(f.sv),
        m: l(f.m),
        mu: l(f.mu),
        mv: l(f.mv),
    }
}

/// The unit normal of every surface between two pieces on their common knot line, `lo` and
/// `hi` the pieces' feet there and `hull` the normal of their jets' hull's foot: `hull`
/// narrowed to the arc between the pieces' normals. On the line the pieces share their
/// point and their partials along it, so the blend `S_θ` of the two has the normal
/// `(1 - θ) n_lo + θ n_hi`, whose unit vector lies on the arc from `m_lo` to `m_hi`: within
/// `1 - cos(δ / 2)` of the chord between them, `δ` the angle between, and so within the
/// componentwise hull of the two widened by that much. The hull of the jets alone loses
/// that the normal only turns: the cross-boundary partial's length differs between the
/// pieces (a `C0` knot line), and normalising its hull spreads the normal by the relative
/// difference.
fn crease_normal(lo: &Foot<Ivl>, hi: &Foot<Ivl>, hull: Vec3<Ivl>) -> Vec3<Ivl> {
    let cos = lo.m.dot(hi.m).lo.min(1.0);
    // 1 - cos(δ/2) = 1 - sqrt((1 + cos δ) / 2), rounded up
    let half = (Ivl::from(1.0) + Ivl::from(cos)) / Ivl::from(2.0);
    let bulge = (Ivl::from(1.0) - half.sqrt()).hi.max(0.0);
    let arc = |a: Ivl, b: Ivl, h: Ivl| {
        let w = a.hull(b);
        let (lo, hi) = (
            round_down(w.lo - bulge).max(h.lo),
            round_up(w.hi + bulge).min(h.hi),
        );
        if lo <= hi { Ivl::new(lo, hi) } else { h }
    };
    Vec3::new(
        arc(lo.m.x, hi.m.x, hull.x),
        arc(lo.m.y, hi.m.y, hull.y),
        arc(lo.m.z, hi.m.z, hull.z),
    )
}

/// The pinned system's value and Jacobian (by columns: `t`, then the three free feet's
/// parameters) on the box `y`, the line's support enclosed by the hull of its two pieces'
/// jets there: `Ok(None)` where it has no enclosure, `Err` where the box leaves a piece
/// along another line.
type PinnedTried = Result<Option<([Ivl; 4], [[Ivl; 4]; 4])>, Miss>;

/// The pinned system of `blend` across `line`, each support's patch homed at `x` (the
/// pinned support's at both pieces): the function [`pinned_over`] proves on.
fn pinned_system(
    blend: &Blend,
    line: KnotLine,
    x: [f64; 4],
) -> Option<impl Fn([Ivl; 4]) -> PinnedTried + '_> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let homes = uvs(x);
    let below = |s: usize| -> [Approach; 2] {
        match (s == line.support, line.axis) {
            (false, _) => ABOVE,
            (true, ParamAxis::U) => [Approach::Below, Approach::Above],
            (true, ParamAxis::V) => [Approach::Above, Approach::Below],
        }
    };
    let patch = |s: usize, sides| blend.supports().get(s)?.wall(*homes.get(s)?, sides);
    let lo = [patch(0, below(0))?, patch(1, below(1))?];
    let hi = [patch(0, ABOVE)?, patch(1, ABOVE)?];
    let free: [usize; 3] = match line.index() {
        0 => [1, 2, 3],
        1 => [0, 2, 3],
        2 => [0, 1, 3],
        _ => [0, 1, 2],
    };
    Some(move |y: [Ivl; 4]| -> PinnedTried {
        let (t, xs) = line.feet(y, Ivl::from(line.knot));
        let [h1, h2] = homes;
        let [u1, v1, u2, v2] = xs;
        if !(in_piece(surfaces[0], h1, u1, v1) && in_piece(surfaces[1], h2, u2, v2)) {
            return Err(Miss::KnotLine);
        }
        let foot_of = |s: usize, u, v| -> Option<Foot<Ivl>> {
            let sign = *signs.get(s)?;
            let h = hi.get(s)?.jet(u, v)?;
            if s != line.support {
                return Some(foot(&h, sign));
            }
            let l = lo.get(s)?.jet(u, v)?;
            let mut f = foot(&l.hull(&h), sign);
            f.m = crease_normal(&foot(&l, sign), &foot(&h, sign), f.m);
            Some(f)
        };
        let (Some(a), Some(b)) = (foot_of(0, u1, v1), foot_of(1, u2, v2)) else {
            return Ok(None);
        };
        let sj = blend.spine().enclose_derivs_over::<2>(t);
        // the plane's direction and its rate: C' and C'', or D and D' on a still end's span
        let [d0, d1] = match blend.lead_over(t) {
            Some(l) => {
                let lj = l.over::<1>(t, Approach::Above);
                let [d1] = lj.d;
                [Vec3::new(lj.point.x, lj.point.y, lj.point.z), d1]
            }
            None => sj.d,
        };
        let c0 = sj.d[0];
        let dual = |v: Ivl, d: Ivl| D1 {
            v,
            du: d,
            dv: Ivl::from(0.0),
        };
        let c = Vec3::new(
            dual(sj.point.x, c0.x),
            dual(sj.point.y, c0.y),
            dual(sj.point.z, c0.z),
        );
        let d = Vec3::new(dual(d0.x, d1.x), dual(d0.y, d1.y), dual(d0.z, d1.z));
        // row PF5145: a chamfer held from the edge read at the knot line's feet
        let (cm, dm) = heading(blend, t.mid());
        let Ok(held) = held_at(blend, size_at(size, D1::u(t)), t.mid(), cm, dm, homes) else {
            return Ok(None);
        };
        let v = system(&fixed(&a), &fixed(&b), held, c, d);
        let f = v.f.map(|x| x.v);
        let tcol = v.f.map(|x| x.du);
        let col = |k: usize| -> [Ivl; 4] {
            v.columns
                .get(k)
                .map_or([Ivl::whole(); 4], |c| c.map(|x| x.v))
        };
        let [i, j, k] = free;
        let columns = [tcol, col(i), col(j), col(k)];
        let ok = f
            .iter()
            .chain(columns.iter().flatten())
            .all(|x| x.is_finite());
        Ok(ok.then_some((f, columns)))
    })
}

/// Every station of every surface between `line`'s two pieces (each continued past the
/// line, and the crease between them) at a `t` of `ts` whose feet's parameters lie in `x`:
/// the feet, their unit normals towards the ball, the centre and the first radius, as the
/// net's sections read them, enclosed (the centre and radius whole for setbacks, whose
/// chord reads only the feet). The line's support is read through the hull of its
/// pieces' jets with [`crease_normal`]'s normal, as [`pinned_system`] reads it on the line.
/// `None` where an enclosure is not finite or the box leaves a piece along another line.
pub(super) fn crossing_feet(
    blend: &Blend,
    line: KnotLine,
    ts: Ivl,
    x: [Ivl; 4],
) -> Option<CrossingFeet> {
    let [s1, s2] = blend.supports();
    let signs = [s1.side().sign(), s2.side().sign()];
    let homes = uvs(x.map(Ivl::mid));
    let mut boxes = [[Ivl::from(0.0); 2]; 2];
    let mut feet = Vec::with_capacity(2);
    for (s, ((support, sign), home)) in blend.supports().iter().zip(signs).zip(homes).enumerate() {
        let surface = support.surface();
        let (u, v) = (*x.get(2 * s)?, *x.get(2 * s + 1)?);
        *boxes.get_mut(s)? = [u, v];
        if s != line.support {
            if !in_piece(surface, home, u, v) {
                return None;
            }
            let h = support.wall(home, ABOVE)?.jet(u, v)?;
            feet.push((h.p, foot(&h, sign).m));
            continue;
        }
        // the box straddles the line: each side of it within its own piece
        let k = line.knot;
        let (across, sides) = match line.axis {
            ParamAxis::U => (u, [Approach::Below, Approach::Above]),
            ParamAxis::V => (v, [Approach::Above, Approach::Below]),
        };
        let at = match line.axis {
            ParamAxis::U => Point2::new(k, home.y),
            ParamAxis::V => Point2::new(home.x, k),
        };
        let part = |lo: f64, hi: f64| -> bool {
            let side = Ivl::new(lo, hi);
            let h = 0.5 * (lo + hi);
            match line.axis {
                ParamAxis::U => in_piece(surface, Point2::new(h, home.y), side, v),
                ParamAxis::V => in_piece(surface, Point2::new(home.x, h), u, side),
            }
        };
        let below_ok = across.lo >= k || part(across.lo, k);
        let above_ok = part(k, across.hi.max(k));
        if !(below_ok && above_ok) {
            return None;
        }
        let l = support.wall(at, sides)?.jet(u, v)?;
        let h = support.wall(at, ABOVE)?.jet(u, v)?;
        let both = l.hull(&h);
        let m = crease_normal(&foot(&l, sign), &foot(&h, sign), foot(&both, sign).m);
        feet.push((both.p, m));
    }
    let [(p1, m1), (p2, m2)] = <[(Vec3<Ivl>, Vec3<Ivl>); 2]>::try_from(feet).ok()?;
    // the centre off the first foot (a chamfer's chord reads only the feet)
    let r = match size_at(blend.size(), ts) {
        SizeAt::Radii(r1, _) => r1,
        SizeAt::Width(w) => {
            let g = m1 - m2;
            w / g.dot(g).sqrt()
        }
        SizeAt::Setbacks(..) | SizeAt::Chords(..) => Ivl::whole(),
    };
    let c = p1 + m1 * r;
    let out = CrossingFeet {
        f: [p1, p2],
        m: [m1, m2],
        c,
        r,
    };
    let fin = |v: Vec3<Ivl>| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    out.f.iter().chain(&out.m).all(|v| fin(*v)).then_some(out)
}

/// [`crossing_feet`]'s enclosures.
pub(super) struct CrossingFeet {
    pub(super) f: [Vec3<Ivl>; 2],
    pub(super) m: [Vec3<Ivl>; 2],
    pub(super) c: Vec3<Ivl>,
    pub(super) r: Ivl,
}

/// The crossing of `line` by the rails, from the station at `t` with feet's parameters `x`
/// near it: Newton's root of the pinned system's middles, then Krawczyk's test about it on
/// the hull system ([`KnotCrossing`]). [`Miss::KnotLine`] where a box met another knot line.
pub(super) fn pinned_over(
    blend: &Blend,
    line: KnotLine,
    t: f64,
    x: [f64; 4],
) -> Result<KnotCrossing, Miss> {
    let (_, mut xk) = line.feet(line.unknowns(t, x), line.knot);
    let value = pinned_system(blend, line, xk).ok_or(Miss::NoBox)?;
    let mids = |y: [f64; 4]| -> Result<Linearised4, Miss> {
        Ok(value(y.map(Ivl::from))?.map(|(f, c)| (f.map(Ivl::mid), c.map(|k| k.map(Ivl::mid)))))
    };
    let mid = newton(line.unknowns(t, xk), mids)?.ok_or(Miss::NoBox)?;
    let (_, x_mid) = line.feet(mid, line.knot);
    xk = x_mid;
    let value = pinned_system(blend, line, xk).ok_or(Miss::NoBox)?;
    let (_, cols) = value(mid.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = cols
        .map(|k| k.map(Ivl::mid))
        .inverse_of_columns()
        .ok_or(Miss::NoBox)?;
    let proof = krawczyk_region(
        mid,
        c_inv,
        |y| Ok(value(y)?.map(|(f, _)| f)),
        |y| Ok(value(y)?.map(|(_, c)| c)),
    )?
    .ok_or(Miss::NoBox)?;
    let (t, x) = line.feet(proof.root, Ivl::from(line.knot));
    Ok(KnotCrossing { t, x })
}

type Linearised4 = Option<([f64; 4], [[f64; 4]; 4])>;

#[cfg(test)]
mod tests;

/// The feet over a run of spine parameters, as series in `t` to the first derivative
/// ([`super::net::Ser`], each coefficient enclosing its value at every `t` of the run): the
/// points, the unit normals towards the ball, the offset points and the offsets, read at the
/// feet's parameters `uv` (each an enclosure over the run, `duv` their derivatives along `t`),
/// each support's patch homed at `home`, a foot on a knot line of `lines` read on its side
/// (row PF5223: a closing piece's sections over a cell of its net, [`feet_at`] over a run).
/// The spine's point and derivative enter as enclosures only, so a chord's offset points
/// (the spine's point) have no derivative. `None` where `uv` leaves a home piece or a jet is
/// missing.
pub(super) fn feet_over_run(
    blend: &Blend,
    ts: Ivl,
    uv: [Ivl; 4],
    duv: [Ivl; 4],
    home: [f64; 4],
    lines: Lines,
) -> Option<SerFeet> {
    use super::net::Ser;
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let [h1, h2] = homes_on(home, lines);
    let [u1, v1, u2, v2] = uv;
    if !(h1.holds(surfaces[0], u1, v1) && h2.holds(surfaces[1], u2, v2)) {
        return None;
    }
    let a = foot(&h1.patch(s1)?.jet(u1, v1)?, s1.side().sign());
    let b = foot(&h2.patch(s2)?.jet(u2, v2)?, s2.side().sign());
    let zero = Ivl::from(0.0);
    let ser = |x: Ivl, d: Ivl| {
        let mut c = [zero; super::net::K];
        c[0] = x;
        c[1] = d;
        Ser::of(c).to_order(2)
    };
    // a value only, its derivative not held
    let flat = |v: Vec3<Ivl>| {
        let f = |x: Ivl| Ser::constant(x).to_order(1);
        Vec3::new(f(v.x), f(v.y), f(v.z))
    };
    let moved = |x: Vec3<Ivl>, du: Vec3<Ivl>, dv: Vec3<Ivl>, (pu, pv): (Ivl, Ivl)| {
        let d = du * pu + dv * pv;
        Vec3::new(ser(x.x, d.x), ser(x.y, d.y), ser(x.z, d.z))
    };
    let [du1, dv1, du2, dv2] = duv;
    let lift = |f: &Foot<Ivl>, rate: (Ivl, Ivl)| Foot {
        p: moved(f.p, f.su, f.sv, rate),
        su: flat(f.su),
        sv: flat(f.sv),
        m: moved(f.m, f.mu, f.mv, rate),
        mu: flat(f.mu),
        mv: flat(f.mv),
    };
    let (fa, fb) = (lift(&a, (du1, dv1)), lift(&b, (du2, dv2)));
    let (ci, di) = heading_over(blend, ts, Approach::Above);
    let t = ser(ts, Ivl::from(1.0));
    let v = system(&fa, &fb, size_at(blend.size(), t), flat(ci), flat(di));
    Some(SerFeet {
        p: [fa.p, fb.p],
        m: [fa.m, fb.m],
        centres: v.centres,
        radii: v.radii,
    })
}

/// The feet [`feet_over_run`] reads, as series in `t`.
pub(super) struct SerFeet {
    /// The points.
    pub(super) p: [Vec3<super::net::Ser>; 2],
    /// The unit normals towards the ball.
    pub(super) m: [Vec3<super::net::Ser>; 2],
    /// The offset points.
    pub(super) centres: [Vec3<super::net::Ser>; 2],
    /// The offsets.
    pub(super) radii: [super::net::Ser; 2],
}
