// Written for solidcorex. Apache-2.0.
//! The station's system and its certified solve (the parent module's docs).

use core::convert::Infallible;
use std::sync::OnceLock;

use scx_algo::krawczyk::{
    Invert, KRAWCZYK_STEPS, Settle, contraction, krawczyk_region, krawczyk_region_refined, newton,
    newton_in_systems, newton_until, plus_c_times, scaled_contraction, start_minus_y,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::CurveJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::breaks;
use super::corrected::Wall;
use super::rail::{KnotCrossing, KnotLine};
use super::{Blend, ChordError, FeetNear, Measure, Size, Station, StationError, Support};
use crate::patch::{Jet, Patch};
use crate::procedural::Definition;
use crate::procedural::dual::D1;
use crate::{Surface, SurfaceError};

mod chord;
mod cover;

use cover::WALKED;

/// Both directions' pieces from above: a foot on a knot line takes the piece above it, as
/// [`Patch::at`] picks its home.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One support's foot: its point, its partials, the unit normal towards the ball and that
/// normal's partials.
pub(super) struct Foot<T> {
    pub(super) p: Vec3<T>,
    su: Vec3<T>,
    sv: Vec3<T>,
    pub(super) m: Vec3<T>,
    mu: Vec3<T>,
    mv: Vec3<T>,
}

/// The foot of the jet `j`, the ball on the side `sign` of it: `m = sign n / |n|` with
/// `n = S_u x S_v`, and `m_u = sign (n_u - n (n . n_u) / (n . n)) / |n|`, likewise in `v`.
pub(super) fn foot<T: Trig>(j: &Jet<T>, sign: f64) -> Foot<T> {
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
    /// A held chamfer limited by the wedge (row `PF5703`, Brett's ruling D75): the asked
    /// distances `d` held at a common fraction, as far as the chord stays clear of the faces,
    /// foot `bind`'s tangent plane through the other foot ([`held_at`]). `short` is each
    /// section's length past the foot's straight distance, as [`SizeAt::Chords`] subtracts it.
    Tapered {
        /// The asked distances along support 1 and support 2.
        d: [T; 2],
        /// Each section's length to its foot less the foot's straight distance.
        short: [T; 2],
        /// The foot whose tangent plane holds the chord.
        bind: usize,
    },
    /// A chamfer's distance and angle held at the station ([`Size::Angled`], [`angled`]).
    Angled {
        /// The straight distance of foot `on` from the spine's point.
        d: T,
        /// The angle's cosine.
        cos: T,
        /// Its sine, negative where the heading by foot `on`'s normal runs away from the edge.
        sin: T,
        /// The foot the distance and the angle are held at.
        on: usize,
    },
}

/// Which of a held chamfer's two systems a read solves (row `PF5703`, the coordinator's 12-19
/// ruling (a)): the distances' ([`SizeAt::Chords`]) or the taper's ([`SizeAt::Tapered`]). A
/// station's Newton picks at each iterate ([`Held::Read`], [`taper_bind`]); its root then names
/// the system it solves, which the knot carries ([`super::RailKnot`]) and every box and series
/// read about it uses ([`Over::held`]), so a read away from the root (a span's middle, a box
/// grown about it) never re-picks the other system there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Held {
    /// Picked at the feet read ([`taper_bind`]); any size other than a held chamfer's.
    Read,
    /// The distances' equations.
    Chords,
    /// The taper's, the chord on foot `bind`'s face.
    Tapered(usize),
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
        Size::Angled {
            distance,
            angle,
            on,
        } => {
            let (sin, cos) = scx_num::fmath::sin_cos(angle);
            SizeAt::Angled {
                d: T::lift(distance.mm()),
                cos: T::lift(cos),
                sin: T::lift(sin),
                on,
            }
        }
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
    if let SizeAt::Tapered { d: ds, short, bind } = size {
        return tapered(a, b, ds, short, bind, c, d);
    }
    if let SizeAt::Angled {
        d: ask,
        cos,
        sin,
        on,
    } = size
    {
        return angled(a, b, (ask, cos, sin), on, c, d);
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
        // the feet alone ([`chords`], [`tapered`], [`angled`], above)
        SizeAt::Chords(..) | SizeAt::Tapered { .. } | SizeAt::Angled { .. } => {
            (zero, zero, [zero; 4], [zero; 4])
        }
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

/// The station's system of a chamfer held by a distance and an angle ([`Size::Angled`], row
/// `PF9077`): each foot `F_k` in the station's plane, `(F_k - c) . D = 0`; foot `on` `ask` from
/// `c`, as in [`chords`]; and the chord `C` from it to the other foot at the angle `a` to its
/// section's tangent, `C . (sin a (D x m) / |D| - cos a m) = 0`. With `m` the foot's unit normal
/// towards the wedge, `D x m` runs along the section (`sin` carries the sign that points it to
/// the edge), as long as `|D|` times `m`'s part in the plane, so in the plane the row is the
/// chord's part across the angle's line whatever `m`'s part along `D`. The row of the other
/// foot holds the angle, so each distance's row stays its own foot's. The offset points are the
/// spine's point; the offsets, `ask` and the other foot's straight distance, are read by no
/// row.
fn angled<T: Trig>(
    a: &Foot<T>,
    b: &Foot<T>,
    (ask, cos, sin): (T, T, T),
    on: usize,
    c: Vec3<T>,
    d: Vec3<T>,
) -> Value<T> {
    let zero = T::lift(0.0);
    let half = T::lift(0.5);
    let (own, far) = if on == 0 { (a, b) } else { (b, a) };
    let (e, g) = (own.p - c, far.p - c);
    let chord = far.p - own.p;
    let across = sin / d.dot(d).sqrt();
    let turned = |m: Vec3<T>| d.cross(m) * across - m * cos;
    let line = turned(own.m);
    let length = (e.dot(e) - ask * ask) * half;
    let angle = chord.dot(line);
    // each foot's columns: its plane row, its distance's and the angle's
    let near = [(own.su, own.mu), (own.sv, own.mv)]
        .map(|(s, m)| (s.dot(d), e.dot(s), chord.dot(turned(m)) - s.dot(line)));
    let past = [far.su, far.sv].map(|s| (s.dot(d), zero, s.dot(line)));
    let (f, columns) = if on == 0 {
        (
            [e.dot(d), length, g.dot(d), angle],
            [
                near.map(|(p, l, q)| [p, l, zero, q]),
                past.map(|(p, l, q)| [zero, l, p, q]),
            ],
        )
    } else {
        (
            [g.dot(d), angle, e.dot(d), length],
            [
                past.map(|(p, l, q)| [p, q, zero, l]),
                near.map(|(p, l, q)| [zero, q, p, l]),
            ],
        )
    };
    let [[c0, c1], [c2, c3]] = columns;
    let reach = g.dot(g).sqrt();
    Value {
        f,
        columns: [c0, c1, c2, c3],
        centres: [c, c],
        radii: if on == 0 { [ask, reach] } else { [reach, ask] },
    }
}

/// The station's system of a held chamfer limited by the wedge ([`SizeAt::Tapered`], row
/// `PF5703`): each foot `F_k` in the station's plane, `(F_k - c) . D = 0`; the feet's section
/// lengths `L_k = |F_k - c| + short_k` one fraction of the asked distances,
/// `L_1 d_2 - L_2 d_1 = 0`; and the chord touching foot `bind`'s face, `(F_2 - F_1) . m_1 = 0`
/// (`bind` 0) or `(F_1 - F_2) . m_2 = 0` (`bind` 1), with `m_k` the unit normal towards the
/// wedge. Both offset points are the spine's point and the offsets the straight distances.
/// The touch row holds at zero width too, a root at every station: [`taper_bind`] picks
/// these equations only where the chord crosses a face, never at a narrow clear one, and
/// [`wedge_accepts`] takes zero width only at a known tangent run-out.
fn tapered<T: Trig>(
    a: &Foot<T>,
    b: &Foot<T>,
    ds: [T; 2],
    short: [T; 2],
    bind: usize,
    c: Vec3<T>,
    d: Vec3<T>,
) -> Value<T> {
    let zero = T::lift(0.0);
    let [d1, d2] = ds;
    let [h1, h2] = short;
    let (e1, e2) = (a.p - c, b.p - c);
    let (l1, l2) = (e1.dot(e1).sqrt(), e2.dot(e2).sqrt());
    let chord = b.p - a.p;
    let (touch, dt) = if bind == 0 {
        (
            chord.dot(a.m),
            [
                chord.dot(a.mu) - a.su.dot(a.m),
                chord.dot(a.mv) - a.sv.dot(a.m),
                b.su.dot(a.m),
                b.sv.dot(a.m),
            ],
        )
    } else {
        (
            -chord.dot(b.m),
            [
                a.su.dot(b.m),
                a.sv.dot(b.m),
                -chord.dot(b.mu) - b.su.dot(b.m),
                -chord.dot(b.mv) - b.sv.dot(b.m),
            ],
        )
    };
    let f = [e1.dot(d), (l1 + h1) * d2 - (l2 + h2) * d1, e2.dot(d), touch];
    let (k1, k2) = (d2 / l1, d1 / l2);
    let columns = [
        [a.su.dot(d), e1.dot(a.su) * k1, zero, pick(&dt, 0, zero)],
        [a.sv.dot(d), e1.dot(a.sv) * k1, zero, pick(&dt, 1, zero)],
        [zero, -(e2.dot(b.su) * k2), b.su.dot(d), pick(&dt, 2, zero)],
        [zero, -(e2.dot(b.sv) * k2), b.sv.dot(d), pick(&dt, 3, zero)],
    ];
    Value {
        f,
        columns,
        centres: [c, c],
        radii: [l1, l2],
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

/// Its four.
const GAUSS4: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_93),
    (0.330_009_478_207_571_87, 0.326_072_577_431_273_07),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_07),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_93),
];

/// Its three.
const GAUSS3: [(f64, f64); 3] = [
    (0.112_701_665_379_258_31, 5.0 / 18.0),
    (0.5, 8.0 / 18.0),
    (0.887_298_334_620_741_7, 5.0 / 18.0),
];

/// The chord from `from` to `f`, the point of `s` at `uv`, where the two are one point of the section
/// by the plane square to `d`: no further apart in that plane than twice what the evaluation of
/// `f` may be off by there ([`astray`]), once for each end. `None` where they are two points or that
/// is not known, for the section to be measured or refused.
fn one_point(s: &Surface, d: Vec3, [from, f]: [Vec3; 2], uv: Point2) -> Option<f64> {
    let e = f - from;
    let whole = e.length();
    // perf: far most feet are past any rounding of the numbers they are summed from, which costs no
    // enclosure
    if whole > 64.0 * f64::EPSILON * summed_from(s, f, uv).max(from.length()) {
        return None;
    }
    let across = unit(d)?;
    let off = 2.0 * astray(s, across, f, uv)?;
    let chord = (e - across * e.dot(across)).length();
    (chord <= off).then_some(if whole <= off { whole } else { chord })
}

/// The most `f`, the computed point of `s` at `uv`, may lie from the surface's own, in the plane square
/// to the unit `across`: from the surface's formula there in intervals, so a number that takes no
/// part in the point, or lies across the plane, adds nothing.
fn astray(s: &Surface, across: Vec3, f: Vec3, uv: Point2) -> Option<f64> {
    let [u, v] = [uv.x, uv.y].map(Ivl::from);
    let off = match s {
        Surface::Nurbs(n) => Vec3::from(n.point_less([u, v], ABOVE, [f.x, f.y, f.z])),
        Surface::Procedural(p) => p.eval(u, v, uv).to_vec() - f.map(Ivl::from),
        _ => {
            let here = Extent2d::from_corners(uv, uv)?;
            let along = |axis: Vec3, x: f64| Some(s.range_along(axis, here)? - Ivl::from(x));
            Vec3::new(
                along(Vec3::X, f.x)?,
                along(Vec3::Y, f.y)?,
                along(Vec3::Z, f.z)?,
            )
        }
    };
    let n = across.map(Ivl::from);
    let off = (off - n * off.dot(n)).norm().hi;
    off.is_finite().then_some(off)
}

/// The largest number `f`, the point of `s` at `uv`, is summed from: the point, a quadric's origin
/// and the step from it, a net's control points ([`net_reach`]).
fn summed_from(s: &Surface, f: Vec3, uv: Point2) -> f64 {
    let quadric = |origin: Point3| {
        let o = origin - Point3::ORIGIN;
        o.length().max((f - o).length())
    };
    let made = match s {
        Surface::Plane(s) => quadric(s.frame().origin()),
        Surface::Cylinder(s) => quadric(s.frame().origin()),
        Surface::Cone(s) => quadric(s.frame().origin()),
        Surface::Sphere(s) => quadric(s.frame().origin()),
        Surface::Torus(s) => quadric(s.frame().origin()),
        Surface::Nurbs(n) => net_reach(n, uv),
        // a revolution's points are turned about its axis, which its net does not hold
        Surface::Procedural(q) => match q.definition() {
            Definition::Revolution(r) => net_reach(q.net(), uv).max(quadric(r.origin())),
            _ => net_reach(q.net(), uv),
        },
    };
    made.max(f.length())
}

/// The largest distance from the origin of the control points `n`'s point at `uv` is summed from,
/// those of its span. The basis functions are positive and sum to one and the weights are
/// positive, so the terms of the numerator, `N w P`, sum to at most this times the denominator:
/// the quotient's rounding is a few ulps of it, whatever the weights and the knots.
fn net_reach(n: &NurbsSurface<3>, uv: Point2) -> f64 {
    let first = |axis: ParamAxis, t: f64| {
        let k = n.knot_vector(axis);
        k.span(t, Approach::Above)
            .map_or(0, |i| i.saturating_sub(k.degree()))
    };
    let [i, j] = [first(ParamAxis::U, uv.x), first(ParamAxis::V, uv.y)];
    let [p, q] = [ParamAxis::U, ParamAxis::V].map(|axis| n.degree(axis));
    let rows = n.points().rows().skip(i).take(p + 1);
    rows.flat_map(|row| row.iter().skip(j).take(q + 1))
        .map(|&[x, y, z]| Vec3::new(x, y, z).length())
        .fold(0.0, f64::max)
}

/// The length along the section of `s` by the station's plane (through `c`, square to `d`)
/// from `from`, a point of that section, to the foot at `uv` (row `PF5145`, Brett's ruling
/// D59). The section is read as a graph over the chord `e = F - from`, on each span of `s` it runs
/// over by itself ([`cover`]): at each of Gauss's nodes `tau` its point `P` solves `(P - c) . d = 0`, `(P - from) . e = tau
/// |e|^2` on `s` by Newton, seeded from the foot's end by the last node's tangent, and the
/// length is the sum of the weighted speeds `|S_u u' + S_v v'|`, `(u', v')` from the same
/// system's Jacobian. A plane's section is its chord (`// perf:` the same length, no solve).
/// Where the two are one point ([`one_point`]) the length is their distance. `None` where a jet
/// is missing or the system is singular (the section turns square to its chord, past any
/// chamfer's bend), where the spans it runs over are not known, and where `work` ended. Sampled:
/// the quadrature has no enclosure
/// (`Owed::ChamferAlong`).
pub(super) fn section_arc(
    s: &Surface,
    c: Vec3,
    d: Vec3,
    from: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<f64> {
    let f = s.jet::<0>(uv, ABOVE).get(0, 0)?;
    section_between(s, c, d, [from, f], uv, work, None)
}

/// The same walk with the endpoint already evaluated at `uv`.
fn section_between(
    s: &Surface,
    c: Vec3,
    d: Vec3,
    [from, f]: [Vec3; 2],
    uv: Point2,
    work: &mut Work<'_>,
    cut: Option<&mut cover::Cut>,
) -> Option<f64> {
    let ee = (f - from).dot(f - from);
    if matches!(s, Surface::Plane(_)) {
        return Some(ee.sqrt());
    }
    // the chord of two readings of one point is their rounding, in any direction, and the system
    // below is singular; two points are measured, however near (t2 1288Z, 1292I)
    if let Some(chord) = one_point(s, d, [from, f], uv) {
        return Some(chord);
    }
    let mut len = 0.0;
    walk_section(s, (c, d), from, uv, work, cut, |_, weight, _, along| {
        len += weight * along.length();
    })?;
    len.is_finite().then_some(len)
}

/// The nodes a stretch of a section `width` of its chord long is read at: as many as leave no more
/// error on it than [`GAUSS8`] on the whole, whose error falls with the width to the power of twice
/// their number.
const fn nodes_for(width: f64) -> &'static [(f64, f64)] {
    if width > 0.3 {
        &GAUSS8
    } else if width > 0.0625 {
        &GAUSS4
    } else {
        &GAUSS3
    }
}

/// The section [`section_arc`] measures, read from the foot back to its start: at Gauss's nodes on
/// each span of the surface it runs over ([`cover::cover`]), and at the foot and both sides of each
/// line it crosses with no weight. Beside a line whose crossing is known only to a part of the chord
/// ([`cover::Crossed::part`]) every node stands clear of that part, those with no weight at its two
/// ends, and the weights are the whole width's. `see` takes `tau`, the weight, the point `P(tau)` and
/// `dP/dtau`.
/// The parameters of the last node's point; `None` as [`section_arc`], where a node's point is not
/// found, and where the spans the section runs over are not known.
fn walk_section(
    s: &Surface,
    at: (Vec3, Vec3),
    from: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
    cut: Option<&mut cover::Cut>,
    mut see: impl FnMut(f64, f64, Vec3, Vec3),
) -> Option<Point2> {
    let graph = cover::Graph::new(s, at, from, uv)?;
    let places = cover::cover(&graph, uv, work, cut)?;
    // the side of a line the span towards `to` is on
    let side = |at: Point2, to: Option<Point2>| {
        let to = to.unwrap_or(at);
        [(at.x, to.x), (at.y, to.y)].map(|(a, b)| {
            if b < a {
                Approach::Below
            } else {
                Approach::Above
            }
        })
    };
    let mut last = uv;
    for (k, ends) in places.windows(2).enumerate() {
        let &[start, end] = ends else {
            return None;
        };
        let (far, near) = (start.tau, end.tau);
        let (far_uv, near_uv) = (start.at?, end.at);
        let towards = if k == 0 {
            [ABOVE[0], ABOVE[1]]
        } else {
            side(far_uv, near_uv)
        };
        let read = graph.read(far_uv, far, towards)?;
        let mut now = (far, far_uv, read);
        // the span is known from `low` to `high`
        let (high, low) = (far - start.part, near + end.part);
        if start.part > 0.0 {
            now = graph.node(&now, high, work)?;
        }
        see(now.0, 0.0, now.2.p, graph.along(&now.2));
        let (width, known) = (far - near, high - low);
        for &(node, weight) in nodes_for(width).iter().rev() {
            now = graph.node(&now, low + known * node, work)?;
            see(now.0, width * weight, now.2.p, graph.along(&now.2));
        }
        last = now.1;
        if end.part > 0.0 {
            now = graph.node(&now, low, work)?;
            see(now.0, 0.0, now.2.p, graph.along(&now.2));
        } else if near > 0.0
            && let Some(at) = near_uv
        {
            let read = graph.read(at, near, side(at, Some(far_uv)))?;
            see(near, 0.0, read.p, graph.along(&read));
        }
    }
    Some(last)
}

/// The units the reads of one station may take ([`alone`]).
const STATION_WORK: u64 = 1 << 16;

/// The work of reading a held chamfer's sections: the caller's budget and stop. The first that ends
/// it is kept and every read after it has no answer, so a reader that says only that a section has
/// none is asked [`Work::why`] before that is taken for the geometry's.
pub(super) struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    end: Option<ChordError>,
}

impl<'a> Work<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            end: None,
        }
    }

    /// Why the work ended, where it did.
    const fn why(&self) -> Option<ChordError> {
        self.end
    }

    /// Whether the work ended.
    const fn ended(&self) -> bool {
        self.end.is_some()
    }

    /// Charges `units` and reads the stop; `None` once the work has ended.
    fn charge(&mut self, units: u64) -> Option<()> {
        if self.ended() {
            return None;
        }
        let charged = self.budget.charge(units).map_err(ChordError::from);
        let polled = charged.and_then(|()| Ok(self.stop.check()?));
        polled.map_err(|e| self.end = Some(e)).ok()
    }

    /// What an inversion gave, its end by the budget or the stop kept.
    fn took<T>(&mut self, read: Result<T, SurfaceError>) -> Option<T> {
        match read {
            Err(SurfaceError::Exhausted(e)) => self.end = Some(e.into()),
            Err(SurfaceError::Stopped) => self.end = Some(ChordError::Stopped),
            Ok(found) => return Some(found),
            Err(_) => {}
        }
        None
    }

    /// The parameters of the point of `s` nearest `p`, searched for over the whole of it.
    fn foot(&mut self, s: &Surface, p: Point3) -> Option<Point2> {
        self.charge(0)?;
        let found = s.invert(p, None, None, self.budget, self.stop);
        self.took(found).map(|f| f.foot().at)
    }

    /// The parameters of the point of `s` nearest `p`, from `seed` on.
    fn point_near(&mut self, s: &Surface, p: Point3, seed: Point2) -> Option<Point2> {
        self.charge(0)?;
        let found = s.point_near(p, seed, self.budget, self.stop);
        self.took(found)?
    }
}

/// `read` with the work of one station: its readers have no budget of a caller's and no stop, so
/// what they take is bounded here ([`STATION_WORK`]) and a station past it says so
/// ([`StationError::Exhausted`]).
pub(super) fn alone<R>(read: impl FnOnce(&mut Work<'_>) -> R) -> R {
    let (mut budget, stop) = (Budget::new(STATION_WORK), Stop::new());
    read(&mut Work::new(&mut budget, &stop))
}

/// Support `support`'s section has no answer at the station at `t`: the work's end where that is why.
const fn unread(t: f64, support: usize, work: &Work<'_>) -> StationError {
    match work.why() {
        Some(ChordError::Exhausted(e)) => StationError::Exhausted { t, limit: e.limit },
        _ => StationError::NoSection { t, support },
    }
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
    held: Held,
    work: &mut Work<'_>,
) -> Result<SizeAt<T>, usize> {
    held_with(
        blend,
        size,
        t,
        c,
        d,
        uv,
        held,
        work,
        &mut SectionReads::default(),
    )
}

/// Carry the exact quadratures at Newton's accepted feet through
/// the interval proof and final point evaluation. The spine
/// parameter and heading stay fixed for the lifetime of the reads.
fn held_with<T: Ring>(
    blend: &Blend,
    size: SizeAt<T>,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    held: Held,
    work: &mut Work<'_>,
    reads: &mut SectionReads,
) -> Result<SizeAt<T>, usize> {
    if let SizeAt::Angled {
        d: ask,
        cos,
        sin,
        on,
    } = size
    {
        let (short, slope) = reads.one(blend, on, t, (c, d), uv, work)?;
        return Ok(SizeAt::Angled {
            d: ask - T::lift(short),
            cos,
            sin: sin * T::lift(edgeward(blend, on, uv, slope, d)?),
            on,
        });
    }
    let SizeAt::Chords(d1, d2) = size else {
        return Ok(size);
    };
    let lengths = reads.lengths(blend, t, (c, d), uv, work)?;
    let [(h1, _), (h2, _)] = lengths;
    let bind = match held {
        Held::Read => taper_bind(blend, t, c, d, uv, lengths, work),
        Held::Chords => None,
        Held::Tapered(bind) => Some(bind),
    };
    if let Some(bind) = bind {
        return Ok(SizeAt::Tapered {
            d: [d1, d2],
            short: [T::lift(h1), T::lift(h2)],
            bind,
        });
    }
    Ok(SizeAt::Chords(d1 - T::lift(h1), d2 - T::lift(h2)))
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
    work: &mut Work<'_>,
) -> Result<[(f64, Vec3); 2], usize> {
    Ok([
        held_length(blend, 0, t, (c, d), uv, work, None)?,
        held_length(blend, 1, t, (c, d), uv, work, None)?,
    ])
}

/// One Newton solve, at a single spine station. A held distance and
/// its slope read only their own foot. In particular one side often
/// settles before the other, and the wedge asks again at the accepted
/// root. A correction near the rounding limit can alternate between
/// two feet on one side while the other side is still moving.
/// perf: keep both successful quadratures per side, with exact
/// keys. No shared state, and no reuse at a different station.
#[derive(Default)]
struct SectionReads {
    last: [[Option<SectionRead>; 2]; 2],
    // The same immutable support on every iterate of this root.
    cuts: [Option<Box<cover::Cut>>; 2],
}

#[derive(Clone, Copy)]
struct SectionRead {
    key: [u64; 2],
    value: (f64, Vec3),
}

impl SectionReads {
    fn one(
        &mut self,
        blend: &Blend,
        k: usize,
        t: f64,
        (c, d): (Vec3, Vec3),
        uv: [Point2; 2],
        work: &mut Work<'_>,
    ) -> Result<(f64, Vec3), usize> {
        let [last, before] = self.last.get_mut(k).ok_or(k)?;
        let p = uv.get(k).ok_or(k)?;
        let key = [p.x.to_bits(), p.y.to_bits()];
        if !work.ended() {
            if let Some(old) = last
                && old.key == key
            {
                return Ok(old.value);
            }
            if let Some(old) = before
                && old.key == key
            {
                return Ok(old.value);
            }
        }
        let slot = self.cuts.get_mut(k).ok_or(k)?;
        let s = blend.supports().get(k).ok_or(k)?;
        if slot.is_none() && s.lead_at(t).is_none() && matches!(s.surface(), Surface::Nurbs(_)) {
            *slot = cover::Cut::of(s.surface()).map(Box::new);
        }
        let value = held_length(blend, k, t, (c, d), uv, work, slot.as_deref_mut())?;
        *before = last.replace(SectionRead { key, value });
        Ok(value)
    }

    fn lengths(
        &mut self,
        blend: &Blend,
        t: f64,
        at: (Vec3, Vec3),
        uv: [Point2; 2],
        work: &mut Work<'_>,
    ) -> Result<[(f64, Vec3); 2], usize> {
        Ok([
            self.one(blend, 0, t, at, uv, work)?,
            self.one(blend, 1, t, at, uv, work)?,
        ])
    }
}

/// [`held_lengths`] of support `k` alone.
fn held_length(
    blend: &Blend,
    k: usize,
    t: f64,
    (c, d): (Vec3, Vec3),
    uv: [Point2; 2],
    work: &mut Work<'_>,
    cut: Option<&mut cover::Cut>,
) -> Result<(f64, Vec3), usize> {
    let s = blend.supports().get(k).ok_or(k)?;
    let uv = *uv.get(k).ok_or(k)?;
    let surface = s.surface();
    if let Some(lead) = s.lead_at(t) {
        let f = surface.jet::<0>(uv, ABOVE).point();
        let (l, g) = led_arc(lead, surface, t, c, d, uv, work).ok_or(k)?;
        return Ok((l - (f - c).length(), g));
    }

    // perf: the chord, its correction and the slope all need this
    // endpoint. A successful NURBS first jet contains the point of
    // order zero bit for bit. Keep the original value evaluation
    // for other kinds and when the derivative is unavailable.
    let j = surface.jet::<1>(uv, ABOVE);
    let f = if matches!(surface, Surface::Nurbs(_)) && vec_finite(j.point()) {
        j.point()
    } else {
        surface.jet::<0>(uv, ABOVE).point()
    };
    let l = section_between(surface, c, d, [c, f], uv, work, cut).ok_or(k)?;
    let g = arc_slope(surface, d, c, j).ok_or(k)?;
    Ok((l - (f - c).length(), g))
}

/// The sign that points `d x m` along support `k`'s section to the edge, at its foot at `uv`
/// ([`angled`]), `m` the normal towards the support's side: its length's gradient `slope`
/// ([`held_lengths`]) runs away from the edge. `Err(k)` where there is no normal or the two are
/// square.
fn edgeward(blend: &Blend, k: usize, uv: [Point2; 2], slope: Vec3, d: Vec3) -> Result<f64, usize> {
    let s = blend.supports().get(k).ok_or(k)?;
    let uv = *uv.get(k).ok_or(k)?;
    let m = foot(&jet_at(s.surface(), uv).ok_or(k)?, s.side().sign()).m;
    let away = d.cross(m).dot(slope);
    if away != 0.0 && away.is_finite() {
        Ok(-away.signum())
    } else {
        Err(k)
    }
}

/// How many points along the run [`held_to`] looks for the station nearest a point among.
const NEAREST_SAMPLES: u32 = 64;

/// The distance of the chamfer held from the edge ([`Size::Chords`]) whose foot on support `k`
/// is `p`, the point of that support at `uv`: the length along the support's section from the
/// spine's point to `p` ([`section_arc`], [`led_arc`] where the support was rolled off another
/// face), in the plane square to the spine through `p`. That plane's station is the spine's
/// point nearest `p`: the nearest of [`NEAREST_SAMPLES`] steps over `over`, then Newton on
/// `(p - c) . c' = 0`. `None` where Newton does not settle on a least distance, its station is not
/// in `over` or as far outside it as `past` (the chamfer has none there: t2 1245C), `p` is off its plane, the section has no length
/// to `p`, or `p` lies short of the seam the support was rolled onto over, where the section is
/// still on the face before. Sampled, as every held length (`Owed::ChamferAlong`).
pub(super) fn held_to(
    blend: &Blend,
    k: usize,
    p: Point3,
    uv: Point2,
    (over, past): ([f64; 2], [f64; 2]),
) -> Option<f64> {
    let s = blend.supports().get(k)?;
    let [lo, hi] = over;
    let at = |i: u32| lo + (hi - lo) * f64::from(i) / f64::from(NEAREST_SAMPLES);
    let far = |t: f64| (p - blend.spine().point(t)).length();
    let mut t = (0..=NEAREST_SAMPLES)
        .map(at)
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))?;
    let mut settled = false;
    for _ in 0..32 {
        let j = blend.spine().jet::<2>(t, Approach::Above);
        let [d1, d2] = j.d;
        let w = p - j.point;
        let slope = w.dot(d2) - d1.dot(d1);
        // a farthest point, or an end with no speed
        if slope >= 0.0 || slope.is_nan() {
            return None;
        }
        let step = w.dot(d1) / slope;
        t -= step;
        if step.abs() <= 4.0 * f64::EPSILON * (1.0 + t.abs()) {
            settled = true;
            break;
        }
    }
    if !settled {
        return None;
    }
    let slack = 1e-9 * (hi - lo).abs();
    let [before, after] = past;
    if !(lo.min(hi) - before - slack <= t && t <= lo.max(hi) + after + slack) {
        return None;
    }
    let (c, d) = heading(blend, t);
    let near = WALKED + 64.0 * f64::EPSILON * c.length();
    let off = (p - Point3::ORIGIN - c).dot(d).abs() / d.length();
    if off.is_nan() || off > near {
        return None;
    }
    if let Some(lead) = s.lead_at(t)
        && let Crossing::At(x, x_uv, s_at) =
            alone(|work| seam_crossing(lead, s.surface(), t, c, d, uv, work))?
        && let on = lead_on(lead, x_uv, s_at, d)?
        && (p - x).dot(on) < -near * on.length()
    {
        return None;
    }
    match s.lead_at(t) {
        None => alone(|work| section_arc(s.surface(), c, d, c, uv, work)),
        Some(lead) => {
            alone(|work| led_arc(lead, s.surface(), t, c, d, uv, work)).map(|(length, _)| length)
        }
    }
}

/// The gradient in the foot's point `F` (at `uv` on `s`) of [`section_arc`]'s length from
/// `from` in the plane square to `d`: the length grows by `t . dP` as the section's end `P`
/// moves along it (`t` its unit tangent there, forward along the chord `e = F - from`), and
/// `P`, held in the plane and at `(P - from) . e = |e|^2`, moves by `dP = t (e . dF) / (e . t)`
/// where `P = F` (the root, where it is exact; off it the step's first order): `e / (e . t)`.
/// A plane's length is its chord, whose gradient is `e / |e|`. `None` where a jet is missing or
/// the section runs square to its chord (`e . t = 0`, as [`section_arc`]).
fn arc_slope(
    s: &Surface,
    d: Vec3,
    from: Vec3,
    j: scx_num::jet::SurfaceJet<Vec3, 1>,
) -> Option<Vec3> {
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

/// Which foot's face the held chord touches where the wedge limits it (row `PF5703`, Brett's
/// ruling D75, which is about an end where the two faces turn tangent: on a link with such an
/// end ([`super::Blend::narrowing_to`]) a held chamfer's width is its distances limited by the
/// wedge, `min(d, widest chord clear of the faces)`, tapering to nothing there; on any other
/// link the distances hold and this is `None`, a chord that meets a face being refused,
/// [`super::Blend::chord_crosses`]), read at the
/// feet `uv` (the station's Newton iterate, or the middle of a box or a series) from the held
/// lengths there (`held`, [`held_lengths`]): `None` where the distances hold. The law is the
/// complementarity `min(rho_k, g_k) = 0` per foot ([`wedge_read`]: `g_k` the foot's clearance,
/// `rho_k = d_k - L_k` its own shortfall), scored in the asked distance's units, `(g_k -
/// rho_k) / d_k`: the distances' equations where neither score is negative, else the touching
/// foot's ([`tapered`]) where it is least. At a tapered root `rho_k = (1 - s) d_k` for the
/// common fraction `s`, so the scaled scores differ by the clearances alone and the touching
/// face scores least; scored in millimetres the longer ask's shortfall could outweigh the
/// clear face's positive clearance and pick it (t2 1218zzEJ: a unit cylinder and a plane asked
/// twice the tangency's lengths, `(0.4, 0.8037)`, picked the plane and settled with both feet
/// across the edge). The taper's equations hold at zero width too, a root at every station,
/// and a narrow clear chord scores the taper (its shortfall above its clearance): where
/// both sections bend towards the wedge or run straight, where they leave the edge and at
/// the feet (`convex`, a picker heuristic read at those four points only: a section with a lead
/// or a change of curvature between them may still close; never acceptance evidence, t2
/// 1218zzGF), the distances hold whatever the score (t2 1218zzFG: a closing piece's narrow start on a
/// square-to-circle loft's clear crease, clearances `+0.30` at widths `1.16` of `1.57`, slid to
/// both feet on the spine's point). A taper's root needs a face bending away from the wedge (a
/// round hole's wall, the wedge outside it), so the gate is never shut there and the score keeps
/// the taper off the switch (a gate on the run-on chord's clearance, second order where the faces
/// turn tangent, shut it at a hole's tangent end and Newton ran a foot 300 off). Read at the
/// section's ends: a lead's face between them is not read. Both systems have the same root where
/// they meet (`L = d`, `g = 0`), so the choice at an iterate near the root does not change the
/// root; [`wedge_accepts`] checks the root against the law, not the pick. There a score that is
/// the rounding of the clearance's points (`16 eps` of their size) picks the distances (row
/// `PF9400`): at the distances' root the clearance rounded to `-1.4e-14`, which picked the taper,
/// whose root on a radius of 40 asked 0.1 stood 1e-11 past the ask, which picked the distances
/// again, until Newton's steps ran out on a root past what [`wedge_accepts`] allows. Sampled: the choice is
/// read in `f64` at `uv` with no enclosure, as the held lengths are (`Owed::ChamferAlong`), and so
/// is a run's switch between the two systems (a span's ends on either side of it carry no system to
/// its boxes, [`Held::Read`], which pick one at their middle: the switch is not located, the span
/// is sampled). `None` too where [`wedge_read`] has no answer.
fn taper_bind(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    held: [(f64, Vec3); 2],
    work: &mut Work<'_>,
) -> Option<usize> {
    if blend.narrows() == [false; 2] {
        return None;
    }
    let w = wedge_read(blend, t, c, d, uv, held, work)?;
    if w.convex {
        return None;
    }
    let score = |g: f64, d: f64, l: f64| (g - (d - l)) / d;
    let [g1, g2] = w.gap;
    let [d1, d2] = w.ask;
    let [l1, l2] = w.len;
    let (o1, o2) = (score(g1, d1, l1), score(g2, d2, l2));
    let (bind, least, d) = if o2 < o1 { (1, o2, d2) } else { (0, o1, d1) };
    // where the two systems meet the distances hold, once, whichever way the clearance rounds
    let tie = (16.0 * f64::EPSILON * (c.length() + d1 + d2)).min(crate::health::NET_TOL);
    (least * d < -tie).then_some(bind)
}

/// The wedge at the feet `uv` ([`taper_bind`]): each foot's clearance `gap`, its section's
/// length `len` (`|F_k - c|` and [`held_lengths`]' excess in `held`) and its asked distance
/// `ask`. The chord from foot 1 to foot 2 is clear of the faces near the feet while each
/// foot's face keeps the other foot on its wedge side, `g_1 = (F_2 - F_1) . m_1 >= 0` and
/// `g_2 = (F_1 - F_2) . m_2 >= 0` (`m_k` the unit normal towards the wedge; between faces
/// bending away from the wedge the face between the edge and the foot then lies behind the
/// chord). `m_k` is read from the station's geometry, not the supports' sides (a held chamfer's
/// sides are not part of its law: the same chamfer is asked by either side and either sense of
/// a face): the wedge's turn about the spine, the sign `w` of `(T_1 x T_2) . D` with `T_k` each
/// section's outgoing unit tangent at the spine's point ([`outgoing`]) and `D` the unit
/// heading, and each section's traversal at its foot, the sense of its length's gradient `G_k`
/// ([`held_lengths`]: along the section away from `c`, carried over a lead's seam by
/// [`led_arc`]), put the wedge on the tangent `n_k x D`'s left for `w > 0`, so `m_1 = n_1
/// sign(w (n_1 x D) . G_1)` and `m_2 = n_2 sign(-w (n_2 x D) . G_2)`; for two planes `m_k` is
/// square to `e_k` towards the other foot.
///
/// The turn is the sections' at the spine, where they leave the edge, not the feet's chords
/// `e_1 x e_2` (t2 1218zzEU: a unit round and a plane leaving it at 45 deg asked a quarter turn
/// round; the chords' turn reverses at 0.9936 of the asks, so read at the full-size feet it
/// turned both normals and read a clearance `+2` where the chord runs inside the round, which
/// tapers at 0.3198). Nor the chord `e_k` for the traversal: after a straight lead the chord
/// from `c` turns square to the foot's tangent well before the section does (t2 1218zzEJ: a lead
/// 4 long and a unit round, at 1.9 rad round).
///
/// The turn is dimensionless (`D` unit: t2 1218zzFG, the same station on a spine of speed
/// 1.3e-12 read a turn of 9.2e-13 through `C'` itself) and its sign is kept wherever it is
/// resolved, `|(T_1 x T_2) . D| > u_1 = e_1 + e_2 + 4 eps` with `e_k` the bound on each
/// tangent's read ([`leaving`]). Within it the sections leave the edge in line: they turn by
/// `s^2 (T_1 x T_2) + s^3 (T_1 x A_2 + A_1 x T_2) / 2` at arclength `s` (`A_k = kappa_k n_k`
/// each section's curvature vector), and the second term's sign is the wedge's only at an
/// established tangent run-out: that sign resolved (`u_2`, the curvatures' reads bounded
/// alike) and agreeing with the wedge approaching it along the spine ([`approaching`]: a turn
/// resolved on one side of the station, or the same on both). Where the faces are tangent all
/// along, or the bend turns the wedge over from the side it approaches on (t2 1218zzFG: a
/// round hole tangent to a plane, the wedge outside the round, which the bend alone puts
/// inside it and full size accepted), there is no turn. `None` for asks not both positive, a
/// missing jet or normal, and a turn or traversal not resolved (an outgoing tangent or its
/// sense not read, the sections in line with no run-out, a zero gradient): [`wedge_accepts`]
/// refuses there.
fn wedge_read(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    held: [(f64, Vec3); 2],
    work: &mut Work<'_>,
) -> Option<Wedge> {
    let Size::Chords([l1, l2]) = blend.size() else {
        return None;
    };
    let ask = [l1.mm(), l2.mm()];
    if !(ask[0] > 0.0 && ask[1] > 0.0) {
        return None;
    }
    let [s1, s2] = blend.supports();
    let [k1, k2] = uv;
    let at = |s: &Support, uv: Point2| -> Option<(Vec3, Vec3)> {
        let j = s.surface().jet::<1>(uv, ABOVE);
        let n = j.get(1, 0)?.cross(j.get(0, 1)?);
        let len = n.length();
        (len > 0.0).then_some((j.get(0, 0)?, n * (1.0 / len)))
    };
    let (p1, n1) = at(s1, k1)?;
    let (p2, n2) = at(s2, k2)?;
    let [(h1, g1), (h2, g2)] = held;
    let d = unit(d)?;
    let legs = [
        first_leg_of(s1, t, c, d, k1, work)?,
        first_leg_of(s2, t, c, d, k2, work)?,
    ];
    let [q1, q2] = [
        outgoing(legs[0], c, d, work)?,
        outgoing(legs[1], c, d, work)?,
    ];
    let (first, u1) = turn(q1, q2, d);
    let w = if first.abs() > u1 {
        first
    } else {
        let second =
            (q1.tangent.cross(q2.normal) * q2.bend + q1.normal.cross(q2.tangent) * q1.bend).dot(d);
        let u2 = (q1.largest + q2.largest) * (2.0 * (q1.err + q2.err) + 16.0 * f64::EPSILON);
        if second.abs().partial_cmp(&u2) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        let from = approaching(blend, t, uv, ask[0] + ask[1], work)?;
        if from.signum() != second.signum() {
            return None;
        }
        second
    };
    let o1 = w * n1.cross(d).dot(g1);
    let o2 = -w * n2.cross(d).dot(g2);
    if !(o1 != 0.0 && o2 != 0.0 && o1.is_finite() && o2.is_finite()) {
        return None;
    }
    let (m1, m2) = (n1 * o1.signum(), n2 * o2.signum());
    let (e1, e2) = (p1 - c, p2 - c);
    let len = [e1.length() + h1, e2.length() + h2];
    // each section's normal curvature towards the wedge, where it leaves the spine's point
    // (on its first leg, the wedge's side there by the same turn) and at its foot
    let at_foot = |s: &Support, uv: Point2, n: Vec3, m: Vec3| -> Option<f64> {
        let surface = s.surface();
        let up = Vec3::from(surface.normal(uv, ABOVE)?);
        let bend = surface.normal_curvature(uv, ABOVE, n.cross(d))?.along;
        Some(bend * up.dot(m).signum())
    };
    let at_edge = |q: Leaving, w: f64| q.bend * (w * q.normal.cross(d).dot(q.tangent)).signum();
    let bends = [
        at_edge(q1, w),
        at_edge(q2, -w),
        at_foot(s1, k1, n1, m1)?,
        at_foot(s2, k2, n2, m2)?,
    ];
    Some(Wedge {
        gap: [(p2 - p1).dot(m1), (p1 - p2).dot(m2)],
        convex: bends.iter().all(|b| *b >= 0.0),
        len,
        ask,
        feet: [p1, p2],
        towards: [m1, m2],
        sides: [o1.signum(), o2.signum()],
    })
}

/// `v` scaled to unit length, `None` where it has none.
fn unit(v: Vec3) -> Option<Vec3> {
    let len = v.length();
    (len > 0.0 && vec_finite(v)).then(|| v * (1.0 / len))
}

/// The surface a section of support `s` leaves the spine's point on ([`first_leg`]: a lead's
/// face, the earliest of a chain, or `s` itself), the far end of that leg (the seam's point or
/// the foot at `uv`) and a seed on the surface near the spine's point.
fn first_leg_of<'a>(
    s: &'a Support,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<(&'a Surface, Vec3, Point2)> {
    match s.lead_at(t) {
        None => Some((s.surface(), s.surface().jet::<0>(uv, ABOVE).get(0, 0)?, uv)),
        Some(lead) => first_leg(lead, s.surface(), t, c, d, uv, work),
    }
}

/// The turn `(T_1 x T_2) . D` of two sections leaving the spine's point and the bound `u_1`
/// its reads carry ([`wedge_read`]).
fn turn(q1: Leaving, q2: Leaving, d: Vec3) -> (f64, f64) {
    (
        q1.tangent.cross(q2.tangent).dot(d),
        q1.err + q2.err + 4.0 * f64::EPSILON,
    )
}

/// The wedge's turn as the spine approaches the station at `t` where its sections leave the
/// edge in line ([`wedge_read`]): the turn's sign read on each station's own legs
/// ([`first_leg_of`] from the same feet, as [`wedge_read`] reads them there) at stations
/// `delta / |C'|` along the spine each way, `delta` `1e-6`, `1e-4`, `1e-2`, `1e-1` then `1`
/// of the asks' sum, the nearest resolved on each side (a run-out fit reads stations past a
/// tangent end, t2 1218zzFG's loft up to `0.11` past it, `0.035` of the asks' sum, where the
/// turn reaching back to the end is the only one read). `Some` where it is resolved on one
/// side only (a tangent run-out, the crease running out at the station) or alike on both (the
/// faces turning tangent and back), `None` where no side resolves (the faces tangent all
/// along: no wedge approaches) or the two sides differ (the turn passing through the station:
/// no side is the wedge's). `// perf:` up to twenty tangent reads, only at a station whose
/// sections leave the edge in line.
fn approaching(
    blend: &Blend,
    t: f64,
    uv: [Point2; 2],
    scale: f64,
    work: &mut Work<'_>,
) -> Option<f64> {
    let [s1, s2] = blend.supports();
    let speed = heading(blend, t).1.length();
    if !(speed > 0.0 && speed.is_finite()) {
        return None;
    }
    let mut read = |t: f64| -> Option<f64> {
        let (c, d) = heading(blend, t);
        let d = unit(d)?;
        let legs = [
            first_leg_of(s1, t, c, d, uv[0], work)?,
            first_leg_of(s2, t, c, d, uv[1], work)?,
        ];
        let (first, u1) = turn(
            outgoing(legs[0], c, d, work)?,
            outgoing(legs[1], c, d, work)?,
            d,
        );
        (first.abs() > u1).then(|| first.signum())
    };
    let mut side = |way: f64| {
        [1e-6, 1e-4, 1e-2, 1e-1, 1.0]
            .iter()
            .find_map(|k| read(t + way * k * scale / speed))
    };
    match (side(-1.0), side(1.0)) {
        (Some(a), Some(b)) => (a == b).then_some(a),
        (a, b) => a.or(b),
    }
}

/// A section's start at the spine's point ([`leaving`], [`outgoing`]): the surface's unit
/// normal `normal` at the point, the section's unit tangent `tangent` (`normal x D`), the
/// normal curvature `bend` along it (the section's curvature vector `bend * normal`, Meusnier:
/// the section lies in the plane square to `D`), the largest principal curvature's magnitude
/// `largest`, and `err`, the bound on the tangent's read.
#[derive(Clone, Copy, Debug)]
struct Leaving {
    normal: Vec3,
    tangent: Vec3,
    bend: f64,
    largest: f64,
    err: f64,
}

/// [`Leaving`] on `surface` at the spine's point `c` with unit heading `d`, unsensed. On a
/// plane its normal crossed with the heading, a direction read to rounding (`8 eps`, not a
/// chord of subtracted points: t2 1218zzFG); else at the surface's point nearest `c`
/// (`point_near` from `seed`: closed form on the analytic kinds, Newton on NURBS), whose
/// normal moves by `largest` times the point's misplacement along the surface (the part of
/// `c - p` in its tangent plane: zero at a nearest point, what Newton left where it stopped
/// early) and the rounding of reading it, `16 eps (1 + largest (|c| + |c - p|))`, over `|n x
/// D|`. The distance `c` stands off the surface is not uncertain (a station whose spine is
/// off a support, a foot rolled onto it or a spine run on past a joint, reads the section at
/// its point nearest the spine's). The non-plane `err` is a sampled screen, not a certified
/// bound (t2 1218zzGF): the slip times the largest curvature is the normal's first-order move,
/// and near a focal point of the surface the nearest point's error is not bounded by it; it is
/// read in `f64` under the held chamfer's `Owed::ChamferAlong` as the rest of the wedge is.
/// `None` where the point, normal or curvature is not read or the heading is along the normal.
fn leaving(
    surface: &Surface,
    c: Vec3,
    d: Vec3,
    seed: Point2,
    work: &mut Work<'_>,
) -> Option<Leaving> {
    let eps = f64::EPSILON;
    if matches!(surface, Surface::Plane(_)) {
        let normal = Vec3::from(surface.normal(seed, ABOVE)?);
        let t = normal.cross(d);
        let len = t.length();
        return (len > 0.0 && vec_finite(t)).then(|| Leaving {
            normal,
            tangent: t * (1.0 / len),
            bend: 0.0,
            largest: 0.0,
            err: 8.0 * eps / len,
        });
    }
    let at = work.point_near(surface, Point3::ORIGIN + c, seed)?;
    let p = surface.jet::<0>(at, ABOVE).get(0, 0)?;
    let normal = Vec3::from(surface.normal(at, ABOVE)?);
    let t = normal.cross(d);
    let len = t.length();
    if !(len > 0.0 && vec_finite(t)) {
        return None;
    }
    let tangent = t * (1.0 / len);
    let curv = surface.normal_curvature(at, ABOVE, tangent)?;
    // the nearest point's misplacement along the surface: the part of `c - p` in its tangent
    // plane (zero at a nearest point, to rounding on the analytic kinds; where Newton stopped
    // early on a NURBS face, what it left)
    let off = c - p;
    let slip = (off - normal * off.dot(normal)).length();
    let err = (curv.largest * slip
        + 16.0 * eps * (1.0 + curv.largest * (c.length() + off.length())))
        / len;
    (curv.along.is_finite() && curv.largest.is_finite() && err.is_finite()).then_some(Leaving {
        normal,
        tangent,
        bend: curv.along,
        largest: curv.largest,
        err,
    })
}

/// The section's [`Leaving`] on its first leg `(surface, end, seed)` ([`first_leg_of`]), its
/// tangent sensed towards the leg's far end `X` (the section is read as a graph over its chord,
/// [`section_arc`], so it leaves `c` with `T . (X - c) > 0`): `None` where [`leaving`] is or
/// the sense is not resolved, `|T . (X - c)|` within the tangent's bound times `|X - c|` and
/// the rounding of the difference. `// perf:` a nearest point per support on curved faces at
/// each read of the wedge, as the held lengths' quadrature is.
fn outgoing(
    (surface, end, seed): (&Surface, Vec3, Point2),
    c: Vec3,
    d: Vec3,
    work: &mut Work<'_>,
) -> Option<Leaving> {
    let q = leaving(surface, c, d, seed, work)?;
    let e = end - c;
    let sense = q.tangent.dot(e);
    let bound = q.err * e.length() + 4.0 * f64::EPSILON * (c.length() + e.length());
    (sense.abs() > bound && sense.is_finite()).then(|| Leaving {
        tangent: q.tangent * sense.signum(),
        ..q
    })
}

/// Whether a section of the station at `t`, its feet at `uv`, leaves the edge away from its face
/// ([`Blend::opening`]): the mirror root of a held chamfer, behind both faces. [`wedge_read`]
/// does not tell it: it reads the clearance in the wedge the feet themselves lie in, which at
/// the mirror root is the one the body does not open to, and between two faces bending away from
/// each other the chord is clear there (row `PF1992`, two unit cylinders at 30 degrees near
/// their joint's end: -0.018 at the chamfer, +0.019 at its mirror root). A section that starts on
/// a support with leads itself, not on a face it rolled off, is not read: the support is then
/// the face rolled onto, whose normal may be turned.
fn leaves_behind(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    work: &mut Work<'_>,
) -> bool {
    let Some(d) = unit(d) else {
        return false;
    };
    let each = blend.opens_at(t).into_iter().zip(blend.supports()).zip(uv);
    each.into_iter().any(|((into, s), uv)| {
        let Some(into) = into else {
            return false;
        };
        let Some(leg) = first_leg_of(s, t, c, d, uv, work) else {
            return false;
        };
        if !s.leads().is_empty() && core::ptr::eq(leg.0, s.surface()) {
            return false;
        }
        outgoing(leg, c, d, work).is_some_and(|q| (q.normal.cross(d).dot(q.tangent) > 0.0) != into)
    })
}

/// The spine's heading at `t`, as the stations read it.
pub(super) fn heading_at(blend: &Blend, t: f64) -> Vec3 {
    heading(blend, t).1
}

/// Whether the station at `t` is a known tangent run-out ([`wedge_accepts`]' zero-width end):
/// the sections leave the spine's point in line (the turn of their unsensed tangents within
/// its bound, [`turn`]) and a turn is resolved at a station near it along the spine on some
/// side (the crease running out, read as [`approaching`] reads it, by magnitude: the feet at
/// the spine's point sense no tangent). `false` where the faces are tangent all along, or a
/// leg or tangent is not read.
fn runs_out(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    scale: f64,
    work: &mut Work<'_>,
) -> bool {
    let [s1, s2] = blend.supports();
    let [k1, k2] = uv;
    let Some(du) = unit(d) else {
        return false;
    };
    // each station's own legs, as [`approaching`] reads them
    let mut in_line = |t: f64, c: Vec3, d: Vec3| -> Option<bool> {
        let d = unit(d)?;
        let (l1, l2) = (
            first_leg_of(s1, t, c, d, k1, work)?,
            first_leg_of(s2, t, c, d, k2, work)?,
        );
        let (first, u1) = turn(
            leaving(l1.0, c, d, l1.2, work)?,
            leaving(l2.0, c, d, l2.2, work)?,
            d,
        );
        Some(first.abs() <= u1)
    };
    let speed = d.length();
    in_line(t, c, du) == Some(true)
        && [-1.0, 1.0].iter().any(|way| {
            [1e-6, 1e-4, 1e-2, 1e-1, 1.0].iter().any(|k| {
                let at = t + way * k * scale / speed;
                let (c, d) = heading(blend, at);
                in_line(at, c, d) == Some(false)
            })
        })
}

/// [`wedge_read`]'s answer.
#[derive(Clone, Copy, Debug)]
struct Wedge {
    gap: [f64; 2],
    /// Whether both sections bend towards the wedge or run straight, where they leave the
    /// edge and at the feet ([`taper_bind`]'s picker heuristic, read at those four points
    /// only: it says nothing of a section with a lead or a change of curvature between them,
    /// and is never evidence for [`wedge_accepts`], t2 1218zzGF).
    convex: bool,
    len: [f64; 2],
    ask: [f64; 2],
    /// The feet's points `F_k`.
    feet: [Vec3; 2],
    /// Each foot's unit normal towards the wedge, `m_k`.
    towards: [Vec3; 2],
    /// `m_k`'s sign against the support's own normal `unit(S_u x S_v)` at the foot.
    sides: [f64; 2],
}

/// The change of each foot's clearance `g_k` (`Wedge::gap`) as the taper's common fraction `s`
/// grows along its branch, both lengths `L_k = s d_k` (row PF5703, t2 1218zzGF): `Some(true)`
/// where it closes (`dg_k/ds` below minus its bound: a larger fraction crosses face `k`, the
/// touch there is the wedge's limit), `Some(false)` where it opens, `None` where its sign is
/// not resolved or a read is missing. Each foot moves along its section (unit tangent `t_k`,
/// `n_k x D` sensed along the held length's gradient `G_k`) at `r_k = d_k / (G_k . t_k)` per
/// unit of `s`, and its wedge normal turns by `r_k dm_k(t_k)` (Weingarten, from the jet's second
/// order): `dg_1/ds = (r_2 t_2 - r_1 t_1) . m_1 + r_1 (F_2 - F_1) . dm_1(t_1)`, and `g_2` alike.
/// At the zero root of an opening wedge the first term is the wedge's opening, `r_2 t_2 . m_1`,
/// positive (t2 1218zzGF: a unit round and a plane at `a = 0.02` from its tangent plane, a root
/// `1.3e-14` of the plane's ask touching both faces, where the limit is at 0.00713). Its bound
/// is the products' rounding and the tangents' reads (`n_k x D` near zero), scaled by the uv
/// solve's conditioning and the length's projection on the tangent (t2 1218zzHD). Sampled: a point
/// read in `f64` at the root, as the held lengths are (`Owed::ChamferAlong`).
fn closes(
    blend: &Blend,
    d: Vec3,
    uv: [Point2; 2],
    w: &Wedge,
    held: [(f64, Vec3); 2],
) -> [Option<bool>; 2] {
    let eps = f64::EPSILON;
    let [s1, s2] = blend.supports();
    let Some(d) = unit(d) else {
        return [None, None];
    };
    // each foot's sensed unit tangent along its section, its rate per unit fraction and the
    // turn of its wedge normal along it
    let moving = |s: &Support,
                  uv: Point2,
                  (_, grad): (f64, Vec3),
                  ask: f64,
                  side: f64|
     -> Option<(Vec3, f64, Vec3, f64)> {
        let j = s.surface().jet::<2>(uv, ABOVE);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let n = su.cross(sv);
        let len = n.length();
        if len.is_nan() || len <= 0.0 {
            return None;
        }
        let normal = n * (1.0 / len);
        let across = normal.cross(d);
        let across_len = across.length();
        let tangent = unit(across)?;
        let gt = tangent.dot(grad);
        if !(gt != 0.0 && gt.is_finite()) {
            return None;
        }
        let tangent = tangent * gt.signum();
        let rate = ask / gt.abs();
        // the unit normal's derivatives in u and v, and `tangent` in uv (least squares)
        let lift = |dn: Vec3| (dn - normal * normal.dot(dn)) * (1.0 / len);
        let nu = lift(suu.cross(sv) + su.cross(suv));
        let nv = lift(suv.cross(sv) + su.cross(svv));
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        let (a, b) = (su.dot(tangent), sv.dot(tangent));
        let (w1, w2) = ((g * a - f * b) / det, (e * b - f * a) / det);
        let turn = (nu * w1 + nv * w2) * side;
        // t2 1218zzHD: the rounding above is amplified by the uv solve's conditioning (its
        // Gram determinant against `e g`) and the length's projection on the tangent (`|G| /
        // |G . t|`); both scale the reads' bound, and past `1e10` the sign is not read
        let amp = (e * g / det) * (grad.length() / gt.abs());
        if !(det > 0.0 && amp.is_finite() && amp <= 1e10) {
            return None;
        }
        (rate.is_finite() && vec_finite(turn)).then_some((tangent, rate, turn, across_len / amp))
    };
    let [h1, h2] = held;
    let [a1, a2] = w.ask;
    let [o1, o2] = w.sides;
    let [k1, k2] = uv;
    let (Some(q1), Some(q2)) = (moving(s1, k1, h1, a1, o1), moving(s2, k2, h2, a2, o2)) else {
        return [None, None];
    };
    let [f1, f2] = w.feet;
    let [m1, m2] = w.towards;
    let c = f1.length().max(f2.length());
    let rate = |own: (Vec3, f64, Vec3, f64), other: (Vec3, f64, Vec3, f64), m: Vec3, e: Vec3| {
        let terms = [
            other.1 * other.0.dot(m),
            -own.1 * own.0.dot(m),
            own.1 * e.dot(own.2),
        ];
        let change: f64 = terms.iter().sum();
        let size: f64 = terms.iter().map(|x| x.abs()).sum();
        let reads = 16.0 * eps * (own.1 + other.1) * (1.0 + own.2.length() * (c + e.length()))
            / own.3.min(other.3);
        let bound = 64.0 * eps * size + reads;
        (change.is_finite() && change.abs() > bound).then_some(change < 0.0)
    };
    [rate(q1, q2, m1, f2 - f1), rate(q2, q1, m2, f1 - f2)]
}

/// Whether the held chamfer's root `uv` is the wedge's law's (t2 1218zzEJ / 1218zzEU /
/// 1218zzFG, at the station's acceptance). On a link with no end its faces turn tangent at
/// ([`Blend::narrowing_to`]), that each length is its ask, on the wedge's side of the edge. On
/// one with such an end, each in length units: both clearances not below
/// `-tol`, each section's length within `[-tol, d_k + tol]` (no overrun of its ask), and
/// either both lengths their asks within `tol` (the distances) or the chord touching a face
/// (a clearance within `tol` of zero) with each length within `tol` of the common fraction `s
/// = (L_1 + L_2) / (d_1 + d_2)` of its ask, `|L_k - s d_k| <= tol` (the taper; the fraction's
/// mismatch as the length it moves each rail's foot) and the touch the wedge's limit on its
/// positive branch: a touching face whose clearance closes as the fraction grows ([`closes`]),
/// resolved; or, both lengths within `tol` of zero, a known tangent run-out ([`runs_out`]).
/// Every station's taper has a zero root, both feet on the spine's point touching both faces,
/// which is no limit where the wedge opens (t2 1218zzGF): there both clearances open and the
/// root is refused, as is a tiny root whose clearances' change is not resolved (no other seed
/// is tried). Read from the root, not from which
/// system [`taper_bind`] picks there. A root of the chosen system alone does not tell the
/// wrong branches apart: the distances' mirror root across the edge (a clearance `-d`), or a
/// taper's root on the clear face with both feet across the edge. `false` where the wedge has
/// no reading ([`wedge_read`]'s `None`: the turn or a traversal not resolved, the root's law
/// not decided), but for the zero-width end at a known tangent run-out ([`runs_out`]) with
/// both held lengths, leads included, within `tol` of zero (the chamfer tapered to nothing
/// where its faces turn tangent: the law holds with no sides). Feet near the spine's point
/// alone are no such end: a missing jet, a lead or a traversal not read leave it `None` too
/// (t2 1218zzFG).
///
/// `tol` is the rounding of the rows the root solves, not a modelling tolerance: Newton
/// settles a held chamfer at its residual (`Settle::Residual`), whose rows are differences of
/// points of size up to `|c| + d_1 + d_2`, each rounded to `eps` of that; `2^10 eps` of it
/// covers their accumulation over the rows and the lengths' sums (the quadrature's error is
/// the same function on both sides of each row, so it does not enter). It grants clearance,
/// so it is bounded by the net's accuracy ([`crate::health::NET_TOL`], a tenth of the default
/// zone; t2 1218zzFG: at `|c| = 1e8` the rounding's bound alone is 2.27e-5): past it a
/// clearance or length is held to that accuracy, and a root that misses it is refused.
fn wedge_accepts(
    blend: &Blend,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    held: [(f64, Vec3); 2],
    work: &mut Work<'_>,
) -> bool {
    if leaves_behind(blend, t, c, d, uv, work) {
        return false;
    }
    if let Size::Angled {
        distance,
        angle,
        on,
    } = *blend.size()
    {
        return angle_accepts(blend, (distance.mm(), angle, on), c, d, uv, held);
    }
    let Size::Chords([d1, d2]) = blend.size() else {
        return false;
    };
    let (d1, d2) = (d1.mm(), d2.mm());
    let tol = (1024.0 * f64::EPSILON * (c.length() + d1 + d2)).min(crate::health::NET_TOL);
    if blend.narrows() == [false; 2] {
        // the distances hold: each length its ask, on the wedge's side of the edge (the
        // mirror root across it lies behind both faces). A chord that comes out of one face
        // is the run's to refuse, by the face ([`super::Blend::chord_crosses`]).
        let behind = wedge_read(blend, t, c, d, uv, held, work).is_some_and(|w| {
            let [g1, g2] = w.gap;
            g1 < -tol && g2 < -tol
        });
        return !behind
            && lengths(blend, c, uv, held)
                .is_some_and(|[l1, l2]| (l1 - d1).abs() <= tol && (l2 - d2).abs() <= tol);
    }
    let Some(w) = wedge_read(blend, t, c, d, uv, held, work) else {
        // the zero-width end: tapered to nothing at a known tangent run-out, both held
        // lengths (leads included) gone to zero; the law holds whatever the wedge's sides
        let [s1, s2] = blend.supports();
        let [(h1, _), (h2, _)] = held;
        let [k1, k2] = uv;
        let gone = |s: &Support, uv: Point2, h: f64| {
            s.surface()
                .jet::<0>(uv, ABOVE)
                .get(0, 0)
                .is_some_and(|p| ((p - c).length() + h).abs() <= tol)
        };
        return gone(s1, k1, h1) && gone(s2, k2, h2) && runs_out(blend, t, c, d, uv, d1 + d2, work);
    };
    let [l1, l2] = w.len;
    let [g1, g2] = w.gap;
    let clear = g1 >= -tol && g2 >= -tol;
    let within = [(l1, d1), (l2, d2)]
        .iter()
        .all(|(l, d)| *l >= -tol && *l <= d + tol);
    let full = (l1 - d1).abs() <= tol && (l2 - d2).abs() <= tol;
    let s = (l1 + l2) / (d1 + d2);
    let fraction = [(l1, d1), (l2, d2)]
        .iter()
        .all(|(l, d)| (l - s * d).abs() <= tol);
    // the taper's root: at nothing only at a verified tangent run-out; else a touch whose
    // clearance closes as the fraction grows (t2 1218zzGF: the zero root of an opening wedge
    // touches both faces and is no limit)
    let mut limited = || {
        if l1 <= tol && l2 <= tol {
            return runs_out(blend, t, c, d, uv, d1 + d2, work);
        }
        let shut = closes(blend, d, uv, &w, held);
        [g1, g2]
            .iter()
            .zip(shut)
            .any(|(g, shut)| g.abs() <= tol && shut == Some(true))
    };
    clear && within && (full || (fraction && limited()))
}

/// Whether a root of [`angled`] is the chamfer asked: foot `on` its distance along its section,
/// and the other foot on the angle's line ahead of it (the row holds behind it too), both to the
/// rounding of [`wedge_accepts`]. A chord that comes out of a face is the run's to refuse
/// ([`super::Blend::chord_crosses`]).
fn angle_accepts(
    blend: &Blend,
    (distance, angle, on): (f64, f64, usize),
    c: Vec3,
    d: Vec3,
    uv: [Point2; 2],
    held: [(f64, Vec3); 2],
) -> bool {
    let read = || {
        let [s1, s2] = blend.supports();
        let [k1, k2] = uv;
        let a = foot(&jet_at(s1.surface(), k1)?, s1.side().sign());
        let b = foot(&jet_at(s2.surface(), k2)?, s2.side().sign());
        let across = b.p - a.p;
        let (own, chord) = if on == 0 { (a, across) } else { (b, -across) };
        let (_, slope) = held.get(on)?;
        let to_edge = edgeward(blend, on, uv, *slope, d).ok()?;
        let length = *lengths(blend, c, uv, held)?.get(on)?;
        let (sin, cos) = scx_num::fmath::sin_cos(angle);
        let d = unit(d)?;
        // along the section to the edge, and square to it towards the wedge
        let along = unit(d.cross(own.m))? * to_edge;
        let up = unit(own.m - d * own.m.dot(d))?;
        let ahead = chord.dot(along * cos + up * sin);
        let off = chord.dot(along * sin - up * cos);
        let reach = c.length() + distance + chord.length();
        let tol = (1024.0 * f64::EPSILON * reach).min(crate::health::NET_TOL);
        Some((length - distance).abs() <= tol && off.abs() <= tol && ahead > tol)
    };
    read().unwrap_or(false)
}

/// Each section's whole length to the foot at `uv`, its chord from the spine's point `c` and
/// what `held` ([`held_lengths`]) adds to it; `None` where a foot has no point.
fn lengths(
    blend: &Blend,
    c: Vec3,
    [k1, k2]: [Point2; 2],
    [(h1, _), (h2, _)]: [(f64, Vec3); 2],
) -> Option<[f64; 2]> {
    let [s1, s2] = blend.supports();
    let to = |s: &Support, uv: Point2| {
        let foot = s.surface().jet::<0>(uv, ABOVE).get(0, 0)?;
        Some((foot - c).length())
    };
    Some([to(s1, k1)? + h1, to(s2, k2)? + h2])
}

/// Whether a held chamfer's station at `t` with its feet at `uv` stands either foot short of
/// its distance by more than `tol` ([`Blend::narrowed`]).
pub(super) fn short_of_asks(blend: &Blend, t: f64, uv: [Point2; 2], tol: f64) -> bool {
    let Size::Chords(asks) = blend.size() else {
        return false;
    };
    lengths_at(blend, t, uv).is_some_and(|l| l.iter().zip(asks).any(|(l, ask)| *l < ask.mm() - tol))
}

/// A held chamfer's lengths along its faces at the station at `t`, its feet at `uv`
/// ([`Blend::held_lengths_at`]).
pub(super) fn lengths_at(blend: &Blend, t: f64, uv: [Point2; 2]) -> Option<[f64; 2]> {
    let (c, d) = heading(blend, t);
    let held = alone(|work| held_lengths(blend, t, c, d, uv, work)).ok()?;
    lengths(blend, c, uv, held)
}

/// The length along the section from the spine's point `c` over the face rolled off (`lead`) to its
/// seam and on over `s` to the foot at `uv` (row `PF5145`): the seam's point `X` in the plane
/// through `c` square to `d` (on a straight seam, its line's one crossing, past the span too
/// (row PF5695); else the sign change of `(C(s) - c) . d` among sixteen samples of the
/// seam's span nearest the foot, or a sample where it is zero, then Newton), its `uv` on the
/// surface rolled off (Newton from the lead's seed, no search), and [`section_arc`] on each side of
/// it, the second signed: negative for a foot on `s` read back short of the seam (away from `c`'s
/// side of `X` along the chord `X - c`). `None` where no sample changes sign or is zero, a solve
/// fails, or the seam's point stands off `s` by more than [`SEAM_OFF`].
///
/// Row PF5629: at the station through the vertex where the seam ends ([`super::SeamVertex`],
/// the roll-on piece's End plane at an open end on the seam's vertex) the seam's point is the
/// spine's point: nothing of the section lies on the face rolled off, and the length is the
/// support's own section from the spine's point. Known from the vertex the trace recorded, never
/// from how near the plane comes to the seam: read by its signs there the plane's residual at
/// the span's end is rounding (8.9e-15 on the tilted top's arc), no sample changes sign, and the
/// station refused `NoSection`. Only a straight seam crossing the plane (t2 1218zzB5): a curved
/// seam through the vertex may meet the plane again, where the section really crosses onto `s`.
fn led_arc(
    lead: &super::RolledOff,
    s: &Surface,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<(f64, Vec3)> {
    let Crossing::At(x, x_uv, s_at) = seam_crossing(lead, s, t, c, d, uv, work)? else {
        return section_arc(s, c, d, c, uv, work).zip(arc_slope(s, d, c, s.jet::<1>(uv, ABOVE)));
    };
    let f = s.jet::<0>(uv, ABOVE).get(0, 0)?;
    let on = lead_on(lead, x_uv, s_at, d)?;
    // the slope's sense at the seam is the section's own way across it ([`lead_on`]), as the
    // length's below: the chord `X - c` has no direction where the plane meets the seam at the
    // spine's point
    let (slope, x_on_s) = led_slope(&lead.surface, x_uv, s, uv, d, (x, on), work)?;
    let x = x - Point3::ORIGIN;
    // row PF1992: a lead rolled off an earlier lead's face measures over that one first (the
    // spine's `t`: the seam's own parameter was read here once, shadowing it)
    let before = match lead.before.as_deref().filter(|b| b.holds(t)) {
        // row PF5695: the spine's point past the seam (on the support's side of it, as near
        // the seam's end, two_distance_rim's arc 9e-5 past it) is short of nothing on the face
        // rolled off: its part is read back, negative, as a foot short of the seam is. Signed by
        // the chord `X - c`, whose direction is rounding only where its length is.
        None => {
            let arc = section_arc(&lead.surface, c, d, c, x_uv, work)?;
            if (x - c).dot(on) >= 0.0 { arc } else { -arc }
        }
        Some(earlier) => led_arc(earlier, &lead.surface, t, c, d, x_uv, work)?.0,
    };
    // from the seam's place on `s` itself: the seam's curve stands off `s` by up to its edge's
    // accuracy, and a leg from the curve's point, never shorter than that, would jump by twice it
    // as the foot passes the seam. A station through a rail's crossing has its foot there, and found
    // no root (row PF7802: a chamfer run on past a leaning end's round, 1e-8 off the spline top)
    let x_s = cover::Graph::beside(s, (c, d), (x, on), x_on_s)?;
    // that place is square across the section's way on, however far off along the other direction:
    // the seam run on past its trim leaves a net that curves away from it, and a length does not
    // jump the space between
    if (x_s - x).length() > SEAM_OFF {
        return None;
    }
    let after = section_arc(s, c, d, x_s, uv, work)?;
    // `before` reads only the spine's point and the seam's: the foot moves `after` alone
    // signed: a foot short of the seam (the surface rolled onto read on back past it, as a
    // support is) shortens the length, so the length runs on through the seam with no fold
    // where the seam and the faces' boundary differ within the tolerance. Row PF5695: on is
    // the section's own way across the seam, its side from the topology ([`lead_on`]), never
    // the chord `X - c`: where the plane meets the seam at the spine's point (a station
    // through the seam's end, `X = c` within rounding) the chord's direction was rounding and
    // the length came out negated (-0.8 for 0.8)
    let ahead = (f - x_s).dot(on) >= 0.0;
    Some(if ahead {
        (before + after, slope)
    } else {
        (before - after, slope)
    })
}

/// The side of its seam `lead`, a lead of support `k` of `blend`, lies on
/// ([`super::RolledOff::fin`], the one it has not read), over the lead's stretch of the spine
/// parameters `range` ([`Blend::with_lead_sides`]): the side the spine's point is on, read at the
/// station of 33 (the stretch's two ends among them) where that point stands farthest from the
/// seam, so a point that touches the seam or passes it by a little where the two end together
/// does not turn the side.
///
/// Where no station has it farther from the seam than the two are read (1e-9 mm, or the rounding
/// of their coordinates where that is larger), nothing of the section lies on the face rolled off
/// and either side gives the length to the foot, but for its sign: the side that has the
/// recorded foot ahead of the seam, where the foot stands farthest from it. `Forward` where the
/// planes meet the seam nowhere, so that no station reads the side.
pub(super) fn lead_side(
    blend: &Blend,
    k: usize,
    lead: &super::RolledOff,
    range: [f64; 2],
) -> scx_num::frame::Sense {
    use scx_num::frame::Sense;
    const STATIONS: u32 = 32;
    let Some(support) = blend.supports().get(k) else {
        return Sense::Forward;
    };
    let run = range[1] - range[0];
    // a lead that holds only past the range is read as far past its joint as the range is long
    let [a, b] = match lead.on {
        [Some(lo), None] if lo >= range[1] => [lo, lo + run],
        [None, Some(hi)] if hi <= range[0] => [hi - run, hi],
        [lo, hi] => [
            lo.map_or(range[0], |lo| lo.max(range[0])),
            hi.map_or(range[1], |hi| hi.min(range[1])),
        ],
    };
    let forward = super::RolledOff {
        fin: Sense::Forward,
        ..lead.clone()
    };
    // how far the spine's point stands behind the seam, and the foot ahead of it, along the
    // section's way on with the side `Forward`: each the reading farthest from zero
    let (mut behind, mut ahead) = (0.0_f64, 0.0_f64);
    let far = |best: &mut f64, x: f64| {
        if x.abs() > best.abs() {
            *best = x;
        }
    };
    for i in 0..=STATIONS {
        let share = f64::from(i) / f64::from(STATIONS);
        let t = if i == STATIONS {
            b
        } else {
            a + (b - a) * share
        };
        let (c, d) = heading(blend, t);
        let uv = support.rail().point(t);
        let Some(Crossing::At(x, x_uv, s_at)) =
            alone(|work| seam_crossing(&forward, support.surface(), t, c, d, uv, work))
        else {
            continue;
        };
        let Some(on) = lead_on(&forward, x_uv, s_at, d) else {
            continue;
        };
        let on = on * (1.0 / on.length());
        let x = x - Point3::ORIGIN;
        if (x - c).length() > (64.0 * f64::EPSILON * c.length()).max(1e-9) {
            far(&mut behind, (x - c).dot(on));
        }
        if let Some(f) = support.surface().jet::<0>(uv, ABOVE).get(0, 0) {
            far(&mut ahead, (f - x).dot(on));
        }
    }
    let decides = if behind == 0.0 { ahead } else { behind };
    if decides < 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    }
}

/// Where [`led_arc`]'s section crosses from the face rolled off onto `s`: `Own` where the
/// section is `s`'s own from the spine's point (the station through the seam's vertex, or a
/// lead past a joint whose plane meets no seam), else the seam's point and its `uv` on the
/// face rolled off and the seam's parameter there. `None` where no crossing is found or a
/// solve fails.
enum Crossing {
    Own,
    At(Point3, Point2, f64),
}

/// [`led_arc`]'s crossing ([`Crossing`]).
fn seam_crossing(
    lead: &super::RolledOff,
    s: &Surface,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<Crossing> {
    let Some((x, s_at)) = seam_met(lead, s, t, c, d, uv)? else {
        return Some(Crossing::Own);
    };
    let x_uv = work.point_near(&lead.surface, x, lead.seed)?;
    // row PF1992: Newton stops at a net's domain, so past it the point read is the domain's end,
    // not the crossing: the length to it stayed 0.66 where the section's own ran out to nothing,
    // and the foot came in from its distance 1 to 0.41 (angled_corner_block's rim). No length then
    let p = lead.surface.jet::<0>(x_uv, ABOVE).get(0, 0)?;
    let off = x - Point3::ORIGIN - p;
    let aside = match lead.surface.normal(x_uv, ABOVE) {
        Some(n) => off - n.as_vec() * off.dot(n.as_vec()),
        None => off,
    };
    (aside.length() <= SEAM_OFF).then_some(Crossing::At(x, x_uv, s_at))
}

/// How far, in millimetres, the seam's point may stand from the points read for it on its two
/// faces: as far as a seam's curve may stand off a face in a sound body at the default resolution.
/// On the face rolled off only what lies along the face is measured ([`seam_crossing`]; a crossing
/// past its domain stands farther), how far the seam stands off it is not; on the face rolled onto
/// it is the whole distance ([`led_arc`]), past the seam's trim too. A lead carries no accuracy
/// of its seam's edge, so a seam recorded looser than this, as one of a body of a coarser resolution
/// may be, is refused.
const SEAM_OFF: f64 = 1e-5;

/// How far apart, in millimetres at most, `span` leaves its ends on `seam` (row `PF11352`): what is
/// lost in rounding its start and the period to one number, where the span's end is that number,
/// else `None`. Far from zero that is an arc, not a rounding (at `2^44` the end of a turn is 0.0019
/// short). The curve runs no faster than its radius, or an ellipse than the larger of its semi-axes,
/// anywhere on the arc left out. Only a circle and an ellipse say that they are periodic: a NURBS
/// curve is not known to be closed.
fn whole_but(seam: &scx_curve::Curve, [a, b]: [f64; 2]) -> Option<f64> {
    let fastest = match seam {
        scx_curve::Curve::Circle(c) => c.radius().mm(),
        scx_curve::Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
        _ => return None,
    };
    let (end, lost) = scx_num::eft::two_sum(a, core::f64::consts::TAU);
    (end == b).then(|| round_up(lost.abs() * fastest))
}

/// The seam's point of [`seam_crossing`] and the seam's parameter there, its `uv` not read:
/// `Some(None)` for [`Crossing::Own`].
#[allow(clippy::option_option)]
fn seam_met(
    lead: &super::RolledOff,
    s: &Surface,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
) -> Option<Option<(Point3, f64)>> {
    // t2 1218zzB5: only a straight seam crossing the plane meets it at the vertex alone; a
    // curved one may meet it again nearer the foot (where the section reaches `s`), so it
    // keeps the search below
    let transverse = |v: &super::SeamVertex| {
        let at = if v.at_end { lead.span[1] } else { lead.span[0] };
        matches!(lead.seam, scx_curve::Curve::Line(_)) && seam_jet(lead, at).d[0].dot(d) != 0.0
    };
    if lead.vertex.is_some_and(|v| v.t == t && transverse(&v)) {
        return Some(None);
    }
    let g = |s: f64| {
        let j = seam_jet(lead, s);
        (
            (j.point - Point3::ORIGIN - c).dot(d),
            j.d[0].dot(d),
            j.point,
        )
    };
    let f = s.jet::<0>(uv, ABOVE).get(0, 0)?;
    let [a, b] = lead.span;
    // row PF5695: a straight seam is its line, over every `t` (as the faces' surfaces run on
    // past their edges): the plane meets it once, in closed form, also where the edge's span
    // ends short of the plane (a neighbour run's station near the vertex the seam ends at,
    // chain_beside_a_window's slot face, seam_neighbour's rounds, creased_island's side
    // edge at t 3.09: no sample in the span changed sign, the station refused `NoSection`).
    // A seam parallel to the plane meets it nowhere. Other seams are read over their span,
    // a straight NURBS seam too: its parameter need not run evenly along its line, so one
    // Newton step is not its crossing (hell_rim_chamfer's e136 stalled on such a reading).
    let straight = matches!(lead.seam, scx_curve::Curve::Line(_));
    let n = if straight { 0 } else { 16 };
    // the span's ends are its trims exactly: `a + (b - a) * n / n` can round past `b`, where
    // the seam is read from below at a point past a knot, on the next piece (t2 1218zzEZ)
    let at = |k: usize| match k {
        0 => a,
        k if k == n => b,
        k => a + (b - a) * (k as f64) / (n as f64),
    };
    let mut best: Option<(f64, f64, f64)> = None;
    if straight {
        let m = 0.5 * (a + b);
        let (v, dv, _) = g(m);
        let t = m - v / dv;
        if dv != 0.0 && t.is_finite() {
            best = Some((t, t, 0.0));
        }
    }
    let mut take = |t0: f64, t1: f64, p0: Point3, p1: Point3| {
        // the crossing nearest the foot: the plane may meet the seam more than once
        let far = ((p0 - Point3::ORIGIN + (p1 - Point3::ORIGIN)) * 0.5 - f).length();
        if best.is_none_or(|(_, _, m)| far < m) {
            best = Some((t0, t1, far));
        }
    };
    // the largest each coordinate of a sample is, for the rounding of a reading at the joint
    let mut size = Vec3::ZERO;
    for k in 0..n {
        let (t0, t1) = (at(k), at(k + 1));
        let ((g0, _, p0), (g1, _, p1)) = (g(t0), g(t1));
        size = Vec3::new(
            size.x.max(p0.x.abs()),
            size.y.max(p0.y.abs()),
            size.z.max(p0.z.abs()),
        );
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
            take(t0, t1, p0, p1);
        }
    }
    // row PF11352: a closed seam runs on from its end to its start, and the plane may cross it at
    // that very point (the station at a rim's own vertex, its rings' vertices beside it). The ends
    // read there are two roundings of zero: where each has the sign of the samples on its own side,
    // no interval holds the crossing, and the plane's other one, across the ring, was taken. The
    // seam is closed by its period ([`whole_but`]), never by how near its ends stand. How far apart
    // the period's rounding leaves them and the end's own distance from the plane are both within
    // the rounding of the points in space, whatever the parameter's size, and within [`SEAM_OFF`]
    if let Some(open) = whole_but(&lead.seam, lead.span).filter(|_| n > 0) {
        let ends = [a, b].map(|t| (t, g(t)));
        let [(_, (ga, ..)), (_, (gb, ..))] = ends;
        if (ga < 0.0) != (gb < 0.0) {
            let sums = (size.x + c.x.abs()) * d.x.abs()
                + (size.y + c.y.abs()) * d.y.abs()
                + (size.z + c.z.abs()) * d.z.abs();
            for (t, (off, _, p)) in ends {
                // the plane's direction turns over the reach to the seam
                let turned = (p - Point3::ORIGIN - c).length() * d.length();
                let within = SEAM_OFF.min(64.0 * f64::EPSILON * (sums + turned));
                if open <= within && off.abs() <= within {
                    take(t, t, p, p);
                }
            }
        }
    }
    // a lead past a joint ([`super::RolledOff::on`]) whose station plane meets the seam
    // nowhere in its span (the station at the joint itself, its plane through the vertex)
    // has no section on the face rolled off: the section is the support's own from the
    // spine's point
    let Some((mut lo, mut hi, _)) = best else {
        return (!lead.throughout()).then_some(None);
    };
    // the seam's parameter at the crossing, `s`: the spine's `t` stays the station's (t2
    // 1218zzBX: read as the seam's root, an earlier lead's stretch and vertex were judged at the
    // wrong station, and the length changed with the seam's parameterization)
    let mut s_at = 0.5 * (lo + hi);
    let g_lo = g(lo).0;
    for _ in 0..60 {
        let (v, dv, _) = g(s_at);
        if v == 0.0 {
            break;
        }
        if (v > 0.0) == (g_lo > 0.0) {
            lo = s_at;
        } else {
            hi = s_at;
        }
        let next = s_at - v / dv;
        s_at = if dv != 0.0 && next > lo.min(hi) && next < lo.max(hi) {
            next
        } else {
            0.5 * (lo + hi)
        };
        if (hi - lo).abs() <= f64::EPSILON * (1.0 + s_at.abs()) {
            break;
        }
    }
    Some(Some((g(s_at).2, s_at)))
}

/// The first leg of a section from the spine's point to the foot at `uv` on `s` led by
/// `lead` ([`led_arc`]): the surface it runs on, its far end (the seam's point, or the foot
/// where the section is `s`'s own) and that end's `uv` there; over a chain of leads
/// ([`super::RolledOff::before`]) the earliest's.
fn first_leg<'a>(
    lead: &'a super::RolledOff,
    s: &'a Surface,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
    work: &mut Work<'_>,
) -> Option<(&'a Surface, Vec3, Point2)> {
    match seam_crossing(lead, s, t, c, d, uv, work)? {
        Crossing::Own => Some((s, s.jet::<0>(uv, ABOVE).get(0, 0)?, uv)),
        // a seam's point on the spine's to within its difference's rounding: nothing of the
        // section lies on the face rolled off, it leaves the edge on `s` (row PF5703: its
        // tangent's sense read from a chord of 1.2e-14 at 20 from the origin is noise)
        Crossing::At(x, _, _)
            if (x - Point3::ORIGIN - c).length() <= 4.0 * f64::EPSILON * c.length() =>
        {
            Some((s, s.jet::<0>(uv, ABOVE).get(0, 0)?, uv))
        }
        // row PF5695, as [`led_arc`] reads it: the spine's point past the seam (on the
        // support's side of it, the seam's line met at or past its span's end) leaves the edge
        // on `s`. Sensed towards that crossing, behind it, the section's tangent was read
        // backwards and both feet's wedge normals with it (creased_island's roll-on piece at t
        // 3.09, the crossing 7.8e-14 behind: clearances -0.3 for a clear chamfer of 0.3)
        Crossing::At(x, x_uv, s_at)
            if (x - Point3::ORIGIN - c).dot(lead_on(lead, x_uv, s_at, d)?) < 0.0 =>
        {
            Some((s, s.jet::<0>(uv, ABOVE).get(0, 0)?, uv))
        }
        Crossing::At(x, x_uv, _) => match lead.before.as_deref().filter(|b| b.holds(t)) {
            None => Some((&lead.surface, x - Point3::ORIGIN, x_uv)),
            Some(earlier) => first_leg(earlier, &lead.surface, t, c, d, x_uv, work),
        },
    }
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
/// leg. With it, `X`'s parameters on `s`.
fn led_slope(
    lead: &Surface,
    x_uv: Point2,
    s: &Surface,
    uv: Point2,
    d: Vec3,
    (x, out): (Point3, Vec3),
    work: &mut Work<'_>,
) -> Option<(Vec3, Point2)> {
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
    let x_on_s = work.point_near(s, x, uv)?;
    let sense = tangent(s, x_on_s)?.dot(at_x);
    if !(sense != 0.0 && sense.is_finite()) {
        return None;
    }
    let at_f = tangent(s, uv)? * sense.signum();
    let m = at_x + at_f;
    let mt = m.dot(at_f);
    let g = m * (1.0 / mt);
    (mt > 0.0 && vec_finite(g)).then_some((g, x_on_s))
}

/// The section's way on across the seam at its parameter `t` (`uv` on the surface rolled off), in
/// the station's plane square to `d` (row PF5695): the surface rolled off's own section's
/// tangent there, `d x n` (`n` its natural normal), turned to leave the face rolled off. Which
/// side of the seam that face lies on is the topology's: `n x (T sense)`, `T` the seam's tangent
/// and `sense` the face's fin on the seam ([`super::RolledOff::fin`]), as the trace reads an
/// edge's faces. `None` where neither reads (a seam point of no tangent) or the plane holds the
/// surface's normal's whole turn (no section there).
fn lead_on(lead: &super::RolledOff, uv: Point2, t: f64, d: Vec3) -> Option<Vec3> {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let j = lead.surface.jet::<1>(uv, ABOVE);
    let natural = match (j.get(1, 0), j.get(0, 1)) {
        (Some(su), Some(sv)) if su.cross(sv) != zero => su.cross(sv),
        // where the partials' cross product vanishes (a pole) the surface's own normal
        _ => lead.surface.normal(uv, ABOVE)?.as_vec(),
    };
    let tangent = seam_jet(lead, t).d[0];
    let run = match lead.fin {
        scx_num::frame::Sense::Forward => tangent,
        scx_num::frame::Sense::Reversed => -tangent,
    };
    let into = natural.cross(run);
    let on = d.cross(natural);
    match on.dot(into) {
        k if k < 0.0 => Some(on),
        k if k > 0.0 => Some(-on),
        _ => None,
    }
}

/// The lead's seam's first jet at its parameter `s`, read from inside the edge's span: from
/// below at and past its upper end, else from above (t2 1218zzEH, row PF5695). The edge may end
/// at an interior C0 knot of its stored curve, whose tangent beyond the trim is not the edge's
/// (a degree-1 seam turning back past it reversed the section's way across the seam and negated
/// the length). Which end is which is the span's alone, never the fin's direction.
fn seam_jet(lead: &super::RolledOff, s: f64) -> CurveJet<1> {
    let side = if s >= lead.span[1] {
        Approach::Below
    } else {
        Approach::Above
    };
    lead.seam.jet::<1>(s, side)
}

/// [`held_at`] at the spine's parameter `t` (the middle of a series' span).
pub(super) fn held_near<T: Ring>(
    blend: &Blend,
    size: SizeAt<T>,
    t: f64,
    uv: [Point2; 2],
    held: Held,
) -> Result<SizeAt<T>, usize> {
    if !matches!(size, SizeAt::Chords(..) | SizeAt::Angled { .. }) {
        return Ok(size);
    }
    let (c, d) = heading(blend, t);
    alone(|work| held_at(blend, size, t, c, d, uv, held, work))
}

/// The system [`held_at`] picks at the feet `x` at `t` ([`Held::Read`] for any other size,
/// and where the held lengths have no answer there: the read that follows refuses as before).
pub(super) fn held_picked(blend: &Blend, t: f64, x: [f64; 4]) -> Held {
    if !blend.size().from_edge() {
        return Held::Read;
    }
    match held_near::<f64>(blend, size_at(blend.size(), t), t, uvs(x), Held::Read) {
        Ok(at) => held_of(&at),
        Err(_) => Held::Read,
    }
}

/// The system `size` names ([`Held`]).
fn held_of<T>(size: &SizeAt<T>) -> Held {
    match size {
        SizeAt::Chords(..) | SizeAt::Angled { .. } => Held::Chords,
        SizeAt::Tapered { bind, .. } => Held::Tapered(*bind),
        SizeAt::Radii(..) | SizeAt::Width(..) | SizeAt::Setbacks(..) => Held::Read,
    }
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
    jet_on(s, uv, ABOVE)
}

/// [`jet_at`] on the pieces `pieces` (`u`, then `v`) of a NURBS surface's knot lines `uv`
/// lies on.
fn jet_on(s: &Surface, uv: Point2, pieces: [Approach; 2]) -> Option<Jet<f64>> {
    let j = s.jet::<2>(uv, pieces);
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
    let entries = match size {
        Size::Chords(_) => [plane(f0), chord(f1, h1), plane(f2), chord(f3, h2)],
        // the angle's row is a length already ([`angled`])
        Size::Angled { on: 0, .. } => [plane(f0), chord(f1, h1), plane(f2), f3],
        Size::Angled { .. } => [plane(f0), f1, plane(f2), chord(f3, h2)],
        _ => [f0, f1, f2, plane(f3)],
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
    size.from_edge() && radii.iter().any(|h| h.ends().0 < 0.0)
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
    let held = alone(|work| {
        held_at(
            blend,
            size_at(blend.size(), t),
            t,
            c,
            d,
            uv,
            Held::Read,
            work,
        )
    })
    .ok()?;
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

/// The feet's points at the parameters `uv`, nothing else of the section read: a chord's
/// section is its two feet, and at the end of a piece that closes at a tangent point (row
/// `PF1992`) they are one point, with no chord for a held length to be read along
/// ([`feet_at`]). `None` where a jet is missing or a point is not finite.
pub(super) fn points_at(blend: &Blend, uv: [Point2; 2]) -> Option<[Vec3; 2]> {
    let [s1, s2] = blend.supports();
    let [u1, u2] = uv;
    let p = [
        foot(&jet_at(s1.surface(), u1)?, s1.side().sign()).p,
        foot(&jet_at(s2.surface(), u2)?, s2.side().sign()).p,
    ];
    p.iter().all(|&x| vec_finite(x)).then_some(p)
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
    work: &mut Work<'_>,
) -> Result<([f64; 4], SectionReads), StationError> {
    let size = blend.size();
    // row PF5145: a chamfer held from the edge reads its held distances at each iterate
    // ([`held_at`]); its Newton settles at its residual, as the pin's plane solve iterates (row
    // `PF3837`), not at the first step that does not shrink (a knot 1.3e-3 short of the root on
    // the leaning wall's run on past its end, when the Jacobian still held the distances fixed;
    // row PF5609 put their change in it, [`held_columns`])
    let settle = if size.from_edge() {
        Settle::Residual
    } else {
        settle
    };
    // why the iterate read last has no value: a step's end that had none, and was then halved into
    // one that has, says nothing of why Newton ended (t2 1245A)
    let mut missing = None;
    let mut reads = SectionReads::default();
    // row PF5703 (t2 1218zzHD): Newton settles within a system ([`linearised_with`] names each
    // iterate's): at a switch the taper's first correction can exceed the distances' last step,
    // and a settling test across the switch returned the iterate before taking it
    let Ok(root) = newton_in_systems(start, settle, |x| {
        missing = None;
        Ok::<_, Infallible>(
            match linearised_with(blend, t, x, (c, d), [ABOVE; 2], work, &mut reads) {
                Ok(((f, columns), system, _)) => Some((f, columns, system)),
                Err(m) => {
                    missing = m;
                    None
                }
            },
        )
    });
    if work.ended() {
        let support = match missing {
            Some(Missing::Section(k)) => k,
            _ => 0,
        };
        return Err(unread(t, support, work));
    }
    match missing {
        Some(Missing::Foot(support)) => return Err(StationError::NoFoot { t, support }),
        Some(Missing::Section(support)) => return Err(StationError::NoSection { t, support }),
        None => {}
    }
    let root = root.ok_or(StationError::Undecided { t, residual: None })?;
    // row PF5703 (t2 1218zzEJ): a held chamfer's root is the wedge's law's, not only its
    // chosen system's
    if size.from_edge() {
        let held = reads
            .lengths(blend, t, (c, d), uvs(root), work)
            .map_err(|support| unread(t, support, work))?;
        let accepted = wedge_accepts(blend, t, c, d, uvs(root), held, work);
        if work.ended() {
            return Err(unread(t, 0, work));
        }
        if !accepted {
            return Err(StationError::Undecided { t, residual: None });
        }
    }
    Ok((root, reads))
}

/// The station's system's value and its Jacobian's columns in the feet ([`linearised`]).
pub(super) type System = ([f64; 4], [[f64; 4]; 4]);

/// What [`linearised_with`] did not find at the feet asked for: a support's foot, or a
/// held chord's section on a support.
#[derive(Clone, Copy)]
enum Missing {
    Foot(usize),
    Section(usize),
}

/// The supports' feet at the parameters `x`, each read on the pieces `pieces` of the knot
/// lines it lies on ([`jet_on`]).
fn feet_on(
    blend: &Blend,
    x: [f64; 4],
    pieces: [[Approach; 2]; 2],
) -> Result<[Foot<f64>; 2], Option<Missing>> {
    let [s1, s2] = blend.supports();
    let [x1, x2] = uvs(x);
    let [on1, on2] = pieces;
    let read = |k: usize, s: &Support, uv, on| {
        jet_on(s.surface(), uv, on)
            .map(|j| foot(&j, s.side().sign()))
            .filter(|f| vec_finite(f.m) && vec_finite(f.mu) && vec_finite(f.mv))
            .ok_or(Some(Missing::Foot(k)))
    };
    Ok([read(0, s1, x1, on1)?, read(1, s2, x2, on2)?])
}

/// The station's system at `t` and the feet's parameters `x` (no solve) and its Jacobian's
/// columns in `x`, as Newton reads them ([`root_near`]), with which system it is: 0 another
/// size's, 1 the distances', 2 + bind the taper's (row `PF5703`). `c` and `d` are the spine's
/// point and derivative at `t`, each support read on the pieces `pieces` of the knot lines its
/// foot lies on ([`jet_on`]), and with the feet's points. `Err(None)` where a value is not finite.
fn linearised_with(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    (c, d): (Vec3, Vec3),
    pieces: [[Approach; 2]; 2],
    work: &mut Work<'_>,
    reads: &mut SectionReads,
) -> Result<(System, u8, [Vec3; 2]), Option<Missing>> {
    let [a, b] = feet_on(blend, x, pieces)?;
    let at = size_at(blend.size(), t);
    let read = |v: Value<f64>, system: u8| {
        let ok = value_finite(&v);
        ok.then_some(((v.f, v.columns), system, [a.p, b.p]))
            .ok_or(None)
    };
    if let SizeAt::Angled {
        d: ask,
        cos,
        sin,
        on,
    } = at
    {
        // the distance and the angle's own way to the edge, read on the foot they are held at
        let (short, g) = reads
            .one(blend, on, t, (c, d), uvs(x), work)
            .map_err(|k| Some(Missing::Section(k)))?;
        let to_edge = edgeward(blend, on, uvs(x), g, d).map_err(|k| Some(Missing::Section(k)))?;
        let h = ask - short;
        let at = SizeAt::Angled {
            d: h,
            cos,
            sin: sin * to_edge,
            on,
        };
        let mut v = system(&a, &b, at, c, d);
        let own = if on == 0 {
            (&a, h, g, 0)
        } else {
            (&b, h, g, 2)
        };
        held_columns(&mut v.columns, [own], c);
        return read(v, 1);
    }
    let SizeAt::Chords(d1, d2) = at else {
        return read(system(&a, &b, at, c, d), 0);
    };
    let held = reads
        .lengths(blend, t, (c, d), uvs(x), work)
        .map_err(|k| Some(Missing::Section(k)))?;
    let [(short1, g1), (short2, g2)] = held;
    // row PF5703: where the wedge limits the chord the iterate solves the taper's
    // equations ([`taper_bind`], as [`held_at`] picks them)
    if let Some(bind) = taper_bind(blend, t, c, d, uvs(x), held, work) {
        let at = SizeAt::Tapered {
            d: [d1, d2],
            short: [short1, short2],
            bind,
        };
        let mut v = system(&a, &b, at, c, d);
        tapered_columns(&mut v.columns, [(&a, g1, 0), (&b, g2, 2)], [d1, d2]);
        return read(v, if bind == 0 { 2 } else { 3 });
    }
    let (h1, h2) = (d1 - short1, d2 - short2);
    let mut v = system(&a, &b, SizeAt::Chords(h1, h2), c, d);
    held_columns(&mut v.columns, [(&a, h1, g1, 0), (&b, h2, g2, 2)], c);
    read(v, 1)
}

/// The station's system at `t` and the feet's parameters `x` (no solve) and its Jacobian's
/// columns in `x`: [`linearised_with`] at the spine's heading there from `side`, each foot read on the
/// pieces `pieces` (`u1, v1, u2, v2`) of the knot lines it lies on. `None` where a foot, a held
/// section or a value is missing.
pub(super) fn linearised(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    pieces: [Approach; 4],
    side: Approach,
) -> Option<System> {
    if !t.is_finite() {
        return None;
    }
    let [a, b, c, d] = pieces;
    let at = heading_from(blend, t, side);
    let read = alone(|work| {
        linearised_with(
            blend,
            t,
            x,
            at,
            [[a, b], [c, d]],
            work,
            &mut SectionReads::default(),
        )
    });
    read.ok().map(|(system, ..)| system)
}

/// How many ulps of the largest number a foot is summed from ([`summed_from`]) its point is taken to be
/// off by in [`held_reading`]: its surface's frame, products and sums, and the spine's point.
const FOOT_ULPS: f64 = 8.0;

/// What a sampled knot of a held chamfer reads at its feet `x` at `t` (row `PF7444`): the system
/// that holds there, as [`held_picked`], and how far, in each parameter, rounding may put `x` from
/// the station. That is `|J^-1| r`, `J` the system's Jacobian there and `r` what its rows are off
/// by where each foot's point `F_k` is off by [`FOOT_ULPS`] of the numbers it is summed from, `q_k`:
///
/// - `(F_k - c) . D` by `q_k |D|`, `(|F_k - c|^2 - h^2) / 2` by `q_k |F_k - c|`;
/// - the angle's row of [`Size::Angled`], `C . m` over a unit line, by `q_1 + q_2`;
/// - the taper's `L_1 d_2 - L_2 d_1` by `q_1 d_2 + q_2 d_1`, and its `(F_2 - F_1) . m` by
///   `q_1 + q_2`.
///
/// To first order in the rounding, as Newton's last step is. Where the faces turn tangent the
/// taper's last row turns with the feet by the faces' angle alone, so the feet are known to the
/// rounding over that angle: 3e-10 at 1e-5 of it, far over the curve's miss between two knots so
/// near each other. No such reading of another size (0), nor where the system is singular, as at the
/// closing point itself.
pub(super) fn held_reading(blend: &Blend, t: f64, x: [f64; 4]) -> (Held, [f64; 4]) {
    // the two distances, which only the taper's rows read; a distance and angle never tapers
    let (d1, d2, angle_on) = match size_at(blend.size(), t) {
        SizeAt::Chords(d1, d2) => (d1, d2, None),
        SizeAt::Angled { on, .. } => (0.0, 0.0, Some(on)),
        _ => return (Held::Read, [0.0; 4]),
    };
    let (c, d) = heading(blend, t);
    let read = alone(|work| {
        linearised_with(
            blend,
            t,
            x,
            (c, d),
            [ABOVE; 2],
            work,
            &mut SectionReads::default(),
        )
    });
    let Ok(((_, columns), system, [p1, p2])) = read else {
        return (held_picked(blend, t, x), [0.0; 4]);
    };
    let [s1, s2] = blend.supports();
    let [uv1, uv2] = uvs(x);
    let off = |s: &Support, p: Vec3, uv: Point2| {
        FOOT_ULPS * f64::EPSILON * summed_from(s.surface(), p, uv).max(c.length())
    };
    let (q1, q2) = (off(s1, p1, uv1), off(s2, p2, uv2));
    let plane = d.length();
    let (held, rows) = match system {
        2 | 3 => (
            Held::Tapered(usize::from(system != 2)),
            [q1 * plane, q1 * d2 + q2 * d1, q2 * plane, q1 + q2],
        ),
        _ => {
            // the angle's row is the chord across a unit line ([`angled`]), off by both feet
            let row = |k: usize, by: f64| match angle_on {
                Some(on) if on != k => q1 + q2,
                _ => by,
            };
            (
                Held::Chords,
                [
                    q1 * plane,
                    row(0, q1 * (p1 - c).length()),
                    q2 * plane,
                    row(1, q2 * (p2 - c).length()),
                ],
            )
        }
    };
    let unsettled = columns.inverse_of_columns().map(|inverse| {
        inverse.map(|row| row.iter().zip(rows).map(|(a, r)| a.abs() * r).sum::<f64>())
    });
    let read = unsettled.filter(|u| u.iter().all(|v| v.is_finite()));
    (held, read.unwrap_or([0.0; 4]))
}

/// The change along `t` of [`linearised`]'s system with the feet held at `x`, the spine read
/// from `side`: only the spine and the size move, so it is closed in the spine's second
/// jet. With `C'` and `D'` the changes of the spine's point and heading, `r_k'` the
/// offsets' and `v_k = p_k + m_k r_k` the offset points, the rows are
/// `m_1 r_1' - m_2 r_2'` and `(m_1 r_1' - C') . D + (v_1 - C) . D'`. `None` where a foot or a
/// value is missing, and for a chamfer held from the edge ([`Size::from_edge`]): what
/// the bend takes off each distance changes along `t` too, by no closed form, and its rate is
/// read between solved feet ([`Blend::sampled_dx`], row `PF1992`).
pub(super) fn drift(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    pieces: [Approach; 4],
    side: Approach,
) -> Option<[f64; 4]> {
    let size = blend.size();
    if !t.is_finite() || size.from_edge() {
        return None;
    }
    let sj = blend.spine().jet::<2>(t, side);
    let c = sj.point - Point3::ORIGIN;
    let [c1, c2] = sj.d;
    let (d, d1) = match blend.lead_at(t) {
        Some(l) => {
            let l = l.jet::<1>(t);
            (l.point - Point3::ORIGIN, pick1(&l.d))
        }
        None => (c1, c2),
    };
    let [pu, pv, qu, qv] = pieces;
    let [a, b] = feet_on(blend, x, [[pu, pv], [qu, qv]]).ok()?;
    let at = size_at(size, t);
    let [v1, _] = system(&a, &b, at, c, d).centres;
    // the offsets' own change: a law's rate, over the normals' gap for a width
    let rate = match size {
        Size::Law(law) => match law.measure() {
            Measure::Radius => law.rate(t),
            Measure::ChordWidth => law.rate(t) / (a.m - b.m).length(),
        },
        _ => 0.0,
    };
    let g = (a.m - b.m) * rate;
    let f = [g.x, g.y, g.z, (a.m * rate - c1).dot(d) + (v1 - c).dot(d1)];
    f.iter().all(|v| v.is_finite()).then_some(f)
}

/// The held lengths' change with the feet in [`tapered`]'s Jacobian (row `PF5703`, as
/// [`held_columns`] for [`chords`]): the fraction's row `L_1 d_2 - L_2 d_1` reads each length
/// `L_k`'s whole gradient `g_k` in its foot's point ([`held_lengths`]), not its straight
/// distance's alone, `d_2 g_1 . dF_1 - d_1 g_2 . dF_2`. Without it the taper's Newton held the
/// sections' excess fixed over a step, and from a start well along a bending section did not
/// settle.
fn tapered_columns(
    columns: &mut [[f64; 4]; 4],
    feet: [(&Foot<f64>, Vec3, usize); 2],
    [d1, d2]: [f64; 2],
) {
    for ((foot, g, k), w) in feet.into_iter().zip([d2, -d1]) {
        for (j, s) in [(k, foot.su), (k + 1, foot.sv)] {
            if let Some(entry) = columns.get_mut(j).and_then(|col| col.get_mut(1)) {
                *entry = w * g.dot(s);
            }
        }
    }
}

/// The held distances' change with the feet in [`chords`]' Jacobian `columns` (row `PF5609`):
/// for each foot (its jet, its held distance `h = d - L + |e|`, `L`'s gradient `g` in the foot's
/// point and the foot's first unknown), the distance's row `(|e|^2 - h^2) / 2` gains
/// `-h dh = h (g - e / |e|) . dF` with `e = F - c`. Without it Newton held the distances fixed
/// over a step and diverged from starts 0.02 or more along the run.
fn held_columns<const N: usize>(
    columns: &mut [[f64; 4]; 4],
    feet: [(&Foot<f64>, f64, Vec3, usize); N],
    c: Vec3,
) {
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
    reads: &mut SectionReads,
) -> Option<([Point3; 2], Point3, Value<f64>)> {
    let [s1, s2] = blend.supports();
    let [h1, h2] = uvs(x);
    let a = foot(&jet_at(s1.surface(), h1)?, s1.side().sign());
    let b = foot(&jet_at(s2.surface(), h2)?, s2.side().sign());
    let held = alone(|work| {
        held_with(
            blend,
            size_at(blend.size(), t),
            t,
            c,
            d,
            [h1, h2],
            Held::Read,
            work,
            reads,
        )
    })
    .ok()?;
    let v = system(&a, &b, held, c, d);
    let [v1, v2] = v.centres;
    let centre = Point3::ORIGIN + (v1 + v2) * 0.5;
    Some(([Point3::ORIGIN + a.p, Point3::ORIGIN + b.p], centre, v))
}

/// The seed of a held chamfer's station at `t` from the station `near` before it (row
/// `PF5703`, the coordinator's 12-19 ruling): each foot's offset from the spine's point,
/// `F_k - c_0`, turned with the spine's direction (the least rotation taking `d_0` to `d`)
/// into the new station's plane and stood off the new spine's point `c`, the foot then put on
/// its support at that point's distance along that direction in the plane: Newton on
/// `(S(uv) - c) . d = 0`, `(S(uv) - c) . w = |F_k - c_0|` (`w` the turned offset's direction)
/// from the foot's own parameters. The rails' first-order prediction ([`super::RailKnot::ahead`])
/// runs on in each support's parameters, which on a bending rim and a long step puts a foot
/// past the edge (a plane support's foot 0.2 outside the outline of `cavity_rim_chamfer`,
/// seeded 17 mm back along the rim): the held distances' Newton then settled at the mirror
/// root across the edge, a foot at its distance on the wrong side, which the wedge's law
/// refuses (gap `-d`). The turned offset keeps each foot on its face's side of the edge.
/// Newton stops at its last finite iterate, the foot's own parameters at worst (a seed, not a
/// result: the station's Newton and proof decide the root).
pub(super) fn held_seed(blend: &Blend, near: &FeetNear, t: f64) -> [Point2; 2] {
    let (c0, d0) = heading(blend, near.t);
    let (c, d) = heading(blend, t);
    let unit = |v: Vec3| v * (1.0 / v.length());
    let (a, b) = (unit(d0), unit(d));
    let w = a.cross(b);
    let cos = a.dot(b);
    // the least rotation taking `a` to `b`: `v + w x v + w x (w x v) / (1 + a . b)`
    let turn = |v: Vec3| {
        if cos > -1.0 {
            v + w.cross(v) + w.cross(w.cross(v)) * (1.0 / (1.0 + cos))
        } else {
            v - b * v.dot(b)
        }
    };
    let [s1, s2] = blend.supports();
    let mut seed = near.uv;
    for ((s, uv), f) in [s1.surface(), s2.surface()]
        .into_iter()
        .zip(&mut seed)
        .zip(near.feet)
    {
        let e = turn(f - Point3::ORIGIN - c0);
        let reach = e.length();
        if !vec_finite(e) || reach <= 0.0 {
            continue;
        }
        let dir = e * (1.0 / reach);
        // each iterate is kept only where its jet is read, so the seed stays on the support
        let mut x = *uv;
        for _ in 0..8 {
            let j = s.jet::<1>(x, ABOVE);
            let (Some(p), Some(su), Some(sv)) = (j.get(0, 0), j.get(1, 0), j.get(0, 1)) else {
                break;
            };
            *uv = x;
            let g = [(p - c).dot(d), (p - c).dot(dir) - reach];
            let (m00, m01, m10, m11) = (su.dot(d), sv.dot(d), su.dot(dir), sv.dot(dir));
            let det = m00 * m11 - m01 * m10;
            let du = (m11 * g[0] - m01 * g[1]) / det;
            let dv = (m00 * g[1] - m10 * g[0]) / det;
            if !(du.is_finite() && dv.is_finite()) {
                break;
            }
            x = Point2::new(x.x - du, x.y - dv);
            if du.abs() + dv.abs() <= f64::EPSILON * (1.0 + x.x.abs() + x.y.abs()) {
                if s.jet::<0>(x, ABOVE).get(0, 0).is_some() {
                    *uv = x;
                }
                break;
            }
        }
    }
    seed
}

/// [`solve_from`] without its proof: the same root's feet and centre, and what is left of
/// the system there.
pub(super) fn feet_from(blend: &Blend, t: f64, start: [f64; 4]) -> Result<FeetNear, StationError> {
    feet_until(blend, t, start, Settle::Step, Approach::Above)
}

/// [`feet_from`] with the spine read from `side`: at a joint of two spine curves, or a knot the
/// spine turns at, the feet its piece on that side has.
pub(super) fn feet_on_side(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    side: Approach,
) -> Result<FeetNear, StationError> {
    feet_until(blend, t, start, Settle::Step, side)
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
    feet_settled_on_side(blend, t, start, Approach::Above)
}

/// [`feet_settled_from`] with the spine read from `side`, as [`feet_on_side`] reads it.
pub(super) fn feet_settled_on_side(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    side: Approach,
) -> Result<FeetNear, StationError> {
    feet_until(blend, t, start, Settle::Residual, side)
}

/// [`feet_from`], Newton settled by `settle`, the spine read from `side`.
fn feet_until(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    settle: Settle,
    side: Approach,
) -> Result<FeetNear, StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let (c, d) = heading_from(blend, t, side);
    let (x, mut reads) = alone(|work| root_near(blend, t, start, (c, d), settle, work))?;
    let undecided = StationError::Undecided { t, residual: None };
    let (feet, centre, v) = value_at(blend, t, x, c, d, &mut reads).ok_or(undecided)?;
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
// root can be proved more tightly. Refine only the inclusion test,
// at a point or over a run `ts`, on a box whose natural Krawczyk
// image protrudes. A box that already certifies the station keeps
// exactly its image, including the enclosure used to predict the
// next rail step. Over a run the Jacobian at the proved root is
// refined too (`over_met_on`): the span's series divide by it.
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
    if !surfaces.iter().any(|s| matches!(s, Surface::Cylinder(_))) {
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

/// How far a station's feet may lie outside the box proved to hold the root, relative to their
/// size, and still be the root to its rounding: as far as Krawczyk's first box reaches past
/// Newton's step ([`scx_algo::krawczyk::krawczyk_region`]).
const SETTLED: f64 = 1e-12;

/// [`solve_from`]; where `read_over`, with [`solve_over`]'s answer.
///
/// Newton stops at the first step that does not shrink ([`Settle::Step`]), which may be one on
/// its way in: from rails with the feet's heights right and their angles a little off, the first
/// step moves the heights by as much as the second moves them back, and the feet were 3e-3 mm off
/// a root the next two steps meet to its rounding. The box proved about such feet does not hold
/// them. So Newton runs on from there, and the station is read and proved again where that ends in
/// the box, if both proofs are of one root ([`same_root`]). Else the first station stays, as where
/// its feet lie in its box, to the bit.
// perf: a station whose feet lie outside its box runs Newton on and is proved twice; any other
// pays the comparison alone
fn proved_from(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    read_over: bool,
) -> Result<(Station, Option<Result<Over, Miss>>), StationError> {
    let first = proved_at_newtons(blend, t, start, read_over)?;
    let station = &first.station;
    let [h1, h2] = station.uv;
    let feet = [h1.x, h1.y, h2.x, h2.y];
    // a held chamfer's Newton has run on already ([`root_near`])
    if holds(&station.proved, feet) || matches!(blend.size(), Size::Chords(_)) {
        return Ok(first.answer());
    }
    let settle = Settle::Residual;
    let Ok((on, _)) = alone(|work| root_near(blend, t, feet, heading(blend, t), settle, work))
    else {
        return Ok(first.answer());
    };
    if !holds(&station.proved, on) {
        return Ok(first.answer());
    }
    match proved_at_newtons(blend, t, on, read_over) {
        Ok(again) if again.station.bound < station.bound && same_root(blend, &first, &again) => {
            Ok(again.answer())
        }
        _ => Ok(first.answer()),
    }
}

/// A station with the box its proof ran on.
struct Solved {
    station: Station,
    /// The box in which the station's root is the only one.
    region: [Ivl; 4],
    /// [`solve_over`]'s answer, where it was asked for.
    over: Option<Result<Over, Miss>>,
}

impl Solved {
    fn answer(self) -> (Station, Option<Result<Over, Miss>>) {
        (self.station, self.over)
    }
}

/// Whether the stations `a` and `b` of `blend` at one parameter are proved to be one root: both
/// proofs read each support by the same formula, so they are of the same equations, and `b`'s box
/// lies in the region where `a`'s root is their only one
/// ([`scx_algo::krawczyk::ProvedRoot::region`]). A proof carries the piece its foot lies on past the
/// piece's end, so from two sides of a knot line the equations are two, however near.
fn same_root(blend: &Blend, a: &Solved, b: &Solved) -> bool {
    let same = |s: &Support, x: Point2, y: Point2| {
        let at = |uv| Patch::at_from(s.surface(), uv, ABOVE);
        matches!((at(x), at(y)), (Some(p), Some(q)) if p.same_formula(&q))
    };
    let [s1, s2] = blend.supports();
    let ([a1, a2], [b1, b2]) = (a.station.uv, b.station.uv);
    same(s1, a1, b1) && same(s2, a2, b2) && within(&b.station.proved, &a.region)
}

/// Whether the box `a` lies in `b`.
fn within(a: &[Ivl; 4], b: &[Ivl; 4]) -> bool {
    a.iter().zip(b).all(|(a, b)| a.lo >= b.lo && a.hi <= b.hi)
}

/// Whether `x` lies in `root`, to its rounding ([`SETTLED`]).
fn holds(root: &[Ivl; 4], x: [f64; 4]) -> bool {
    root.iter().zip(x).all(|(r, x)| {
        let slack = SETTLED * (1.0 + x.abs());
        x >= r.lo - slack && x <= r.hi + slack
    })
}

/// [`proved_from`] at the point Newton first stops at.
fn proved_at_newtons(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    read_over: bool,
) -> Result<Solved, StationError> {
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

    let (x, mut reads) = alone(|work| root_near(blend, t, start, (c, d), Settle::Step, work))?;

    // row PF5145: a chamfer held from the edge read at Newton's feet
    let at_t = alone(|work| {
        held_with(
            blend,
            size_at(size, Ivl::from(t)),
            t,
            c,
            d,
            uvs(x),
            Held::Read,
            work,
            &mut reads,
        )
    })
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
    let Some((feet, centre, v)) = value_at(blend, t, x, c, d, &mut reads) else {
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
            held: held_of(&at_t),
        })
    });
    Ok(Solved {
        station,
        region: proof.region,
        over: read,
    })
}

/// [`heading_from`] from above: the side every station is solved on.
fn heading(blend: &Blend, t: f64) -> (Vec3, Vec3) {
    heading_from(blend, t, Approach::Above)
}

/// The spine's point at `t`, read from `side`, and the direction its station's plane is square to there: `C'`,
/// or on a still end's span `D = C' / |t - t0|` ([`Blend::lead_at`], row `PF1246`), the same
/// plane read without the rounding `C'`'s direction carries near `t0`.
fn heading_from(blend: &Blend, t: f64, side: Approach) -> (Vec3, Vec3) {
    let sj = blend.spine().jet::<1>(t, side);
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
    /// The system the box was read in ([`Held`]): the series about it read the same.
    pub(super) held: Held,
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
    let (value, held) = system_over_on(blend, ts, side, x, lines, Held::Read).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = point_columns(Some(&at_x))
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let start = centred_value(blend, ts, x, lines, at_x.f, held);
    // Over a spline span a ball near the curvature radius can leave
    // almost no travel in its offset. Use the same intersection as
    // box_and_centre, including on the final root box. Its formula
    // uses the ordinary home and the spine's right-hand heading.
    let sharpen =
        ts.lo < ts.hi && side == Approach::Above && lines == OFF_LINES && spline_offset(blend);
    let read = |y| -> Result<_, Miss> {
        Ok(value(y)?.map(|mut v| {
            if sharpen {
                let _ = centred_columns(blend, ts, x, y, &at_x, &mut v);
            }
            v.columns
        }))
    };
    let proof = krawczyk_region_refined(
        x,
        c_inv,
        |_| Ok(Some(start)),
        read,
        |y, columns| station_columns(blend, ts, side, lines, x, y, columns),
    )?
    .ok_or(Miss::NoBox)?;
    let mut columns = read(proof.root)?.ok_or(Miss::NoBox)?;
    if ts.lo < ts.hi {
        station_columns(blend, ts, side, lines, x, proof.root, &mut columns);
    }
    Ok(Over {
        root: proof.root,
        region: proof.region,
        columns,
        held,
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
    // row PF5703: a point read at a station picks at the station's root
    let (value, _) = system_over_on(blend, Ivl::from(t), Approach::Above, x, lines, Held::Read)?;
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
    // row PF5703: picked at the station's root, carried on the answer ([`Over::held`])
    let (value, held) = system_over_on(blend, Ivl::from(t), side, x, lines, Held::Read)?;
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
        held,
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

/// The farthest a foot's coordinate may stand from the knot `k` and still be on its line: the
/// pin's margin, `sm_FeetOnKnots`'s `1e-9 (1 + |k|)`. Which line a foot is on is
/// [`breaks::lines_at`]'s answer, within this.
pub(super) fn on_knot(k: f64) -> f64 {
    1.0e-9 * (1.0 + k.abs())
}

/// How far each of the feet's parameters `x` of the station at `t` is uncertain: Newton's next
/// step from `x` (the system's residual there, which its last iterates only turn over), and
/// what the rounding of the system's own arguments moves the root by, `x_i`'s and `t`'s,
/// `J^-1 (|J| |x| + |F_t| |t|)` units in the last place taken all one way. Nothing where the
/// system is not read or `J` is singular: the parameter's span then decides alone.
pub(super) fn uncertainty(blend: &Blend, t: f64, x: [f64; 4]) -> [f64; 4] {
    let read = || {
        let (f, columns) = linearised(blend, t, x, [Approach::Above; 4], Approach::Above)?;
        // a held chamfer's is not read in closed form: `t`'s rounding is left out of its
        let ft = match blend.size() {
            size if size.from_edge() => [0.0; 4],
            _ => drift(blend, t, x, [Approach::Above; 4], Approach::Above)?,
        };
        Some((f, columns, columns.inverse_of_columns()?, ft))
    };
    let Some((f, columns, inv, ft)) = read() else {
        return [0.0; 4];
    };
    let mut moves = ft.map(|v| (v * t).abs());
    for (column, xi) in columns.iter().zip(x) {
        for (m, c) in moves.iter_mut().zip(column) {
            *m += (c * xi).abs();
        }
    }
    let mut out = [0.0; 4];
    for ((o, row), xi) in out.iter_mut().zip(&inv).zip(x) {
        let step: f64 = row.iter().zip(&f).map(|(r, v)| r * v).sum();
        let spread: f64 = row.iter().zip(&moves).map(|(r, m)| r.abs() * m).sum();
        *o = step.abs() + f64::EPSILON * (xi.abs() + spread);
    }
    out
}

/// How far Newton's next step from the feet `x` at `t` takes one of them over a knot line of its
/// support that it does not stand on ([`breaks::lines_at`]), the farther of the two feet where
/// both go; 0 where neither does. Where one does, `x` is no station. Where a wall
/// turns away from the ball at such a line, the ball rests on the line itself for a short way
/// along the spine: each piece's root lies past the line, on the other piece, and Newton goes
/// from one to the other until its steps stop shrinking (row PF6126).
pub(super) fn swaps_pieces(blend: &Blend, t: f64, x: [f64; 4]) -> f64 {
    let read = || {
        let (f, columns) = linearised(blend, t, x, [Approach::Above; 4], Approach::Above)?;
        Some((f, columns.inverse_of_columns()?))
    };
    let Some((f, inv)) = read() else {
        return 0.0;
    };
    let mut next = x;
    for (n, row) in next.iter_mut().zip(&inv) {
        *n -= row.iter().zip(&f).map(|(r, v)| r * v).sum::<f64>();
    }
    let [u1, v1, u2, v2] = breaks::passes_lines(blend, t, x, next);
    let foot = |x: [f64; 4], m: usize| Point2::new(at(x, 2 * m), at(x, 2 * m + 1));
    (blend
        .supports()
        .iter()
        .zip([u1 || v1, u2 || v2])
        .enumerate())
    .filter(|(_, (_, passes))| *passes)
    .map(|(m, (s, _))| (s.surface().point(foot(next, m)) - s.surface().point(foot(x, m))).length())
    .fold(0.0, f64::max)
}

/// Which feet of the station `x` at `t` stand on a knot line of their support
/// ([`breaks::lines_at`]), and the side each is read on (the pin's `sm_FeetOnKnots`, c5b6bb7):
/// a foot on a line where the support's partials to `order` differ on its two sides (it is
/// `C^(p - multiplicity)` there) is taken on the piece it moves into as `t` grows (the sign of
/// `rate`'s, the feet's derivative along `t`, read only where some foot is on such a line),
/// or with `approach` [`Approach::Below`] the one it comes from. [`OFF_LINES`] where no foot
/// is, or `rate` gives nothing. `rate` is asked on the lines the feet stand on, each read from
/// above (row PF7425).
pub(super) fn feet_on_lines(
    blend: &Blend,
    t: f64,
    x: [f64; 4],
    approach: Approach,
    order: usize,
    rate: impl FnOnce(Lines) -> Option<[f64; 4]>,
) -> Lines {
    let mut on = Vec::new();
    for (q, line) in breaks::lines_at(blend, t, x).into_iter().enumerate() {
        if let Some(k) = line
            && breaks::breaks_to(blend, q, k, order)
        {
            on.push((q / 2, q % 2, q, k));
        }
    }
    if on.is_empty() {
        return OFF_LINES;
    }
    let sided = |side: &dyn Fn(usize) -> Approach| {
        let mut lines = OFF_LINES;
        for &(s, c, q, k) in &on {
            if let Some(slot) = lines.get_mut(s).and_then(|l| l.get_mut(c)) {
                *slot = Some((side(q), k));
            }
        }
        lines
    };
    let Some(dx) = rate(sided(&|_| Approach::Above)) else {
        return OFF_LINES;
    };
    sided(&|q| {
        let up = (dx.get(q).copied().unwrap_or(0.0) >= 0.0) == (approach == Approach::Above);
        if up { Approach::Above } else { Approach::Below }
    })
}

/// Whether the box `u x v` lies in the piece of `s` that holds `home`: always for an
/// analytic kind (its home formula is a parametrisation of the whole surface, and the
/// station's system is geometric), within the home knot span for a NURBS surface. Past the
/// domain's end the end span's polynomial is the surface (research 80, `BL8n` decision 1, as
/// `BL7n`'s decision 2 reads a face across): a support continues there as an analytic
/// formula does, so a rail can be traced past a face that fills its patch and be seen to
/// leave it. Only an interior knot bounds a piece.
pub(super) fn in_piece(s: &Surface, home: Point2, u: Ivl, v: Ivl) -> bool {
    in_piece_but(s, home, u, v, None)
}

/// [`in_piece`] for a box read on both sides of the line `beside` ([`breaks::leaves_piece_but`]).
fn in_piece_but(
    s: &Surface,
    home: Point2,
    u: Ivl,
    v: Ivl,
    beside: Option<(ParamAxis, f64)>,
) -> bool {
    let leaves = |to| breaks::leaves_piece_but(s, home, to, [false; 2], beside);
    !leaves(Point2::new(u.lo, v.lo)) && !leaves(Point2::new(u.hi, v.hi))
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
    held: Held,
) -> Option<(impl Fn([Ivl; 4]) -> Tried + '_, Held)> {
    system_over_on(blend, ts, side, x, OFF_LINES, held)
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
    let (value, _) = system_over_on(blend, Ivl::from(t), side, x, lines, Held::Read)?;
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
    let (value, _) = system_over_on(blend, Ivl::from(t), side, x, lines, Held::Read)?;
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
    let f = system_over(blend, Ivl::from(t), Approach::Below, x, ov.held)?.0(p.map(Ivl::from))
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
        // the joined system is one: a held chamfer's equations as its first piece picks them
        let mut held = Held::Read;
        for (lines, x, _) in pieces {
            let (value, picked) = system_over_on(blend, ts, Approach::Above, *x, *lines, held)?;
            held = picked;
            let columns = value(hull).ok()??.columns;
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
    let columns = system_over_on(blend, ts, Approach::Above, x, lines, Held::Read)?.0(hull)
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
    let size = size_at(blend.size(), ts);
    let held = alone(|work| held_at(blend, size, ts.mid(), cm, dm, uvs(x), ov.held, work)).ok()?;
    let fixed = |r: Ivl| scalar(r, zero);
    let held = match held {
        SizeAt::Radii(p, q) => SizeAt::Radii(fixed(p), fixed(q)),
        SizeAt::Chords(p, q) => SizeAt::Chords(fixed(p), fixed(q)),
        SizeAt::Setbacks(p, q) => SizeAt::Setbacks(fixed(p), fixed(q)),
        SizeAt::Width(p) => SizeAt::Width(fixed(p)),
        SizeAt::Angled { d, cos, sin, on } => SizeAt::Angled {
            d: fixed(d),
            cos: fixed(cos),
            sin: fixed(sin),
            on,
        },
        SizeAt::Tapered { d, short, bind } => SizeAt::Tapered {
            d: d.map(fixed),
            short: short.map(fixed),
            bind,
        },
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
    held: Held,
) -> Option<(impl Fn([Ivl; 4]) -> Tried + '_, Held)> {
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let (ci, di) = heading_over(blend, ts, side);
    let [h1, h2] = homes_on(x, lines);
    let (p1, p2) = (h1.patch(s1)?, h2.patch(s2)?);
    // row PF5145: a chamfer held from the edge read at the box's middle
    let (cm, dm) = heading(blend, ts.mid());
    // row PF5703: in the system `held` names, else the one picked there, which the box's
    // answer carries ([`Over::held`])
    let held = alone(|work| {
        held_at(
            blend,
            size_at(size, ts),
            ts.mid(),
            cm,
            dm,
            uvs(x),
            held,
            work,
        )
    })
    .ok()?;
    let read = held_of(&held);
    let value = move |y: [Ivl; 4]| -> Tried {
        let [u1, v1, u2, v2] = y;
        if !(h1.holds(surfaces[0], u1, v1) && h2.holds(surfaces[1], u2, v2)) {
            return Err(Miss::KnotLine);
        }
        let (Some(a), Some(b)) = (p1.jet(u1, v1), p2.jet(u2, v2)) else {
            return Ok(None);
        };
        let v = system(&foot(&a, signs[0]), &foot(&b, signs[1]), held, ci, di);
        Ok(value_finite(&v).then_some(v))
    };
    Some((value, read))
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
    let (value, _) =
        system_over(blend, ts, Approach::Above, home, Held::Read).ok_or(Miss::NoBox)?;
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
///
/// `held` is the system the knots about the box solve ([`Held`]; [`Held::Read`] picks it at
/// `x` and the middle of `ts`), and so for [`centre_over`], [`at_box`], [`over_box_met`] and
/// [`contraction_over`].
pub(super) fn over_box(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
    held: Held,
) -> Option<Over> {
    over_box_met(blend, ts, x, radius, held).ok()
}

/// Row `PF2590` (c): the ball's centre (the first support's offset point) enclosed at every
/// `t` of `ts` on the branch through `x`, with the box Krawczyk's test ran on (the system has
/// one root in it at each `t`); `None` where [`over_box`] does not prove the box.
pub(super) fn centre_over(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
    held: Held,
) -> Option<(Vec3<Ivl>, [Ivl; 4])> {
    let (ov, centre) = box_and_centre(blend, ts, x, radius, held).ok()?;
    Some((centre, ov.region))
}

/// The station's system over `ts` on the box `y`, each support's patch homed at `home` (a
/// point of `y`), as the box test's answer about a box that need not be proved to hold a
/// root: `y` itself and the Jacobian enclosed over it. The series about it
/// ([`super::net::feet_coefficients`]) encloses the feet's rates at every point of `y` from
/// the jets over `y` alone. `None` where the system has no finite value on `y` or `y` leaves
/// a home piece.
pub(super) fn at_box(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    y: [Ivl; 4],
    held: Held,
) -> Option<Over> {
    let (value, held) = system_over(blend, ts, Approach::Above, home, held)?;
    let columns = value(y).ok()??.columns;
    Some(Over {
        root: y,
        region: y,
        columns,
        held,
    })
}

/// [`over_box`], naming why it failed as [`over_met`] does.
pub(super) fn over_box_met(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
    held: Held,
) -> Result<Over, Miss> {
    box_and_centre(blend, ts, x, radius, held).map(|(ov, _)| ov)
}

/// An uncorrected cubic spline against a plane, at constant offsets.
///
/// Use the same span selection for tracing and fitting. A residual bound
/// can change the accepted end span even when both fits prove the distance
/// tolerance. This changes the end normals read at a subsequent shallow
/// joint. Keep the direct series on linear and conic pieces and on higher
/// degrees, where the homogeneous patch itself has terms past the cubic.
pub(super) fn spline_offset(blend: &Blend) -> bool {
    if !matches!(blend.size(), Size::Constant(_) | Size::Offsets(_))
        || blend.supports().iter().any(|s| s.corrected().is_some())
    {
        return false;
    }
    let [a, b] = blend.supports();
    let ((Surface::Nurbs(n), Surface::Plane(_)) | (Surface::Plane(_), Surface::Nurbs(n))) =
        (a.surface(), b.surface())
    else {
        return false;
    };
    n.degree(ParamAxis::U).max(n.degree(ParamAxis::V)) == 3
}

/// For an inward offset close to the curvature radius, `S_i` and `r m_i`
/// can nearly cancel. Enclose their *sum* at x and bound its change
/// over the segment to y with the Hessian of S + r m. Both boxes have
/// already passed the same piece test. Only intersect an independent
/// enclosure with the ordinary columns, never replace a failed test.
fn centred_columns(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    y: [Ivl; 4],
    at: &Value<Ivl>,
    v: &mut Value<Ivl>,
) -> Option<()> {
    if !spline_offset(blend) {
        return None;
    }
    let homes = homes_on(x, OFF_LINES);
    let [a, b] = blend.supports();
    let [u, vv, w, q] = y;
    let [h, k] = homes;
    let [r, s] = at.radii;
    let (surf, home, u, vv, r, first) = match (a.surface(), b.surface()) {
        (Surface::Nurbs(_), Surface::Plane(_)) => (a, h, u, vv, r, true),
        (Surface::Plane(_), Surface::Nurbs(_)) => (b, k, w, q, s, false),
        _ => return None,
    };

    let patch = Patch::at_from(surf.surface(), home.at, home.sides)?;
    let (du, dv) = (u - Ivl::from(home.at.x), vv - Ivl::from(home.at.y));
    let t = patch.spline_jet3(u.hull(Ivl::from(home.at.x)), vv.hull(Ivl::from(home.at.y)))?;
    let read = |i, j| t.get(i, j).map(Vec3::from);
    let (a, b) = (read(1, 0)?, read(0, 1)?);
    let (aa, ab, bb) = (read(2, 0)?, read(1, 1)?, read(0, 2)?);
    let (aaa, aab, abb, bbb) = (read(3, 0)?, read(2, 1)?, read(1, 2)?, read(0, 3)?);
    let n = a.cross(b);
    let len = n.norm();
    if len.lo <= 0. || !len.is_finite() {
        return None;
    }
    let inv = Ivl::from(1.) / len;
    let m = n * inv;
    let nu = aa.cross(b) + a.cross(ab);
    let nv = ab.cross(b) + a.cross(bb);
    let (lu, lv) = (m.dot(nu), m.dot(nv));
    let mu = (nu - m * lu) * inv;
    let mv = (nv - m * lv) * inv;
    let two = Ivl::from(2.);
    let nuu = aaa.cross(b) + aa.cross(ab) * two + a.cross(aab);
    let nuv = aab.cross(b) + aa.cross(bb) + a.cross(abb);
    let nvv = abb.cross(b) + ab.cross(bb) * two + a.cross(bbb);
    let reach = r * Ivl::from(surf.side().sign());
    // n = len m and m.m = 1. Project n_ij onto the tangent plane,
    // subtract len_i m_j + len_j m_i, and use m.m_ij = -m_i.m_j.
    let offset = |d: Vec3<Ivl>, nij: Vec3<Ivl>, mi: Vec3<Ivl>, mj: Vec3<Ivl>, li: Ivl, lj: Ivl| {
        d + ((nij - m * nij.dot(m) - mi * lj - mj * li) * inv - m * mi.dot(mj)) * reach
    };
    let uu = offset(aa, nuu, mu, mu, lu, lu);
    let uv = offset(ab, nuv, mu, mv, lu, lv);
    let v2 = offset(bb, nvv, mv, mv, lv, lv);
    // Hold the spine parameter fixed for the parameter-space difference.
    let (_, d) = heading_over(blend, ts, Approach::Above);
    let dir = if first { Ivl::from(1.) } else { Ivl::from(-1.) };
    for (i, dv) in [uu * du + uv * dv, uv * du + v2 * dv]
        .into_iter()
        .enumerate()
    {
        let j = if first { i } else { i + 2 };
        let off = dv * dir;
        let change = [
            off.x,
            off.y,
            off.z,
            if first { dv.dot(d) } else { Ivl::from(0.) },
        ];
        for ((wide, &base), e) in v
            .columns
            .get_mut(j)?
            .iter_mut()
            .zip(at.columns.get(j)?)
            .zip(change)
        {
            let t = base + e;
            if t.lo <= wide.hi && t.hi >= wide.lo {
                *wide = Ivl::new(t.lo.max(wide.lo), t.hi.min(wide.hi));
            }
        }
    }
    Some(())
}

/// The final system evaluation at the enclosed root gives both the
/// Jacobian and the first support's offset point. Keep the point for
/// [`centre_over`] so it need not build and evaluate the same system again.
fn box_and_centre(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    radius: [f64; 4],
    held: Held,
) -> Result<(Over, Vec3<Ivl>), Miss> {
    let (value, held) = system_over(blend, ts, Approach::Above, x, held).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?.ok_or(Miss::NoBox)?;
    let c_inv = point_columns(Some(&at_x))
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let start = centred_start(blend, ts, x, &c_inv, at_x.f, held).ok_or(Miss::NoBox)?;
    let mut radius = radius;
    for _ in 0..BOX_STEPS {
        if !radius.iter().all(|r| r.is_finite()) {
            return Err(Miss::NoBox);
        }
        let y = boxed(x, radius);
        let mut wide = value(y)?.ok_or(Miss::NoBox)?;
        let _ = centred_columns(blend, ts, x, y, &at_x, &mut wide);
        let rows = rows_of(&wide.columns);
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
            let mut v = value(root)?.ok_or(Miss::NoBox)?;
            let _ = centred_columns(blend, ts, x, root, &at_x, &mut v);
            let [centre, _] = v.centres;
            let ov = Over {
                root,
                region: y,
                columns: v.columns,
                held,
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

/// At fixed parameters, two constant offsets on uncorrected supports
/// do not move along the spine. Only the section plane moves. Its
/// equation uses the first offset point even away from a root.
/// Reuse its enclosure from the midpoint evaluation at the same feet.
fn slope_at(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    lines: Lines,
    held: Held,
    value: &Value<Ivl>,
) -> Option<[Ivl; 4]> {
    if !spline_offset(blend) {
        return super::net::system_slope(blend, ts, x, lines, held);
    }
    let spine = spine_over::<2>(blend, ts, Approach::Above);
    let p = spine.point;
    let c = Vec3::new(p.x, p.y, p.z);
    let [dc, ddc] = spine.d;
    let (d, dd) = match blend.lead_over(ts) {
        Some(lead) => {
            let j = lead.over::<1>(ts, Approach::Above);
            let p = j.point;
            (Vec3::new(p.x, p.y, p.z), pick1(&j.d))
        }
        None => (dc, ddc),
    };
    let [a, _] = value.centres;
    let slope = (a - c).dot(dd) - dc.dot(d);
    let zero = Ivl::from(0.);
    slope.is_finite().then_some([zero, zero, zero, slope])
}

/// The system at the feet `x` over the run `ts`, the tighter of `wide`, its value with the
/// spine enclosed over `ts`, and the centred form `F(x, t_m) + F_t(x, ts) (ts - t_m)`, `t_m`
/// the middle: what [`centred_start`] reads for a rail's step, here for a net's span. For a ball
/// of radius `r` inside a round of radius `R` the plane row moves at about `1 - r / R` of the
/// spine's speed, the difference of two parts that `wide` encloses apart, and the
/// preconditioner magnifies what that loses by `1 / (R - r)`: at 1.9 inside 2 no span over
/// 3e-5 long was proved. `wide` where `ts` is a point, or where the spine has a knot inside it:
/// its direction may jump there, and the centred form does not hold across a jump.
/// A held chamfer's is read in the system `held` names, as the box's own value is (row `PF1992`).
fn centred_value(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    lines: Lines,
    wide: [Ivl; 4],
    held: Held,
) -> [Ivl; 4] {
    if ts.lo >= ts.hi
        || breaks::spine_knots(blend.spine(), ts.lo, ts.hi)
            .next()
            .is_some()
    {
        return wide;
    }
    let tm = Ivl::from(ts.mid());
    let at_mid = system_over_on(blend, tm, Approach::Above, x, lines, held)
        .and_then(|(value, _)| value(x.map(Ivl::from)).ok().flatten());
    let Some(at_mid) = at_mid else {
        return wide;
    };
    let Some(slope) = slope_at(blend, ts, x, lines, held, &at_mid) else {
        return wide;
    };
    let dt = ts - tm;
    core::array::from_fn(|i| {
        let get = |v: &[Ivl; 4]| v.get(i).copied().unwrap_or_else(Ivl::whole);
        let (w, c) = (get(&wide), get(&at_mid.f) + get(&slope) * dt);
        let (lo, hi) = (w.lo.max(c.lo), w.hi.min(c.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { w }
    })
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
    held: Held,
) -> Option<[Ivl; 4]> {
    let mid = x.map(Ivl::from);
    let wide = start_minus_y(mid, c_inv, &wide);
    let tm = ts.mid();
    let at_mid = system_over(blend, Ivl::from(tm), Approach::Above, x, held)?.0(mid).ok()??;
    let slope = slope_at(blend, ts, x, OFF_LINES, held, &at_mid)?;
    let dt = ts - Ivl::from(tm);
    let rate = start_minus_y([Ivl::from(0.0); 4], c_inv, &slope);
    let centred = start_minus_y(mid, c_inv, &at_mid.f);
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
    held: Held,
) -> Result<[f64; 2], Miss> {
    let (value, _) = system_over(blend, ts, Approach::Above, x, held).ok_or(Miss::NoBox)?;
    let at_x = value(x.map(Ivl::from))?;
    let scales = at_x.as_ref().and_then(|v| foot_scales(&v.columns));
    let c_inv = point_columns(at_x.as_ref())
        .and_then(|c| c.inverse_of_columns())
        .ok_or(Miss::NoBox)?;
    let y = boxed(x, radius);
    let mut wide = value(y)?.ok_or(Miss::NoBox)?;
    let _ = centred_columns(
        blend,
        ts,
        x,
        y,
        at_x.as_ref().ok_or(Miss::NoBox)?,
        &mut wide,
    );
    let rows = rows_of(&wide.columns);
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
        // the line's support is read on both its sides, so its box may stand on the line
        let beside = |s: usize| (s == line.support).then_some((line.axis, line.knot));
        if !(in_piece_but(surfaces[0], h1, u1, v1, beside(0))
            && in_piece_but(surfaces[1], h2, u2, v2, beside(1)))
        {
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
        let Ok(held) = alone(|work| {
            held_at(
                blend,
                size_at(size, D1::u(t)),
                t.mid(),
                cm,
                dm,
                homes,
                Held::Read,
                work,
            )
        }) else {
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
        // both sides are read over the whole box below, so ending on the line is no matter
        let part = |lo: f64, hi: f64| -> bool {
            let side = Ivl::new(lo, hi);
            let h = 0.5 * (lo + hi);
            let (from, u, v) = match line.axis {
                ParamAxis::U => (Point2::new(h, home.y), side, v),
                ParamAxis::V => (Point2::new(home.x, h), u, side),
            };
            in_piece_but(surface, from, u, v, Some((line.axis, k)))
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
        SizeAt::Setbacks(..)
        | SizeAt::Chords(..)
        | SizeAt::Tapered { .. }
        | SizeAt::Angled { .. } => Ivl::whole(),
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
