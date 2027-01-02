// Written for solidcorex. Apache-2.0.
//! An offset surface continued past a side by a distance across the offset itself
//! ([`extend_offset_across`]).
//!
//! The pin's `offset_extended` asks the distance of the offset's base: past the straight side of
//! a cylinder of radius 10 offset by 2, an ask of 3 runs 3.6 along the offset. That is the reach
//! a shell's walls are continued by ([`extend_offset_by_distance`]); a face the user grows by a
//! distance is measured on its own surface, and the base's ask that gives it is found here.
//!
//! The ask is found with a quadrature of the offset's speed; the length it gives is then enclosed
//! ([`length_enclosed`]), and the enclosure is the answer's bound. Where the base has no
//! enclosure of its partials to order 4 (a blend's), or the enclosure stays wide, the quadrature
//! stands and [`AcrossOffset::sampled`] says so ([`Owed::OffsetLength`]).

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::series::{Ser, Trunc, VSer};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::{
    ACROSS_STOP, ByDistance, ContinueAs, extend_by_distance_paid, extend_offset_by_distance,
    flipped, offset_of_grown, offset_side,
};
use crate::blend::{GAUSS_NODES, GAUSS_WEIGHTS};
use crate::procedural::{Definition, Offset};
use crate::{Result, Surface, SurfaceError};

/// How near the length is met, relative to the distance: a few of the base's own stops, below
/// which its answers are its rounding.
const MET: f64 = 4.0 * ACROSS_STOP;

/// Secant steps to the base's ask: the length across is as smooth in it as the offset is.
const STEPS: usize = 24;

/// The most panels a piece's length is read on.
const PANELS: u32 = 1 << 12;

/// How wide the enclosure of a length may be, relative to the distance, to stand as its proof.
const ENCLOSED: f64 = 1e-7;

/// The most panels the enclosure of a length is read on.
const ENCLOSED_PANELS: usize = 1 << 11;

/// An offset surface extended by a distance across itself ([`extend_offset_across`]).
#[derive(Debug, Clone, PartialEq)]
pub struct AcrossOffset {
    /// The extension. Its [`ByDistance::bound`] is of the length across the offset: proved,
    /// unless [`AcrossOffset::sampled`] is set.
    pub by: ByDistance,
    /// [`Owed::OffsetLength`] where the bound is only measured, by quadrature of the offset's
    /// speed: the caller notes it on its operation.
    pub sampled: Option<Owed>,
}

/// An offset surface continued past side `side` of its face box `dom` so that the length across
/// the offset, at the side's middle, is `distance`: [`extend_offset_by_distance`] with the ask of
/// its base that gives that length.
///
/// # Errors
///
/// Those of [`extend_offset_by_distance`]; [`SurfaceError::NotReached`] where no ask of the base
/// gives the length (the offset folds short of it).
pub fn extend_offset_across(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<AcrossOffset> {
    let offset = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let Some(o) = offset else {
        // refused there as no offset
        return extend_offset_by_distance(surface, dom, side, distance, how, budget, stop)
            .map(|by| AcrossOffset { by, sampled: None });
    };
    let not_reached = || SurfaceError::NotReached { distance };
    let (base_dom, base_side) = (flipped(dom, o.flip()), offset_side(side, o.flip()));
    let mut last: Option<(f64, f64)> = None;
    let mut ask = distance;
    for _ in 0..STEPS {
        if !(ask.is_finite() && ask > 0.0) {
            return Err(not_reached());
        }
        let base = extend_by_distance_paid(o.base(), base_dom, base_side, ask, how, budget, stop)?;
        let ran = length_across(o, &base, base_dom, base_side).ok_or_else(not_reached)?;
        let off = ran - distance;
        if off.abs() <= MET * distance {
            let proved = length_enclosed(o, &base, base_dom, base_side, ENCLOSED * distance);
            let (bound, sampled) = match proved {
                Some(l) => {
                    let off = l - Ivl::from(distance);
                    (off.mag(), None)
                }
                None => (
                    round_up(off.abs() + base.bound * (ran / ask)),
                    Some(Owed::OffsetLength),
                ),
            };
            let made = offset_of_grown(o, base, budget, stop)?;
            return Ok(AcrossOffset {
                by: ByDistance { bound, ..made },
                sampled,
            });
        }
        let next = match last {
            Some((a, f)) if f != off => ask - off * (ask - a) / (off - f),
            _ => ask * distance / ran,
        };
        last = Some((ask, off));
        ask = next;
    }
    Err(not_reached())
}

/// Where the grown part's length is read, on the base: the axis across the side, the other
/// parameter at the side's middle, and the range from `from`'s side to the grown one.
fn grown_line(base: &ByDistance, from: Extent2d, side: Boundary) -> (ParamAxis, f64, f64, f64) {
    let (u, v) = (from.x_interval().mid(), from.y_interval().mid());
    match side {
        Boundary::UMin => (ParamAxis::U, v, base.to.x_min(), from.x_min()),
        Boundary::UMax => (ParamAxis::U, v, from.x_max(), base.to.x_max()),
        Boundary::VMin => (ParamAxis::V, u, base.to.y_min(), from.y_min()),
        Boundary::VMax => (ParamAxis::V, u, from.y_max(), base.to.y_max()),
    }
}

/// The length of the offset `o` of `base`'s surface across `side`, from `from`'s side to the
/// grown one, at the side's middle. `None` where the offset has no speed there, or its length does
/// not settle.
fn length_across(o: &Offset, base: &ByDistance, from: Extent2d, side: Boundary) -> Option<f64> {
    let s = &base.extended.surface;
    let (axis, mid, a, b) = grown_line(base, from, side);
    let speed = |t: f64| {
        let uv = match axis {
            ParamAxis::U => Point2::new(t, mid),
            ParamAxis::V => Point2::new(mid, t),
        };
        let v = velocity(s, uv, axis, o.distance().mm())?;
        let l = o.place().apply_vec(v).length();
        l.is_finite().then_some(l)
    };
    let mut ends = vec![a];
    ends.extend(s.piece_breaks(axis, a, b)?);
    ends.push(b);
    let mut total = 0.0;
    for w in ends.windows(2) {
        let &[lo, hi] = w else { continue };
        let mut panels = 1;
        let mut seen = panelled(&speed, lo, hi, panels)?;
        loop {
            panels *= 2;
            if panels > PANELS {
                return None;
            }
            let finer = panelled(&speed, lo, hi, panels)?;
            let settled = (finer - seen).abs() <= 0.1 * ACROSS_STOP * finer;
            seen = finer;
            if settled {
                break;
            }
        }
        total += seen;
    }
    Some(total)
}

/// Gauss-Legendre's 8-point rule for the integral of `f` over `lo..hi` in `panels` equal parts.
fn panelled(f: &impl Fn(f64) -> Option<f64>, lo: f64, hi: f64, panels: u32) -> Option<f64> {
    let half = 0.5 * (hi - lo) / f64::from(panels);
    let mut sum = 0.0;
    for i in 0..panels {
        let mid = lo + half * f64::from(2 * i + 1);
        for (&(x, _), &(w, _)) in GAUSS_NODES.iter().zip(&GAUSS_WEIGHTS) {
            sum += w * (f(mid - half * x)? + f(mid + half * x)?);
        }
    }
    Some(sum * half)
}

/// The velocity along `axis` of the offset of `s` by `d` along its normal, at `uv`:
/// `S_t + d n_t`. `None` where `s` is singular.
fn velocity(s: &Surface, uv: Point2, axis: ParamAxis, d: f64) -> Option<Vec3> {
    let jet = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (st, sut, svt) = match axis {
        ParamAxis::U => (su, jet.get(2, 0)?, jet.get(1, 1)?),
        ParamAxis::V => (sv, jet.get(1, 1)?, jet.get(0, 2)?),
    };
    let normal = su.cross(sv);
    let n = normal.normalized()?.as_vec();
    let turn = sut.cross(sv) + su.cross(svt);
    Some(st + (turn - n * n.dot(turn)) * (d / normal.length()))
}

/// An enclosure no wider than `width` of the length [`length_across`] reads. On a panel of
/// middle `m` the speed is `g(m) + g'(m) x + g''(c) x^2 / 2` for some `c` of the panel, so its
/// integral is that of the first two terms, and of the last with `g''` enclosed over the panel.
/// Panels are halved until each holds its share of `width`. `None` where the base has no
/// enclosure of its partials, or [`ENCLOSED_PANELS`] do not reach `width`.
fn length_enclosed(
    o: &Offset,
    base: &ByDistance,
    from: Extent2d,
    side: Boundary,
    width: f64,
) -> Option<Ivl> {
    let s = &base.extended.surface;
    let (axis, mid, a, b) = grown_line(base, from, side);
    let speed = |lo: f64, hi: f64| speed_over(o, s, axis, mid, lo, hi);
    let mut ends = vec![a];
    ends.extend(s.piece_breaks(axis, a, b)?);
    ends.push(b);
    let mut open: Vec<(f64, f64)> = ends
        .windows(2)
        .filter_map(|w| match w {
            &[lo, hi] => Some((lo, hi)),
            _ => None,
        })
        .collect();
    // A base with no enclosure here has none on any panel.
    let &(first, _) = open.first()?;
    speed(first, first)?;
    let mut total = Ivl::from(0.0);
    let mut read = 0;
    while let Some((lo, hi)) = open.pop() {
        read += 1;
        if read > ENCLOSED_PANELS {
            return None;
        }
        let m = 0.5 * lo + 0.5 * hi;
        let (up, down) = (Ivl::from(hi) - Ivl::from(m), Ivl::from(m) - Ivl::from(lo));
        let part = speed(m, m)
            .zip(speed(lo, hi))
            .map(|([g0, g1, _], [_, _, g2])| {
                g0 * (up + down)
                    + g1 * (up * up - down * down) / Ivl::from(2.0)
                    + g2 * (up * up * up + down * down * down) / Ivl::from(3.0)
            });
        match part {
            Some(p) if p.hi - p.lo <= width * ((hi - lo) / (b - a)) => total = total + p,
            _ if lo < m && m < hi => open.extend([(m, hi), (lo, m)]),
            _ => return None,
        }
    }
    (total.hi - total.lo <= 2.0 * width).then_some(total)
}

/// The Taylor coefficients to order 2 (`g`, `g'`, `g''/2`) of the speed along `axis` of the
/// offset `o` of `s`, each enclosed over `lo..hi` at `mid` of the other parameter. `None` where
/// the partials are not enclosed or the normal or the speed is not proved to be one.
fn speed_over(
    o: &Offset,
    s: &Surface,
    axis: ParamAxis,
    mid: f64,
    lo: f64,
    hi: f64,
) -> Option<[Ivl; 3]> {
    let (third, second) = (Trunc::new(3, 0).ok()?, Trunc::new(2, 0).ok()?);
    let uv = match axis {
        ParamAxis::U => Extent2d::from_bounds(lo, mid, hi, mid),
        ParamAxis::V => Extent2d::from_bounds(mid, lo, mid, hi),
    }?;
    let jet = s.jet4_over(uv)?;
    // The series along the axis of the partial of order `along` in it and `other` across it.
    let series = |along: usize, other: usize| -> Option<VSer<Ivl>> {
        let zero = Ivl::from(0.0);
        let mut out = VSer::constant(Vec3::new(zero, zero, zero));
        for (j, factorial) in [1.0, 1.0, 2.0, 6.0].into_iter().enumerate() {
            let d = match axis {
                ParamAxis::U => jet.get(along + j, other)?,
                ParamAxis::V => jet.get(other, along + j)?,
            };
            for (a, d) in out.a.iter_mut().zip(d) {
                a.set(j, 0, d / Ivl::from(factorial));
            }
        }
        Some(out)
    };
    let (st, sc) = (series(1, 0)?, series(0, 1)?);
    let normal = match axis {
        ParamAxis::U => st.cross(&sc, third),
        ParamAxis::V => sc.cross(&st, third),
    };
    let unit = normal.times(&normal.dot(&normal, third).inv_sqrt(third).ok()?, third);
    let d = Ivl::from(o.distance().mm());
    let mut velocity = st;
    for (v, n) in velocity.a.iter_mut().zip(&unit.a) {
        for (j, order) in [1.0, 2.0, 3.0].into_iter().enumerate() {
            v.set(j, 0, v.at(j, 0) + d * Ivl::from(order) * n.at(j + 1, 0));
        }
    }
    // The placement's columns, exact: each is the image of an axis.
    let [cx, cy, cz] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .map(|e| o.place().apply_vec(e));
    let [x, y, z] = &velocity.a;
    let row = |[a, b, c]: [f64; 3]| -> Ser<Ivl> {
        x.scale(Ivl::from(a), second)
            .add(&y.scale(Ivl::from(b), second), second)
            .add(&z.scale(Ivl::from(c), second), second)
    };
    let placed = VSer {
        a: [
            row([cx.x, cy.x, cz.x]),
            row([cx.y, cy.y, cz.y]),
            row([cx.z, cy.z, cz.z]),
        ],
    };
    let square = placed.dot(&placed, second);
    let speed = square.mul(&square.inv_sqrt(second).ok()?, second);
    let out = [speed.at(0, 0), speed.at(1, 0), speed.at(2, 0)];
    out.iter().all(|g| g.is_finite()).then_some(out)
}
