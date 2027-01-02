// Written for solidcorex. Apache-2.0.
//! A sphere face trimmed by circles about one axis, re-charted about that axis
//! (research 87, QK2).
//!
//! The enclosure (`enclose`) integrates a face in its surface's own chart. A sphere face
//! whose trim circles run about another axis, past the chart's poles, sets every column
//! across a band the trim's `v` swings through, and the cells never narrow: a cap a box
//! face cuts beside a pole took 20k to 131k cells. The same face, charted about the trims'
//! own axis, is a band or a cap between latitudes: the closed form (`closed`) gives it
//! whole.
//!
//! The new chart is the face's sphere (centre, radius, sense) on the first trim circle's
//! axes, `Frame::from_axes` keeping their bits: a rigid rotation of the parametrisation,
//! the same point set. A circle's angle `t` is the new chart's longitude
//! `alpha + zeta sigma t` (`alpha` its x axis's longitude, `zeta` its axis's direction,
//! `sigma` its sense) and its latitude is constant, `theta = atan2(s h, rho)`. By Green's
//! theorem each arc contributes the columns between its latitude and a base: the pole the
//! face holds, or any latitude when it holds neither. An edge a loop runs both ways (a
//! slit, as a seam) is skipped, its two runs cancelling in any chart; a face bounded only
//! by slits is the whole sphere. The face's value is that sum, padded by bounds of every
//! way the arcs and the chart miss the true ones: the circles off the latitude circles
//! (`d`), the axes' rounding off orthonormal, and the arcs' longitudes not closing to
//! whole turns at their vertices.
//!
//! Any other trim (an edge not a circle about the first circle's axis, a use without a
//! pcurve, a loop not closing to at most one turn) leaves the face to the cells.

use core::f64::consts::PI;

use scx_brep::{EdgeShape, Face, Loop, UseGeom};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::closed;
use crate::flux::Flux;

/// How far a loop's arcs may miss a whole turn and still be read as one.
const TURN_SLACK: f64 = 1e-6;

/// How far a circle's axis may be from the chart's and still be read as about it.
const AXIS_SLACK: f64 = 1e-9;

/// An arc of a trim circle as the new chart reads it: its longitudes, entry and exit.
struct Arc {
    phi_in: Ivl,
    phi_out: Ivl,
}

fn i(x: f64) -> Ivl {
    Ivl::from(x)
}

fn ivec(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `|v|` as an interval.
fn norm(v: Vec3<Ivl>) -> Ivl {
    let q = v.dot(v);
    Ivl::new(q.lo.max(0.0), q.hi.max(0.0)).sqrt()
}

/// An upper bound of how far `frame`'s axes are from orthonormal and right-handed.
fn frame_defect(frame: &Frame) -> f64 {
    let (x, y, z) = (ivec(*frame.x()), ivec(*frame.y()), ivec(*frame.z()));
    let one = i(1.0);
    [
        x.dot(x) - one,
        y.dot(y) - one,
        z.dot(z) - one,
        x.dot(y),
        x.dot(z),
        y.dot(z),
        norm(x.cross(y) - z),
        norm(y.cross(z) - x),
        norm(z.cross(x) - y),
    ]
    .iter()
    .fold(0.0, |m, e| m.max(e.mag()))
}

/// A loop of trim arcs on one circle, read in the new chart.
struct Ring {
    arcs: Vec<Arc>,
    /// The circle's latitude in the new chart.
    theta: f64,
    /// How far the circle may sit off that latitude circle.
    d: Ivl,
    /// The circle's radius.
    rho: f64,
    /// How far its arcs' longitudes miss a whole turn.
    miss: f64,
    /// The turns its arcs sweep: `+1`, `-1`, or `0` for a loop that goes out and back
    /// along its circle (a slit, bounding nothing).
    turns: i32,
}

/// A loop as the new chart reads it.
enum Trim {
    /// Collapsed edges alone: a point, nothing to integrate.
    Point,
    /// Slits and collapsed edges alone: bounds nothing.
    Slit,
    Ring(Ring),
}

/// One loop as a [`Trim`]; `None` when it is not arcs of circles about `chart`'s axis at
/// one latitude, closing to at most one turn.
fn ring(lp: Loop<'_>, sphere: (Point3, f64, f64), chart: &mut Option<Frame>) -> Option<Trim> {
    let (o, big_r, s) = sphere;
    let mut arcs = Vec::new();
    // Each arc's circle: its centre's height on the axis and its radius.
    let mut circles: Vec<(Ivl, Vec3<Ivl>, f64, Ivl)> = Vec::new();
    // An edge the loop runs both ways is a slit: its two runs cancel in any chart.
    let runs: Vec<_> = lp.uses().map(|u| (u.edge().id(), u.sense())).collect();
    let slit = |u: &scx_brep::Use<'_>| {
        let id = u.edge().id();
        runs.iter().any(|&(e, sense)| e == id && sense != u.sense())
    };
    let mut slits = false;
    for u in lp.uses() {
        if slit(&u) {
            slits = true;
            continue;
        }
        let UseGeom::Pcurve { interval, .. } = u.geom() else {
            return None;
        };
        let c = match u.edge().shape() {
            EdgeShape::Collapsed => continue,
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c,
            EdgeShape::Curve { .. } => return None,
        };
        if chart.is_none() {
            *chart = Some(Frame::from_axes(o, *c.frame().x(), *c.frame().z()).ok()?);
        }
        let f = chart.as_ref()?;
        let (x, y, z) = (ivec(*f.x()), ivec(*f.y()), ivec(*f.z()));
        let (cx, cy, cz) = (
            ivec(*c.frame().x()),
            ivec(*c.frame().y()),
            ivec(*c.frame().z()),
        );
        // The circle's axis along the chart's, either way (`zeta`), and its x axis at the
        // angle `alpha` about it: the circle's `t` is the longitude `alpha + zeta sigma t`.
        let zeta = if cz.dot(z).mid() < 0.0 { -1.0 } else { 1.0 };
        if norm(cz - z * i(zeta)).hi > AXIS_SLACK {
            return None;
        }
        let alpha = fmath::atan2(cx.dot(y).mid(), cx.dot(x).mid());
        let (sa, ca) = i(alpha).sin_cos();
        // How far the circle's axes are from the ones that longitude reads.
        let tilt = norm(cx - (x * ca + y * sa)) + norm(cy - (y * ca - x * sa) * i(zeta));
        let (lo, hi) = (interval.min(), interval.max());
        let (t_in, t_out) = match u.sense() {
            Sense::Forward => (lo, hi),
            Sense::Reversed => (hi, lo),
        };
        let turn = zeta * c.sense().sign();
        arcs.push(Arc {
            phi_in: i(alpha) + i(turn * t_in),
            phi_out: i(alpha) + i(turn * t_out),
        });
        let rho = c.radius().mm();
        let oc = ivec(c.frame().origin() - o);
        circles.push((oc.dot(z), oc, rho, tilt * i(rho)));
    }
    let Some(&(h, _, rho0, _)) = circles.first() else {
        return Some(if slits { Trim::Slit } else { Trim::Point });
    };
    let f = chart.as_ref()?;
    // The turn the loop makes: its arcs' sweeps and the steps between one arc's exit and
    // the next one's entry (whole turns taken out); the steps, and the longitudes' own
    // widths, are where the arcs miss a closed loop.
    let mut turn = 0.0;
    let mut miss = 0.0;
    for (j, a) in arcs.iter().enumerate() {
        let b = arcs.get((j + 1) % arcs.len()).unwrap_or(a);
        let step = b.phi_in.mid() - a.phi_out.mid();
        let step = step - (step / (2.0 * PI)).round() * 2.0 * PI;
        turn += (a.phi_out.mid() - a.phi_in.mid()) + step;
        miss += step.abs() + (a.phi_in.hi - a.phi_in.lo) + (a.phi_out.hi - a.phi_out.lo);
    }
    let k = (turn / (2.0 * PI)).round();
    let miss = up(up(miss) + up((turn - k * 2.0 * PI).abs()));
    if k.abs() > 1.0 || miss > TURN_SLACK {
        return None;
    }
    // The latitude the first circle sits at; every circle's distance from that latitude
    // circle: its centre off the latitude circle's, its radius off that one's along the
    // axes' directions (each of length at most `|x| + |y|`), and its axes' tilt.
    let theta = fmath::atan2(s * h.mid(), rho0);
    let (st, ct) = i(theta).sin_cos();
    let z = ivec(*f.z());
    let scale = norm(ivec(*f.x())) + norm(ivec(*f.y()));
    let mut d = i(0.0);
    let mut rho_max = 0.0_f64;
    for &(_, oc, rho, tilt) in &circles {
        let off = oc - z * (i(s) * i(big_r) * st);
        let dc = norm(off) + i((i(rho) - i(big_r) * ct).mag()) * scale + tilt;
        if dc.hi > big_r * TURN_SLACK {
            return None;
        }
        d = Ivl::new(0.0, d.hi.max(dc.hi));
        rho_max = rho_max.max(rho);
    }
    Some(Trim::Ring(Ring {
        arcs,
        theta,
        d,
        rho: rho_max,
        miss,
        turns: k as i32,
    }))
}

/// `x` rounded up as an interval's top.
fn up(x: f64) -> f64 {
    Ivl::checked(x, x).hi
}

/// The value of `face`'s integral, `-(z - z0) (S_u x S_v)_z` over its domain (as the
/// cells sum it), when it is a sphere face trimmed by circles about one axis through its
/// centre; `None` leaves it to the cells.
pub(crate) fn value(face: Face<'_>, flux: Flux) -> Option<Ivl> {
    let Surface::Sphere(sphere) = face.surface() else {
        return None;
    };
    let o = sphere.frame().origin();
    let big_r = sphere.radius().mm();
    let s = sphere.sense().sign();
    let mut chart = None;
    let mut rings = Vec::new();
    let mut slits = false;
    for lp in face.loops() {
        match ring(lp, (o, big_r, s), &mut chart)? {
            Trim::Ring(r) => rings.push(r),
            Trim::Slit => slits = true,
            Trim::Point => {}
        }
    }
    if chart.is_none() && slits {
        // Slits alone: any chart about the centre takes the whole sphere.
        chart = Frame::from_axes(o, *sphere.frame().x(), *sphere.frame().z()).ok();
    }
    let frame = chart?;
    // The new chart keeps the old one's handedness (both a right-handed frame, the axis
    // flipped by the sense), so the face lies left of its loops in it too: a net turn up
    // the longitude holds the north pole, down it the south.
    let winding: i32 = rings.iter().map(|r| r.turns).sum();
    let base = match winding {
        0 => 0.0,
        1 => PI / 2.0,
        -1 => -PI / 2.0,
        _ => return None,
    };
    let surface = face.surface();
    let mut sum = i(0.0);
    let (mut d, mut sweep, mut miss, mut rho) = (i(0.0), i(0.0), i(0.0), 0.0_f64);
    for r in &rings {
        for a in &r.arcs {
            // Green's theorem as the cells take it (`enclose`): each arc adds its columns
            // from the base to its latitude, over its longitudes in the direction of travel.
            sum = sum
                + closed::rect_on(
                    surface,
                    &frame,
                    flux,
                    (a.phi_in, a.phi_out),
                    (i(base), i(r.theta)),
                )?;
            sweep = sweep + i((a.phi_out - a.phi_in).mag());
        }
        d = d + r.d;
        miss = miss + i(r.miss);
        rho = rho.max(r.rho);
    }
    // Arcs that turn no way in all bound a thin part of the sphere or all but that part (a thin
    // band whose loop runs along a seam, a lune). The turns do not tell which: the cells do.
    if !rings.is_empty() && rings.iter().all(|r| r.turns == 0) {
        return None;
    }
    // Loops that are all slits bound nothing, so the face is the whole sphere: the cap
    // about the north pole grown to the south one.
    if rings.is_empty() {
        sum = sum
            + closed::rect_on(
                surface,
                &frame,
                flux,
                (i(0.0), i(2.0 * PI)),
                (i(PI / 2.0), i(-PI / 2.0)),
            )?;
        sweep = sweep + i(2.0 * PI);
        // `2 PI` rounded is short of the turn by under an ulp of it.
        miss = miss + i(1e-15);
    }
    let eps = i(frame_defect(&frame));
    let big = i(big_r);
    // The surface the chart traces sits within `2 R eps` of the sphere's; the circles
    // within `d` of the latitude circles.
    let d = d + i(2.0) * big * eps;
    let reach = i((i(flux.coord(frame.origin())) - i(flux.at)).mag()) + big + d;
    let pi = i(PI) + i(1e-15);
    // The flux of `(0, 0, z - z0)` (divergence one) between two surfaces within `d` of
    // each other: the volume between them, at most their area times `d`, plus the flux
    // through the strip joining their boundaries, the reach times its area.
    let between = i(4.0) * pi * (big + d) * (big + d) * d
        + reach * i(2.0) * pi * (i(rho) + d) * d * i(rings.len() as f64);
    // Room for the axes' cross products within `3 eps` of the axes, over a domain of
    // `sweep * pi` with an integrand at most `reach R^2` per unit of each. The closed form
    // takes the true products (issue #953), so nothing known needs it; it stays because
    // the rest of this pad has no proof.
    let axes = reach * big * big * i(2.0) * i(3.0) * eps * sweep * pi;
    // A loop's arcs not closing to a whole turn: a column of that width.
    let gaps = reach * big * big * pi * miss;
    let pad = i(2.0) * (between + axes + gaps);
    let p = pad.hi;
    Some(sum + Ivl::new(-p, p))
}
