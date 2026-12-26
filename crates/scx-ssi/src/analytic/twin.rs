// Written for solidcorex. Apache-2.0.
//! Two procedural patches on one surface with one `u` (row PF1560): twin walls.
//!
//! A turned body's swept pieces stand walls on the edges they share. Two sub-patches that
//! meet along an edge each stand a wall on it from that edge's one record, so the two walls'
//! records are equal; an edge split where two sub-patches meet stands two walls on collinear
//! pieces of one line, the revolutions of one line about one axis. Either way the walls are
//! one surface, and the general method, asked where two copies of one surface meet, finds a
//! singular or unresolved valley everywhere. The pin's walls are nets, and its coincidence
//! check (`base_coincidence_check`, whose first test is one surface) takes twin walls as one
//! surface; here the records say so exactly:
//!
//! - **equal records** ([`equal`]): one surface with one uv, the overlap the rectangles both
//!   extents share, as two patches of one net ([`super::overlap::one_net`]);
//! - **revolutions of one line** ([`one_line`]): two revolutions about the same axis (origin
//!   and direction equal to the bit, as one motion records them) whose generators are lines
//!   on one carrier. A revolution's `u` turns from its generator's own half-plane, so `u` is
//!   the same on both, and `v`, a line's own parameter, maps affinely
//!   (`v_a = shift + s v_b`). The second's generator, over its extent's `v`, lies within
//!   `off` of the first's carrier (its ends' distances bound it, a segment's distance from a
//!   line being convex), and a turn about the shared axis keeps every distance, so the
//!   surfaces over the extents are within `off` of each other; the pair is taken only where
//!   `off` is within the tolerance, else it is left to the general method.
//! - **revolutions turned about their own axis** ([`one_turned`], PF7134): two revolutions
//!   whose axis lines and generators agree but for where each starts its turn, which way its
//!   axis points and which way its generator runs ([`scx_surface::revolution_twin`], with its
//!   bound): a body joined with itself turned. The second's angle is the first's up to a turn
//!   and a sign, `v` the same or reversed, so the overlap is a rectangle in both `uv`; a
//!   turn's `u` is a rational parameter of its angle, so the two `u` agree at the rectangle's
//!   sides and part by a few degrees between. A NURBS net proved a revolution is read as one,
//!   its own row giving the angle (row PF6060): the net of a turned body and its copy. Two whose
//!   generators have different ends are compared over the stretch both hold, and are answered
//!   where their windows add nothing past it ([`only_there`]).
//!
//! - **screws of one line** ([`one_screwed_line`], PF1577): two sweeps by one screw (the
//!   motions' records equal) whose generators are lines on one carrier, as the walls two
//!   neighbouring screw prisms stand on the edge their pieces share, each from its own
//!   piece's edge (the generators may run opposite ways). At one net `u` both rows are the
//!   same rigid map of the generators (a turn, a lift and the law's offset along one
//!   direction, the net's arcs the same for both), so `u` is the same on both and `v` maps
//!   affinely as for revolutions; the bound `off` holds as there. A screw is not periodic in
//!   `u` (a turn later is a pitch along), so only the rectangle at the same `u` is read.
//!
//! - **screws of one line up to a phase** ([`one_screw_by_phase`], PF1684): two sweeps by
//!   screws on one axis line with one pitch and no law, the second's generator the first's
//!   screwed by an angle `phi`, as two threads on one helix overlapping along it. The second
//!   at the definition's angle `theta` is the first at `theta + phi`; each net's `u` is read
//!   from that angle exactly, so the overlap is a rectangle in both `uv`.
//!
//! - **screws of one level line or circle** ([`one_screwed_level`], PF1939): two sweeps by
//!   one screw of pieces of one line or circle square to the screw's axis, as the walls two
//!   neighbouring screw prisms stand on the two pieces a characteristic cut splits an edge
//!   into (helical milling of a rod beside the axis: the side's front half and the top disc
//!   share the cut rim's ends; a bored block: its top edges cut where they touch the
//!   cylinder of their distance from the axis). The generator records are equal, so at one
//!   `(u, v)` both are one point; a level generator is lifted by `lambda theta` as it turns,
//!   so two of its points at different angles of the screw stand at different heights, and
//!   a line or circle meets itself only at one parameter (a circle's up to whole turns): the
//!   patches meet exactly where their `(u, v)` windows share points. Pieces that only touch
//!   end to end give a piece of no width along that row (the general method, asked there,
//!   finds the two copies of one surface singular); pieces that overlap, the rectangle.
//!
//! The overlap is a rectangle per turn of `u` that meets: where both directions overlap with
//! width, a piece with width; where one has width and the other only touches (its gap,
//! carried into distance along the ruling and with `off` added, within the tolerance), a
//! piece of no width at the gap, as touching patches give elsewhere. Patches farther apart in
//! `uv` are left to the general method: apart in `uv` does not bound apart in space here.

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Definition, Generator, Motion, Procedural, Revolution, RevolutionTwin, Surface, Turning, climb,
    revolution_twin, turning,
};

use super::overlap::{Map1, Span1, one_net, spans};
use super::{Intersection, Overlap};

/// Two patches of one procedural surface on one uv over `ae` and `be`: the rectangles both
/// extents share with width (module docs). One surface on one uv is one record, or two whose
/// gap at one `(u, v)` is within `tol` ([`scx_surface::uv_twin_gap`]: one path sweep under two
/// placements within `tol` of each other over `a`'s patch, as a body mirrored and mirrored back
/// gives, row PF4180). `None` where the records differ otherwise or the patches share no
/// rectangle with width (a touch is left to [`one_line`], then the general method).
// perf: a record comparison per procedural pair; a definition comparison where both are path
// sweeps, and a box of `a`'s patch only where their placements differ.
pub(super) fn equal(
    (a, x): (&Surface, &Arc<Procedural>),
    ae: &Extent2d,
    (b, y): (&Surface, &Arc<Procedural>),
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let within = |gap: f64| gap <= tol;
    if !(Arc::ptr_eq(x, y)
        || scx_surface::uv_twin_gap(a, b, || a.box_over(*ae)).is_some_and(within))
    {
        return None;
    }
    let domain = x.domain();
    let pieces = one_net(ae, be, [domain.u.period(), domain.v.period()])?;
    Some(Intersection::Coincident(pieces))
}

/// A revolution of a line: its axis, its generator's carrier `o + t d`.
struct LineRevolution {
    origin: Point3,
    axis: Vec3,
    o: Point3,
    d: Vec3,
}

fn line_revolution(p: &Procedural) -> Option<LineRevolution> {
    let Definition::Revolution(r) = p.definition() else {
        return None;
    };
    of_revolution(r)
}

fn of_revolution(r: &Revolution) -> Option<LineRevolution> {
    let Generator::Line { origin, direction } = r.generator() else {
        return None;
    };
    Some(LineRevolution {
        origin: r.origin(),
        axis: r.axis().as_vec(),
        o: origin,
        d: direction,
    })
}

/// The distance of `p` from the line `o + t d`.
fn off_line(p: Point3, o: Point3, d: Vec3) -> f64 {
    (p - o).cross(d).length() / d.length()
}

/// Two revolutions of one line about one axis over `ae` and `be`, within `tol` of each
/// other (module docs). `None` where they are not that pair, the second's generator is off
/// the first's carrier by more than `tol`, or the patches neither overlap nor touch nor stand
/// a turn apart (the other closed forms, then the general method, answer those).
pub(super) fn one_line(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (a, b) = (line_revolution(x)?, line_revolution(y)?);
    if a.origin != b.origin || a.axis != b.axis {
        return None;
    }
    let dd = a.d.dot(a.d);
    if dd.is_nan() || dd <= 0.0 {
        return None;
    }
    let [v0, v1] = [be.min().y, be.max().y];
    let off = off_line(b.o + b.d * v0, a.o, a.d).max(off_line(b.o + b.d * v1, a.o, a.d));
    if off.is_nan() || off > tol {
        return None;
    }
    // v_a = shift + s v_b along the shared carrier
    let (shift, s) = ((b.o - a.o).dot(a.d) / dd, b.d.dot(a.d) / dd);
    if s == 0.0 || !s.is_finite() || !shift.is_finite() {
        return None;
    }
    let (m0, m1) = (shift + s * v0, shift + s * v1);
    let (c0, c1) = (m0.min(m1), m0.max(m1));
    let len = a.d.length();
    // a gap of `g` in the first's `v` is `g len` along the ruling
    let touch_v = (tol - off) / len;
    // a gap in `u` (whole turns `1`) is `TAU rho` at distance `rho` from the axis; the
    // nearest the carrier comes to the axis bounds `rho` from below
    let rho = {
        let w = a.d.cross(a.axis);
        let ww = w.dot(w);
        if ww > 0.0 {
            ((a.o - a.origin).dot(w)).abs() / ww.sqrt()
        } else {
            off_line(a.o, a.origin, a.axis)
        }
    };
    let touch_u = if rho > 0.0 {
        (tol - off) / (core::f64::consts::TAU * rho)
    } else {
        0.0
    };
    let back = |va: f64| (va - shift) / s;
    let mut out = Vec::new();
    for du in [-1.0, 0.0, 1.0] {
        let (u0, u1) = (
            ae.min().x.max(be.min().x + du),
            ae.max().x.min(be.max().x + du),
        );
        let (w0, w1) = (ae.min().y.max(c0), ae.max().y.min(c1));
        let (gu, gv) = (u0 - u1, w0 - w1);
        let piece = if gu < 0.0 && gv < 0.0 {
            ([u0, u1], [w0, w1])
        } else if gu < 0.0 && gv <= touch_v {
            let w = (0.5 * (w0 + w1)).clamp(ae.min().y, ae.max().y);
            ([u0, u1], [w, w])
        } else if gv < 0.0 && gu <= touch_u {
            let u = (0.5 * (u0 + u1)).clamp(ae.min().x, ae.max().x);
            ([u, u], [w0, w1])
        } else if apart_around(gu, rho, tol) {
            // every point of this turn's copy is more than `tol` from the first patch
            continue;
        } else {
            // near in `u` but apart in `v`, or touching at a corner: not read here
            return None;
        };
        let ([u0, u1], [w0, w1]) = piece;
        let corners = [(u0, w0), (u1, w0), (u1, w1), (u0, w1)];
        let on_a = corners.map(|(u, v)| Point2::new(u, v)).to_vec();
        let on_b = corners
            .map(|(u, v)| {
                Point2::new(
                    (u - du).clamp(be.min().x, be.max().x),
                    back(v).clamp(be.min().y, be.max().y),
                )
            })
            .to_vec();
        out.push(Overlap { on_a, on_b });
    }
    if out.is_empty() {
        return None;
    }
    Some(Intersection::Coincident(out))
}

/// Two revolutions that are one surface wherever each starts its turn, over `ae` and `be`,
/// within `tol` of each other (PF7134, module docs): a rectangle for each stretch of angle and
/// of generator both patches reach, a side of no width where one direction only touches. Each is
/// a record or a NURBS net proved one ([`scx_surface::turning`], row PF6060), whose distance from
/// it comes off the tolerance.
/// `None` where they are not that pair, or the patches neither overlap nor touch along a side
/// (the general method answers those).
///
/// **Generators of different ends.** The nets of two trimmed faces of one surface are cut at each
/// face's own `v`. Where the two are not one over their whole ranges they are compared over the
/// stretch of `v` both hold, and the map between them is used there only: each window is clipped
/// to that stretch. The answer is of the whole windows, so what a window holds past the stretch
/// is proved to add nothing ([`only_there`]); where that is not proved, `None`.
// perf: a definition match per procedural pair; two dot products more for two revolutions, and
// their control nets read once where their axes are one. One pass over each net of a pair of
// surfaces that are records or nets of degree 2 one way; a second reading of two nets of
// different ends over the stretch they share, and one pass over each generator where a window
// reaches past it.
pub(super) fn one_turned(
    x: &Surface,
    ae: &Extent2d,
    y: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let one = |ra: &Turning<'_>, rb: &Turning<'_>| {
        // what the two readings leave of the tolerance
        let tol = tol - ra.gap - rb.gap;
        (tol > 0.0)
            .then(|| revolution_twin(&ra.revolution, &rb.revolution, tol))?
            .map(|t| (t, tol - t.gap))
    };
    // each patch's window: the turning parameter's, the generator's
    let window = |r: &Turning<'_>, e: &Extent2d| {
        let (u, v) = ([e.min().x, e.max().x], [e.min().y, e.max().y]);
        match r.axis {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        }
    };
    let (ra, rb) = (turning(x)?, turning(y)?);
    let ((ua, va), (ub, vb)) = (window(&ra, ae), window(&rb, be));
    let (ra, rb, (t, left), [va, vb]) = if let Some(t) = one(&ra, &rb) {
        (ra, rb, t, [va, vb])
    } else {
        // over the stretch both hold, they are one where they keep the surface's own parameter
        let (a, b) = (ra.revolution.range(), rb.revolution.range());
        let both = Extent1d::new(a.min().max(b.min()), a.max().min(b.max()))
            .filter(|v| a != b && v.length() > 0.0)?;
        let cut = [ra.over(both)?, rb.over(both)?];
        let (t, left) = one(&cut[0], &cut[1])?;
        if !only_there([(&ra, va), (&rb, vb)], &cut, both, &t, left) {
            return None;
        }
        let held = |v: [f64; 2]| {
            let v = [v[0].max(both.min()), v[1].min(both.max())];
            (v[0] <= v[1]).then_some(v)
        };
        let [ra, rb] = cut;
        (ra, rb, (t, left), [held(va)?, held(vb)?])
    };
    // the generator's stretch both patches hold, or the row where their ends meet
    let ends = vb.map(|v| t.v_on_a(v));
    let (w0, w1) = (
        va[0].max(ends[0].min(ends[1])),
        va[1].min(ends[0].max(ends[1])),
    );
    let rows = if w0 < w1 {
        [w0, w1]
    } else {
        let at = |v: f64| x.point(ra.uv(ua[0], v));
        let near = (at(w0) - at(w1)).length();
        if near.is_nan() || near > left {
            return None;
        }
        let w = (0.5 * (w0 + w1)).clamp(va[0], va[1]);
        [w, w]
    };
    // the angles both hold
    let angles = |r: &Turning<'_>, u: [f64; 2]| u.map(|u| r.angle(u));
    let map = Map1 {
        s: t.turn,
        shift: t.shift,
        turns: true,
    };
    let touch = left / t.reach;
    let mut around = spans(angles(&ra, ua), angles(&rb, ub), map, touch, f64::INFINITY)?;
    // Copies an exact part of a turn apart overlap by a rounding beside their true pieces: a
    // piece no wider than the tolerance goes where a wide one covers all of it on both.
    let wide = |s: &Span1| s.width() > touch;
    let full: Vec<Span1> = around.iter().copied().filter(wide).collect();
    around.retain(|s| wide(s) || !full.iter().any(|f| f.covers(s, true)));
    if rows[0] >= rows[1] {
        // the ends meet along a row: a place no wider than the tolerance on it is a corner only
        around = full;
    }
    if around.is_empty() {
        return None;
    }
    // (a patch's own side to the bit)
    let on = |r: &Turning<'_>, u: [f64; 2], angle: f64| {
        let [lo, hi] = angles(r, u);
        if angle <= lo {
            u[0]
        } else if angle >= hi {
            u[1]
        } else {
            r.parameter(angle).clamp(u[0], u[1])
        }
    };
    let v_b = rows.map(|v| t.v_on_b(v).clamp(vb[0], vb[1]));
    let corners = |r: &Turning<'_>, [u0, u1]: [f64; 2], [v0, v1]: [f64; 2]| {
        [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
            .map(|(u, v)| r.uv(u, v))
            .to_vec()
    };
    let pieces: Vec<Overlap> = around
        .iter()
        .map(|s| Overlap {
            on_a: corners(&ra, s.a.map(|t| on(&ra, ua, t)), rows),
            on_b: corners(&rb, s.b.map(|t| on(&rb, ub, t)), v_b),
        })
        .collect();
    // The twin's bound is on uv paired exactly; these are rounded, and a net may run far
    // between two neighbouring parameters. Each vertex is held to the tolerance as it stands.
    let one = |(p, q): (&Point2, &Point2)| (x.point(*p) - y.point(*q)).length() <= tol;
    pieces
        .iter()
        .all(|p| p.on_a.iter().zip(&p.on_b).all(one))
        .then_some(Intersection::Coincident(pieces))
}

/// Whether two revolutions, `t` one surface over the stretch `both` of their generators (`cut`,
/// which leaves `left` of the tolerance), meet nowhere else within their windows of `v`, but for
/// places within `left` of the end the stretch gives them both. `whole` is each one's reading
/// before the cut, with its window.
///
/// Nothing past the stretch, nothing to prove. Else, at each end of the stretch one of the two at
/// most runs on, and each generator, over its window and the stretch, climbs its axis all the way
/// ([`climb`]), the two the same way along one axis as `t` pairs them: over a stretch no higher
/// than the gaps they may agree and yet be walked one up and one down (review 1247F), and both
/// then run on to one side. What runs on then stands past the stretch's end in height and all of the other
/// before it, up to `slack`: how far the readings, the axes and the two ends may stand apart. A
/// place on both is within `slack` in height of that end, so within `slack / least` of it.
fn only_there(
    whole: [(&Turning<'_>, [f64; 2]); 2],
    cut: &[Turning<'_>; 2],
    both: Extent1d,
    t: &RevolutionTwin,
    left: f64,
) -> bool {
    // over the generator's own range: a window may stand a rounding past it
    let whole = whole.map(|(r, v)| {
        let range = r.revolution.range();
        (r, [v[0].max(range.min()), v[1].min(range.max())])
    });
    let [a, mut b] = whole.map(|(_, v)| [v[0] < both.min(), v[1] > both.max()]);
    if a == [false; 2] && b == [false; 2] {
        return true;
    }
    let backwards = t.v_on_a(both.min()) > t.v_on_a(both.max());
    if backwards {
        b.reverse();
    }
    if a.iter().zip(b).any(|(&a, b)| a && b) {
        return false;
    }
    let [ka, kb] = whole.map(|(r, v)| {
        let r = r.over(Extent1d::new(v[0].min(both.min()), v[1].max(both.max()))?)?;
        Some((climb(&r.revolution)?, r.gap))
    });
    let (Some((ka, ga)), Some((kb, gb))) = (ka, kb) else {
        return false;
    };
    // the second's sense along the first's axis, as the first's parameter grows
    let paired = kb.sense * t.turn * if backwards { -1.0 } else { 1.0 };
    if ka.sense * paired <= 0.0 {
        return false;
    }
    let slack = ga + gb + cut[0].gap + cut[1].gap + t.gap + t.tilt * kb.far;
    // (twice: the products' own rounding)
    2.0 * slack <= left * ka.least.min(kb.least)
}

/// A sweep of a line by a screw: the screw, the generator's carrier `o + t d`.
pub(super) fn screwed_line(p: &Procedural) -> Option<(&scx_surface::Screw, Point3, Vec3)> {
    let Definition::Sweep(w) = p.definition() else {
        return None;
    };
    let Motion::Screw(m) = w.motion() else {
        return None;
    };
    let Generator::Line { origin, direction } = w.generator() else {
        return None;
    };
    Some((m, origin, direction))
}

/// Two sweeps of one line by one screw over `ae` and `be`, within `tol` of each other
/// (module docs): their common rectangle of `u` and of `v` mapped onto the first's, a piece of
/// no width where one direction only touches. `None` where they are not that pair, the
/// second's generator is off the first's carrier by more than `tol`, or the patches neither
/// overlap nor touch (the general method answers those).
pub(super) fn one_screwed_line(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((ma, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if ma != mb {
        return None;
    }
    let dd = ad.dot(ad);
    if dd.is_nan() || dd <= 0.0 {
        return None;
    }
    let [v0, v1] = [be.min().y, be.max().y];
    let off = off_line(bo + bd * v0, ao, ad).max(off_line(bo + bd * v1, ao, ad));
    if off.is_nan() || off > tol {
        return None;
    }
    // v_a = shift + s v_b along the shared carrier
    let (shift, s) = ((bo - ao).dot(ad) / dd, bd.dot(ad) / dd);
    if s == 0.0 || !s.is_finite() || !shift.is_finite() {
        return None;
    }
    let (m0, m1) = (shift + s * v0, shift + s * v1);
    let (c0, c1) = (m0.min(m1), m0.max(m1));
    let (u0, u1) = (ae.min().x.max(be.min().x), ae.max().x.min(be.max().x));
    let (w0, w1) = (ae.min().y.max(c0), ae.max().y.min(c1));
    if !(u0 < u1 && w0 < w1) {
        // Apart along the ruling, or meeting only along a row or across `u`, with no
        // width: the patches share at most a boundary (the pieces of one split edge meet
        // end to end along a helix row, a curve and not an overlap), which the general
        // method answers.
        return None;
    }
    let back = |va: f64| (va - shift) / s;
    let corners = [(u0, w0), (u1, w0), (u1, w1), (u0, w1)];
    let on_a = corners.map(|(u, v)| Point2::new(u, v)).to_vec();
    let on_b = corners
        .map(|(u, v)| {
            Point2::new(
                u.clamp(be.min().x, be.max().x),
                back(v).clamp(be.min().y, be.max().y),
            )
        })
        .to_vec();
    Some(Intersection::Coincident(vec![Overlap { on_a, on_b }]))
}

/// Two extrusions of one circle along one vector (the records' generators and directions
/// equal, the ranges not), over `ae` and `be`, within `tol` of each other (PF2021): the rim
/// walls two pieces of a face cut on its characteristic stand on the two arcs the cut splits
/// a circle into, slid by one vector.
///
/// Both surfaces are `G(u) + v E` with one `G` and one `E`, so they are one surface with one
/// uv (a circle's `u` up to whole turns). Two of its points differ by `D + dv E`, `D` the
/// chord `R (c(u) - c(u'))`. Seen along `E` the circle is its image under a map whose least
/// stretch is `k = |E . n| / |E|` (`n` the circle's normal), so the part of the difference
/// across `E` is at least `k |D|`, and its part along `E` at least `|dv| |E| - |D|`: the
/// points are at least `max(k |D|, g - |D|) >= k g / (1 + k)` apart for a gap `g` of `v`
/// times `|E|`, and at least `2 k R sin(d / 2)` apart for an angle `d` between their rulings
/// (up to half a turn). The patches meet where their windows, the second's moved by a whole
/// turn or none, share points: a rectangle where both overlap with width; a row of no width
/// where one overlaps with width and the other's ends meet within `tol` (the chord, or the
/// gap of `v` along a ruling, nets' bounds added); nowhere where every window pair is farther
/// apart than `tol` by those bounds.
///
/// `None` where they are not that pair, an extent is wider than a turn, or a gap is too near
/// to call either way (the general method answers those).
pub(super) fn one_extruded(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (Definition::Extrusion(ea), Definition::Extrusion(eb)) = (x.definition(), y.definition())
    else {
        return None;
    };
    let along = ea.along();
    if along != eb.along() {
        return None;
    }
    let g = ea.generator();
    if g != eb.generator() {
        return None;
    }
    let Generator::Conic { a, b, .. } = g else {
        return None;
    };
    let eps = 32.0 * f64::EPSILON;
    let r = a.length();
    if !(r > 0.0 && (b.length() - r).abs() <= eps * r && a.dot(b).abs() <= eps * r * r) {
        return None;
    }
    let n = a.cross(b).normalized()?.as_vec();
    let speed = along.length();
    let least = along.dot(n).abs() / speed;
    if !(least > 0.0 && tol > 0.0) || ae.size().x > CONIC_TURN || be.size().x > CONIC_TURN {
        return None;
    }
    let bounds = x.bound() + y.bound();
    let turn = scx_curve::arcs::Arcs::turn(CONIC_TURN);
    // `v`'s windows: both ends shared with width, or the gap along a ruling.
    let (w0, w1) = (ae.min().y.max(be.min().y), ae.max().y.min(be.max().y));
    let v_gap = (w0 - w1).max(0.0) * speed;
    let mut out = Vec::new();
    for du in [-CONIC_TURN, 0.0, CONIC_TURN] {
        let (u0, u1) = (
            ae.min().x.max(be.min().x + du),
            ae.max().x.min(be.max().x + du),
        );
        // the angle from the end of one window to the start of the other
        let gap = if u0 < u1 {
            0.0
        } else {
            turn.angle(u0) - turn.angle(u1)
        };
        if !gap.is_finite() {
            return None;
        }
        if gap >= core::f64::consts::PI {
            // the same places are nearer by another shift
            continue;
        }
        let chord = 2.0 * r * scx_num::fmath::sin(0.5 * gap);
        let apart = (least * chord).max(least * v_gap / (1.0 + least));
        let ((lo, hi), (vlo, vhi)) = if gap == 0.0 && v_gap == 0.0 {
            ((u0, u1), (w0, w1))
        } else if apart - bounds > tol {
            continue;
        } else if gap == 0.0 && v_gap + bounds <= tol {
            let v = 0.5 * (w0 + w1);
            ((u0, u1), (v, v))
        } else if v_gap == 0.0 && chord + bounds <= tol {
            let u = 0.5 * (u0 + u1);
            ((u, u), (w0, w1))
        } else {
            return None;
        };
        let corners = [(lo, vlo), (hi, vlo), (hi, vhi), (lo, vhi)];
        let on_a = corners
            .map(|(u, v)| {
                Point2::new(
                    u.clamp(ae.min().x, ae.max().x),
                    v.clamp(ae.min().y, ae.max().y),
                )
            })
            .to_vec();
        let on_b = corners
            .map(|(u, v)| {
                Point2::new(
                    (u - du).clamp(be.min().x, be.max().x),
                    v.clamp(be.min().y, be.max().y),
                )
            })
            .to_vec();
        out.push(Overlap { on_a, on_b });
    }
    if out.is_empty() {
        return Some(Intersection::Empty);
    }
    Some(Intersection::Coincident(out))
}

/// The turn of a conic generator's own parameter (the quarter-arc parameter: four quarter
/// arcs over `[0, 1]`, `scx_surface::procedural`'s `TURN`).
const CONIC_TURN: f64 = 1.0;

/// Two sweeps by one screw (equal records, no law) of pieces of one line or circle square to
/// the screw's axis, over `ae` and `be`, within `tol` of each other (PF1939, module docs).
///
/// The surfaces' `u` is the same, and `v` too (a circle's up to whole turns). A point of the
/// first at `(u, v)` and one of the second at `(u', v')` are one point only where `u = u'`
/// (the heights `h + lambda theta` differ otherwise) and `v = v'` (a circle's up to a whole
/// turn: a line or circle is one to one over a turn), so the patches meet where their
/// windows, the second's moved by a whole turn of a circle's `v` or none, share points: a
/// rectangle where they overlap with width, a row of no width where they meet end to end (or
/// come within `tol`, the ends' chord). Rows apart by more than a chord within `tol` are
/// apart in space by more than `tol` (two places within `tol` lie at angles of the screw
/// within `tol / lambda`, which moves a point by at most `reach tol / lambda`, `reach` the
/// generator's farthest from the axis over both windows, and a chord of a line or circle
/// grows with its parameter's gap, a circle's up to half a turn: a gap of half a turn or
/// more one way round is read by the shift that takes it the other way).
///
/// `None` where they are not that pair, the `u` windows share no width, a gap is too near to
/// call, or nothing meets (the other closed forms, then the general method, answer those).
pub(super) fn one_screwed_level(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (Definition::Sweep(sa), Definition::Sweep(sb)) = (x.definition(), y.definition()) else {
        return None;
    };
    let (Motion::Screw(m), Motion::Screw(mb)) = (sa.motion(), sb.motion()) else {
        return None;
    };
    if m != mb || m.law().is_some_and(|l| !l.is_nought()) {
        return None;
    }
    let g = sa.generator();
    if g != sb.generator() {
        return None;
    }
    let (k, o) = (m.axis().as_vec(), m.origin());
    let lambda = m.pitch() / core::f64::consts::TAU;
    let square = |v: Vec3| v - k * v.dot(k);
    let eps = 32.0 * f64::EPSILON;
    // A level generator: its shifts of `v` that bring it onto itself, and its reach.
    let (shifts, reach, turn): (&[f64], f64, f64) = match g {
        Generator::Line { origin, direction } => {
            let d = direction.length();
            if !(d > 0.0 && direction.dot(k).abs() <= eps * d) {
                return None;
            }
            let far = [ae.min().y, ae.max().y, be.min().y, be.max().y]
                .into_iter()
                .map(|v| square(origin + direction * v - o).length())
                .fold(0.0, f64::max);
            (&[0.0], far, f64::INFINITY)
        }
        Generator::Conic { origin, a, b } => {
            let r = a.length();
            // A circle: square, equal semi-diameters, both square to the axis.
            let circle = r > 0.0
                && (b.length() - r).abs() <= eps * r
                && a.dot(b).abs() <= eps * r * r
                && a.dot(k).abs() <= eps * r
                && b.dot(k).abs() <= eps * r;
            if !circle {
                return None;
            }
            (
                &[-CONIC_TURN, 0.0, CONIC_TURN],
                square(origin - o).length() + r,
                CONIC_TURN,
            )
        }
        _ => return None,
    };
    if !(lambda.abs() > 0.0 && lambda.is_finite() && reach.is_finite() && tol > 0.0) {
        return None;
    }
    let (u0, u1) = (ae.min().x.max(be.min().x), ae.max().x.min(be.max().x));
    if u0 >= u1 {
        return None;
    }
    let bounds = x.bound() + y.bound();
    let um = 0.5 * (u0 + u1);
    let mut out = Vec::new();
    for &dv in shifts {
        let (lo, hi) = (be.min().y + dv, be.max().y + dv);
        let (w0, w1) = (ae.min().y.max(lo), ae.max().y.min(hi));
        let corners = if w0 < w1 {
            [(u0, w0), (u1, w0), (u1, w1), (u0, w1)]
        } else if w0 - w1 >= 0.5 * turn {
            // half a turn or more apart this way round: the same places are nearer by
            // another shift
            continue;
        } else {
            // the gap's ends, `w1` the end of one window and `w0` the start of the other
            let chord = (x.point(Point2::new(um, w1)) - x.point(Point2::new(um, w0))).length();
            if !chord.is_finite() {
                return None;
            }
            if chord + bounds <= tol {
                let w = 0.5 * (w0 + w1);
                [(u0, w), (u1, w), (u1, w), (u0, w)]
            } else if chord - reach * tol / lambda.abs() - bounds > tol {
                continue;
            } else {
                return None;
            }
        };
        let on_a = corners
            .map(|(u, v)| Point2::new(u, v.clamp(ae.min().y, ae.max().y)))
            .to_vec();
        let on_b = corners
            .map(|(u, v)| {
                Point2::new(
                    u.clamp(be.min().x, be.max().x),
                    (v - dv).clamp(be.min().y, be.max().y),
                )
            })
            .to_vec();
        out.push(Overlap { on_a, on_b });
    }
    if out.is_empty() {
        return None;
    }
    Some(Intersection::Coincident(out))
}

/// `p` screwed by the angle `phi` about the line through `o` along the unit `k`, lifted
/// `lambda phi` along it.
fn screwed(p: Point3, o: Point3, k: Vec3, lambda: f64, phi: f64) -> Point3 {
    o + turned(p - o, k, phi) + k * (lambda * phi)
}

/// `v` turned through `phi` about the unit `k`.
fn turned(v: Vec3, k: Vec3, phi: f64) -> Vec3 {
    let along = k * v.dot(k);
    let w = v - along;
    let (s, c) = scx_num::fmath::sin_cos(phi);
    along + w * c + k.cross(w) * s
}

/// The most phases a sweep of a line along the axis is read at: one per whole turn its copy
/// is lifted by (a pitch along its own carrier).
const MOST_PHASES: f64 = 64.0;

/// Two sweeps of one line by one screw up to a phase over `ae` and `be`, within `tol` of each
/// other (PF1684, module docs): the screws are on one axis line with one pitch and no law,
/// and the second's generator is the first's screwed by an angle `phi`. Then the second
/// surface at the definition's angle `theta` is the first at `theta + phi`, so the two share
/// the rectangle of angles both turns reach, carried to each net's `u` exactly
/// ([`scx_surface::Screw::param_at`]), and of `v` mapped affinely as for one screw.
///
/// `phi` is exact up to the rounding. A generator not along the axis has one foot on it (its
/// nearest point), which the screw carries along the axis by `lambda phi`: `phi` is the feet's
/// height apart over `lambda`. A generator along the axis is lifted along its own carrier by a
/// whole turn, so its phases are the angle between the two generators about the axis plus
/// every whole turn whose copy meets the first's turn: a rectangle each. `None` where they are
/// not that pair, a carrier is off by more than `tol`, a copy only touches or comes within
/// `tol` without width, or no rectangle has width (the general method answers those).
pub(super) fn one_screw_by_phase(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((ma, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if ma.axis() != mb.axis() || ma.pitch() != mb.pitch() {
        return None;
    }
    if [ma, mb]
        .iter()
        .any(|m| m.law().is_some_and(|l| !l.is_nought()))
    {
        return None;
    }
    let (k, o) = (ma.axis().as_vec(), ma.origin());
    let lambda = ma.pitch() / core::f64::consts::TAU;
    let size = |p: Point3| (p - Point3::ORIGIN).length();
    let big = size(o) + size(mb.origin()) + size(ao) + size(bo) + ad.length() + bd.length();
    let eps = 32.0 * f64::EPSILON * big;
    // One axis line: the second's origin on the first's axis to the rounding.
    if (mb.origin() - o).cross(k).length() > eps || lambda == 0.0 || !lambda.is_finite() {
        return None;
    }
    let dd = ad.dot(ad);
    if dd.is_nan() || dd <= 0.0 {
        return None;
    }
    let square = |v: Vec3| v - k * v.dot(k);
    let (ap, bp) = (square(ad), square(bd));
    let [v0, v1] = [be.min().y, be.max().y];
    let span = ad.length() * (ae.max().y - ae.min().y).abs().max(1.0);
    let phases: Vec<f64> = if ap.length() * span > eps {
        // The feet on the axis: the nearest points of the carriers to it.
        let foot = |p: Point3, d: Vec3, dp: Vec3| {
            let s = -square(p - o).dot(dp) / dp.dot(dp);
            (p + d * s - o).dot(k)
        };
        if bp.length() * span <= eps {
            return None;
        }
        vec![(foot(bo, bd, bp) - foot(ao, ad, ap)) / lambda]
    } else {
        let (wa, wb) = (square(ao - o), square(bo - o));
        if wa.length() <= eps || wb.length() <= eps {
            return None;
        }
        let phi0 = scx_num::fmath::atan2(wa.cross(wb).dot(k), wa.dot(wb));
        // Every whole turn whose copy of the second's angles meets the first's.
        let (ta, tb) = (angles(ma, ae), angles(mb, be));
        let tau = core::f64::consts::TAU;
        let lo = ((ta.0 - tb.1 - phi0) / tau).floor();
        let hi = ((ta.1 - tb.0 - phi0) / tau).ceil();
        if !(lo.is_finite() && hi.is_finite()) || hi - lo > MOST_PHASES {
            return None;
        }
        let mut out = Vec::new();
        let mut n = lo;
        while n <= hi {
            out.push(phi0 + tau * n);
            n += 1.0;
        }
        out
    };
    let (ta, tb) = (angles(ma, ae), angles(mb, be));
    let mut out = Vec::new();
    for phi in phases {
        if !phi.is_finite() {
            return None;
        }
        // The first's carrier screwed by `phi`, against the second's generator.
        let (o2, d2) = (screwed(ao, o, k, lambda, phi), turned(ad, k, phi));
        let off = off_line(bo + bd * v0, o2, d2).max(off_line(bo + bd * v1, o2, d2));
        if off.is_nan() || off > tol {
            return None;
        }
        let (shift, s) = ((bo - o2).dot(d2) / dd, bd.dot(d2) / dd);
        if s == 0.0 || !s.is_finite() || !shift.is_finite() {
            return None;
        }
        let (m0, m1) = (shift + s * v0, shift + s * v1);
        let (w0, w1) = (ae.min().y.max(m0.min(m1)), ae.max().y.min(m0.max(m1)));
        let (t0, t1) = (ta.0.max(tb.0 + phi), ta.1.min(tb.1 + phi));
        if t0 < t1 && w0 < w1 {
            let (u0, u1) = (ma.param_at(t0), ma.param_at(t1));
            let (b0, b1) = (mb.param_at(t0 - phi), mb.param_at(t1 - phi));
            let back = |va: f64| ((va - shift) / s).clamp(be.min().y, be.max().y);
            let corners = [(u0, b0, w0), (u1, b1, w0), (u1, b1, w1), (u0, b0, w1)];
            let clamp_a = |u: f64| u.clamp(ae.min().x, ae.max().x);
            let clamp_b = |u: f64| u.clamp(be.min().x, be.max().x);
            out.push(Overlap {
                on_a: corners.map(|(u, _, v)| Point2::new(clamp_a(u), v)).to_vec(),
                on_b: corners
                    .map(|(_, u, v)| Point2::new(clamp_b(u), back(v)))
                    .to_vec(),
            });
            continue;
        }
        // Apart in angle: a copy along the axis stands at least the chord off; apart along
        // the ruling at one angle: the gap along it (both copies lift alike with the angle).
        let r = square(ao - o).length();
        let chord = |g: f64| 2.0 * r * scx_num::fmath::sin(0.5 * g.min(core::f64::consts::PI));
        let apart = (t0 >= t1 && chord(t0 - t1) > tol) || (t0 < t1 && (w0 - w1) * dd.sqrt() > tol);
        if !apart {
            return None;
        }
    }
    if out.is_empty() {
        return None;
    }
    Some(Intersection::Coincident(out))
}

/// The definition's angles over `e`'s `u` on the screw `m`.
fn angles(m: &scx_surface::Screw, e: &Extent2d) -> (f64, f64) {
    (m.turn_at(e.min().x), m.turn_at(e.max().x))
}

/// Whether two patches of one revolution `gap` turns apart in `u` (any `v`) are more than
/// `tol` apart: square to the axis, points at distances `r1 <= r2` from it and an angle
/// `t` apart are at least `r1` times the chord `2 sin(t / 2)` apart, and `rho` bounds every
/// `r` from below.
fn apart_around(gap: f64, rho: f64, tol: f64) -> bool {
    gap > 0.0 && gap < 1.0 && {
        let t = core::f64::consts::TAU * gap.min(1.0 - gap);
        2.0 * rho * scx_num::fmath::sin(0.5 * t) > tol
    }
}
