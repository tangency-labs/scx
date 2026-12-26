// Written for solidcorex. Apache-2.0.
//! A contact line's curvature where the round runs on straight past its edge (row `PF7661`).
//!
//! A round runs on past an end of its edge along the edge's tangent, so its contact lines run
//! on straight there. Where the edge itself ends without curvature (a fitted spline does) the
//! true contact line meets that straight stretch with no step in its curvature. The net's row
//! has one all the same: a cubic Hermite span holds the place and the direction at its ends,
//! and its curvature there is off by about `x_4 h^2 / 12`, four times less each time the span
//! is halved. The step is far under the net's tolerance (2e-5 per mm on a span of 2 mm), but
//! whoever extrudes the outline of the face beside the round reads it as the end of the bent
//! stretch, and the wall over one edge falls in two faces.
//!
//! The knot is one of the spine, or the wall's: past its own end the wall is ruled on (row
//! `PF1955`), and the spine there carries on its last cubic.
//!
//! So the span beside such a knot is cut once more, near the knot, where the short span's
//! curvature there is within [`AIM`] of none ([`cut_beside`]). One span more an end, each part
//! held to the net's own allowance as every span is. A row whose true curvature steps keeps
//! its step, and a row that meets the limit as laid is left as it is, to the bit.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Vec3, sqrt};
use scx_nurbs::Approach;

use super::{
    Blend, Hom, KNOT_ORDER, Knot, Laid, SHORT_SPAN, SectionMemo, Ser, Size, Tight, coefs, knot,
    point_over, station, station_solved_on,
};

/// The step in curvature, per mm, within which a wall swept over a straight stretch and the
/// bent one beside it is one face: `scx_planar::one_wall_across`'s limit where one side is
/// straight (the pin's `evaluate_curve_continuity`, `EFF_ZERO_SQRT / 10`).
pub(super) const STEP: f64 = 1e-7;

/// The false curvature a cut leaves at the knot at most, and the least one worth a cut. The rest
/// of [`STEP`] is room for what comes after the fit. A curve read into a sketch loses the knots
/// it can within about `1e-12` of its extent a copy (`scx_planar::classify_pieces`, the pin's
/// joint merge): on a side of 40 mm that moves the short span's control points by up to 1e-10,
/// and its curvature by `6e-10 / h^2`. A smaller aim makes a shorter span, `h` as the aim's
/// square root, and that error grows past what the aim gains (at an eighth of [`STEP`], spans of
/// 0.05 mm, a plate side still fell in two).
const AIM: f64 = 0.4 * STEP;

/// The curvature within which a run-on's span is straight. Not a line to rounding: where the
/// station's series is not reached at the knot its derivative is a difference
/// (`super::sampled_knot`), which leaves the span 1e-11 mm off its chord.
const FLAT: f64 = STEP / 8.0;

/// The most stations tried for one cut. Each is placed by the last one's error and the error's
/// square law, so the second already stands within the aim but where the law's fourth
/// derivative changes along the span; one that gains less than half ends the search (the
/// rows' rounding, which grows as the span shrinks, has taken over).
const TRIES: usize = 4;

/// The curvature vector (`T x dT/ds`, along the run) at one end of the cubic Bézier rows
/// `rows` of one control point down the section: the end's own three points, weights read.
fn bend(rows: [Hom<f64>; 4], at_end: bool) -> Option<Vec3> {
    let [a, b, c, d] = rows;
    let ([p, q, r], along) = if at_end {
        ([d, c, b], -1.0)
    } else {
        ([a, b, c], 1.0)
    };
    let point = |[x, y, z, w]: Hom<f64>| Vec3::new(x / w, y / w, z / w);
    let (e, f) = (point(q) - point(p), point(r) - point(q));
    let l = e.length();
    let k = e.cross(f) * (along * 2.0 / 3.0 * p[3] * r[3] / (q[3] * q[3]) / (l * l * l));
    (l > 0.0 && k.length().is_finite()).then_some(k)
}

/// The two contact rows of a span's stored rows: its first and last control points down the
/// section. `None` for a span that is not cubic.
fn contacts(rows: &[Vec<Hom<f64>>]) -> Option<[[Hom<f64>; 4]; 2]> {
    let [a, b, c, d] = rows else {
        return None;
    };
    Some([
        [*a.first()?, *b.first()?, *c.first()?, *d.first()?],
        [*a.last()?, *b.last()?, *c.last()?, *d.last()?],
    ])
}

/// The exact contact lines' curvature vectors at `joint`, on the side of the span to `far`: the
/// station's own series there. `None` where the series is not reached. A foot on a line of its
/// wall (where the wall is ruled on, it is) is read on the piece the span lies on, by the way the
/// feet run over it: the rate at the knot itself, which `knot_lines` reads, is not reached where
/// the foot was solved a rounding past the line.
fn true_bends(blend: &Blend, joint: &Knot, far: &Knot) -> Option<[Vec3; 2]> {
    let (t, x) = (joint.t, joint.x);
    let (approach, w) = if far.t > t {
        (Approach::Above, 1.0)
    } else {
        (Approach::Below, -1.0)
    };
    let mut rate = far.x;
    for (r, a) in rate.iter_mut().zip(x) {
        *r = w * (*r - a);
    }
    let lines = station::feet_on_lines(blend, t, x, approach, KNOT_ORDER, |_| Some(rate));
    let ov = point_over(blend, t, approach, x, lines)?;
    let foot = station_solved_on(blend, Ivl::from(t), approach, x, lines, &ov, 3)?
        .feet
        .f;
    let one = |f: &Vec3<Ser>| {
        let at = |k: usize| Vec3::new(f.x.at(k).mid(), f.y.at(k).mid(), f.z.at(k).mid());
        // the coefficient 2 is half the second derivative
        let (d, s) = (at(1), at(2) * 2.0);
        let l = d.length();
        let k = d.cross(s) * (1.0 / (l * l * l));
        (l > 0.0 && k.length().is_finite()).then_some(k)
    };
    let [f, g] = &foot;
    Some([one(f)?, one(g)?])
}

/// Which contact rows of `bent` (whose `at_end` end is the knot) end there with a curvature over
/// [`AIM`] though `straight`, the span past the knot, is straight in that row: the larger of
/// those curvatures by row, `None` where neither does.
fn steps(bent: &Laid, at_end: bool, straight: &Laid) -> Option<[Option<f64>; 2]> {
    let (b, s) = (contacts(&bent.rows)?, contacts(&straight.rows)?);
    let one = |b: [Hom<f64>; 4], s: [Hom<f64>; 4]| {
        let flat = [false, true]
            .iter()
            .all(|&e| bend(s, e).is_some_and(|k| k.length() <= FLAT));
        bend(b, at_end)
            .map(Vec3::length)
            .filter(|&k| flat && k > AIM)
    };
    let ([b0, b1], [s0, s1]) = (b, s);
    let out = [one(b0, s0), one(b1, s1)];
    out.iter().any(Option::is_some).then_some(out)
}

/// The far end of the bent one of the neighbouring spans `a` and `b` where a contact row runs on
/// straight from their knot with no step over [`STEP`] in its stored curvature: a net made coarser
/// ([`super::BlendNet::coarsened`]) keeps that span, or the step would be back.
pub(super) fn smooth_beside(a: &Laid, b: &Laid) -> Option<f64> {
    let mut rows = contacts(&a.rows)?.into_iter().zip(contacts(&b.rows)?);
    rows.find_map(|(p, q)| {
        let size = |r, e| bend(r, e).map(Vec3::length);
        let (p0, p1) = (size(p, false)?, size(p, true)?);
        let (q0, q1) = (size(q, false)?, size(q, true)?);
        let (below, above) = (p0.max(p1) <= FLAT, q0.max(q1) <= FLAT);
        (below != above && p1.max(q0) <= STEP).then_some(if below { b.t[1] } else { a.t[0] })
    })
}

/// The span `bent` cut once beside its end `at_end`, a knot past which the span `straight`
/// runs on: its ends and the knot between. `None` where no contact row has a false
/// step in its curvature there, or no cut takes it under [`STEP`] (module docs).
pub(super) fn cut_beside(
    tight: &Tight<'_>,
    (bent, straight): (&Laid, &Laid),
    at_end: bool,
    memo: &mut SectionMemo,
) -> Option<[Knot; 3]> {
    let blend = tight.blend;
    let over = steps(bent, at_end, straight)?;
    let [a, b] = bent.t;
    // a chamfer held from its edge moves its held lengths along the run, which the series
    // leaves out: its true curvature is not read here
    if matches!(blend.size(), Size::Chords(_)) {
        return None;
    }
    let mut solve = |t: f64| knot(blend, tight.layout, t, memo, tight.how).ok();
    let (mut lo, mut hi) = (solve(a)?, solve(b)?);
    // the rows the neighbours share stay as stored
    lo.q.clone_from(bent.rows.first()?);
    hi.q.clone_from(bent.rows.last()?);
    let (joint, far) = if at_end { (&hi, &lo) } else { (&lo, &hi) };
    // a row whose own line bends at the knot has a true step, and keeps it
    let [p, q] = true_bends(blend, joint, far)?.map(|k| k.length() <= 0.5 * STEP);
    let [f, g] = over;
    let meant = [f.is_some() && p, g.is_some() && q];
    let worst_of = |k: [Option<f64>; 2]| {
        k.into_iter()
            .zip(meant)
            .filter_map(|(k, m)| k.filter(|_| m))
            .reduce(f64::max)
    };
    let mut worst = worst_of(over)?;
    let mut h = b - a;
    let mut best = None;
    for _ in 0..TRIES {
        h *= sqrt(0.9 * AIM / worst).min(0.5);
        let t = if at_end { b - h } else { a + h };
        if !(h > SHORT_SPAN * (1.0 + a.abs().max(b.abs())) && t > a && t < b) {
            break;
        }
        let Some(m) = solve(t) else { break };
        let short = if at_end {
            coefs(&m, &hi)
        } else {
            coefs(&lo, &m)
        };
        let ends = contacts(&short)?;
        let left =
            worst_of(ends.map(|r| Some(bend(r, at_end).map_or(f64::INFINITY, Vec3::length))))?;
        let gains = left < 0.5 * worst;
        if left < worst {
            best = Some((m, left));
            worst = left;
        }
        if left <= AIM || !gains {
            break;
        }
    }
    let (m, left) = best?;
    (left <= STEP).then_some([lo, m, hi])
}
