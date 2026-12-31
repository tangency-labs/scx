// Written for solidcorex. Apache-2.0.
// After solidcore at 303f928276: `solidcore-sweep/src/sweep/skin_planar_g1.rs` (`skin_planar_g1`,
// `section_curve`, `compatible`, `common_basis`, `chord_scale`, `patch`, `refine_control_net`)
// and `solidcore-ops/src/sweep.rs` (`loft_sheet_planar_g1`).
// Upstream record (verbatim from the first): An interpolating skin between two matched planar
// loops, with one prescribed end tangent.
// Changes: the sections are matched by scx's loft match (`section::matched`, the pin's
// `match_loft_sections`) and written as the loft's section curves (`nurbs::curves`: piece `j`
// over `[j, j + 1]`, one curve per section) instead of one curve per matched segment; the
// sheet is one skin cut into a face per matched segment by the loft's writer (`Grid`), whose
// edges are shared as made, where the pin wrote a face per segment and stitched them. The
// chord bound's interval sums round outward (the pin's round to nearest). Errors are typed.

//! [`loft_sheet_planar_g1`]: a sheet through two closed planar sections that leaves one of
//! them tangent to the line between their centres (task PF1636).
//!
//! - **Rims.** The two sections, matched as a loft matches them ([`section`](super::section)),
//!   are the skin's first and last rows, unchanged. They are given one denominator first: each
//!   curve's homogeneous points times the other's weight function where both are rational and
//!   unlike, a polynomial one times the rational one's, then both in one basis. With shared
//!   weights the skin blends their points at equal parameters in space, not their weights, so
//!   a circle's smooth joints stay smooth in the sheet.
//! - **Across.** One more row makes the skin a quadratic Bézier across the sections (the
//!   three-constraint Hermite interpolant): at the tangent end its derivative across is `D`
//!   everywhere round the rim, `D` along the step `R` from the first section's centre to the
//!   last's. The middle row is the tangent rim moved by `D / 2` (toward the other).
//! - **Speed.** `|D| = s (1 + crown) |R| / 3`, with `s` a lower bound, over the rims, of each
//!   chord's length in the oblique coordinates where `R` is 1 (its height along the tangent
//!   plane's normal over `R`'s, or its part square to `R` over `|R|`), so that the crown's
//!   at most 4/3 of the shortest forward chord stays below the factor of two at which a
//!   quadratic would turn back. The bound is read from the chord curve's hull, span by span,
//!   halving a span (ten times at most) while its hull holds zero. One speed for the whole
//!   sheet keeps both sides of each wall's edge on one curve.
//! - **Net.** Where the control net turns back along the sections (a tall parabola's polygon),
//!   every span along them is halved by knot insertion, three times at most: the surface is
//!   the same, its net nearer it.
//! - **Faces.** One per matched segment, each traced to the given segments of both sections it
//!   runs over. Not capped.
//! - **Side.** With `faced` the faces face out of the region the sections bound, read at the
//!   tangent rim; without it they face as the first section's segments run as given (the
//!   pin's unfaced sheet), the step's direction crossed with them.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::Segment;
use scx_surface::net_turns_back;

use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{Flat, Grid, finish_solid};
use super::nurbs;
use super::rules::LoftRules;
use super::section::{
    Holds, Matched, Section, area_centroid, matched, middle, piece_sources, pieces_in,
};
use super::sheet::{SectionCurve, SheetFace, points};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::MakeError;

/// The crown's range (the pin's `-0.9..=3.0`): `1 + crown` stays positive and at most 4, so the
/// tangent end's speed is at most 4/3 of the shortest forward chord.
const CROWN: core::ops::RangeInclusive<f64> = -0.9..=3.0;
/// A step whose height along the tangent section's normal is at most this share of its length
/// lies in that plane (the pin's `EFF_ZERO`).
const IN_PLANE: f64 = 1e-12;
/// The most halvings of a span of the chord curve while its hull holds zero (the pin's).
const CHORD_DEPTH: u32 = 10;
/// The most halvings of every span along the sections while the net turns back (the pin's).
const REFINE_ALONG: usize = 3;

/// The sheet through the closed planar sections `first` and `last` that leaves the one `at`
/// names tangent to the step between their centres, `crown` (from -0.9 to 3) stretching it
/// there: one face per segment of the matched sections, each traced to the segments of both
/// sections it runs over, `faced` facing out of the region the sections bound (the
/// [module](self)'s rules). Not capped: the sections' plane faces close it.
///
/// Segments drawn as one curve ([`Section::with_joins`]) are matched segment by segment, as the
/// pin's sheet matches them. A section two of whose segments may cross is noted for the operation
/// that runs this one ([`Scratch::note_warning`](scx_brep::op::Scratch::note_warning)).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError::Refused`]: a crown out of range
/// ([`LoftRefusal::Crown`]); the match's refusals for the two sections (not closed, not finite,
/// a segment of no length, the last centre in the first plane); the first centre in the last
/// plane when the last is the tangent end ([`LoftRefusal::StepInPlane`]); chords between the
/// sections not shown apart from zero ([`LoftRefusal::ChordsMeet`]); the writer's refusals of
/// the sheet. [`MakeError::Stopped`] or an exhausted budget as the work stops.
pub fn loft_sheet_planar_g1(
    first: &Section,
    last: &Section,
    at: End,
    crown: f64,
    faced: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<Vec<SheetFace>>, MakeError> {
    let mark = cx.scratch.owed_mark();
    let made = planar_g1(first, last, at, crown, faced, cx);
    crate::owing(made, cx, mark)
}

/// [`loft_sheet_planar_g1`]'s body, its notes left in `cx`'s scratch.
fn planar_g1(
    first: &Section,
    last: &Section,
    at: End,
    crown: f64,
    faced: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<Vec<SheetFace>>, MakeError> {
    if !CROWN.contains(&crown) {
        return Err(LoftError::Refused(LoftRefusal::Crown { value: crown }).into());
    }
    let doc = *cx.doc;
    let res = doc.resolution().zone().mm();
    // Each section in a frame at its first vertex, before any moment or match is read: a small
    // loop far from its plane's origin keeps its area and centre (the pin's).
    let local = [local(0, first)?, local(1, last)?];
    let mut budget = cx.budget();
    let made = planned(&local, at, crown, faced, res, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let Planned {
        skin,
        walls,
        sources,
        owed,
        warnings,
    } = made?;
    for owed in owed {
        cx.scratch.owe(owed, None);
    }
    // The sheet's record is its faces alone: said to the operation that makes it.
    for w in warnings {
        cx.scratch.note_warning(w);
    }
    let us: Vec<f64> = (0..=walls).map(|j| j as f64).collect();
    let mut asm = Assembly::one_sheet(&doc)?;
    let cells = Grid {
        skin: &skin,
        us: &us,
        vs: &[0.0, 1.0],
        round: true,
        across: false,
        shift: 0,
        points: points(&skin, [true, false], res),
        flat: Flat::Sheet(res),
        own_length: &[],
    }
    .write(&mut asm, cx)?;
    let body = finish_solid(asm)?;
    let faces = cells
        .faces
        .into_iter()
        .zip(sources)
        .map(|(face, sources)| SheetFace { face, sources })
        .collect();
    Ok(Made { body, faces })
}

/// Section `k` in its own plane moved to its first vertex, its segments with it; joins dropped.
fn local(k: usize, s: &Section) -> Result<Section, LoftError> {
    let Some(shift) = s.segments.first().map(Segment::start) else {
        return Ok(Section::new(s.frame, s.segments.clone()));
    };
    let origin = s.frame.origin() + *s.frame.x() * shift.x + *s.frame.y() * shift.y;
    let frame = Frame::from_axes(origin, *s.frame.x(), *s.frame.z())
        .map_err(|_| LoftError::Refused(LoftRefusal::NotFinite { section: k }))?;
    let by = Vec2::new(-shift.x, -shift.y);
    Ok(Section::new(
        frame,
        s.segments.iter().map(|g| g.translated(by)).collect(),
    ))
}

/// The skin, its walls and each wall's sources.
struct Planned {
    skin: NurbsSurface<3>,
    walls: usize,
    sources: Vec<Vec<SectionCurve>>,
    /// What the match owes (`Matched::owed`).
    owed: Vec<scx_num::cert::Owed>,
    /// Its warnings (`Matched::warnings`).
    warnings: Vec<scx_brep::op::Warning>,
}

fn planned(
    sections: &[Section; 2],
    at: End,
    crown: f64,
    faced: bool,
    res: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Planned, LoftError> {
    let Matched {
        placed,
        owed,
        warnings,
        ..
    } = matched(
        sections,
        Holds::by(LoftRules::as_saved()),
        res,
        budget,
        cx.stop,
    )?;
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let ([pa, pb], [sa, sb]) = (
        [
            placed.first().ok_or_else(bad)?,
            placed.get(1).ok_or_else(bad)?,
        ],
        sections,
    );
    let run = middle(1, sb, res)? - middle(0, sa, res)?;
    let (active, given) = match at {
        End::Start => (pa, sa),
        End::End => (pb, sb),
    };
    let normal = *given.frame.z();
    let height = run.dot(normal);
    if !height.is_finite() || height.abs() <= IN_PLANE * run.length() {
        return Err(LoftError::Refused(LoftRefusal::StepInPlane));
    }
    let curves = nurbs::curves(&placed, None)?;
    let (a, b) = (
        curves.curve(0).ok_or_else(bad)?,
        curves.curve(1).ok_or_else(bad)?,
    );
    let (a, b) = shared_weights(a, b)?;
    let scale = chord_scale(&a, &b, run, normal, budget, cx)?;
    // One speed for the whole sheet keeps both sides of each wall's edge on one curve.
    let d = run * (scale * (1.0 + crown) / 3.0);
    let flip = if faced {
        // The skin's normal at the tangent rim is the rim's direction (counter-clockwise about
        // the shared normal) crossed with `d`: out of the region where `d` runs along it.
        d.dot(active.n) < 0.0
    } else {
        // Without `faced`, the step crossed with the first section's segments as given: the
        // skin's normal is the other way round where the match kept that section's winding.
        let given = pieces_in(0, &sa.frame, &sa.segments, *sa.frame.x(), *sa.frame.y())?;
        let area = area_centroid(&given).0;
        (area > 0.0) == (sa.frame.z().dot(pa.n) > 0.0)
    };
    let skin = refined_along(skin(&a, &b, at, d, flip)?, cx)?;
    let from = piece_sources(sections, &placed)?;
    let walls = pa.pieces.len();
    let sources = (0..walls)
        .map(|j| {
            let named = |section: usize| {
                from.get(section)
                    .and_then(|f| f.get(j))
                    .into_iter()
                    .flatten()
                    .map(move |&curve| SectionCurve { section, curve })
            };
            named(0).chain(named(1)).collect()
        })
        .collect();
    Ok(Planned {
        skin,
        walls,
        sources,
        owed,
        warnings,
    })
}

/// Whether every weight of `c` is 1.
fn unit(c: &NurbsCurve<3>) -> bool {
    c.weights().is_none_or(|w| w.iter().all(|&w| w == 1.0))
}

/// The weights of `c` as a function on its knots.
fn weight_function(c: &NurbsCurve<3>) -> Result<NurbsCurve<1>, LoftError> {
    let w: Vec<[f64; 1]> = match c.weights() {
        Some(w) => w.iter().map(|&w| [w]).collect(),
        None => vec![[1.0]; c.points().len()],
    };
    Ok(NurbsCurve::new(c.knot_vector().clone(), w, None)?)
}

/// The two section curves with one denominator and one basis (the pin's `compatible` and
/// `common_basis`): their points unchanged, so the skin blends them in space.
fn shared_weights(
    a: NurbsCurve<3>,
    b: NurbsCurve<3>,
) -> Result<(NurbsCurve<3>, NurbsCurve<3>), LoftError> {
    let (ua, ub) = (unit(&a), unit(&b));
    let (a, b) = match (ua, ub) {
        (true, true) => (a, b),
        (false, false) if a.weights() == b.weights() && a.knots() == b.knots() => (a, b),
        (false, false) => (
            a.reweighted(&weight_function(&b)?)?,
            b.reweighted(&weight_function(&a)?)?,
        ),
        (true, false) => (a.reweighted(&weight_function(&b)?)?, b),
        (false, true) => {
            let wa = weight_function(&a)?;
            (a, b.reweighted(&wa)?)
        }
    };
    let both = CompatibleCurves::from_curves(&[a, b])?;
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let (a, b) = (
        both.curve(0).ok_or_else(bad)?,
        both.curve(1).ok_or_else(bad)?,
    );
    // The same function in the same basis: only the products' rounding can differ. One copy of
    // the weights on every row.
    match a.weights() {
        Some(w) => {
            let b = NurbsCurve::new(
                a.knot_vector().clone(),
                b.points().to_vec(),
                Some(w.to_vec()),
            )?;
            Ok((a, b))
        }
        None => Ok((a, b)),
    }
}

/// A lower bound, over the rims, of each chord `b(t) - a(t)`'s length in the oblique
/// coordinates where `run` is 1: the larger of its height along `normal` over `run`'s and its
/// part square to `run` over `|run|` (the pin's `chord_scale`), and at most 1. Read from the
/// chord curve's hull span by span, a span halved while its hull holds zero.
fn chord_scale(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    run: Vec3,
    normal: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, LoftError> {
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let (r, n) = (iv(run), iv(normal));
    let height = dot(n, r);
    let length_sq = dot(r, r);
    // The chord curve shares the rims' weights; its points' rounding bounds the subtraction.
    let mut rounding = 0.0_f64;
    let delta: Vec<[f64; 3]> = a
        .points()
        .iter()
        .zip(b.points())
        .map(|(p, q)| {
            let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            let big = d.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            rounding = rounding.max(round_up(big * f64::EPSILON + f64::from_bits(1)));
            d
        })
        .collect();
    let weights = a.weights().map(<[f64]>::to_vec);
    let chords = Curve::Nurbs(Arc::new(NurbsCurve::new(
        a.knot_vector().clone(),
        delta,
        weights,
    )?));
    let bound = |lo: f64, hi: f64| -> Option<f64> {
        let (points, err) = chords.hull_points(lo, hi)?;
        let widen = Ivl::new(-1.0, 1.0).mul_ulp(Ivl::from(round_up(err + rounding)));
        points
            .into_iter()
            .map(|p| {
                let v = iv(p - Point3::ORIGIN).map(|x| x.add_ulp(widen));
                let x = dot(n, v).div_ulp(height);
                let q = cross(r, v).map(|c| c.div_ulp(length_sq));
                (x, q)
            })
            .reduce(|(x, [a, b, c]), (y, [d, e, f])| (x.hull(y), [a.hull(d), b.hull(e), c.hull(f)]))
            .map(|(x, q)| x.mig().max(norm_low(q)))
    };
    let mut scale = 1.0_f64;
    let mut todo: Vec<(f64, f64, u32)> = a
        .knots()
        .windows(2)
        .filter_map(|w| match *w {
            [lo, hi] if hi > lo => Some((lo, hi, 0)),
            _ => None,
        })
        .collect();
    while let Some((lo, hi, depth)) = todo.pop() {
        cx.stop.check().map_err(LoftError::Stopped)?;
        budget.charge(1).map_err(LoftError::Exhausted)?;
        // No hull, or none apart from zero: the span is halved (the pin's subdivision by the
        // bound, not a retry).
        let lower = bound(lo, hi).filter(|x| x.is_finite()).unwrap_or(0.0);
        if lower > 0.0 {
            scale = scale.min(lower);
        } else if depth < CHORD_DEPTH {
            let mid = lo + (hi - lo) * 0.5;
            todo.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)]);
        } else {
            return Err(LoftError::Refused(LoftRefusal::ChordsMeet {
                at: lo + (hi - lo) * 0.5,
            }));
        }
    }
    Ok(scale)
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0].mul_ulp(b[0])
        .add_ulp(a[1].mul_ulp(b[1]))
        .add_ulp(a[2].mul_ulp(b[2]))
}

fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1].mul_ulp(b[2]).sub_ulp(a[2].mul_ulp(b[1])),
        a[2].mul_ulp(b[0]).sub_ulp(a[0].mul_ulp(b[2])),
        a[0].mul_ulp(b[1]).sub_ulp(a[1].mul_ulp(b[0])),
    ]
}

/// A lower bound of the length of a vector inside the box `q`.
fn norm_low(q: [Ivl; 3]) -> f64 {
    let sum = q.iter().fold(0.0_f64, |s, x| {
        let m = x.mig();
        round_down(s + round_down(m * m))
    });
    round_down(sum.sqrt())
}

/// The quadratic skin across the rims `a` (first row) and `b` (last), the tangent end's
/// derivative across `d` (the pin's `patch`): the middle row the tangent rim moved by `d / 2`
/// toward the other, on the rims' weights. With `flip`, the rows run from `b` to `a` (the same
/// surface, the other side).
fn skin(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    at: End,
    d: Vec3,
    flip: bool,
) -> Result<NurbsSurface<3>, LoftError> {
    let (rim, half) = match at {
        End::Start => (a, d * 0.5),
        End::End => (b, d * -0.5),
    };
    let n = a.points().len();
    let mut points = Vec::with_capacity(3 * n);
    for ((p, q), m) in a.points().iter().zip(b.points()).zip(rim.points()) {
        let mid = [m[0] + half.x, m[1] + half.y, m[2] + half.z];
        if flip {
            points.extend([*q, mid, *p]);
        } else {
            points.extend([*p, mid, *q]);
        }
    }
    let weights = a
        .weights()
        .map(|w| Net::new(n, 3, w.iter().flat_map(|&w| [w; 3]).collect()))
        .transpose()?;
    let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    Ok(NurbsSurface::new(
        a.knot_vector().clone(),
        across,
        Net::new(n, 3, points)?,
        weights,
    )?)
}

/// The skin with every span along the sections halved, at most [`REFINE_ALONG`] times, while
/// its net turns back (the pin's `refine_control_net`): the same surface.
fn refined_along(mut s: NurbsSurface<3>, cx: &Cx<'_>) -> Result<NurbsSurface<3>, LoftError> {
    for _ in 0..REFINE_ALONG {
        cx.stop.check().map_err(LoftError::Stopped)?;
        if !net_turns_back(&s) {
            break;
        }
        let knots = s.knots(ParamAxis::U).to_vec();
        let middles: Vec<f64> = knots
            .windows(2)
            .filter_map(|w| match *w {
                [lo, hi] if lo < hi => Some(lo + (hi - lo) * 0.5),
                _ => None,
            })
            .collect();
        for t in middles {
            s = s.insert_knot(ParamAxis::U, t, 1)?;
        }
    }
    Ok(s)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod tests {
    //! The pin's own tests of `skin_planar_g1.rs`, on the rims as NURBS curves.

    use core::f64::consts::{FRAC_PI_2, PI};

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_nurbs::Approach;

    use super::*;

    /// The arc of radius `r` about the `z` axis at height `z` from `start` through `sweep`, in
    /// `spans` equal rational quadratic spans (each knot `i / spans` double).
    fn arc(r: f64, z: f64, start: f64, sweep: f64, spans: usize) -> NurbsCurve<3> {
        let step = sweep / spans as f64;
        let w = scx_num::fmath::cos(step / 2.0);
        let at = |t: f64, k: f64| {
            [
                k * r * scx_num::fmath::cos(t),
                k * r * scx_num::fmath::sin(t),
                z,
            ]
        };
        let mut points = vec![at(start, 1.0)];
        let mut weights = vec![1.0];
        let mut knots = vec![0.0; 3];
        for i in 0..spans {
            let t0 = start + step * i as f64;
            points.push(at(t0 + step / 2.0, 1.0 / w));
            points.push(at(t0 + step, 1.0));
            weights.extend([w, 1.0]);
            if i + 1 < spans {
                let k = (i + 1) as f64 / spans as f64;
                knots.extend([k, k]);
            }
        }
        knots.extend([1.0; 3]);
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap()
    }

    fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(kv, vec![a, b], None).unwrap()
    }

    fn conic(w: f64, z: f64) -> NurbsCurve<3> {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-1.0, 0.0, z], [0.0, 2.0, z], [1.0, 0.0, z]];
        NurbsCurve::new(kv, points, Some(vec![1.0, w, 1.0])).unwrap()
    }

    const SIDE: [Approach; 2] = [Approach::Above, Approach::Above];

    fn v3(p: [f64; 3]) -> Vec3 {
        Vec3::new(p[0], p[1], p[2])
    }

    /// The skin's rows at `v = 0` and `v = 1` are the rims, at every sampled parameter.
    #[track_caller]
    fn rims(s: &NurbsSurface<3>, a: &NurbsCurve<3>, b: &NurbsCurve<3>) {
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            for (v, c) in [(0.0, a), (1.0, b)] {
                let got = v3(s.point([u, v], SIDE).unwrap());
                let want = v3(c.point(u, Approach::Above).unwrap());
                assert!((got - want).length() < 1e-10, "{u} {v}: {got:?} {want:?}");
            }
        }
    }

    #[test]
    fn a_polynomial_and_a_semicircle_make_a_smooth_wall_through_both_rims() {
        let a = line([1.0, -8.0, 0.0], [1.0, 8.0, 0.0]);
        let b = arc(8.0, 30.0, -FRAC_PI_2, PI, 2);
        let d = Vec3::new(0.0, 0.0, 10.0);
        for (first, second, d) in [(a.clone(), b.clone(), d), (b, a, -d)] {
            let (p, q) = shared_weights(first.clone(), second.clone()).unwrap();
            for at in [End::Start, End::End] {
                let s = skin(&p, &q, at, d, false).unwrap();
                rims(&s, &first, &second);
                let v_end = if at == End::Start { 0.0 } else { 1.0 };
                // Each section is C1 at u = 0.5, so their blend is too.
                let below = s
                    .jet::<1>([0.5, 0.5], [Approach::Below, Approach::Above])
                    .unwrap();
                let above = s.jet::<1>([0.5, 0.5], SIDE).unwrap();
                for (i, j) in [(1, 0), (0, 1)] {
                    let gap = v3(below.get(i, j).unwrap()) - v3(above.get(i, j).unwrap());
                    assert!(gap.length() < 1e-10, "({i}, {j}): {gap:?}");
                }
                for k in 0..=4 {
                    let u = f64::from(k) / 4.0;
                    let jet = s.jet::<1>([u, v_end], SIDE).unwrap();
                    assert!((v3(jet.get(0, 1).unwrap()) - d).length() < 1e-10, "{u}");
                }
                // Flipped, the rows run the other way: the same surface.
                let f = skin(&p, &q, at, d, true).unwrap();
                let (x, y) = (
                    s.point([0.3, 0.2], SIDE).unwrap(),
                    f.point([0.3, 0.8], SIDE).unwrap(),
                );
                assert!((v3(x) - v3(y)).length() < 1e-10);
            }
        }
    }

    fn cx_run<R>(f: impl FnOnce(&Cx<'_>) -> R) -> R {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        f(&cx)
    }

    #[test]
    fn chord_bound_subdivides_when_only_the_control_hull_contains_zero() {
        // The chord runs along (2t - 1, 0, 4t(1 - t)). Its unsplit hull holds zero on the base,
        // the chord itself never does.
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let a = NurbsCurve::new(kv.clone(), vec![[0.0; 3]; 3], None).unwrap();
        let b = NurbsCurve::new(
            kv,
            vec![[-1.0, 0.0, 0.0], [0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
            None,
        )
        .unwrap();
        cx_run(|cx| {
            let l = chord_scale(&a, &b, Vec3::Z, Vec3::Z, &mut Budget::unlimited(), cx).unwrap();
            // The true least in the max norm is (sqrt 5 - 1) / 2, where |2t - 1| = 4t(1 - t).
            assert!(l > 0.0 && l <= (5.0_f64.sqrt() - 1.0) / 2.0, "{l}");
            let e = chord_scale(&a, &a, Vec3::Z, Vec3::Z, &mut Budget::unlimited(), cx);
            assert!(
                matches!(e, Err(LoftError::Refused(LoftRefusal::ChordsMeet { .. }))),
                "{e:?}"
            );
            // The first hull and no more: the budget stops it.
            let e = chord_scale(&a, &a, Vec3::Z, Vec3::Z, &mut Budget::new(1), cx);
            assert!(matches!(e, Err(LoftError::Exhausted(_))), "{e:?}");
        });
    }

    #[test]
    fn arc_products_keep_distinct_span_knots() {
        let a = arc(8.0, 0.0, 0.0, PI, 2);
        let b = arc(8.0, 30.0, 0.0, 4.0 * PI / 3.0, 3);
        let (p, q) = shared_weights(a.clone(), b.clone()).unwrap();
        let s = skin(&p, &q, End::Start, Vec3::Z * 10.0, false).unwrap();
        rims(&s, &a, &b);
        for u in [1.0 / 3.0, 0.5, 2.0 / 3.0] {
            assert!(s.knots(ParamAxis::U).contains(&u), "{u}");
            let below = s
                .jet::<1>([u, 0.5], [Approach::Below, Approach::Above])
                .unwrap();
            let above = s.jet::<1>([u, 0.5], SIDE).unwrap();
            let gap = v3(below.get(1, 0).unwrap()) - v3(above.get(1, 0).unwrap());
            assert!(gap.length() < 1e-10, "{u}: {gap:?}");
        }
    }

    #[test]
    fn unequal_conic_weights_are_kept_in_the_quadratic_blend() {
        // Within the pin's weight pruning tolerance; above its general skin's range; small.
        for (wa, wb) in [(0.999_8, 1.000_2), (99.0, 50.0), (5e-6, 5e-6)] {
            let (a, b) = (conic(wa, 0.0), conic(wb, 30.0));
            let (p, q) = shared_weights(a.clone(), b.clone()).unwrap();
            let d = Vec3::new(0.0, 0.0, 10.0);
            let pa = Vec3::new(0.0, 2.0 * wa / (1.0 + wa), 0.0);
            let pb = Vec3::new(0.0, 2.0 * wb / (1.0 + wb), 30.0);
            for (at, mid) in [(End::Start, pa + d * 0.5), (End::End, pb - d * 0.5)] {
                let s = skin(&p, &q, at, d, false).unwrap();
                rims(&s, &a, &b);
                let want = pa * 0.25 + mid * 0.5 + pb * 0.25;
                let got = v3(s.point([0.5, 0.5], SIDE).unwrap());
                assert!((got - want).length() < 1e-10, "{got:?} != {want:?}");
            }
        }
    }
}
