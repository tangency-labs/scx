// Written for solidcorex. Apache-2.0.
//! A bend zone's ends and reliefs in the flat (research 78 §4.6, row SH4): a torn end
//! ([`torn`]), an end that follows its panels' outlines ([`outline_end`]), an obround slot
//! ([`obround`]), how far a panel reaches across a joint ([`panel_across`]) and a corner's
//! relief ([`corner_cut`]).
//!
//! | pin (`develop/layout.rs`) | here |
//! |---|---|
//! | a torn end's corner found by bisecting 64 samples, 60 halvings each | its closed-form root, proved by Krawczyk's test |
//! | a torn end through a spline of at most 16 spans checked at samples | cubic pieces proved by the Hermite remainder of its closed-form fourth derivative |
//! | an outline's image pieces `None` past their cap | the bound reached, recorded [`FitBound::Unproven`] |
//! | `panel_across` of a curved panel: 0.0 | [`SheetCause::CurvedAcross`] |
//! | a corner with no zone, or whose bends run alike: no cut | [`Refusal::Corner`] |

use core::f64::consts::PI;

use scx_algo::krawczyk::krawczyk_region;
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_num::wrap_angle;

use crate::bend::{BendMap, JointFrame, Side, Wrap};
use crate::cross::{Unresolved, crossings, extremes, line_past, part, place_on, portion};
use crate::develop::{EDGE_TOL, FitBound, Zone};
use crate::hermite::{self, ROUNDING};
use crate::joint::{Anchor, Bend, Corner, CornerRelief};
use crate::outline::Outline;
use crate::refusal::{JointRefusal, Refusal, SheetCause, SheetDefect, SheetError};
use crate::rip::with_ends;
use crate::rule::BendRule;
use crate::seg::SegMeasure;
use crate::sheet::{PanelId, Sheet};
use crate::surface::Surface;
use scx_planar::Segment;

/// How near (mm) a torn or followed end of a zone keeps to the curve it stands for.
pub(crate) const TEAR_TOL: f64 = 1e-3;

/// How far (parameter) [`walk_from`] looks either side of where it starts to find the way into
/// the band.
const PROBE: f64 = 1e-4;

/// A torn end of a bend's zone in the flat, from `from` along the joint on the `a` panel's
/// tangent line to `to` on the `b` panel's: at each turn `φ` round the bend, the length along
/// the joint where the bend's metal, through its whole thickness, keeps off the tear's plane
/// `p · normal = offset` by as much as the ends give in proportion.
///
/// Each face of the sheet (depth 0 and `T`) asks for `A_d(φ) = k_d + l φ + b_d cos φ + c_d sin
/// φ` along the joint, `b_d = n_y σ ρ_d / n_x`, `c_d = −n_z ρ_d / n_x`, `ρ_d = r − σ d` its radius
/// round the axis; the face nearer the plane keeps the metal off it. The two ask alike where
/// `g(φ) = n_y cos φ − σ n_z sin φ` is zero: at `atan2(n_y, σ n_z)` modulo a half turn, the one
/// corner of the curve within a bend of at most a half turn, proved there by Krawczyk's test.
/// Each smooth run is followed by cubic pieces whose Hermite remainder, from the run's fourth
/// derivative `√(b_d² + c_d²) L⁴` over a step of its parameter, keeps them within
/// [`TEAR_TOL`]; at [`hermite::MAX_PIECES`] the bound reached is recorded.
///
/// # Errors
/// [`JointRefusal::TornEnd`] where the corner is not proved or a run has no finite bound.
pub(crate) fn torn(
    bend: &Bend,
    thickness: Length,
    rule: BendRule,
    frame: &JointFrame,
    (normal, offset): (Vec3, Length),
    (from, to): (f64, f64),
) -> Result<(Vec<Segment>, FitBound), JointRefusal> {
    let (t, theta) = (thickness.mm(), bend.angle);
    let wrap = Wrap::of(bend, thickness, rule);
    let (setback, neutral, sign) = (wrap.setback, wrap.neutral, wrap.sign);
    let straight = vec![Segment::Line {
        start: frame.at(from, -setback),
        end: frame.at(to, theta * neutral - setback),
    }];
    // Along the joint, the distance off the plane changes alike at every depth.
    if !(normal.x.abs() > 1e-9 && neutral > 0.0 && theta > 0.0) {
        return Ok((straight, FitBound::Proven(0.0)));
    }
    let offset = offset.mm();
    let off = |along: f64, phi: f64, depth: f64| wrap.at(along, phi, depth).dot(normal) - offset;
    let least = |along: f64, phi: f64| off(along, phi, 0.0).min(off(along, phi, t));
    let (c0, c1) = (least(from, 0.0), least(to, theta));
    let lin = (c1 - c0) / theta / normal.x;
    // Along the joint at `φ` for the face at `depth`.
    let need = |phi: f64, depth: f64| {
        from + (c0 + (c1 - c0) * phi / theta - off(from, phi, depth)) / normal.x
    };
    let pick = |phi: f64| {
        let (a0, a1) = (need(phi, 0.0), need(phi, t));
        let deeper = if normal.x > 0.0 { a1 > a0 } else { a1 < a0 };
        if deeper { t } else { 0.0 }
    };
    // The corner, where `g` is zero within the bend.
    let g = |p: Ivl| {
        let (s, c) = p.sin_cos();
        Ivl::from(normal.y) * c - Ivl::from(sign * normal.z) * s
    };
    let dg = |p: Ivl| {
        let (s, c) = p.sin_cos();
        -(Ivl::from(normal.y) * s) - Ivl::from(sign * normal.z) * c
    };
    let mut breaks = vec![0.0];
    if fmath::hypot(normal.y, normal.z) > 1e-12 {
        let star = fmath::atan2(normal.y, sign * normal.z).rem_euclid(PI);
        if star > 0.0 && star < theta {
            let slope = dg(Ivl::from(star)).mid();
            let proved = krawczyk_region::<(), _, _, 1>(
                [star],
                [[1.0 / slope]],
                |[x]| Ok(Some([g(x)])),
                |[x]| Ok(Some([[dg(x)]])),
            )
            .ok()
            .flatten()
            .ok_or(JointRefusal::TornEnd)?;
            let [root] = proved.root;
            breaks.push(root.mid());
        }
    }
    breaks.push(theta);
    let size =
        frame.origin().to_vec().length() + from.abs().max(to.abs()) + theta * neutral + setback;
    let mut out = Vec::new();
    let mut worst = 0.0_f64;
    let mut capped = false;
    for (&p0, &p1) in breaks.iter().zip(breaks.iter().skip(1)) {
        let span = p1 - p0;
        if span.is_nan() || span <= 0.0 {
            continue;
        }
        let depth = pick(0.5 * (p0 + p1));
        let rho = wrap.sheet - sign * depth;
        let (b, c) = (normal.y * sign * rho / normal.x, -normal.z * rho / normal.x);
        let fourth = fmath::hypot(b, c) * fmath::powi(span, 4) * (1.0 + ROUNDING);
        let slack = ROUNDING * 16.0 * size;
        let nodes = hermite::nodes(
            |t0, t1| Some(hermite::remainder(t1 - t0, fourth) + slack),
            hermite::even_steps(fourth, TEAR_TOL),
            TEAR_TOL,
        )
        .ok_or(JointRefusal::TornEnd)?;
        capped |= nodes.bound > TEAR_TOL;
        worst = worst.max(nodes.bound);
        let at = |u: f64| {
            let phi = p0 + span * u;
            let (s, co) = fmath::sin_cos(phi);
            let along = need(phi, depth);
            let rate = lin - b * s + c * co;
            (
                frame.at(along, phi * neutral - setback),
                (*frame.along() * rate + *frame.toward_b() * neutral) * span,
            )
        };
        for (&u0, &u1) in nodes.params.iter().zip(nodes.params.iter().skip(1)) {
            let ((q0, d0), (q3, d3)) = (at(u0), at(u1));
            out.push(hermite::cubic(q0, d0, q3, d3, u1 - u0));
        }
    }
    // The pieces meet exactly, and end on the zone's corners.
    let ends = (
        frame.at(from, -setback),
        frame.at(to, theta * neutral - setback),
    );
    stitch(&mut out, ends);
    let bound = if capped {
        FitBound::Unproven(Some(worst))
    } else {
        FitBound::Proven(worst)
    };
    Ok((out, bound))
}

/// `segs` made end to end exactly, each piece starting where the one before it ends, the first
/// starting at `ends.0` and the last ending at `ends.1`.
fn stitch(segs: &mut [Segment], ends: (Point2, Point2)) {
    let mut before = ends.0;
    for s in segs.iter_mut() {
        *s = with_ends(s, Some(before), None);
        before = s.end();
    }
    if let Some(last) = segs.last_mut() {
        *last = with_ends(last, None, Some(ends.1));
    }
}

/// The search limit as the outline end's refusal.
const fn unresolved(_: Unresolved) -> JointRefusal {
    JointRefusal::CrossingsUnresolved
}

/// The end of a bend's zone that follows its panels' outlines ([`Relief::Outline`]
/// (`crate::Relief::Outline`)): from `from` along the joint on the `a` panel's tangent line to
/// `to` on the `b` panel's. Each panel's placed outline (`outlines`, `(a, b)`), from where it
/// crosses its tangent line there on to the sharp, is carried into the zone by the bend's map
/// ([`BendMap`]); where the two reach the sharp apart, a line joins them along the middle of the
/// zone. A bend with no map (a hem) runs straight across, as at a notch, as does a sheet whose
/// given ends no longer lie on its outlines. With the end, how near its pieces are proved to
/// the outline's image (`None` where none is followed).
///
/// # Errors
/// [`JointRefusal::OutlineEnd`] where an outline runs along its tangent line at the end or
/// meets it again before it reaches the sharp, [`JointRefusal::OutlineFit`] where no cubic
/// pieces are had or their ends are further than they allow from the zone's corners, and
/// [`JointRefusal::CrossingsUnresolved`] where a crossing search reaches its limit.
#[allow(clippy::too_many_arguments)]
pub(crate) fn outline_end(
    bend: &Bend,
    thickness: Length,
    rule: BendRule,
    frame: &JointFrame,
    outlines: (Option<&Outline>, Option<&Outline>),
    (from, to): (f64, f64),
    budget: &mut Budget,
) -> Result<(Vec<Segment>, Option<FitBound>), JointRefusal> {
    let width = rule.allowance(bend, thickness).mm();
    let setback = bend.setback(thickness).mm();
    let (start, end) = (frame.at(from, -setback), frame.at(to, width - setback));
    let straight = vec![Segment::Line { start, end }];
    let Some(map) = BendMap::of(bend, thickness, rule) else {
        return Ok((straight, None));
    };
    let (a, b) = (
        carried(outlines.0, frame, &map, Side::A, from, budget)?,
        carried(outlines.1, frame, &map, Side::B, to, budget)?,
    );
    let ((mut out, fa), (back, fb)) = match (a, b) {
        (Carried::Along(a, fa), Carried::Along(b, fb)) => ((a, fa), (b, fb)),
        (Carried::Off, _) | (_, Carried::Off) => return Ok((straight, None)),
        _ => return Err(JointRefusal::OutlineEnd),
    };
    let mut back: Vec<Segment> = back.iter().rev().map(Segment::reversed).collect();
    // Moving a cubic's end by `d` moves none of its points further than `d`: the ends are moved
    // onto the zone's corners, and the two sides onto one point at the sharp, only within the
    // quarter of the tolerance `follow` leaves for it.
    let moved = |p: Option<Point2>, q: Point2| p.map_or(0.0, |p| p.distance(q));
    let snaps = [
        moved(out.first().map(Segment::start), start),
        moved(back.last().map(Segment::end), end),
    ];
    if snaps.iter().any(|d| d.is_nan() || *d > TEAR_TOL / 4.0) {
        return Err(JointRefusal::OutlineFit);
    }
    let mid = (
        out.last().map_or(start, Segment::end),
        back.first().map_or(end, Segment::start),
    );
    if mid.0.distance(mid.1) > EDGE_TOL {
        out.push(Segment::Line {
            start: mid.0,
            end: mid.1,
        });
    } else if let Some(first) = back.first_mut() {
        *first = with_ends(first, Some(mid.0), None);
    }
    out.extend(back);
    stitch(&mut out, (start, end));
    // Lines that run on in one line are one: a square end is the one line across a notch's is.
    let mut joined: Vec<Segment> = Vec::new();
    for s in out {
        if let (Some(&Segment::Line { start: a, end: m }), Segment::Line { start: m2, end: b }) =
            (joined.last(), &s)
        {
            let (u, v) = (m - a, *b - *m2);
            if m.distance(*m2) <= EDGE_TOL
                && u.dot(v) > 0.0
                && u.cross(v).abs() <= EDGE_TOL * u.length().max(v.length())
            {
                if let Some(last) = joined.last_mut() {
                    *last = Segment::Line { start: a, end: *b };
                }
                continue;
            }
        }
        joined.push(s);
    }
    let fit = match (fa, fb) {
        (Some(x), Some(y)) => Some(x.worse(y)),
        (x, y) => x.or(y),
    };
    Ok((joined, fit))
}

/// What [`carried`] makes of a panel's outline at a bend's end.
enum Carried {
    /// The outline from the tangent line to the sharp, carried into the zone, and how near its
    /// followed pieces are to the image (`None` where none is followed).
    Along(Vec<Segment>, Option<FitBound>),
    /// The end's given place is not on the outline.
    Off,
    /// The outline turns back before the sharp, or runs along the tangent line.
    Astray,
}

/// The panel `outline`, or the hole of it the crossing lies on ([`walk_region`]), from where it
/// crosses its tangent line at `at` along the joint on to the sharp, carried into the zone by
/// `map` (the `side` panel's); [`Carried::Off`] for no panel. The loop is walked from
/// the crossing the way that runs into the band between the tangent line and the sharp, up to
/// where it first meets either line again ([`first_meeting`]). A stretch square across the joint
/// stays a line; any other is carried by cubic pieces ([`follow`]).
fn carried(
    outline: Option<&Outline>,
    frame: &JointFrame,
    map: &BendMap,
    side: Side,
    at: f64,
    budget: &mut Budget,
) -> Result<Carried, JointRefusal> {
    let Some(outline) = outline else {
        return Ok(Carried::Off);
    };
    let (tangent, way) = map.side(side);
    let sharp = tangent + way * map.setback();
    let walk = match walk_region(
        outline,
        frame.at(at, tangent),
        |q: Point2| (frame.read(q).1 - tangent) * way,
        budget,
    )? {
        Walk::Round(walk) => walk,
        Walk::NotOn => return Ok(Carried::Off),
        Walk::Along => return Ok(Carried::Astray),
    };
    let mut pieces = Vec::new();
    let mut reached = false;
    for s in walk {
        match first_meeting(&s, frame, &[tangent, sharp], budget)? {
            Some((_, 0)) => return Ok(Carried::Astray),
            Some((t, _)) => {
                pieces.extend(part(&s, 0.0, t));
                reached = true;
                break;
            }
            None => pieces.push(s),
        }
    }
    if !reached {
        return Ok(Carried::Astray);
    }
    let mut out = Vec::new();
    let mut fit: Option<FitBound> = None;
    for s in pieces {
        match s {
            Segment::Line { start, end }
                if (frame.read(start).0 - frame.read(end).0).abs() <= EDGE_TOL =>
            {
                out.push(Segment::Line {
                    start: map.carry(frame, side, start),
                    end: map.carry(frame, side, end),
                });
            }
            _ => {
                let (followed, bound) = follow(&s, frame, map, side)?;
                out.extend(followed);
                fit = Some(fit.map_or(bound, |f| f.worse(bound)));
            }
        }
    }
    Ok(Carried::Along(out, fit))
}

/// What [`walk_from`] finds where it starts.
enum Walk {
    /// The point is not on the loop.
    NotOn,
    /// The loop runs along the band's edge there, so that no way leads in.
    Along,
    /// The loop from there, round to where it started.
    Round(Vec<Segment>),
}

/// The loop of `outline` that `from` lies on, its outer loop or one of its holes, walked from
/// there as [`walk_from`] walks it: a bend on a hole's edge ends on the hole's loop, beside a
/// slit run out from the hole's corner for one (#24071, #11903). [`Walk::NotOn`] where `from`
/// lies on none.
fn walk_region(
    outline: &Outline,
    from: Point2,
    into: impl Fn(Point2) -> f64,
    budget: &mut Budget,
) -> Result<Walk, JointRefusal> {
    for segs in outline.loops() {
        let walk = walk_from(segs, from, &into, budget)?;
        if !matches!(walk, Walk::NotOn) {
            return Ok(walk);
        }
    }
    Ok(Walk::NotOn)
}

/// The loop `segs` walked from its point at `from` the way `into` grows (the way into a band),
/// round to where it started.
fn walk_from(
    segs: &[Segment],
    from: Point2,
    into: impl Fn(Point2) -> f64,
    budget: &mut Budget,
) -> Result<Walk, JointRefusal> {
    let n = segs.len();
    let Some(start) = place_on(segs, from, EDGE_TOL, budget).map_err(unresolved)? else {
        return Ok(Walk::NotOn);
    };
    let total = n as f64;
    let point = |x: f64| {
        let x = x.rem_euclid(total);
        let k = (x.floor() as usize).min(n.saturating_sub(1));
        segs.get(k).map(|s| s.at(x - k as f64))
    };
    let (Some(ahead), Some(behind)) = (point(start + PROBE), point(start - PROBE)) else {
        return Ok(Walk::Along);
    };
    let (ahead, behind) = (into(ahead), into(behind));
    if (ahead - behind).abs() <= EDGE_TOL * PROBE {
        return Ok(Walk::Along);
    }
    Ok(Walk::Round(if ahead > behind {
        portion(segs, start, start + total - PROBE * 1e-3)
            .into_iter()
            .map(|(s, _)| s)
            .collect()
    } else {
        portion(segs, start + PROBE * 1e-3, start + total)
            .into_iter()
            .rev()
            .map(|(s, _)| s.reversed())
            .collect()
    }))
}

/// Where along `s`, past its start, it first meets one of the lines along the joint at `levels`
/// across it: the parameter and which level, read off the segment's own crossings with each
/// line ([`crossings`]).
fn first_meeting(
    s: &Segment,
    frame: &JointFrame,
    levels: &[f64],
    budget: &mut Budget,
) -> Result<Option<(f64, usize)>, JointRefusal> {
    let mut first: Option<(f64, usize)> = None;
    for (k, level) in levels.iter().enumerate() {
        let line = line_past(s, frame.origin(), *frame.along(), *frame.toward_b(), *level);
        for c in crossings(&[line], core::slice::from_ref(s), budget).map_err(unresolved)? {
            let t = c.v;
            if s.at(t).distance(s.start()) > EDGE_TOL && first.is_none_or(|(f, _)| t < f) {
                first = Some((t, k));
            }
        }
    }
    Ok(first)
}

/// Segment `s` of a placed outline under a bend, carried into the zone by `map` (the `side`
/// panel's) as cubic pieces: the segment's [`hermite::Rates`] and the map's bounds
/// ([`BendMap::bounds`]) give each piece's remainder over a step (Faà di Bruno, then the Hermite
/// remainder), and steps are halved until every piece is within half of [`TEAR_TOL`]; the
/// rounding of the cubics' own control points takes at most a quarter more. The last quarter is
/// [`outline_end`]'s. At [`hermite::MAX_PIECES`] the bound reached is recorded.
///
/// # Errors
/// [`JointRefusal::OutlineFit`] where the segment has no finite rates, or a cubic's rounding is
/// past its quarter.
fn follow(
    s: &Segment,
    frame: &JointFrame,
    map: &BendMap,
    side: Side,
) -> Result<(Vec<Segment>, FitBound), JointRefusal> {
    let rates = hermite::rates(s).ok_or(JointRefusal::OutlineFit)?;
    let g = map.bounds();
    let fourth = hermite::fourth(rates.bounds, g);
    let slack = rates.slack * g[0];
    let aim = TEAR_TOL / 2.0;
    let nodes = hermite::nodes(
        |t0, t1| Some(hermite::remainder(t1 - t0, fourth) + slack),
        hermite::even_steps(fourth, aim),
        aim,
    )
    .ok_or(JointRefusal::OutlineFit)?;
    let size_of = |s: &Segment| {
        s.control_points()
            .iter()
            .map(|p| p.to_vec().length())
            .fold(0.0, f64::max)
    };
    let inputs = size_of(s) + frame.origin().to_vec().length();
    let carried_at = |t: f64| map.carry_rate(frame, side, s.at(t), s.derivative_at(t));
    let mut out = Vec::with_capacity(nodes.params.len());
    for (&t0, &t1) in nodes.params.iter().zip(nodes.params.iter().skip(1)) {
        let ((p0, d0), (p3, d3)) = (carried_at(t0), carried_at(t1));
        let cubic = hermite::cubic(p0, d0, p3, d3, t1 - t0);
        let rounding = ROUNDING * (inputs + size_of(&cubic));
        if rounding.is_nan() || rounding > TEAR_TOL / 4.0 {
            return Err(JointRefusal::OutlineFit);
        }
        out.push(cubic);
    }
    let bound = nodes.bound + TEAR_TOL / 4.0;
    Ok((
        out,
        if nodes.bound <= aim {
            FitBound::Proven(bound)
        } else {
            FitBound::Unproven(Some(bound))
        },
    ))
}

/// Where along the joint a panel's side at a bend's end bounds its band, the band running from
/// `line` to `line + depth` across the joint: on `line` and on `line + depth`. The side is the
/// loop of the panel's `outline` or of one of its holes (a bend on a hole's edge beside a slit,
/// [`walk_region`]) from where it crosses its tangent line (`line`) at `at` along the joint,
/// walked on through the band until it first meets either of its lines again
/// ([`first_meeting`]). A side that runs straight across the band, out through its far line (a
/// slanted slit or a slanted edge), bounds it where it crosses each line: the band's end follows
/// it, so that a slit's far side, which a square end there would cross, keeps its band (#11903).
/// A straight side split at vertices of its loop is one side there ([`straight_start`]). Any
/// other side bounds it square across at its reach, its furthest point the way `way` (−1 past
/// the zone's start, 1 past its end), never short of `at`, read off the points that hold each
/// segment ([`extremes`]). `None` where the crossing is on no loop of the panel.
///
/// # Errors
/// [`JointRefusal::CrossingsUnresolved`] where a crossing search reaches its limit.
pub(crate) fn side_reach(
    outline: &Outline,
    frame: &JointFrame,
    (line, depth): (f64, f64),
    at: f64,
    way: f64,
    budget: &mut Budget,
) -> Result<Option<(f64, f64)>, JointRefusal> {
    let sign = depth.signum();
    let walk = match walk_region(
        outline,
        frame.at(at, line),
        |q: Point2| (frame.read(q).1 - line) * sign,
        budget,
    )? {
        Walk::Round(walk) => straight_start(walk),
        Walk::Along => Vec::new(),
        Walk::NotOn => return Ok(None),
    };
    let mut reach = 0.0_f64;
    for (k, s) in walk.iter().enumerate() {
        let met = first_meeting(s, frame, &[line, line + depth], budget)?;
        // Straight across: its first segment, a line, leaves through the far line or ends on it.
        if let (0, Segment::Line { end, .. }) = (k, s) {
            let ends_on_far = (frame.read(*end).1 - (line + depth)).abs() <= EDGE_TOL;
            match met {
                Some((t, 1)) => return Ok(Some((at, frame.read(s.at(t)).0))),
                None if ends_on_far => return Ok(Some((at, frame.read(*end).0))),
                _ => {}
            }
        }
        let inside = match met {
            Some((t, _)) => part(s, 0.0, t),
            None => Some(*s),
        };
        for q in inside.iter().flat_map(|i| extremes(i, &[*frame.along()])) {
            reach = reach.max((frame.read(q).0 - at) * way);
        }
        if met.is_some() {
            break;
        }
    }
    let x = at + way * reach;
    Ok(Some((x, x)))
}

/// `walk` with the lines it starts with read as one where they run on in line, each from where
/// the last ended to a point further along their line, within [`EDGE_TOL`] of it: a straight
/// side split at vertices of its loop (an edge of the part split there) is one side.
fn straight_start(walk: Vec<Segment>) -> Vec<Segment> {
    let Some(&Segment::Line {
        start,
        end: first_end,
    }) = walk.first()
    else {
        return walk;
    };
    let mut end = first_end;
    let mut k = 1;
    while let Some(&Segment::Line { start: p, end: q }) = walk.get(k) {
        let Some(dir) = (end - start).normalized() else {
            break;
        };
        let dir = *dir;
        if p.distance(end) > EDGE_TOL
            || dir.cross(q - start).abs() > EDGE_TOL
            || (q - end).dot(dir) <= EDGE_TOL
        {
            break;
        }
        end = q;
        k += 1;
    }
    if k == 1 {
        return walk;
    }
    core::iter::once(Segment::Line { start, end })
        .chain(walk.into_iter().skip(k))
        .collect()
}

/// An obround bend relief's outline: the slot `s0`…`s1` along the joint and `l0`…`l1` across
/// it (`sign` the way from `l0` toward `l1`), its `l0` end a half round as wide as the slot that
/// reaches `l0` at its deepest. A slot no longer than its half width is left square: there is
/// no straight part for the round to end.
pub(crate) fn obround(
    frame: &JointFrame,
    (s0, s1): (f64, f64),
    (l0, l1): (f64, f64),
    sign: f64,
) -> Vec<Segment> {
    let r = (s1 - s0).abs() / 2.0;
    let mid = l0 + sign * r;
    if !(r > 0.0 && (l1 - mid) * sign > EDGE_TOL) {
        return polygon(&[
            frame.at(s0, l0),
            frame.at(s1, l0),
            frame.at(s1, l1),
            frame.at(s0, l1),
        ]);
    }
    let along = (s0 + s1) / 2.0;
    let (c, a, b) = (frame.at(along, mid), frame.at(s0, mid), frame.at(s1, mid));
    let deep = frame.at(along, l0);
    // The half turn from `b` to `a` through the slot's deepest point: the turn that passes it.
    let sense = if (b - c).cross(deep - c) > 0.0 {
        scx_num::frame::Sense::Forward
    } else {
        scx_num::frame::Sense::Reversed
    };
    let (a1, b1) = (frame.at(s0, l1), frame.at(s1, l1));
    vec![
        Segment::Arc {
            centre: c,
            start: b,
            end: a,
            sense,
        },
        Segment::Line { start: a, end: a1 },
        Segment::Line { start: a1, end: b1 },
        Segment::Line { start: b1, end: b },
    ]
}

/// The closed polygon through `corners`.
pub(crate) fn polygon(corners: &[Point2]) -> Vec<Segment> {
    corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&start, &end)| Segment::Line { start, end })
        .collect()
}

/// How far panel `panel`'s region reaches across a joint from its anchor `at` there (in the
/// panel's parameters): what a bend relief beside it runs on past. A planar panel's is its
/// outline's furthest points square to the anchor ([`extremes`]); a panel with no region
/// reaches nowhere.
///
/// # Errors
/// [`SheetCause::CurvedAcross`] for a curved panel, whose width across is not measured.
pub(crate) fn panel_across(sheet: &Sheet, panel: PanelId, at: &Anchor) -> Result<f64, SheetError> {
    let p = sheet.panel(panel).ok_or(Refusal::NoPanel(panel))?;
    let Some(region) = &p.region else {
        return Ok(0.0);
    };
    if p.surface != Surface::Plane {
        return Err(SheetError::Unsupported(SheetCause::CurvedAcross(panel)));
    }
    let across = at.dir.perp();
    Ok(region
        .outer()
        .iter()
        .flat_map(|s| extremes(s, &[across]))
        .map(|q| (q - at.origin).cross(at.dir).abs())
        .fold(0.0, f64::max))
}

/// The relief corner `corner` (its place `index` in the sheet) cuts from the flat: centred
/// where its two bends' zones' centre lines cross. `None` for a notch or a tear, which cut
/// nothing of their own.
///
/// The zones are looked up directly by joint: a corner names its two, and a sheet has a zone
/// per bend at most.
///
/// # Errors
/// [`Refusal::Corner`] where either bend has no zone, the two run alike, or the size is not
/// above 0; [`SheetDefect::Corner`] where the outline made is not one.
pub(crate) fn corner_cut(
    zones: &[Zone],
    corner: &Corner,
    index: usize,
) -> Result<Option<Outline>, SheetError> {
    let round = match corner.relief {
        CornerRelief::Round => true,
        CornerRelief::Square => false,
        CornerRelief::Notch | CornerRelief::Tear => return Ok(None),
    };
    let refused = || SheetError::Refused(Refusal::Corner(index));
    let [ja, jb] = corner.joints;
    let zone = |j| zones.iter().find(|z| z.joint == j);
    let (za, zb) = (zone(ja).ok_or_else(refused)?, zone(jb).ok_or_else(refused)?);
    let centre_line = |z: &Zone| {
        let ([n0, n1], [f0, f1]) = (z.near, z.far);
        let (a, b) = (n0 + (f0 - n0) * 0.5, n1 + (f1 - n1) * 0.5);
        Some((a, *(b - a).normalized()?))
    };
    let ((p, u), (q, w)) = (
        centre_line(za).ok_or_else(refused)?,
        centre_line(zb).ok_or_else(refused)?,
    );
    let turn = u.cross(w);
    let r = corner.size.mm() / 2.0;
    if !(turn.abs() > 1e-9 && r > 0.0) {
        return Err(refused());
    }
    let c = p + u * ((q - p).cross(w) / turn);
    let outer = if round {
        // Two arcs that meet only in the gap past the corner ([`gap_span`]), a quarter of the way
        // in from each side of it; where the circle reaches no gap, two halves from 0.
        let [s1, s2] = gap_span(za, zb, c, r).map_or([0.0, PI], |[lo, hi]| {
            let in_by = (hi - lo) / 4.0;
            [lo + in_by, hi - in_by]
        });
        let on = |a: f64| {
            let (s, co) = fmath::sin_cos(a);
            c + Vec2::new(co, s) * r
        };
        let (m1, m2) = (on(s1), on(s2));
        vec![
            Segment::Arc {
                centre: c,
                start: m1,
                end: m2,
                sense: scx_num::frame::Sense::Forward,
            },
            Segment::Arc {
                centre: c,
                start: m2,
                end: m1,
                sense: scx_num::frame::Sense::Forward,
            },
        ]
    } else {
        // Its sides run along the two bends, each `r` from the centre.
        let k = r / turn.abs();
        polygon(&[
            c + (u + w) * k,
            c + (w - u) * k,
            c - (u + w) * k,
            c + (u - w) * k,
        ])
    };
    Outline::of_segments(outer, Vec::new())
        .map(Some)
        .map_err(|e| {
            SheetError::Defect(SheetDefect::Corner {
                corner: index,
                fault: e.fault,
            })
        })
}

/// The angles round `c` at which the circle of radius `r` lies in the gap past the corner of
/// two bends' zones `a` and `b`: beyond both zones' far lines, away from the panel both bends
/// hold. `[lo, hi]` with `lo < hi`, or `None` where the bends share no panel or the circle
/// does not reach past both lines at once. A point `c + r (cos θ, sin θ)` lies past a zone's
/// far line where `cos(θ − τ) > d / r`: `τ` the angle of the zone's way out, `d` the far line's
/// distance from `c` that way.
fn gap_span(a: &Zone, b: &Zone, c: Point2, r: f64) -> Option<[f64; 2]> {
    let shared = a.panels.iter().find(|p| b.panels.contains(p))?;
    let past = |z: &Zone| -> Option<(f64, f64)> {
        let ([n0, n1], [f0, f1]) = (z.near, z.far);
        let (near, far) = (n0 + (n1 - n0) * 0.5, f0 + (f1 - f0) * 0.5);
        let way = if z.panels.first() == Some(shared) {
            far - near
        } else {
            near - far
        };
        let out = way.normalized()?;
        let d = (far - c).dot(*out);
        (d < r).then(|| (fmath::atan2(out.y, out.x), fmath::acos((d / r).max(-1.0))))
    };
    let ((ta, wa), (tb, wb)) = (past(a)?, past(b)?);
    let tb = ta + wrap_angle(tb - ta);
    let (lo, hi) = ((ta - wa).max(tb - wb), (ta + wa).min(tb + wb));
    (hi > lo).then_some([lo, hi])
}
