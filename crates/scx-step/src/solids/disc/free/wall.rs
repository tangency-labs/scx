// Written for solidcorex. Apache-2.0.
//! The wall of a tube of one radius along a free path, and how far it is from the tube.
//!
//! **Made** of the exact circles at some parameters of the path, the stations: their centres and two
//! radii that are carried along the path without a twist are each a cubic spline through the stations,
//! smooth to the second derivative, with the exact speed at the ends and where two pieces of the path
//! meet, where only the first is. All rows of the net are sums of these three. So the wall runs in the
//! path's own parameter, and its sections are the images of one circle. Each run of the path has one
//! wall. On a closed path the radii can come back turned. Fitted walls share the turn back.
//! With only exact walls the two seams can meet the closing circle at different points.
//!
//! **Held against the tube** ([`off`]) on the whole of each piece between two stations, at the same
//! parameter of the path and the same place round the circle. Each control across is compared with
//! that of the exact circle, whose way round starts where the wall's does; as both go once round and
//! once along, no point of the tube is farther from the wall either. Where that is too much the piece
//! has more stations.
//!
//! **Without a fold.** On the inside of a bend that is hardly wider than the disc the tube goes forward
//! very slowly, and a wall that is near it may still go back. So each point of the wall is proved to go
//! forward, the way that the path faces, no less than half as fast as that of the tube; where it is not,
//! the piece has more stations too.

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::Stop;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::taylor_model::Tm;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{self, End};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::bezier::{Hb, Patch, patches};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, Regularity};
use scx_surface::{Flaw, nurbs_health};

use super::clear::Cell;
use crate::curves::directrix::way::{Exact, Piece, Run, Way, direction, is_positive, over, unit};
use crate::import::DirectrixFault;

/// The most stations of a wall, and the most for each that it begins with where that is more: a long path
/// has as many more. What they cost in all is up to the budget.
const MOST: [usize; 2] = [1024, 64];

/// How often a wall is made again with more of them.
const ROUNDS: usize = 12;

/// Where the controls of a circle are, one after another round it, for its two radii: every other one
/// is a corner of the square about it.
const ROUND: [[f64; 2]; 9] = [
    [1.0, 0.0],
    [1.0, 1.0],
    [0.0, 1.0],
    [-1.0, 1.0],
    [-1.0, 0.0],
    [-1.0, -1.0],
    [0.0, -1.0],
    [1.0, -1.0],
    [1.0, 0.0],
];

/// A section of the tube: the centre, the way it faces and the radius that its seam starts at, both of
/// length one.
#[derive(Clone, Copy)]
pub(super) struct Section {
    pub(super) centre: Vec3,
    pub(super) faces: Vec3,
    pub(super) seam: Vec3,
}

/// What the wall of a run is.
pub(super) enum Shape {
    /// Fitted, over a span of the run's own parameter, with its seam.
    Net {
        surface: Arc<NurbsSurface<3>>,
        seam: Arc<NurbsCurve<3>>,
        span: [f64; 2],
    },
    /// A cylinder or a torus.
    Exact(Exact),
}

/// The wall of one run and its sections at both ends.
pub(super) struct Wall {
    pub(super) shape: Shape,
    pub(super) ends: [Section; 2],
    pub(super) radius: f64,
    /// How far (mm) it is from the tube at most, and the tube from it.
    pub(super) by: f64,
}

/// The walls of the tube of `radius` along `way`, one for each run, which are proved to be off by no
/// more than `aim`, or where that takes too many stations by no more than `most`. Else which run failed
/// and why. `spend` is asked for each control before it is made, once more before it is held against
/// the tube and again before the proof that the wall has no fold; and for each part of a run that is
/// looked at for a line or for its tightest bend. That proof is given up once `stop` is set, which
/// `spend` then tells.
///
/// # Errors
///
/// Those of `spend`.
pub(super) fn fit<E>(
    way: &Way,
    cells: &[Cell<'_>],
    radius: f64,
    [aim, most]: [f64; 2],
    stop: &Stop,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<Vec<Wall>, (usize, DirectrixFault)>, E> {
    let aim = aim.min(most);
    let mut exact = Vec::with_capacity(way.runs.len());
    for run in &way.runs {
        spend(run.pieces.len() * usize::from(Piece::PARTS))?;
        exact.push(run.exact(radius));
    }
    let is_free: Vec<bool> = exact.iter().map(Option::is_none).collect();
    let mut stations: Vec<Vec<f64>> = Vec::with_capacity(way.runs.len());
    let of_runs = way.runs.iter().zip(cells.chunk_by(|a, b| a.run == b.run));
    for ((run, cells), is_free) in of_runs.zip(&is_free) {
        if !is_free {
            stations.push(run.span().to_vec());
            continue;
        }
        let cells: Vec<_> = cells.iter().map(|c| (c.span, c.turn)).collect();
        spend(2 * cells.len())?;
        stations.push(with_tightest(
            first(run, &cells),
            run,
            &cells,
            radius,
            spend,
        )?);
    }
    let begins = stations.iter().map(Vec::len).sum::<usize>();
    let most_stations = MOST[0].max(MOST[1] * begins);
    let mut kept = Err((0, DirectrixFault::Wall));
    for _ in 0..ROUNDS {
        let count = ROUND.len() * stations.iter().map(Vec::len).sum::<usize>();
        spend(count)?;
        let Some(sections) = sections(way, &stations, &is_free) else {
            break;
        };
        let mut walls = Vec::with_capacity(way.runs.len());
        let mut sound = Ok(());
        let mut more = Vec::new();
        for (at, (((run, stations), sections), exact)) in
            (way.runs.iter().zip(&stations).zip(&sections).zip(&exact)).enumerate()
        {
            if let Some((exact, by)) = exact {
                let Some(wall) = exactly(run, *exact, *by, sections, radius) else {
                    return Ok(kept.map_err(|_| (at, DirectrixFault::Wall)));
                };
                if wall.by.is_nan() || wall.by > most {
                    sound = sound.and(Err((at, DirectrixFault::Wall)));
                }
                walls.push(wall);
                continue;
            }
            let Some((surface, seam)) = through(stations, sections, radius) else {
                return Ok(kept.map_err(|_| (at, DirectrixFault::Wall)));
            };
            let Some(offs) = off(&surface, run, stations, radius, spend)? else {
                return Ok(kept.map_err(|_| (at, DirectrixFault::Wall)));
            };
            let by = offs.iter().map(|off| off.by).fold(0.0, f64::max);
            let forward = offs.iter().all(|off| off.forward);
            let around = way.closed && way.runs.len() == 1;
            if by <= most && forward {
                spend(ROUND.len() * stations.len())?;
                let flat = unfolded(&surface, run, stations, radius, around, stop);
                // Not proved for a stop is no finding.
                spend(0)?;
                if let Err(why) = flat {
                    sound = sound.and(Err((at, why)));
                }
            } else {
                sound = sound.and(Err((at, DirectrixFault::Wall)));
            }
            if !(by <= aim && forward) {
                more.push((at, refined(stations, &offs, aim)));
            }
            let &[first, .., last] = sections.0.as_slice() else {
                return Ok(kept.map_err(|_| (at, DirectrixFault::Wall)));
            };
            let wall = Wall {
                shape: Shape::Net {
                    surface: Arc::new(surface),
                    seam: Arc::new(seam),
                    span: run.span(),
                },
                ends: [first, last],
                radius,
                by,
            };
            walls.push(wall);
        }
        match sound {
            Ok(()) => kept = Ok(walls),
            Err(why) => kept = kept.map_err(|_| why),
        }
        if more.is_empty() {
            break;
        }
        for (at, more) in more {
            let Some((old, more)) = stations.get_mut(at).zip(more) else {
                return Ok(kept);
            };
            *old = more;
        }
        if stations.iter().map(Vec::len).sum::<usize>() > most_stations {
            break;
        }
    }
    Ok(kept)
}

/// The controls between two quarters of a circle are √2 as far out as the wall. Where that is past the
/// centre of a bend their row turns back, and the check asks for a proof that the wall does not. Whether
/// one of them is there is up to the seam, so the proof is asked for wherever one could be.
///
/// # Errors
///
/// [`DirectrixFault::FoldUndecided`] if the proof fails. The bend locates the tightest station
/// of the run, not a fold (none is known).
fn unfolded(
    surface: &NurbsSurface<3>,
    run: &Run,
    stations: &[f64],
    radius: f64,
    around: bool,
    stop: &Stop,
) -> Result<(), DirectrixFault> {
    let (parameter, curvature) = stations.iter().fold((0.0, 0.0), |best, &t| {
        let bend = run.bend(t);
        if bend > best.1 { (t, bend) } else { best }
    });
    let short = curvature * radius * std::f64::consts::SQRT_2 < 1.0;
    let proved = || {
        let closes = [ParamAxis::U, ParamAxis::V];
        let closes = closes.get(..1 + usize::from(around)).unwrap_or_default();
        surface
            .certify_unfolded(closes, 0.5 * ZONE_DEFAULT, stop)
            .is_ok_and(|known| known == Regularity::Regular)
    };
    match nurbs_health(surface).flaws.as_slice() {
        [] if short || proved() => Ok(()),
        // A control row can turn back. The health check keeps that flag when the
        // same proof cannot clear it, even if the surface itself never turns back.
        [] | [Flaw::Folds] if !short => Err(DirectrixFault::FoldUndecided {
            bend: curvature.recip(),
            parameter,
        }),
        _ => Err(DirectrixFault::Wall),
    }
}

/// The wall of `radius` along `run`, which is `exact` but for `by` (mm), between its two `sections`: the
/// first is where the run before ends, and goes as that does.
fn exactly(
    run: &Run,
    exact: Exact,
    by: f64,
    (sections, _): &Sections,
    radius: f64,
) -> Option<Wall> {
    let &[first, .., last] = sections.as_slice() else {
        return None;
    };
    let mut most = by;
    for (section, t) in [first, last].into_iter().zip(run.span()) {
        let [centre, v, _] = run.jet(t)?;
        let faces = direction(v)?.as_vec();
        let off = (centre - section.centre).length() + (faces - section.faces).length() * radius;
        // The rounding of the numbers that it is made of.
        most = most.max(by + off + 8.0 * f64::EPSILON * (centre.length() + radius));
    }
    Some(Wall {
        shape: Shape::Exact(exact),
        ends: [first, last],
        radius,
        by: most,
    })
}

/// The stations of `run` to begin with, no more than a sixteenth of a turn apart: as many of the cells,
/// each with how much it turns, go together. One is where two of its pieces meet.
fn first(run: &Run, cells: &[([f64; 2], f64)]) -> Vec<f64> {
    let [from, to] = run.span();
    let mut out = vec![from];
    let mut turned = 0.0;
    for ([at, _], turn) in cells {
        if *at > from && (run.meets(*at) || turned + turn > PI / 8.0) {
            out.push(*at);
            turned = 0.0;
        }
        turned += turn;
    }
    out.push(to);
    out
}

/// `stations` with one wherever `run` bends more than before and after, by the ends and the middles of
/// its cells; one that is close by moves there, but where two pieces meet.
///
/// Where the disc almost reaches the centre of such a bend, the wall on its inside goes on as a cubic
/// does that all but stops there. The net of that turns back wherever the place is between two
/// stations: a square is nowhere below nothing, but its control for a span about nothing is. So a bend
/// counts from where the disc reaches halfway to its centre.
///
/// # Errors
///
/// That of `spend`, which is asked before each bend is looked for.
fn with_tightest<E>(
    stations: Vec<f64>,
    run: &Run,
    cells: &[([f64; 2], f64)],
    radius: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<f64>, E> {
    const ROUNDS: usize = 60;
    let bend = |t: f64| run.bend(t);
    let of = |([lo, hi], _): &([f64; 2], f64)| [*lo, f64::midpoint(*lo, *hi)];
    let mut places: Vec<(f64, f64)> = cells.iter().flat_map(of).map(|t| (t, bend(t))).collect();
    let end = run.span()[1];
    places.push((end, bend(end)));
    // Such bends come one after another, as the stations do: each is gone by once.
    let mut out: Vec<f64> = Vec::with_capacity(stations.len());
    let mut left = stations.into_iter().peekable();
    for three in places.windows(3) {
        let &[(mut lo, before), (_, most), (mut hi, after)] = three else {
            continue;
        };
        if most * radius < 0.5 || most <= before || most < after {
            continue;
        }
        spend(2 * ROUNDS)?;
        for _ in 0..ROUNDS {
            let third = (hi - lo) / 3.0;
            if bend(lo + third) < bend(hi - third) {
                lo += third;
            } else {
                hi -= third;
            }
        }
        let t = f64::midpoint(lo, hi);
        while let Some(s) = left.next_if(|s| *s < t) {
            out.push(s);
        }
        let (Some(&a), Some(&b)) = (out.last(), left.peek()) else {
            continue;
        };
        let part = (t - a) / (b - a);
        if part < 0.25 && out.len() > 1 && !run.meets(a) {
            out.pop();
            out.push(t);
        } else if part > 0.75 && b < end && !run.meets(b) {
            left.next();
            out.push(t);
        } else if a < t && t < b {
            out.push(t);
        }
    }
    out.extend(left);
    Ok(out)
}

/// What is known of a piece of a wall between two stations.
#[derive(Clone, Copy)]
struct Off {
    /// How far (mm) it is from the tube at most.
    by: f64,
    /// Whether it goes forward everywhere, at least half as fast as the tube.
    forward: bool,
}

/// `stations` with more on each piece that is off by more than `aim` or does not go forward: an error
/// goes with the fourth power of the piece. `None` where there is no room or that is too many.
fn refined(stations: &[f64], offs: &[Off], aim: f64) -> Option<Vec<f64>> {
    let mut out = Vec::with_capacity(2 * stations.len());
    for (pair, off) in stations.windows(2).zip(offs) {
        let &[a, b] = pair else { return None };
        out.push(a);
        if off.by <= aim && off.forward {
            continue;
        }
        let times = fmath::powf(off.by / aim, 0.25) * 1.1;
        // One that is not known, too.
        let parts = if times < 8.0 {
            times.ceil().max(2.0)
        } else {
            8.0
        };
        let mut k = 1.0;
        while k < parts {
            let at = a + (b - a) * (k / parts);
            if at <= out.last().copied()? || at >= b {
                return None;
            }
            out.push(at);
            k += 1.0;
        }
    }
    out.push(*stations.last()?);
    Some(out)
}

/// The sections of one run, and how the centre and the two radii go on for one of the parameter at the
/// start of each of its pieces and at its end; with the place of that section among them.
type Sections = (Vec<Section>, Vec<(usize, [Vec3; 3])>);

/// The sections of the tube along `way` at the `stations` of each run. Where one run ends and the next
/// starts there is one section.
///
/// The radii are carried from one to the next by two reflections, in the plane between the two
/// centres and in the one between the two ways that they then face. Along a line and an arc that is
/// exact.
fn sections(way: &Way, stations: &[Vec<f64>], is_free: &[bool]) -> Option<Vec<Sections>> {
    let mirrored = |v: Vec3, across: Vec3| {
        let size = across.dot(across);
        if size > 0.0 {
            v - across * (2.0 * v.dot(across) / size)
        } else {
            v
        }
    };
    let mut all: Vec<Vec<Section>> = Vec::with_capacity(way.runs.len());
    let mut last: Option<Section> = None;
    for (run, stations) in way.runs.iter().zip(stations) {
        let mut out = Vec::with_capacity(stations.len());
        // The end of the run before is the start of this one.
        out.extend(last);
        for &t in stations.get(out.len()..)? {
            let [centre, v, _] = run.jet(t)?;
            let faces = direction(v)?.as_vec();
            let seam = match last {
                None => faces.any_perp().as_vec(),
                Some(before) => {
                    let across = centre - before.centre;
                    let [seam, faced] = [before.seam, before.faces].map(|v| mirrored(v, across));
                    mirrored(seam, faces - faced)
                }
            };
            let seam = (seam - faces * seam.dot(faces)).normalized()?.as_vec();
            let section = Section {
                centre,
                faces,
                seam,
            };
            out.push(section);
            last = Some(section);
        }
        all.push(out);
    }
    let turn = if way.closed {
        closed(&mut all, stations, is_free)?
    } else {
        0.0
    };
    let goes = |run: &Run, at: &Section, t: f64, spin: f64| -> Option<[Vec3; 3]> {
        let [_, v, a] = run.jet(t)?;
        let speed = v.length();
        let faces = at.faces;
        let turn = (a - faces * a.dot(faces)) / speed;
        let other = faces.cross(at.seam);
        Some([
            v,
            other * spin - faces * at.seam.dot(turn),
            at.seam * -spin - faces * other.dot(turn),
        ])
    };
    let runs = way.runs.iter().zip(stations).zip(all).zip(is_free);
    runs.map(|(((run, stations), sections), is_free)| {
        let [lo, hi] = run.span();
        let spin = if *is_free { turn / (hi - lo) } else { 0.0 };
        let starts = run.pieces.iter().map(|piece| piece.span[0]).chain([hi]);
        let held = starts.map(|t| {
            let at = stations.binary_search_by(|s| s.total_cmp(&t)).ok()?;
            Some((at, goes(run, sections.get(at)?, t, spin)?))
        });
        let held = held.collect::<Option<_>>()?;
        Some((sections, held))
    })
    .collect()
}

/// Turns the seams of `all`, evenly in the parameter of each run that `is_free` and as much on each, so
/// that the last one is the first where there is such a run. How much they turn on one,
/// in radians. On a line or an arc they do not turn: its wall is cut along a line or an arc.
fn closed(all: &mut [Vec<Section>], stations: &[Vec<f64>], is_free: &[bool]) -> Option<f64> {
    let first = *all.first()?.first()?;
    let last = *all.last()?.last()?;
    let other = first.faces.cross(first.seam);
    let ahead = fmath::atan2(last.seam.dot(other), last.seam.dot(first.seam));
    let count = is_free.iter().filter(|is_free| **is_free).count();
    if count == 0 {
        // Keep the transported seam on the closing circle. Neither a cylinder nor a torus
        // can take up the turn along its straight or circular seam.
        let (s, c) = fmath::sin_cos(ahead);
        *all.last_mut()?.last_mut()? = Section {
            seam: first.seam * c + other * s,
            ..first
        };
        return Some(0.0);
    }
    let turn = -ahead / f64::from(u32::try_from(count).ok()?);
    let mut before = 0.0;
    for ((sections, stations), is_free) in all.iter_mut().zip(stations).zip(is_free) {
        let turn = if *is_free { turn } else { 0.0 };
        let (lo, hi) = (*stations.first()?, *stations.last()?);
        for (section, t) in sections.iter_mut().zip(stations) {
            let (s, c) = fmath::sin_cos(before + turn * ((t - lo) / (hi - lo)));
            section.seam = section.seam * c + section.faces.cross(section.seam) * s;
        }
        before += turn;
    }
    *all.last_mut()?.last_mut()? = first;
    Some(turn)
}

/// The wall of `radius` through the `sections` at the `stations`, and its seam.
///
/// Where two pieces of the path meet it goes on by the same first derivative, and has its knot there
/// twice: the path is smooth to the second derivative, but the radii go with its way, whose second
/// derivative steps.
fn through(
    stations: &[f64],
    (sections, held): &Sections,
    radius: f64,
) -> Option<(NurbsSurface<3>, NurbsCurve<3>)> {
    let [lo, .., hi] = stations else {
        return None;
    };
    let mut knots = vec![*lo; 3];
    for (at, t) in stations.iter().enumerate() {
        let meet = held.binary_search_by_key(&at, |(k, _)| *k).is_ok();
        let twice = meet && at > 0 && at < stations.len() - 1;
        knots.extend(std::iter::repeat_n(*t, if twice { 2 } else { 1 }));
    }
    knots.extend([*hi; 3]);
    let along = KnotVector::new(3, knots).ok()?;
    // Each part between two of those has its first derivative at both ends.
    let part = |of: fn(&Section) -> Vec3, k: usize, held: &[(usize, [Vec3; 3])]| {
        let &[(from, start), (to, end)] = held else {
            return None;
        };
        let stations = stations.get(from..=to)?;
        let data: Vec<_> = sections
            .get(from..=to)?
            .iter()
            .map(|s| of(s).to_array())
            .collect();
        let mut knots = vec![*stations.first()?; 3];
        knots.extend(stations);
        knots.extend([*stations.last()?; 3]);
        let knots = KnotVector::new(3, knots).ok()?;
        let [start, end] =
            [start, end].map(|by| by.get(k).map(|d| End::Tangent { d1: d.to_array() }));
        let made = fit::interpolate_on(&knots, &data, stations, &start?, &end?).ok()?;
        Some(
            made.points()
                .iter()
                .map(|p| Vec3::from_array(*p))
                .collect::<Vec<_>>(),
        )
    };
    let spline = |of: fn(&Section) -> Vec3, k: usize| {
        let mut points: Vec<Vec3> = Vec::with_capacity(stations.len() + 2 * held.len());
        for held in held.windows(2) {
            let more = part(of, k, held)?;
            // The point at the knot itself is between the two beside it.
            let joins = points.pop().is_some();
            points.extend(more.into_iter().skip(usize::from(joins)));
        }
        Some(points)
    };
    let centres = spline(|s| s.centre, 0)?;
    let ones = spline(|s| s.seam, 1)?;
    let others = spline(|s| s.faces.cross(s.seam), 2)?;
    let mut points = Vec::with_capacity(ROUND.len() * centres.len());
    let mut weights = Vec::with_capacity(ROUND.len() * centres.len());
    for (k, [x, y]) in ROUND.into_iter().enumerate() {
        let weight = if k % 2 == 0 { 1.0 } else { 0.5_f64.sqrt() };
        for ((c, one), other) in centres.iter().zip(&ones).zip(&others) {
            points.push((*c + (*one * x + *other * y) * radius).to_array());
            weights.push(weight);
        }
    }
    let seam = points.get(..centres.len())?.to_vec();
    let seam = NurbsCurve::new(along.clone(), seam, None).ok()?;
    let round = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let round = KnotVector::new(2, round.to_vec()).ok()?;
    let net = |of| Net::new(ROUND.len(), centres.len(), of).ok();
    let weights = Net::new(ROUND.len(), centres.len(), weights).ok()?;
    let surface = NurbsSurface::new(round, along, net(points)?, Some(weights)).ok()?;
    Some((surface, seam))
}

/// How far (mm) `wall` is from the tube of `radius` along `run` at most on each piece between two of
/// the `stations`; any distance on one where that is not known.
///
/// # Errors
///
/// That of `spend`, which is asked before each piece.
fn off<E>(
    wall: &NurbsSurface<3>,
    run: &Run,
    stations: &[f64],
    radius: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<Vec<Off>>, E> {
    let all = patches(wall);
    let count = stations.len() - 1;
    let whole = |p: &Patch| p.degrees == (2, 3) && p.net.len() == 12;
    if all.len() != 4 * count || !all.iter().all(whole) {
        return Ok(None);
    }
    let of = |at: usize| {
        let &[lo, hi] = stations.get(at..at + 2)? else {
            return None;
        };
        let quarter = |k: usize| all.get(k * count + at);
        let round = [quarter(0)?, quarter(1)?, quarter(2)?, quarter(3)?];
        let on = run.on(f64::midpoint(lo, hi))?;
        piece_off(round, on, [lo, hi], Ivl::from(radius))
    };
    let unknown = Off {
        by: f64::INFINITY,
        forward: false,
    };
    let mut out = Vec::with_capacity(count);
    for at in 0..count {
        spend(4 * ROUND.len())?;
        out.push(of(at).unwrap_or(unknown));
    }
    Ok(Some(out))
}

/// [`off`] on the piece `span`, whose four quarters round are `round`.
fn piece_off(round: [&Patch; 4], on: &Piece, span: [f64; 2], radius: Ivl) -> Option<Off> {
    // The four controls along of the row `k` across, one for each coordinate and the weight.
    let controls = |p: &Patch, k: usize| -> Option<[[Ivl; 4]; 4]> {
        let net: &[Hb; 4] = p.net.get(4 * k..4 * k + 4)?.try_into().ok()?;
        Some([0, 1, 2, 3].map(|c| {
            net.map(|(p, error)| {
                let at = |v: [f64; 4]| v.get(c).copied().unwrap_or(f64::NAN);
                let error = at(error);
                Ivl::from(at(p)) + Ivl::new(-error, error)
            })
        }))
    };
    let row = |p, k| Some(controls(p, k)?.map(Tm::from_cubic_bernstein));
    let jet @ [centre, v, _] = on.jet(over(span));
    let faces = unit(&v)?;
    // The exact circle starts where the wall does, seen from the exact centre.
    let [x, y, z, w] = row(round[0], 0)?;
    let seam = Vec3::new(x, y, z) - centre * w;
    let one = unit(&(seam - faces * seam.dot(faces)))?;
    let other = faces.cross(one);
    let root = Ivl::from(0.5).sqrt();
    let mut worst = 0.0_f64;
    for (k, [x, y]) in ROUND.into_iter().enumerate() {
        // A control between two quarters is the last of the one and the first of the other.
        let on = [(k / 2, k % 2), (k.wrapping_sub(1) / 2, 2)];
        let on = on.into_iter().take(if k > 0 && k % 2 == 0 { 2 } else { 1 });
        let ideal = if k % 2 == 0 { Ivl::from(1.0) } else { root };
        let out = one * Tm::lift(x) + other * Tm::lift(y);
        for (quarter, of) in on {
            let Some(patch) = round.get(quarter) else {
                continue;
            };
            let [px, py, pz, w] = row(patch, of)?;
            let weight = w.range();
            if !weight.is_positive() {
                return None;
            }
            // The wall is H / W and the circle C + D / B, with D and B the sums of the ideal
            // controls. (H - W C - D) + (B - W) D / B over W is what is between them. Across, the
            // basis is nowhere less than nothing, so the most of it at a control, over the weight
            // there, is the most of it all.
            let gap = Vec3::new(px, py, pz) - centre * w - out.map(|d| d.scale(ideal * radius));
            let shift = gap.map(|d| d.range()).norm();
            let change = Ivl::from((w - Tm::constant(ideal)).range().mag());
            let by = (shift + radius * change) / weight;
            if !by.is_finite() {
                return None;
            }
            worst = worst.max(by.hi);
        }
    }
    let lines = [
        controls(round[0], 0)?,
        controls(round[0], 2)?,
        controls(round[1], 2)?,
    ];
    Some(Off {
        by: worst,
        forward: goes_forward(&lines, &jet, &[faces, one, other], span, radius),
    })
}

/// Whether each point of a wall on the piece `span` goes forward, along the first of the `frame` of the
/// tube there, more than half as fast as the point of the tube beside it. The `lines` along are those a
/// quarter of a turn apart from the start of the frame's circle; `jet` is the path.
///
/// Both speeds are `a + b cos w + c sin w` round a section, which is nowhere less than a - |(b, c)|. For
/// the tube a is that of the path, and the two others what the radii take from it in the bend.
fn goes_forward(
    lines: &[[[Ivl; 4]; 4]; 3],
    [_, v, turns]: &[Vec3<Tm>; 3],
    [faces, one, other]: &[Vec3<Tm>; 3],
    [lo, hi]: [f64; 2],
    radius: Ivl,
) -> bool {
    let third = Ivl::from(1.0) / Ivl::from(3.0);
    let (two, half) = (Ivl::from(2.0), Ivl::from(0.5));
    let step = Ivl::from(3.0) / (Ivl::from(hi) - Ivl::from(lo));
    // The way that a cubic goes on, raised to a cubic.
    let goes = |[a, b, c, d]: [Ivl; 4]| {
        let (x, y, z) = ((b - a) * step, (c - b) * step, (d - c) * step);
        Tm::from_cubic_bernstein([x, (x + y * two) * third, (y * two + z) * third, z])
    };
    let [zero, quarter, across] = lines.map(|[x, y, z, _]| Vec3::new(goes(x), goes(y), goes(z)));
    // Nor may the net turn back, on the four lines that are on the wall, as the points of a cubic that
    // only goes forward can: each step goes more forward than aside.
    let ahead = faces.map(|x| x.at(0.0).mid());
    let steps = |line: [[Ivl; 4]; 4]| {
        let [a, b, c, d] = [0, 1, 2, 3].map(|k| {
            let at = |c: [Ivl; 4]| c.get(k).map_or(f64::NAN, |x| x.mid());
            let [x, y, z, _] = line;
            Vec3::new(at(x), at(y), at(z))
        });
        [b - a, c - b, d - c]
    };
    let onward = |step: Vec3| {
        let along = step.dot(ahead);
        along > (step - ahead * along).length()
    };
    let [from, side, over] = lines.map(steps);
    let all = from.into_iter().zip(side).zip(over);
    let four = all.flat_map(|((from, side), over)| [from, side, over, from + over - side]);
    if !four.into_iter().all(onward) {
        return false;
    }
    let halved = Tm::constant(half);
    let centre = (zero + across) * halved;
    let speed = v.dot(*faces);
    let slower = Tm::constant(radius * half) * speed.recip();
    let along = centre.dot(*faces) - speed * halved;
    let b = (zero - centre).dot(*faces) + one.dot(*turns) * slower;
    let c = (quarter - centre).dot(*faces) + other.dot(*turns) * slower;
    is_positive(&along) && is_positive(&(along * along - b * b - c * c))
}

/// The point of `section` where its seam starts, on the circle of `radius`.
pub(super) fn seam_of(section: &Section, radius: f64) -> Point3 {
    (section.centre + section.seam * radius).to_point()
}

#[cfg(test)]
mod tests {
    use scx_curve::{Curve, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::super::clear;
    use super::*;
    use crate::geom::bounded::CurvePiece;

    /// A stop that is set while any part of the work goes on ends it as a stop, also in the proof that the
    /// wall has no fold, and never as a wall that is refused.
    #[test]
    fn a_stop_in_any_part_of_the_work_is_one() {
        let axes = [10.0, 6.0].map(Length::from_mm);
        let ellipse = Ellipse::new(Frame::WORLD, axes[0], axes[1], Sense::Forward).unwrap();
        let part = CurvePiece {
            curve: Curve::Ellipse(ellipse),
            range: Extent1d::new(-0.5, 1.0).unwrap(),
        };
        // The tightest bend is 3.6: the proof is asked for.
        let radius = 3.4;
        let (way, _) = Way::along([(&part, 1, 0)], radius).unwrap();
        let free = &mut |_| Ok::<_, ()>(());
        let cells = clear::regular(&way, radius, 1e-5, free).unwrap().unwrap();
        // Set once `at` parts are paid for, so it is heard at the next.
        let run = |at: usize| {
            let (stop, mut asked) = (Stop::new(), 0);
            let mut spend = |_| {
                if stop.check().is_err() {
                    return Err(());
                }
                asked += 1;
                if asked == at {
                    stop.set();
                }
                Ok(())
            };
            let made = fit(&way, &cells.all, radius, [1e-6, 2.5e-6], &stop, &mut spend);
            let is = made.map(|made| made.is_ok());
            (is, asked)
        };
        let (made, all) = run(usize::MAX);
        assert_eq!(made, Ok(true));
        assert!(all > 5, "{all}");
        for at in 1..all {
            assert_eq!(run(at).0, Err(()), "{at} of {all}");
        }
    }
}
