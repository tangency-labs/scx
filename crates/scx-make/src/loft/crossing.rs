// Written for solidcorex. Apache-2.0.
//! A solid loft whose skin crosses its own end face or itself between the sections (row
//! PF6872), read from the skin before any body is made. `super::lies_back` reads the sections;
//! here it is what the skin does between them:
//!
//! - **Through an end face.** The wall starts on an end section. A point of it that is in that
//!   section's plane again, inside the section and farther than the zone from its curve, is a
//!   point of the wall on the end face ([`LoftRefusal::BackThroughEnd`]).
//! - **Two walls that change places.** Along the rail two neighbouring walls share, with tangent
//!   `t` and the walls leaving it along `a` and `b`, `det(t, a, b)` has the sign of the angle
//!   from the one wall to the other. Where it changes sign with `a` and `b` on one side of the
//!   rail the angle goes through 0, not through a half turn: beside the rail the one wall is
//!   above the other before that place and below it after, so between the two they cross
//!   ([`LoftRefusal::WallsCross`]). It is looked for between the places of a grid along
//!   the rail, and then by `det(t, a, b)` and the side as polynomials along it, halved where they
//!   may hold a change: the grid steps over one that goes there and back between two places, and
//!   cannot be narrowed to one very near a section.
//! - **A straight wall that turns round**, its two neighbours proved to go through each other
//!   beside it ([`LoftRefusal::WallsCross`], [`super::reverse`]).
//! - **Shrunk to a segment.** A whole slice across the loft is within the zone of a line, clear of
//!   both ends and longer than a point. The closed curve runs along it there and back, so two parts
//!   of the wall meet all along it ([`LoftRefusal::Pinched`], [`super::slices`]).
//! - **Shrunk through the centre.** Where every slice is one shape scaled, the scale is followed
//!   from section to section ([`super::scale`]). Where it goes through 0 and back, the whole wall
//!   runs through its centre twice, for a lobe between that no section asks for
//!   ([`LoftRefusal::WallsCross`]). Where the sections themselves are turned half round to each
//!   other it goes through 0 once, and two solids share a point and nothing else: each is written
//!   with its own walls up to one vertex there, which is warned of
//!   ([`WarningKind::Pinched`](scx_brep::op::WarningKind::Pinched), PF7206). A narrow neck is
//!   built, and one that is not told from a point is too, and owes [`Owed::LoftNeck`] (PF7644).
//!
//! The pin builds such bodies, and its own check calls most of them valid
//! (`bug:loft-walls-cross-between-sections`).
//!
//! The other places are searched for by samples; a refusal is made only on what is proved at them from
//! the skin's control points in interval arithmetic, so a place not found, or found and left
//! open, is a loft built as before and no claim. Both ask for more than the zone, so that walls
//! that only touch are left alone. A wall flat within the zone becomes its plane, which need not
//! leave the rail as the skin does: its rails are passed over. A loft with marked folds
//! ([`Loft::with_folds`](super::Loft::with_folds)) is not read.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::powi;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::error::{Crossed, End, LoftDefect, LoftError, LoftRefusal};
use super::grid::mean;
use super::lies_back::{CapPlane, height};
use super::passes::passes;
use super::reverse::{narrowed, reversed};
use super::scale::{Scale, scale};
use super::slab::inside;
use super::slices::{Fault, faulty};
use super::touches::{Meets, meets};
use crate::error::MakeError;

/// How many parts of each stretch between two of the skin's own places are looked at, along the
/// sections for a wall that nears an end face.
const PARTS: u32 = 16;
/// How many parts of each span across the sections a rail is looked at in.
const RAIL_PARTS: u32 = 16;
/// How often the stretch in which two walls change places is halved to prove them on one side of
/// the rail all along it.
const HALVED: u32 = 4;
/// How many places a span the depth of a crossing is read at.
const ALONG: u32 = 128;
/// How many places each side of the one where walls change places they are read at toward it, each
/// half as far off as the one before.
const CLOSE: i32 = 40;
/// How many places round the first section a wall through its own centre is measured from.
const AROUND: u32 = 64;
/// How often a stretch of a rail is halved at most: the 52 that take a span to single steps of
/// its parameter.
const STEPS: u32 = 52;
/// How often the stretch in which two walls change places is halved toward the change, and how
/// near its own section a wall is looked at that runs along the end face.
const NEARER: usize = 12;

/// A loft's walls, as they are asked whether they cross.
pub(super) struct Walls<'a> {
    pub(super) skin: &'a NurbsSurface<3>,
    /// The rails, the ends of the skin among them; the first and the last are one where the
    /// sections are closed.
    pub(super) us: &'a [f64],
    /// The sections' parameters across the skin.
    pub(super) stations: &'a [f64],
    /// Whether the first section and the last are points.
    pub(super) points: [bool; 2],
}

/// Refuses a solid loft of closed sections `curves` whose skin is proved to cross an end face
/// ([`LoftRefusal::BackThroughEnd`]), to shrink to a segment between them ([`LoftRefusal::Pinched`]),
/// to turn inside out between level sections ([`LoftRefusal::TurnsOver`]),
/// or to have neighbouring walls that cross at the rail they share, or a wall that runs through its
/// own centre ([`LoftRefusal::WallsCross`]); the [module](self) has the rules. Gives the
/// loft's necks: where it is to be two solids that share a point, and what it owes.
///
/// `caps` are the unit normals of the end faces the walls may not come through, and `level` that of
/// the first section; a skin whose rows are not level in it is not read for turning over.
// perf: the heights of the skin's inner control points over each end plane, and for each rail
// three curves read at `RAIL_PARTS` places a span and one form a span; more only for a skin that
// reaches an end plane between the sections (PF6872), and there only its spans near the end face
// (PF7656).
pub(super) fn crossing(
    walls: &Walls<'_>,
    curves: &CompatibleCurves<3>,
    caps: [Option<Vec3>; 2],
    level: Option<Vec3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Necks, LoftError> {
    let &Walls { skin, us, .. } = walls;
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let last = curves.count().saturating_sub(1);
    for ((end, k), n) in [(End::Start, 0), (End::End, last)].into_iter().zip(caps) {
        let Some(n) = n else { continue };
        stop.check().map_err(LoftError::Stopped)?;
        let section = curves.curve(k).ok_or_else(lost)?;
        if let Some(cap) = CapPlane::new(&section, n)
            && through(skin, &section, &cap, k == 0, zone)
        {
            return Err(LoftError::Refused(LoftRefusal::BackThroughEnd { end }));
        }
    }
    stop.check().map_err(LoftError::Stopped)?;
    let copies = centred(walls, zone, budget, stop)?;
    let neck = match faulty(skin, level, zone) {
        Some(Fault::Pinched(pinch)) if pinch.along => {
            return Err(LoftError::Refused(LoftRefusal::Pinched { at: pinch.at }));
        }
        Some(Fault::TurnsOver(at)) => {
            return Err(LoftError::Refused(LoftRefusal::TurnsOver { at }));
        }
        neck => neck.is_some(),
    };
    let on = rails(skin, us);
    let crossed = match swapped(skin, us, &on, zone, budget, stop)? {
        None => reversed(skin, us, &on, zone),
        found => found,
    };
    if let Some((at, by)) = crossed {
        return Err(walls_cross(skin, at, Crossed::Walls, by.max(zone)));
    }
    passes(skin, zone, budget, stop)?;
    Ok(Necks::of(copies, neck))
}

/// The necks of a loft that is not refused for them.
#[derive(Debug, Clone, PartialEq, Default)]
pub(super) struct Necks {
    /// Where across the sections the whole wall is one point, in order.
    pub(super) at: Vec<f64>,
    /// [`Owed::LoftNeck`] where one is left that is not decided, or is one point only within what
    /// the slices differ by from copies of one shape.
    pub(super) owed: Option<Owed>,
}

impl Necks {
    /// What the scale says, or `seen`, whether a slice was found within the zone of a point where
    /// there is no scale to ask.
    pub(super) fn of(copies: Option<Scale>, seen: bool) -> Self {
        let (at, open) = match copies {
            Some(Scale::Points { at, exact }) => (at, !exact),
            Some(Scale::Unsure(_)) => (Vec::new(), true),
            Some(_) => (Vec::new(), false),
            None => (Vec::new(), seen),
        };
        Self {
            at,
            owed: open.then_some(Owed::LoftNeck),
        }
    }
}

/// [`crossing`] for walls with no end faces, `round` where the sections are closed: refused where
/// they run through their centre, or those beside a straight one that turns round cross
/// ([`LoftRefusal::WallsCross`]).
///
/// An open sheet that is flat is not asked: where its sides cross it is refused by its width
/// ([`named`]).
pub(super) fn crossing_alone(
    walls: &Walls<'_>,
    round: bool,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Necks, LoftError> {
    let &Walls { skin, us, .. } = walls;
    if !round && flat(skin, 0, skin.points().nrows().saturating_sub(1), zone) {
        return Ok(Necks::default());
    }
    let found = Necks::of(centred(walls, zone, budget, stop)?, false);
    let turned = round
        .then(|| reversed(skin, us, &rails(skin, us), zone))
        .flatten();
    if let Some((at, by)) = turned {
        return Err(walls_cross(skin, at, Crossed::Walls, by.max(zone)));
    }
    passes(skin, zone, budget, stop).map_err(|e| {
        // A flat wall that turns round would be refused by its width when its face is made: that
        // says what crosses.
        let through = matches!(e, LoftError::Refused(LoftRefusal::PassesThrough { .. }));
        let on = (through && !round).then(|| rails(skin, us));
        let turned = on.and_then(|on| us.iter().find_map(|&u| narrowed(skin, us, &on, u, zone)));
        turned.map_or(e, |(at, by)| walls_cross(skin, at, Crossed::Width, by))
    })?;
    Ok(found)
}

/// The refusal for walls of `skin` that cross at `at`, by about `by`.
fn walls_cross(skin: &NurbsSurface<3>, at: [f64; 2], how: Crossed, by: f64) -> LoftError {
    match place_on(skin, at) {
        Ok(place) => LoftError::Refused(LoftRefusal::WallsCross {
            place,
            by,
            how,
            apart: None,
        }),
        Err(e) => e,
    }
}

/// The point of `skin` at `at`, for a refusal to name.
///
/// # Errors
///
/// [`LoftDefect::Matching`] where the skin has no finite point there: it was read there before, so
/// that is ours, and no other place is named for it.
pub(super) fn place_on(skin: &NurbsSurface<3>, at: [f64; 2]) -> Result<Point3, LoftError> {
    let place = skin.point(at, [Approach::Above; 2]).map(Point3::from_array);
    (place.ok())
        .filter(|p| p.is_finite())
        .ok_or(LoftError::Defect(LoftDefect::Matching))
}

/// Polls `stop` and charges `units` for the reads that follow.
pub(super) fn spend(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), LoftError> {
    stop.check().map_err(LoftError::Stopped)?;
    budget.charge(units).map_err(LoftError::Exhausted)
}

/// How far a signed distance `read` across the sections gets before the stretch `on`, in which it
/// goes through 0, and after it, before it is 0 again: the less of the two. Read at [`ALONG`]
/// places a span between the `knots`, and nearer and nearer `on`, but not in it: where in it the
/// distance is 0 is not known. So it is no bound: it may be a little more between two places.
/// Listing a place costs one unit, and reading it `price` more, read or not.
fn either_way(
    on: [f64; 2],
    knots: &[f64],
    price: u64,
    budget: &mut Budget,
    stop: &Stop,
    read: impl Fn(f64, Approach) -> Option<f64>,
) -> Result<f64, LoftError> {
    let [from, to] = on;
    let mut places: Vec<f64> = Vec::new();
    for w in knots.windows(2) {
        spend(budget, stop, u64::from(ALONG))?;
        places.extend(parts(w, ALONG));
    }
    let ends = [knots.first(), knots.last()].into_iter().flatten();
    for (&end, at) in ends.zip([from, to]) {
        spend(budget, stop, u64::from(CLOSE.unsigned_abs()) + 1)?;
        places.extend((0..CLOSE).map(|k| at + (end - at) * powi(0.5, k)));
        places.push(at);
    }
    // At one place alone the distance is 0 but for its rounding, which has any sign.
    places.retain(|&v| from < to || v != from);
    places.sort_by(f64::total_cmp);
    let before = places.iter().take_while(|&&v| v <= from).count();
    let past = places.partition_point(|&v| v < to);
    let (before, after) = (places.get(..before), places.get(past..));
    let (before, after) = (before.unwrap_or_default(), after.unwrap_or_default());
    let last = knots.last().copied();
    let mut most = |ways: &mut dyn Iterator<Item = &f64>| -> Result<f64, LoftError> {
        let mut most = 0.0_f64;
        for &v in ways {
            let side = if last == Some(v) {
                Approach::Below
            } else {
                Approach::Above
            };
            spend(budget, stop, price)?;
            let Some(off) = read(v, side) else { continue };
            if off * most < 0.0 {
                break;
            }
            if off.abs() > most.abs() {
                most = off;
            }
        }
        Ok(most.abs())
    };
    Ok(most(&mut before.iter().rev())?.min(most(&mut after.iter())?))
}

/// What the scale of the slices of `walls` does between the sections, where they are copies of one
/// shape; refused where the wall is proved to run through its centre and back.
fn centred(
    walls: &Walls<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Scale>, LoftError> {
    let found = scale(walls.skin, walls.stations, walls.points, zone);
    match found {
        Some(Scale::Crosses(v)) => {
            let at = [walls.us.first().copied().unwrap_or(0.0), v];
            let by = turned_over(walls.skin, walls.stations, at, budget, stop)?.max(zone);
            Err(walls_cross(walls.skin, at, Crossed::Centre, by))
        }
        _ => Ok(found),
    }
}

/// About how wide `skin`, whose slices are copies of one shape, is where it is turned over beside
/// `at`, or where it is not where that is less: from the rail there to the place of a section
/// farthest from it, of all `stations`, for the first may be a point.
// perf: only for a wall that is refused: two points of the skin for each place read.
fn turned_over(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    at: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, LoftError> {
    let dom = skin.domain();
    let point = |u: f64, v: f64, side: Approach| {
        let p = skin.point([u, v], [Approach::Above, side]).ok()?;
        Some(Point3::from_array(p))
    };
    let to = |u: f64, v: f64, side| Some(point(u, v, side)? - point(at[0], v, side)?);
    let mut far: Option<(f64, Vec3)> = None;
    for &v in stations {
        let side = if v < dom.y_max() {
            Approach::Above
        } else {
            Approach::Below
        };
        for u in parts(&[dom.x_min(), dom.x_max()], AROUND) {
            spend(budget, stop, 2)?;
            let Some(d) = to(u, v, side) else { continue };
            if far.is_none_or(|(_, most)| d.length_squared() > most.length_squared()) {
                far = Some((u, d));
            }
        }
    }
    let Some((far, d)) = far.and_then(|(u, d)| Some((u, Vec3::from(d.normalized()?)))) else {
        return Ok(0.0);
    };
    let across = skin.knot_vector(ParamAxis::V);
    let knots: Vec<f64> = across.breakpoints().map(|(t, _)| t).collect();
    either_way([at[1]; 2], &knots, 2, budget, stop, |v, side| {
        Some(to(far, v, side)?.dot(d))
    })
}

/// Whether a point of `skin` off its first row (its last where not `first`) is proved on the end
/// face `section` bounds in the plane `cap`: within `zone` of the plane, and inside the section
/// farther than that from its curve.
fn through(
    skin: &NurbsSurface<3>,
    section: &NurbsCurve<3>,
    cap: &CapPlane,
    first: bool,
    zone: f64,
) -> bool {
    let rows = reaches(skin, cap);
    // The skin's rows but its own on the cap: all on one side of the plane, so is the wall.
    let own = if first {
        0
    } else {
        skin.points().ncols().saturating_sub(1)
    };
    let others = rows.iter().flatten().enumerate().filter(|&(i, _)| i != own);
    if let Some([high, ..]) = others.map(|(_, &r)| r).reduce(join)
        && (high.lo > zone || high.hi < -zone)
    {
        return false;
    }
    // A wall that leaves its section along the end face is on the face a way, not at one place.
    let dom = skin.domain();
    let (own, far) = if first {
        (dom.y_min(), dom.y_max())
    } else {
        (dom.y_max(), dom.y_min())
    };
    let beside: Vec<f64> = core::iter::successors(Some(0.5), |&part| Some(part * 0.5))
        .take(NEARER)
        .map(|part| own + (far - own) * part)
        .collect();
    let on = match (rows, reach_of(section, cap)) {
        (Some(rows), Some(face)) => stretches(skin, &rows, &face, zone),
        _ => vec![[dom.y_min(), dom.y_max()]],
    };
    on.into_iter().any(|[lo, hi]| {
        let beside: Vec<f64> = beside
            .iter()
            .copied()
            .filter(|v| (lo..=hi).contains(v))
            .collect();
        // A stretch that cannot be cut out is looked for on the skin itself.
        let piece = Extent2d::from_bounds(dom.x_min(), lo, dom.x_max(), hi)
            .and_then(|over| skin.restrict(&over).ok());
        let piece = piece.as_ref().unwrap_or(skin);
        lands([skin, piece], section, cap, &beside, zone)
    })
}

/// Bounds of the height over a plane, of x, of y and of z of some points.
type Reach = [Ivl; 4];

/// The bounds of both.
fn join(a: Reach, b: Reach) -> Reach {
    let ([a, b, c, d], [e, f, g, h]) = (a, b);
    [a.hull(e), b.hull(f), c.hull(g), d.hull(h)]
}

/// The [`Reach`] over `cap` of the control point `p`, and of the numerator over the weight that an
/// enclosure is read from (`stored`), which may be a rounding off it.
fn reach(p: [f64; 3], stored: Option<([f64; 3], f64)>, cap: &CapPlane) -> Reach {
    let [x, y, z] = p.map(Ivl::from);
    let at = stored.map_or([x, y, z], |(q, w)| {
        let [a, b, c] = q.map(|q| Ivl::from(q) / Ivl::from(w));
        [x.hull(a), y.hull(b), z.hull(c)]
    });
    let [x, y, z] = at;
    [height(at, cap.at, cap.n), x, y, z]
}

/// The [`Reach`] over `cap` of each row of control points of `skin` along the sections; `None`
/// where a weight is not positive, whose points hold no hull.
fn reaches(skin: &NurbsSurface<3>, cap: &CapPlane) -> Option<Vec<Reach>> {
    let (points, weighted) = (skin.points(), skin.weighted_points());
    let row = |j: usize| -> Option<Reach> {
        let one = |i: usize| -> Option<Reach> {
            let stored = match (weighted, skin.weights()) {
                (Some(q), Some(w)) => Some((*q.get(i, j)?, *w.get(i, j).filter(|&&w| w > 0.0)?)),
                _ => None,
            };
            Some(reach(*points.get(i, j)?, stored, cap))
        };
        (1..points.nrows()).try_fold(one(0)?, |held, i| Some(join(held, one(i)?)))
    };
    (0..points.ncols()).map(row).collect()
}

/// [`reaches`] of all of a curve.
fn reach_of(c: &NurbsCurve<3>, cap: &CapPlane) -> Option<Reach> {
    let (weighted, weights) = (c.weighted_points(), c.weights());
    let one = |(i, &p): (usize, &[f64; 3])| -> Option<Reach> {
        let stored = match (weighted, weights) {
            (Some(q), Some(w)) => Some((*q.get(i)?, *w.get(i).filter(|&&w| w > 0.0)?)),
            _ => None,
        };
        Some(reach(p, stored, cap))
    };
    let all: Option<Vec<Reach>> = c.points().iter().enumerate().map(one).collect();
    all?.into_iter().reduce(join)
}

/// Where across the sections `skin`, whose [`reaches`] are `rows`, may be on the end face of reach
/// `face`, in stretches of whole spans.
///
/// A span is in the hull of the control points it reads, so its height over the plane and its
/// coordinates are within the bounds of theirs. A point on the face ([`CapPlane::holds`], [`inside`])
/// is within `zone` of the plane and, along the normal, no farther than that from a point of the
/// hull of the section's curve. So a span whose bounds are proved more than twice `zone` from the
/// face's, in height or along an axis, has no such point. Any other is kept, one whose rounding
/// leaves it open too.
fn stretches(skin: &NurbsSurface<3>, rows: &[Reach], face: &Reach, zone: f64) -> Vec<[f64; 2]> {
    let near = |span: &[Reach]| {
        let held = span.iter().copied().reduce(join);
        let apart = |(&h, &f): (&Ivl, &Ivl)| (h - f).lo > 2.0 * zone || (f - h).lo > 2.0 * zone;
        !held.is_some_and(|held| held.iter().zip(face).any(apart))
    };
    // The span that begins at knot `i` reads the rows `i - degree ..= i`.
    let degree = skin.degree(ParamAxis::V);
    let begins = skin.knots(ParamAxis::V).iter().skip(degree);
    let mut out: Vec<[f64; 2]> = Vec::new();
    for (span, (&lo, &hi)) in rows
        .windows(degree + 1)
        .zip(begins.clone().zip(begins.skip(1)))
    {
        if lo < hi && near(span) {
            match out.last_mut() {
                Some(last) if last[1] == lo => last[1] = hi,
                _ => out.push([lo, hi]),
            }
        }
    }
    out
}

/// Whether a point of `whole` is proved on the end face `section` bounds in the plane `cap`
/// ([`through`]), looked for on `skin`, a stretch of it across the sections, and at `beside`.
fn lands(
    [whole, skin]: [&NurbsSurface<3>; 2],
    section: &NurbsCurve<3>,
    cap: &CapPlane,
    beside: &[f64],
    zone: f64,
) -> bool {
    // Where to look along the sections: the skin's knots, where a row of its control points
    // passes through the plane (the wall leaves the cap's edge along the cap there), and parts
    // of each stretch between two such places.
    let mut us = skin.knots(ParamAxis::U).to_vec();
    for i in 0..skin.points().ncols() {
        let points = skin.points().rows().filter_map(|l| l.get(i).copied());
        let weights = skin
            .weights()
            .map(|w| w.rows().filter_map(|l| l.get(i).copied()).collect());
        if let Ok(row) = NurbsCurve::new(
            skin.knot_vector(ParamAxis::U).clone(),
            points.collect(),
            weights,
        ) {
            us.extend(meets(&Meets::new(&row), (cap.at, cap.n), zone));
        }
    }
    us.sort_by(f64::total_cmp);
    us.dedup();
    let between: Vec<f64> = us
        .windows(2)
        .flat_map(|w| parts(w, PARTS).skip(1))
        .collect();
    let side = [Approach::Above; 2];
    us.into_iter().chain(between).any(|u| {
        skin.iso(ParamAxis::U, u).is_ok_and(|line| {
            meets(&Meets::new(&line), (cap.at, cap.n), zone)
                .into_iter()
                .chain(beside.iter().copied())
                .any(|v| {
                    cap.holds(whole.point_over([u, v].map(Ivl::from), side), zone)
                        .is_some_and(|(p, off)| inside(section, p, cap.n, zone + off))
                })
        })
    })
}

/// `count` places from the first of the two in `w`, the second left out.
pub(super) fn parts(w: &[f64], count: u32) -> impl Iterator<Item = f64> + use<> {
    let (a, b) = (
        w.first().copied().unwrap_or(0.0),
        w.last().copied().unwrap_or(0.0),
    );
    (0..count).map(move |i| a + (b - a) * f64::from(i) / f64::from(count))
}

/// The refusal `e` of walls alone, a flat one whose two rails cross by the one name it has in a
/// solid too: [`LoftRefusal::Folded`] is [`LoftRefusal::WallsCross`] where the wall's width is
/// proved to go through 0.
pub(super) fn named(e: MakeError, skin: &NurbsSurface<3>, us: &[f64], zone: f64) -> MakeError {
    let MakeError::Loft(LoftError::Refused(LoftRefusal::Folded { at: [u, _] })) = e else {
        return e;
    };
    match narrowed(skin, us, &rails(skin, us), u, zone) {
        Some((at, by)) => walls_cross(skin, at, Crossed::Width, by).into(),
        None => e,
    }
}

/// The control line on each of the rails `us` of `skin`: the one whose point the row passes
/// through there.
fn rails(skin: &NurbsSurface<3>, us: &[f64]) -> Vec<Option<usize>> {
    let (knots, degree) = (skin.knots(ParamAxis::U), skin.degree(ParamAxis::U));
    let last = us.len().saturating_sub(1);
    let one = |(j, &u): (usize, &f64)| match j {
        0 => Some(0),
        j if j == last => skin.points().nrows().checked_sub(1),
        _ => {
            let i = knots.iter().position(|&k| k == u)?;
            let held = knots.iter().skip(i).take_while(|&&k| k == u).count();
            (held >= degree).then(|| i.checked_sub(1))?
        }
    };
    us.iter().enumerate().map(one).collect()
}

/// The place on a rail of `skin` at which the walls either side of it are proved to change
/// places through an angle of 0, and about how far they stand off each other on the side of it
/// they do less on. `us` are the rails, the first and the last being one.
fn swapped(
    skin: &NurbsSurface<3>,
    us: &[f64],
    on: &[Option<usize>],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([f64; 2], f64)>, LoftError> {
    let Some(faces) = us.len().checked_sub(1) else {
        return Ok(None);
    };
    let curved: Vec<bool> = on
        .windows(2)
        .map(|w| match *w {
            [Some(a), Some(b)] => !flat(skin, a, b, zone),
            _ => false,
        })
        .collect();
    let across = skin.knot_vector(ParamAxis::V);
    let line = |c: usize| line(skin, across, c);
    for (j, &u) in us.iter().take(faces).enumerate() {
        let before = (j + faces - 1) % faces;
        if ![j, before].iter().all(|&w| curved.get(w) == Some(&true)) {
            continue;
        }
        // The seam's rail is the first line and the last.
        let near = if j == 0 { on.last() } else { on.get(j) };
        let (Some(&Some(c)), Some(&Some(d))) = (on.get(j), near) else {
            continue;
        };
        let (Some(rail), Some(next), Some(prev)) =
            (line(c), line(c + 1), d.checked_sub(1).and_then(line))
        else {
            continue;
        };
        let rail = Rail {
            on: rail,
            next,
            prev,
        };
        if let Some((v, by)) = rail.crosses(zone, budget, stop)? {
            return Ok(Some(([u, v], by)));
        }
    }
    Ok(None)
}

/// The curve of control line `c` of `skin`, along `across`.
pub(super) fn line(skin: &NurbsSurface<3>, across: &KnotVector, c: usize) -> Option<NurbsCurve<3>> {
    let points = skin.points().rows().nth(c)?.to_vec();
    let weights = match skin.weights() {
        Some(w) => Some(w.rows().nth(c)?.to_vec()),
        None => None,
    };
    NurbsCurve::new(across.clone(), points, weights).ok()
}

/// Whether the control lines `a..=b` of `skin` are within `zone` of one plane, as a wall that is
/// written as its plane is (`super::grid`).
fn flat(skin: &NurbsSurface<3>, a: usize, b: usize, zone: f64) -> bool {
    let points: Vec<Point3> = skin
        .points()
        .rows()
        .skip(a)
        .take((b + 1).saturating_sub(a))
        .flatten()
        .map(|&p| Point3::from_array(p))
        .collect();
    let longest = |it: &mut dyn Iterator<Item = Vec3>| {
        it.max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))
    };
    let middle = mean(&points);
    let Some(far) = longest(&mut points.iter().map(|&p| p - middle)) else {
        return true;
    };
    let Some(n) = longest(&mut points.iter().map(|&p| far.cross(p - middle)))
        .and_then(Vec3::normalized)
        .map(Vec3::from)
    else {
        return true;
    };
    points.iter().all(|&p| (p - middle).dot(n).abs() <= zone)
}

/// What [`Rail::change`] has read of a span so far.
struct Seen<'a> {
    /// The last place at which the walls stood clear of each other, which way round, and
    /// whether they are proved on one side of the rail since.
    last: Option<(f64, f64, bool)>,
    /// How many stretches were read, over all spans.
    stretches: &'a mut usize,
}

/// A rail as a curve across the sections, and the control lines beside it in the two walls that
/// share it: a wall leaves the rail toward its own.
struct Rail {
    on: NurbsCurve<3>,
    next: NurbsCurve<3>,
    prev: NurbsCurve<3>,
}

/// The forms of one span of a [`Rail`], or of a stretch of one ([`Rail::turns`]).
struct Turn {
    /// The stretch's ends along the rail.
    ends: [f64; 2],
    order: Bounded,
    /// The tangent and the ways to the two lines, that `beside` is made of.
    along: Bounded3,
    a: Bounded3,
    b: Bounded3,
    /// The weights of the rail and of the lines `a` and `b` go to.
    weights: [Bounded; 3],
}

impl Turn {
    /// `(a·b)(t·t) − (a·t)(b·t)`.
    fn beside(&self) -> Option<Bounded> {
        let Self { along, a, b, .. } = self;
        let leaves = a.dot(along).ok()?.mul(&b.dot(along).ok()?).ok()?;
        let square = along.dot(along).ok()?;
        a.dot(b).ok()?.mul(&square).ok()?.sub(&leaves).ok()
    }

    /// The two halves, that meet at `mid`.
    fn halves(&self, mid: f64) -> [Self; 2] {
        let three = |p: &Bounded3| {
            let ([x0, x1], [y0, y1], [z0, z1]) = (p.x.halves_u(), p.y.halves_u(), p.z.halves_u());
            [Poly3::new(x0, y0, z0), Poly3::new(x1, y1, z1)]
        };
        let [lo, hi] = self.ends;
        let [o0, o1] = self.order.halves_u();
        let ([t0, t1], [a0, a1], [b0, b1]) = (three(&self.along), three(&self.a), three(&self.b));
        let [w, wa, wb] = &self.weights;
        let ([w0, w1], [p0, p1], [q0, q1]) = (w.halves_u(), wa.halves_u(), wb.halves_u());
        let half = |ends, order, along, a, b, weights| Self {
            ends,
            order,
            along,
            a,
            b,
            weights,
        };
        [
            half([lo, mid], o0, t0, a0, b0, [w0, p0, q0]),
            half([mid, hi], o1, t1, a1, b1, [w1, p1, q1]),
        ]
    }

    /// A lower bound over the stretch of what the order must pass for [`Rail::sign`] to call the
    /// walls clear: `zone |t| max(|a|, |b|)` times the weights the order has.
    fn least(&self, zone: f64) -> f64 {
        let short = |p: &Bounded3| {
            let near = |f: &Bounded| Ivl::from(enclosed(f).mig());
            length([near(&p.x), near(&p.y), near(&p.z)])
        };
        let [w, wa, wb] = (self.weights.each_ref()).map(|w| Ivl::from(enclosed(w).lo.max(0.0)));
        let wide = (short(&self.a) * w * wb)
            .lo
            .max((short(&self.b) * w * wa).lo);
        (Ivl::from(zone) * short(&self.along) * Ivl::from(wide.max(0.0)))
            .lo
            .max(0.0)
    }
}

/// The values of `f` over its stretch, from its coefficients and its bound.
fn enclosed(f: &Bounded) -> Ivl {
    let err = Ivl::from(f.err);
    let (lo, hi) = (f.f.min_coefficient(), f.f.max_coefficient());
    Ivl::new((Ivl::from(lo) - err).lo, (Ivl::from(hi) + err).hi)
}

/// Whether a coefficient of `f` is past its bound downward, and one upward.
fn past(f: &Bounded) -> (bool, bool) {
    (
        f.f.min_coefficient() < -f.err,
        f.f.max_coefficient() > f.err,
    )
}

impl Rail {
    /// The rail's tangent at `v`, from `side` at a knot, and the ways to the lines beside it.
    fn frame(&self, v: Ivl, side: Approach) -> [[Ivl; 3]; 3] {
        let (p, [t]) = self.on.jet_over::<Ivl, 1>(v, side);
        let to = |c: &NurbsCurve<3>| less(c.point_over(v, side), p);
        [t, to(&self.next), to(&self.prev)]
    }

    /// Roughly how far the ends of the narrower wall stand off the other at `v`, signed: the
    /// sine of the angle between them times its width.
    fn off(&self, v: f64, side: Approach) -> Option<f64> {
        let [p, t] = self.on.derivs::<2>(v, side).ok()?.map(Vec3::from);
        let to = |c: &NurbsCurve<3>| Some(Vec3::from(c.point(v, side).ok()?) - p);
        let (a, b) = (to(&self.next)?, to(&self.prev)?);
        let off = t.triple_product(a, b) / (t.length() * a.length().max(b.length()));
        off.is_finite().then_some(off)
    }

    /// Which way round the rail the walls stand at `v`, proved clear of each other: the sign of
    /// `det(t, a, b)` where the sine of the angle between them times the narrower one's width
    /// is more than `zone`; 0 for no answer.
    fn sign(&self, v: f64, side: Approach, zone: f64) -> f64 {
        let [t, a, b] = self.frame(Ivl::from(v), side);
        let det = dot(t, cross(a, b));
        let wide = Ivl::from(length(a).hi.max(length(b).hi));
        let least = (Ivl::from(zone) * length(t) * wide).hi;
        if det.lo > least {
            1.0
        } else if det.hi < -least {
            -1.0
        } else {
            0.0
        }
    }

    /// The rail's spans across the sections, each with its two ends and the two forms the walls'
    /// places are read from, with their rounding ([`Bounded`]). With `(X, W)` the rail's
    /// homogeneous points and `(X_n, W_n)`, `(X_p, W_p)` the lines' beside it, `t~ = X' W − X W'`,
    /// `a~ = X_n W − X W_n` and `b~ = X_p W − X W_p` are the tangent and the ways to the two
    /// lines, each times positive weights. `order = det(t~, a~, b~)` has the sign of the angle
    /// from the one wall to the other; `beside = (a~·b~)(t~·t~) − (a~·t~)(b~·t~)` is above 0
    /// where the walls leave the rail less than a quarter turn apart.
    fn turns(&self) -> Option<Vec<Turn>> {
        let ends: Vec<f64> = self
            .on
            .knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        let forms = |c: &NurbsCurve<3>| -> Option<Vec<(Bounded3, Bounded)>> {
            // A span's points are convex combinations of the curve's, a level for each knot
            // put in: at most the degree.
            let levels = c.degree();
            bezier_spans(c)?
                .iter()
                .map(|span| {
                    let one = |k: usize| -> Option<Bounded> {
                        let c: Vec<f64> = span
                            .iter()
                            .map(|(p, w)| if k < 3 { p.get(k).copied() } else { Some(*w) })
                            .collect::<Option<_>>()?;
                        let f = Bernstein2::new(c.len().checked_sub(1)?, 0, c).ok()?;
                        let err = gamma(levels) * f.max_abs_coefficient();
                        Some(Bounded { f, err })
                    };
                    Some((Poly3::new(one(0)?, one(1)?, one(2)?), one(3)?))
                })
                .collect()
        };
        let (on, next, prev) = (forms(&self.on)?, forms(&self.next)?, forms(&self.prev)?);
        if on.len() + 1 != ends.len() || next.len() != on.len() || prev.len() != on.len() {
            return None;
        }
        on.iter()
            .zip(next.iter().zip(&prev))
            .zip(ends.windows(2))
            .map(|(((x, w), ((xn, wn), (xp, wp))), ends)| {
                let &[lo, hi] = ends else { return None };
                let along = x
                    .deriv_u()
                    .mul_each(w)
                    .ok()?
                    .sub(&x.mul_each(&w.deriv_u()).ok()?)
                    .ok()?;
                let to = |y: &Bounded3, v: &Bounded| -> Option<Bounded3> {
                    y.mul_each(w).ok()?.sub(&x.mul_each(v).ok()?).ok()
                };
                let (a, b) = (to(xn, wn)?, to(xp, wp)?);
                let order = along.dot(&a.cross(&b).ok()?).ok()?;
                Some(Turn {
                    ends: [lo, hi],
                    order,
                    along,
                    a,
                    b,
                    weights: [w.clone(), wn.clone(), wp.clone()],
                })
            })
            .collect()
    }

    /// Whether the two walls are proved to be on one side of the rail all along `v`: the parts of
    /// `a` and `b` square to the tangent less than a quarter turn apart. `v` is wider than a
    /// point, so no side is taken at its ends.
    fn together(&self, v: Ivl, halvings: u32) -> bool {
        let [t, a, b] = self.frame(v, Approach::Above);
        let along = dot(a, b) * dot(t, t) - dot(a, t) * dot(b, t);
        if along.lo > 0.0 {
            return true;
        }
        if along.hi <= 0.0 || halvings == 0 {
            return false;
        }
        let mid = v.mid();
        self.together(Ivl::new(v.lo, mid), halvings - 1)
            && self.together(Ivl::new(mid, v.hi), halvings - 1)
    }

    /// The stretch between the two places `on` in which the walls are proved to change places through
    /// an angle of 0: clear of each other either side of it, the way of `before` at the first, and
    /// on one side of the rail from the one to the other. The walls may turn right round the rail
    /// close by, so the stretch is halved toward the change while that is not proved. Both places
    /// are of one span, each read from inside it: at a corner of the rail the walls turn at once.
    fn through(&self, on: [f64; 2], before: f64, zone: f64) -> Option<[f64; 2]> {
        let [mut from, mut to] = on;
        for _ in 0..NEARER {
            if self.together(Ivl::new(from, to), HALVED) {
                let changed = self.sign(from, Approach::Above, zone)
                    * self.sign(to, Approach::Below, zone)
                    < 0.0;
                return changed.then_some([from, to]);
            }
            let mid = f64::midpoint(from, to);
            let off = self.off(mid, Approach::Above).filter(|o| o.abs() > zone)?;
            if off * before > 0.0 {
                from = mid;
            } else {
                to = mid;
            }
        }
        None
    }

    /// Between which places along the rail the walls are proved to change places through an angle of
    /// 0, from [`RAIL_PARTS`] places a span.
    fn on_grid(&self, zone: f64) -> Option<[f64; 2]> {
        let ends: Vec<f64> = self
            .on
            .knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        ends.windows(2).find_map(|w| {
            // The last place at which the walls stood clear of each other, in this span: the
            // rail has one tangent inside it.
            let mut last: Option<(f64, f64)> = None;
            let places = parts(w, RAIL_PARTS).map(|v| (v, Approach::Above));
            for (v, side) in places.chain(w.last().map(|&v| (v, Approach::Below))) {
                let Some(off) = self.off(v, side).filter(|o| o.abs() > zone) else {
                    continue;
                };
                if let Some((from, before)) = last
                    && before * off < 0.0
                    && let Some(at) = self.through([from, v], before, zone)
                {
                    return Some(at);
                }
                last = Some((v, off));
            }
            None
        })
    }

    /// About where along the rail the walls are proved to change places
    /// ([`changes`](Self::changes)), and about how far they stand off each other on the side of it
    /// they do less on.
    fn crosses(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, LoftError> {
        let Some(on) = self.changes(zone) else {
            return Ok(None);
        };
        let across = self.on.knot_vector();
        let knots: Vec<f64> = across.breakpoints().map(|(t, _)| t).collect();
        let by = either_way(on, &knots, 3, budget, stop, |v, side| self.off(v, side))?;
        Ok(Some((f64::midpoint(on[0], on[1]), by)))
    }

    /// Between which places along the rail the walls are proved to change places through an angle of
    /// 0: clear of each other at two places ([`sign`](Self::sign)), the other way round at the
    /// second, and on one side of the rail all the way between them.
    ///
    /// The rail is read at places of a grid ([`on_grid`](Self::on_grid)), and what is found there
    /// stands. The [search by its forms](Self::read) is asked after it, for a change the grid
    /// steps over or cannot narrow down to, as one close to a section. Neither proves that there is
    /// none.
    fn changes(&self, zone: f64) -> Option<[f64; 2]> {
        self.on_grid(zone).or_else(|| self.read(zone).0)
    }

    /// The stretch of a change of places by the rail's forms, with the number of stretches read.
    ///
    /// Each span is read whole, from its two forms' coefficients ([`turns`](Self::turns)), and
    /// halved only as far as it takes. A way round is ruled out over a stretch where the order,
    /// its rounding added, stays within what [`sign`](Self::sign) asks for ([`Turn::least`]): there
    /// is no clear place to find there. A stretch is halved
    ///
    /// - while both ways are open, or `beside` is above 0 over a part of it;
    /// - while one way is open and neither of its ends is clear, until a clear place is found or
    ///   the order is within 9/8 of what is asked for. That is a limit on the work alone: a
    ///   place clear by less may be passed over.
    ///
    /// A span with one way ruled out has no change, and `beside` is not made. No stretch is halved
    /// more than [`STEPS`] times, nor one whose order is all within its rounding for a clear place.
    // perf: `beside` is made and stretches are halved only for a span that may be clear both ways:
    // halving a rail that ends smoothly 52 times to its end took more than the rest of the loft.
    fn read(&self, zone: f64) -> (Option<[f64; 2]>, usize) {
        let mut stretches = 0;
        let Some(turns) = self.turns() else {
            return (None, 0);
        };
        let at = turns.into_iter().find_map(|t| {
            let (open, least) = (enclosed(&t.order), t.least(zone));
            if open.lo >= -least || open.hi <= least {
                stretches += 1;
                return None;
            }
            let mut seen = Seen {
                last: None,
                stretches: &mut stretches,
            };
            self.change(&t, &t.beside()?, 0, zone, &mut seen)
        });
        (at, stretches)
    }

    /// [`changes`](Self::changes) over the stretch `turn` of a span, `beside` the span's form over
    /// it, after the stretches before it left `seen`.
    fn change(
        &self,
        turn: &Turn,
        beside: &Bounded,
        halvings: u32,
        zone: f64,
        seen: &mut Seen<'_>,
    ) -> Option<[f64; 2]> {
        let [a, b] = turn.ends;
        let (order, least) = (enclosed(&turn.order), turn.least(zone));
        let (down, up) = (order.lo < -least, order.hi > least);
        let blind = past(&turn.order) == (false, false);
        let above = beside.f.min_coefficient() > beside.err;
        let mid = f64::midpoint(a, b);
        // A change needs the walls on one side of the rail all the way: where they are proved so
        // nowhere there is none to look for.
        let more = past(beside).1 && halvings < STEPS && a < mid && mid < b;
        let ends = [(a, Approach::Above), (b, Approach::Below)];
        // The one way that is open has no witness yet.
        let hidden = || {
            (down || up)
                && order.mag() > 1.125 * least
                && ends
                    .iter()
                    .all(|&(v, from)| self.sign(v, from, zone) == 0.0)
        };
        if more && (!above || (!blind && ((down && up) || hidden()))) {
            let ([t0, t1], [s0, s1]) = (turn.halves(mid), beside.halves_u());
            return self
                .change(&t0, &s0, halvings + 1, zone, seen)
                .or_else(|| self.change(&t1, &s1, halvings + 1, zone, seen));
        }
        *seen.stretches += 1;
        for (v, from) in ends {
            let now = self.sign(v, from, zone);
            if now != 0.0 {
                // A change where they stood clear the other way round before it and on one side of
                // the rail since.
                if let Some((before, was, true)) = seen.last
                    && was * now < 0.0
                {
                    return Some([before, v]);
                }
                seen.last = Some((v, now, true));
            }
            if v < b
                && let Some((_, _, together)) = seen.last.as_mut()
            {
                *together &= above;
            }
        }
        None
    }
}

pub(super) fn less([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> [Ivl; 3] {
    [a - x, b - y, c - z]
}

pub(super) fn dot([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> Ivl {
    a * x + b * y + c * z
}

pub(super) fn cross([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> [Ivl; 3] {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

pub(super) fn length([a, b, c]: [Ivl; 3]) -> Ivl {
    (a.square() + b.square() + c.square()).sqrt()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::sync::atomic::{AtomicU32, Ordering};

    use scx_nurbs_surface::Net;

    use super::*;

    type P = [f64; 3];

    /// Lines over halves of [0, 1] through `points`.
    fn bent(points: [P; 3]) -> NurbsCurve<3> {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, points.to_vec(), None).unwrap()
    }

    /// The middle of a stretch.
    fn middle(on: Option<[f64; 2]>) -> Option<f64> {
        on.map(|[a, b]| f64::midpoint(a, b))
    }

    /// The rail through `on`, its walls' lines `next` and `prev` off it there.
    fn rail(on: [P; 3], next: [P; 3], prev: [P; 3]) -> Rail {
        let off = |by: [P; 3]| {
            let mut at = on;
            for (p, d) in at.iter_mut().zip(by) {
                for (x, d) in p.iter_mut().zip(d) {
                    *x += d;
                }
            }
            bent(at)
        };
        Rail {
            on: bent(on),
            next: off(next),
            prev: off(prev),
        }
    }

    /// At a corner of the rail the tangent turns at once, and `det(t, a, b)` with it: on neither
    /// side of it do the walls change places. On a straight rail they do where the one's line
    /// passes the other's.
    #[test]
    fn walls_that_keep_their_places_either_side_of_a_corner_do_not_cross_at_it() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let up = [0.0, 0.0, 1.0];
        let corner = rail([[0.0; 3], up, [0.3, 0.0, 0.0]], [a; 3], [b; 3]);
        let sides = [Approach::Below, Approach::Above].map(|side| corner.sign(0.5, side, 1.0e-5));
        assert!(sides[0] * sides[1] < 0.0, "{sides:?}");
        assert_eq!(corner.changes(1.0e-5), None);

        let straight = [[0.0; 3], up, [0.0, 0.0, 2.0]];
        let passed = rail(straight, [a; 3], [b, b, [1.0, -1.0, 0.0]]);
        let at = middle(passed.changes(1.0e-5)).unwrap();
        assert!((0.7..0.8).contains(&at), "{at}");
        assert_eq!(rail(straight, [a; 3], [b; 3]).changes(1.0e-5), None);
    }

    /// How deep walls cross is read beside the stretch they change places in, wherever in it they do.
    /// The one's line stands off the other's by `y` from 1 to `end`, over the rail's second half: the
    /// sine of their angle times the wider wall is `y / sqrt(1 + y^2)`, most at the ends of the
    /// rail, and its less is that of `end`. (Read from the middle of the stretch, what is left of it
    /// past the change was taken for the one side: a hundredth of this.)
    #[test]
    fn how_deep_walls_cross_does_not_hang_on_where_in_a_stretch_they_do() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let straight = [[0.0; 3], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
        for k in 1u32..40 {
            let end = -0.025 * f64::from(k);
            let rail = rail(straight, [a; 3], [b, b, [1.0, end, 0.0]]);
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let (at, by) = rail.crosses(1.0e-5, budget, &stop).unwrap().unwrap();
            let zero = 0.5 + 0.5 / (1.0 - end);
            assert!((at - zero).abs() < 1.0 / 32.0, "{end}: {at} {zero}");
            let want = -end / (1.0 + end * end).sqrt();
            assert!((by - want).abs() < 1e-9, "{end}: {by} {want}");
        }
    }

    /// A rail whose walls keep their places is read as one stretch a span (it was read at 16
    /// places a span); one whose walls change places is halved toward the change only, and a
    /// change a millionth of the way up a span is found.
    #[test]
    fn a_rail_is_read_whole_and_halved_only_at_a_change() {
        let (a, b) = ([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let straight = [[0.0; 3], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]];
        assert_eq!(rail(straight, [a; 3], [b; 3]).read(1.0e-5), (None, 2));
        let (at, stretches) = rail(straight, [a; 3], [b, b, [1.0, -1.0, 0.0]]).read(1.0e-5);
        assert!(
            (0.7..0.8).contains(&middle(at).unwrap()) && stretches <= 2 + 2 * 52,
            "{stretches}"
        );
        // the second wall's line starts 1e-6 to one side of the first's and ends far to the other
        let near = rail(
            straight,
            [a; 3],
            [[1.0, 1.0e-6, 0.0], [1.0, -1.0, 0.0], [1.0, -1.0, 0.0]],
        );
        let (at, stretches) = near.read(1.0e-9);
        assert!(
            middle(at).unwrap() < 1.0e-5 && stretches <= 2 + 2 * 52,
            "{at:?} {stretches}"
        );
    }

    /// A rail straight up of one span, the one wall's line at `(1, t)` off it and the other's at
    /// `(1, t + f(t))`, `f` by its Bezier coefficients; the other way about where `turned`.
    fn bowed(f: &[f64], turned: bool) -> Rail {
        let q = f.len() - 1;
        let ends = [vec![0.0; q + 1], vec![1.0; q + 1]].concat();
        let knots = KnotVector::new(q, ends).unwrap();
        let n = f64::from(u32::try_from(q).unwrap());
        let line = |x: f64, y: &dyn Fn(f64, f64) -> f64| {
            let points = (0u32..).zip(f).map(|(i, &c)| {
                let z = f64::from(i) / n;
                [x, y(z, c), z]
            });
            NurbsCurve::new(knots.clone(), points.collect(), None).unwrap()
        };
        let (one, other) = (line(1.0, &|z, _| z), line(1.0, &|z, c| z + c));
        let (next, prev) = if turned { (other, one) } else { (one, other) };
        Rail {
            on: line(0.0, &|_, _| 0.0),
            next,
            prev,
        }
    }

    /// The order is `f`. Walls that pass each other and come back stand clear the other way only
    /// between two places where they touch: `k (t - 1/4)(t - 1/2)` is 0 at 1/4 and at 1/2, places
    /// a halving falls on, and `-k/64` between them. It is a change while that is past the
    /// zone (times the width, under 1.3 there) and none once it is within it.
    #[test]
    fn walls_clear_the_other_way_only_between_two_touches_change_places() {
        let zone = 1.0e-5;
        let lobe = |k: f64| [k / 8.0, -k / 4.0, 3.0 * k / 8.0];
        for turned in [false, true] {
            for depth in [1.0 / 64.0, 1.0e-3, 1.0e-4, 2.0e-5] {
                let (at, stretches) = bowed(&lobe(64.0 * depth), turned).read(zone);
                assert!(
                    middle(at).is_some_and(|v| (0.0..0.5).contains(&v)) && stretches < 256,
                    "{turned} {depth}: {at:?} {stretches}"
                );
            }
            for depth in [0.9e-5, 0.0] {
                let (at, stretches) = bowed(&lobe(64.0 * depth), turned).read(zone);
                assert!(
                    at.is_none() && stretches < 256,
                    "{turned} {depth}: {at:?} {stretches}"
                );
            }
            // clear one way in the open half before 1/2 alone, touching at the end itself
            let (at, _) = bowed(&[0.0, 0.25, -0.5], turned).read(zone);
            assert!(
                middle(at).is_some_and(|v| (0.0..1.0).contains(&v)),
                "{turned}: {at:?}"
            );
        }
    }

    /// The order over the zone is `12 (t - 1/8)^2 - 1.05`: clear the other way by a twentieth, about
    /// 1/8, a place of the grid. The search by the forms stops short of it.
    #[test]
    fn a_change_between_places_of_the_grid_is_found_however_little_past_the_zone() {
        let zone = 1.0e-5;
        let f = [-0.8625, -2.3625, 8.1375].map(|c| c * zone);
        for turned in [false, true] {
            let at = bowed(&f, turned).changes(zone);
            assert!(
                middle(at).is_some_and(|v| (0.1..0.6).contains(&v)),
                "{turned}: {at:?}"
            );
        }
    }

    /// Spans of degree 2 and 5 with orders from a tenth of the zone to ten thousand of it: what the
    /// grid finds is found, and what is found is so, the order past the zone both ways. The forms
    /// add some that the grid has not.
    #[test]
    fn a_rails_changes_are_those_of_the_grid_and_more() {
        let zone = 1.0e-5;
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            f64::from(u32::try_from(state >> 32).unwrap()) / f64::from(u32::MAX) * 2.0 - 1.0
        };
        let (mut grid, mut more) = (0, 0);
        for i in 0..6000 {
            let size = [0.1, 1.0, 1.5, 3.0, 10.0, 1.0e4][i % 6] * zone;
            let f: Vec<f64> = (0..if i % 4 < 2 { 3 } else { 6 })
                .map(|_| size * unit())
                .collect();
            let rail = bowed(&f, i % 2 == 0);
            let (on_grid, all) = (rail.on_grid(zone), rail.changes(zone));
            if on_grid.is_some() {
                grid += 1;
                assert_eq!(all, on_grid, "{f:?}");
            } else if all.is_some() {
                more += 1;
            }
            if all.is_some() {
                let form = Bernstein2::new(f.len() - 1, 0, f.clone()).unwrap();
                let at = (0..=4096).map(|k| form.eval(f64::from(k) / 4096.0, 0.0));
                let (lo, hi) = at.fold((0.0f64, 0.0f64), |(l, h), x| (l.min(x), h.max(x)));
                assert!(lo < -0.9 * zone && hi > 0.9 * zone, "{f:?}: {lo} {hi}");
            }
        }
        assert!(grid > 500 && more > 0, "{grid} {more}");
    }

    /// Orders about what the zone asks for all along the rail, where no stretch is plainly clear or
    /// plainly not: the search ends, and soon.
    #[test]
    fn walls_that_part_by_the_zone_all_along_are_read_soon() {
        let zone = 1.0e-5;
        for part in [0.5, 0.9, 1.0, 1.05, 1.2, 1.5, 2.0] {
            let p = part * zone;
            for f in [[p, p, p], [p, -p, p], [p, -3.0 * p, p], [-p, 0.0, p]] {
                let (at, stretches) = bowed(&f, false).read(zone);
                assert!(stretches < 512, "{part} {f:?}: {at:?} {stretches}");
            }
        }
    }

    /// A square tube of straight spans up from its end face, over, down beside the face and
    /// under it: of its spans only the first comes near the face. One more, thinner, up through
    /// the face is found there though it is the last.
    #[test]
    fn a_wall_is_looked_for_on_its_end_face_only_where_a_span_comes_near_it() {
        let tube = |at: &[(P, f64)]| {
            let ring = [
                [1.0, 1.0],
                [-1.0, 1.0],
                [-1.0, -1.0],
                [1.0, -1.0],
                [1.0, 1.0],
            ];
            let points = ring.iter().flat_map(|[x, y]| {
                at.iter()
                    .map(move |([a, b, c], r)| [a + r * x, b + r * y, *c])
            });
            let knots = |n: u32| {
                let inner = (0..n).map(f64::from);
                let ends = [0.0].into_iter().chain(inner).chain([f64::from(n - 1)]);
                KnotVector::new(1, ends.collect()).unwrap()
            };
            let across = u32::try_from(at.len()).unwrap();
            let net = Net::new(ring.len(), at.len(), points.collect()).unwrap();
            NurbsSurface::new(knots(5), knots(across), net, None).unwrap()
        };
        let read = |skin: &NurbsSurface<3>| {
            let zone = 1.0e-5;
            let section = skin.iso(ParamAxis::V, 0.0).unwrap();
            let cap = CapPlane::new(&section, Vec3::Z).unwrap();
            let face = reach_of(&section, &cap).unwrap();
            let on = stretches(skin, &reaches(skin, &cap).unwrap(), &face, zone);
            (on, through(skin, &section, &cap, true, zone))
        };
        let mut at = vec![
            ([0.0, 0.0, 0.0], 1.0),
            ([0.0, 0.0, 3.0], 1.0),
            ([5.0, 0.0, 3.0], 1.0),
            ([5.0, 0.0, -3.0], 1.0),
            ([0.0, 0.0, -3.0], 0.2),
        ];
        assert_eq!(read(&tube(&at)), (vec![[0.0, 1.0]], false));
        at.push(([0.0, 0.0, 3.0], 0.2));
        assert_eq!(read(&tube(&at)), (vec![[0.0, 1.0], [4.0, 5.0]], true));
    }

    /// Two rows so far off that a coordinate less the cap's is rounded to itself, with a span
    /// between them that crosses the middle of the face: read in `f64` its corners are all more
    /// than twice the zone above the plane. It is kept, at that size and at a 2048th of it.
    #[test]
    fn a_span_whose_height_is_lost_to_rounding_is_still_looked_at() {
        for scale in [1.0, 1.0 / 2048.0] {
            let zone = 1.0e-5 * scale;
            let d = 1.0 / 16384.0;
            let (e, far) = (3.0 / 131_072.0, 3.0 * 549_755_813_888.0);
            let cap = [[d, 0.0, -d], [0.0, d, -d], [-d, 0.0, d], [0.0, -d, d]];
            let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
            let round = cap.into_iter().zip(square).cycle().take(5);
            let points = round.flat_map(|([x, y, z], [i, j])| {
                let off = |s: f64| [s * far + i, -s * far + j, s * e];
                [[x, y, z], [x, y, z - 1.0], off(-1.0), off(1.0)]
            });
            let points = points.map(|p| p.map(|c| c * scale)).collect();
            let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
            let net = Net::new(5, 4, points).unwrap();
            let skin = NurbsSurface::new(along, across, net, None).unwrap();
            let n = Vec3::from(Vec3::new(1.0, 1.0, 1.0).normalized().unwrap());
            // In `f64`, the span's corners against the plane.
            let at = Point3::new(d * scale, 0.0, -d * scale);
            let high = skin.points().rows().flat_map(|r| r.iter().skip(2));
            let least = high
                .map(|&p| (Point3::from_array(p) - at).dot(n))
                .fold(f64::INFINITY, f64::min);
            assert!(least > 2.0 * zone, "{least}");

            let section = skin.iso(ParamAxis::V, 0.0).unwrap();
            let cap = CapPlane::new(&section, n).unwrap();
            let face = reach_of(&section, &cap).unwrap();
            let on = stretches(&skin, &reaches(&skin, &cap).unwrap(), &face, zone);
            assert!(on.iter().any(|&[lo, hi]| lo <= 2.0 && 3.0 <= hi), "{on:?}");
        }
    }

    /// The least of a wave's two sides of its zero, over spans of its own; the reads.
    fn waved(limit: u64, stop_at: Option<u32>, missed: bool) -> (Result<f64, LoftError>, u64, u32) {
        let (stop, mut budget) = (Stop::new(), Budget::new(limit));
        let reads = AtomicU32::new(0);
        let by = either_way([1.0; 2], &[0.0, 1.0, 3.0], 3, &mut budget, &stop, |v, _| {
            let read = reads.fetch_add(1, Ordering::Relaxed) + 1;
            if stop_at == Some(read) {
                stop.set();
            }
            // Down to -1 at 0 before, up to 4 at 2 and back to 0 at 3 after.
            let off = if v < 1.0 {
                v - 1.0
            } else {
                4.0 * (v - 1.0) * (3.0 - v)
            };
            (!missed).then_some(off)
        });
        (by, budget.used(), reads.into_inner())
    }

    #[test]
    fn every_read_of_a_depth_is_paid_before_it_and_a_miss_is_too() {
        let (by, used, reads) = waved(u64::MAX, None, false);
        assert_eq!(by, Ok(1.0));
        let listed = 2 * u64::from(ALONG) + 2 * u64::from(CLOSE.unsigned_abs() + 1);
        assert_eq!(used, listed + 3 * u64::from(reads));
        // A skin that gives no point pays the same.
        let (none, paid, asked) = waved(u64::MAX, None, true);
        assert_eq!((none, paid, asked), (Ok(0.0), used, reads));
        for limit in 0..used {
            let (short, _, read) = waved(limit, None, false);
            assert!(
                matches!(short, Err(LoftError::Exhausted(_))),
                "{limit}: {short:?}"
            );
            // Nothing is read that was not paid for.
            assert!(
                read == 0 || listed + 3 * u64::from(read) <= limit,
                "{limit}: {read}"
            );
        }
        assert_eq!(waved(used, None, false).0, Ok(1.0));
    }

    #[test]
    fn a_stop_set_during_the_reads_of_a_depth_ends_them() {
        let (_, _, reads) = waved(u64::MAX, None, false);
        for at in [1, 2, reads / 2, reads - 1] {
            let (by, _, read) = waved(u64::MAX, Some(at), false);
            assert!(matches!(by, Err(LoftError::Stopped(_))), "{at}: {by:?}");
            assert_eq!(read, at);
        }
    }

    /// A place off the skin is an error of ours, not the origin.
    #[test]
    fn a_place_that_is_not_found_is_not_named() {
        let row = |y: f64| [0.0, 1.0].map(|x| [x + 7.0, y, 3.0]);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, [row(0.0), row(1.0)].concat()).unwrap();
        let skin = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let there = walls_cross(&skin, [0.5, 0.5], Crossed::Walls, 1.0);
        assert!(
            matches!(there, LoftError::Refused(LoftRefusal::WallsCross { place, .. })
                if place == Point3::new(7.5, 0.5, 3.0)),
            "{there:?}"
        );
        let off = walls_cross(&skin, [f64::NAN, 0.5], Crossed::Walls, 1.0);
        assert_eq!(off, LoftError::Defect(LoftDefect::Matching));
    }
}
