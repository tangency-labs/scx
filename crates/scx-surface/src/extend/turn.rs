// Written for solidcorex. Apache-2.0.
//! A net that is a cylinder, a cone or a torus, continued round its axis without coming round
//! onto itself (row `PF8667`).
//!
//! How far a part of the net turns is proved, not read at points: a step between two points says
//! which way they lie from each other, not how often the net went round between them (t2 1280W: four
//! arcs of 300 degrees whose middle two take a hundredth of the parameter were read as 60 the other
//! way, and grown to 380). The part is cut at its knots into Bezier patches with bounded
//! coefficients. The radial image of a patch (its points less the axis, seen along it) is within the
//! cone of its coefficients' directions, the weights being positive. Where that cone is within an
//! open half-plane each point of the patch has one angle from the cone's middle, under a quarter turn
//! either way. Two patches that share a side are then placed by a point of it, so the whole part has
//! one continuous angle, and its least and most are bounded. A patch whose cone is wider is halved.

use core::f64::consts::{FRAC_PI_2, TAU};
use std::collections::VecDeque;
use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::eft::two_sum;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::UnitVec3;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{Hb, patches_within};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{SideMargins, extend, extend_by_margin};
use crate::health::SECTION_TOL;
use crate::procedural::{
    NetRevolution, RevolvedError, continued_along_meridian, longest, net_revolution_proved_paid,
};
use crate::{Surface, SurfaceError, Torus};

/// The times a part's patches are halved both ways before it is left unproved. A quadratic of
/// positive weights turns under half a turn and needs none; a patch that holds the axis is never
/// proved.
const HALVED: u32 = 4;

/// The halvings that find where a side has turned as far as it may: the place only sizes the
/// box, a billionth of it is enough. Each place kept is proved.
const HALVINGS: u32 = 30;

/// The halvings that find a root ([`first_loss`]): to about the rounding of the parameter.
const ROOT_HALVINGS: u32 = 50;

/// How far a side whose turn was not proved as far as asked is set back from where the search for it
/// stopped, where the row there is short: a share of the way back to the face's own side. On a cone
/// that search stops at the apex to rounding, and the row there is neither a pole nor a side with a
/// length (the health check's `NearlySingular`). A share of the parameter, which need not be the
/// same share of a length, and the row it ends in is not measured again.
const SHORT_OF_APEX: f64 = 1e-3;

/// The length that setback aims at for the row on a small face, in the accuracy the net is known to
/// ([`About::within`]): more than [`SHORT_OF_APEX`] is left there, and a face whose own side is no
/// longer than this is not continued toward the apex. No least length for every net: a side proved
/// as far as asked stays there, however short its row.
const LEAST_ROW: f64 = 4.0;

/// [`extend_by_margin`] of `s` over the face box `fb`, where [`crate::recognize`] proves `s` the
/// surface `known` there to `within`, stopped short of coming round onto itself: past each side the
/// continuation turns round `known`'s axis by at most half of the turn the face leaves open, less
/// a small angle that keeps the two sides from meeting (row PF9376, [`About::clear`]).
///
/// A net has no period to say so, so without this the wall of a bore open at a plate's side, 286
/// degrees of a cylinder, is continued past both sides over part of itself. Each point there has
/// two places on the net, and an edge's pcurve found from the wrong one runs off the net's end. The
/// margin does not bound it: the box is grown at the speed of the chord across the face, which is
/// short where the face goes nearly all the way round.
///
/// Where the net itself goes on past the face, what is grown past its other end lies beside all of
/// it: the turn left open is the whole net's (row PF9549), or the face's where the net's is not proved.
///
/// The turn is proved over the whole box (the module docs). Growth that is not proved is not made:
/// a side is drawn in to where it is, and a face whose own turn is not proved is not continued. So
/// a cone's net asked to go past its apex stops short of it, by a thousandth of the way there
/// ([`SHORT_OF_APEX`]) or more on a small face ([`LEAST_ROW`]). Asked to stop just before the apex, it
/// stops where it was asked.
///
/// The pin stops at a quarter of the open turn (`analytic_extended_sides`). Half is what a net
/// with a period is given ([`super::grown_by_sides`]): the two sides then all but meet: what
/// is out of reach is a strip too narrow to tell its sides apart. A direction with a period is left to that rule. A sphere has no one
/// axis and is continued as by [`extend_by_margin`]; so is every other kind. A torus is bounded round
/// its tube too, by the length of its meridian ([`short_of_its_tube`], row PF9549).
///
/// perf: the patches of the face and of each grown side; where a side is stopped, its patches 30
/// times.
#[must_use]
pub fn extend_short_of_itself(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    known: &Surface,
    within: Accuracy,
) -> (Surface, Extent2d) {
    let (axis, tube) = match known {
        Surface::Cylinder(c) => (c.frame(), None),
        Surface::Cone(c) => (c.frame(), None),
        Surface::Torus(t) => (t.frame(), Some(t)),
        _ => return extend_by_margin(s, fb, margin),
    };
    about(s, fb, margin, (axis, tube), within)
}

/// [`extend_short_of_itself`] of a net proved to be a circular arc turned about an axis, within
/// `within` of it: past the arc's ends the net goes on round the arc's own circle (row
/// `PF12664`). `None` for any other net.
///
/// [`crate::recognize`] reads such a net as a torus where the arc's centre stands on the arc's side of
/// the axis. A barrel's wall bulges less than a ball's: its centre is past the axis, and no
/// [`Torus`] is that surface. It is read here as a revolution ([`crate::net_revolution_proved`]) whose meridian is proved an
/// arc ([`Curve::as_arc_within`]).
///
/// The net goes on by its own end span's polynomial. For the arc's exact rational quadratic that is
/// the same circle again; for one off it by a rounding, on a span that is a thousandth of what it is
/// grown by, it leaves the circle by a tenth of a millimetre. So the grown net is measured, all of it:
/// it is to stand within `within` of the circle the net was read as, turned about the axis the net was
/// read about ([`on_the_turned_arc`]), the turn's own error counted. `None` where that is not proved.
///
/// Such an arc runs into the axis before it turns back, and the net is stopped short of there as a
/// cone's is short of its apex.
///
/// A wall that is moved itself in the same call as its end goes on by [`turned_arc_along_meridian`].
///
/// The pin: `arc_carried_on` (`offset_executive/reach.rs`, #37284), which steps on and holds the
/// result to the arc on a grid of points.
///
/// The work charged is one unit for every [`CONTROLS`] of the net a pass reads, and one for every
/// piece of the arc that is measured.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`] from `budget` and `stop`.
pub fn extend_turned_arc(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    within: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Extent2d)>, SurfaceError> {
    paid(budget, stop, |spend| {
        turned_arc_grown(s, fb, margin, within, spend)
    })
}

/// [`crate::continued_along_meridian`] of `n` past the face's box `fb` by `margins`, for its offset by
/// `d`, going on round its own arc on every side (row `PF12894`): where `n` is proved an arc turned
/// about an axis and all that it is grown to is proved on the same circle, as [`extend_turned_arc`]
/// asks. `None` for any other net, and where the growth is refused.
///
/// The work charged is the reading's and the measuring's, as there, and the continuation's.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`] from `budget` and `stop`.
pub fn turned_arc_along_meridian(
    n: &Arc<NurbsSurface<3>>,
    fb: Extent2d,
    margins: SideMargins,
    d: f64,
    within: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, SideMargins)>, SurfaceError> {
    let read = paid(budget, stop, |spend| turned_arc(n, within, spend))?;
    let Some((read, circle)) = read else {
        return Ok(None);
    };
    let made = continued_along_meridian(n, fb, (margins, [false; 4]), d, budget, stop);
    let (base, rest) = match made {
        Ok(Some((Surface::Nurbs(base), rest, _))) => (base, rest),
        Err(RevolvedError::Stopped) => return Err(SurfaceError::Stopped),
        Err(RevolvedError::Exhausted) => {
            let limit = budget.limit();
            return Err(SurfaceError::Exhausted(Exhausted { limit }));
        }
        _ => return Ok(None),
    };
    let start = n.knot_vector(read.turn).ends().0;
    let holds = base.domain() == n.domain()
        || paid(budget, stop, |spend| {
            on_the_turned_arc(&base, (&read, start, &circle), within, spend)
        })?
        .unwrap_or(false);
    Ok(holds.then(|| (Surface::Nurbs(base), rest)))
}

/// Pays for the units it is told, or ends the reading by `None`.
type Spend<'a> = dyn FnMut(u64) -> Option<()> + 'a;

/// `read`, paid from `budget` and ended at `stop`.
fn paid<T>(
    budget: &mut Budget,
    stop: &Stop,
    read: impl FnOnce(&mut Spend<'_>) -> Option<T>,
) -> Result<Option<T>, SurfaceError> {
    let mut halt = None;
    let made = read(&mut |units| {
        let spent = stop
            .check()
            .map_err(|_| SurfaceError::Stopped)
            .and_then(|()| budget.charge(units).map_err(SurfaceError::Exhausted));
        spent.map_err(|e| halt = Some(e)).ok()
    });
    halt.map_or(Ok(made), Err)
}

/// The controls of a net that are read for one unit of work.
const CONTROLS: usize = 64;

/// [`extend_turned_arc`], ended with `None` where `spend` gives it.
fn turned_arc_grown(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    within: Accuracy,
    spend: &mut Spend<'_>,
) -> Option<(Surface, Extent2d)> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let (read, circle) = turned_arc(net, within, spend)?;
    let axis = Frame::toward_first(read.centre, read.axis, &[Vec3::X, Vec3::Y])?;
    let (grown, to) = about(s, fb, margin, (&axis, None), within);
    let Surface::Nurbs(made) = &grown else {
        return None;
    };
    let start = net.knot_vector(read.turn).ends().0;
    (made.domain() == net.domain()
        || on_the_turned_arc(made, (&read, start, &circle), within, spend)?)
    .then_some((grown, to))
}

/// `net` read as an arc turned about an axis, within `within` of it: the reading, and the circle its
/// meridian is on.
fn turned_arc(
    net: &NurbsSurface<3>,
    within: Accuracy,
    spend: &mut Spend<'_>,
) -> Option<(NetRevolution, Circle)> {
    let mut controls = |n: usize| spend(n.div_ceil(CONTROLS) as u64);
    let read = net_revolution_proved_paid(net, &mut controls)?;
    // a gap past what is allowed leaves the arc no tolerance, and nothing is read
    let left = within.length().mm() - read.gap;
    let over = read.meridian.domain();
    let meridian = Curve::Nurbs(Arc::new(read.meridian.clone()));
    let (circle, ..) = (meridian.as_arc_by(over, left, &mut |n| spend(n).ok_or(()))).ok()??;
    Some((read, circle))
}

/// Whether all of `made`, the net read as `read` grown, is proved within `within` of `circle`, the arc
/// of `read`'s meridian, turned about `read`'s axis. The meridian stood at `start` of the turn. `None`
/// where `spend` ends it, or where `made` is no such net.
///
/// With `R` the revolution of a curve about an axis, `L` the line of `made` where the old meridian
/// stood, `M` its first line, and `a`, `b` the axes `read` and the new reading give:
///
/// - `made` is within the new gap of `R(M, b)`, and so is `L`, a line of it. So `R(M, b)` and `R(L, b)`
///   are within the gap of each other, and `made` is within twice the gap of `R(L, b)`.
/// - A point `q` turned by one angle about `a` and about `b` is moved apart by at most
///   `2 (o + t |q|)`, `|q|` from `read`'s centre `c`. The turn about `a` leaves `c` where it is, and
///   the one about `b` moves it by at most twice its distance `o` from `b`; the two turns' matrices
///   differ by at most twice the angle `t` between the axes, which is at most `PI / 2` of its sine.
///   Not the distance of the new centre from `a`: that is nothing where `b` leans through a point
///   of `a` far from `c` (t2 1413L).
/// - `L` is within the arc's proved distance of the circle.
///
/// The sum is taken in intervals.
fn on_the_turned_arc(
    made: &NurbsSurface<3>,
    (read, start, circle): (&NetRevolution, f64, &Circle),
    within: Accuracy,
    spend: &mut Spend<'_>,
) -> Option<bool> {
    let mut controls = |n: usize| spend(n.div_ceil(CONTROLS) as u64);
    let new = net_revolution_proved_paid(made, &mut controls)?;
    if new.turn != read.turn {
        return None;
    }
    let lift = |v: Vec3| v.map(Ivl::from);
    let one = |v: Vec3| lift(v) * (Ivl::from(1.0) / lift(v).dot(lift(v)).sqrt());
    let (centre, a, b) = (lift(read.centre.to_vec()), one(read.axis), one(new.axis));
    let across = longest((lift(new.centre.to_vec()) - centre).cross(b));
    let tilt = Ivl::from(FRAC_PI_2.next_up()) * Ivl::from(longest(a.cross(b)));
    let points = made.points().points();
    controls(points.len())?;
    let reach = (points.iter())
        .map(|&p| longest(lift(Vec3::from(p)) - centre))
        .fold(0.0, f64::max);
    let moved = Ivl::from(across) + tilt * Ivl::from(reach);
    let left = Ivl::from(within.length().mm()) - Ivl::from(2.0) * (Ivl::from(new.gap) + moved);
    let line = made.iso(read.turn, start).ok()?;
    let over = line.domain();
    let line = Curve::Nurbs(Arc::new(line));
    Some(
        line.stays_on_circle_by(over, circle, left.lo, &mut |n| spend(n).ok_or(()))
            .ok()?
            .is_some(),
    )
}

/// [`extend_by_margin`] stopped as [`extend_short_of_itself`] says about `axis`, and round the
/// tube of a torus.
fn about(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    (axis, tube): (&Frame, Option<&Torus>),
    within: Accuracy,
) -> (Surface, Extent2d) {
    let (grown, to) = extend_by_margin(s, fb, margin);
    let Surface::Nurbs(net) = &grown else {
        return (grown, to);
    };
    if to == fb {
        return (grown, to);
    }
    let about = About {
        surface: &grown,
        net,
        axis,
        within: within.length().mm(),
    };
    // what is grown lies beside the whole net, not the face's part of it only
    let own = match s {
        Surface::Nurbs(n) if net.domain() != n.domain() => beside(n, fb),
        _ => fb,
    };
    let stopped = match about.stopped(own, to) {
        None if own != fb => about.stopped(fb, to),
        x => x,
    };
    let Some(short) = stopped else {
        return (s.clone(), fb);
    };
    let short = match tube {
        Some(t) => short_of_its_tube(net, t, [own, short], within),
        None => short,
    };
    if short == to {
        return (grown, to);
    }
    match extend(s, short) {
        Ok(made) => (made.surface, short),
        Err(_) => (s.clone(), fb),
    }
}

/// The face box `fb` and the whole range of the net `n` it is on, but along a direction that repeats.
fn beside(n: &NurbsSurface<3>, fb: Extent2d) -> Extent2d {
    let along = |axis, own: Extent1d, of: Extent1d| {
        if n.period(axis).is_some() {
            own
        } else {
            own.union(of)
        }
    };
    let d = n.domain();
    Extent2d::from_intervals(
        along(ParamAxis::U, fb.x_interval(), d.x_interval()),
        along(ParamAxis::V, fb.y_interval(), d.y_interval()),
    )
}

/// The box `to`, `fb` grown over `net`, which is the torus `t`, each side drawn in to where the net
/// past it goes round the tube by at most half of what the face leaves open. Grown past that from
/// both sides the net came round onto itself, and a rim's place on it was found on the wrong turn.
///
/// The turn is read off the length of the net's meridian in the middle of the face, over the tube's
/// radius: a proved bracket, which counts each time round. That the line is a meridian is read at
/// three places. A net whose lines are no meridians, or whose length is not had, is left as it is.
///
/// perf: the meridian's length over the face and over each grown side; [`HALVINGS`] more where a
/// side is stopped.
fn short_of_its_tube(
    net: &NurbsSurface<3>,
    t: &Torus,
    [fb, to]: [Extent2d; 2],
    within: Accuracy,
) -> Extent2d {
    let off = 4.0 * within.length().mm() / t.minor().mm();
    let (o, z, r) = (t.frame().origin(), t.frame().z().as_vec(), t.minor().mm());
    let mut us = [to.x_min(), to.x_max()];
    let mut vs = [to.y_min(), to.y_max()];
    let runs = [
        (
            ParamAxis::V,
            fb.y_interval().mid(),
            fb.x_interval(),
            &mut us,
        ),
        (
            ParamAxis::U,
            fb.x_interval().mid(),
            fb.y_interval(),
            &mut vs,
        ),
    ];
    for (held, at, own, out) in runs {
        let along = match held {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        if net.period(along).is_some() {
            continue;
        }
        // a face may stand whole periods from the net's own parameters
        let Ok(line) = net.iso(held, net.home(held, at, Approach::Above).0) else {
            continue;
        };
        let line = Curve::Nurbs(Arc::new(line));
        let radial = |p: f64| {
            let d = line.point(p) - o;
            (d - z * d.dot(z)).normalized()
        };
        let (Some(a), Some(m), Some(b)) = (radial(own.min()), radial(own.mid()), radial(own.max()))
        else {
            continue;
        };
        // a meridian stays in its half-plane, but for how far the net may stand off the torus; a
        // line round the axis leaves it by the face's own width
        let meridian = |q: UnitVec3| {
            a.as_vec().cross(q.as_vec()).length() < off && a.as_vec().dot(q.as_vec()) > 0.0
        };
        if !meridian(m) || !meridian(b) {
            continue;
        }
        let turn = |lo: f64, hi: f64| {
            let range = Extent1d::new(lo, hi)?;
            let len = line.length_bracket(range, 1.0e-3 * r).ok()?;
            Some(len.upper / r)
        };
        let Some(had) = turn(own.min(), own.max()) else {
            continue;
        };
        let half = 0.5 * (TAU - had).max(0.0);
        for (side, end) in [own.min(), own.max()].into_iter().zip(out) {
            let fits = |t: f64| turn(side.min(t), side.max(t)).is_some_and(|by| by <= half);
            let past = if side == own.min() {
                *end < side
            } else {
                *end > side
            };
            if !past || fits(*end) {
                continue;
            }
            let (mut kept, mut lost) = (side, *end);
            for _ in 0..HALVINGS {
                let t = 0.5 * (kept + lost);
                if fits(t) {
                    kept = t;
                } else {
                    lost = t;
                }
            }
            *end = kept;
        }
    }
    let ([u0, u1], [v0, v1]) = (us, vs);
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(to)
}

/// `grown`, a net of the domain `own` continued Ruled on every side it could be, cut back where the
/// lines it goes on along come together (row PF9549): past that the net runs through itself (a
/// cone's through its apex) and lies the other way up. No net is read as another surface for it.
/// `None` where a side that must be cut back cannot be, or its rows
/// are not had: the net is then not to be continued.
///
/// The net itself is looked at, not the box a face asked for: [`super::extend_ruled_by_margin`]
/// grows every side of the net, also one the face stops short of, and whoever holds the net alone
/// meets all of it.
///
/// Past a side each control point goes on straight, so the leg between two neighbours of the end
/// row is linear in how far it has gone. Each side stops [`SHORT_OF_APEX`] of the way before the
/// first leg has turned square to what it was. Where the points' weights change along the way the
/// place is only near: it chooses how far the net goes on, and proves nothing. Legs that keep
/// their way round do not say that the net nowhere meets itself.
#[must_use]
pub fn ruled_short_of_crossing(
    grown: Arc<NurbsSurface<3>>,
    own: Extent2d,
) -> Option<Arc<NurbsSurface<3>>> {
    let legs = |axis: ParamAxis, at: f64| -> Option<Vec<Vec3>> {
        let row = grown.iso(axis, at).ok()?;
        let leg = |w: &[[f64; 3]]| match w {
            [p, q] => Some(Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2])),
            _ => None,
        };
        row.points().windows(2).map(leg).collect()
    };
    let short = drawn_in::<()>(own, grown.domain(), |axis, side, end| {
        let [a, b] = [legs(axis, side).ok_or(())?, legs(axis, end).ok_or(())?];
        Ok(crossing(a.into_iter().zip(b)).map(|share| share * (end - side)))
    });
    let short = short.ok().flatten()?;
    cut_to(grown, short)
}

/// `grown`, a net of the domain `own` before it was continued past its sides, cut back where it or its
/// offset by `d` along its normal is taken to turn over (row `PF12647`). Past the offset's turn the
/// offset lies the other way up, so no face of it reaches there: a cone's net moved toward its axis
/// has its offset's apex short of its own. Past the net's own there is no normal to move it by.
///
/// Only a side continued along straight lines is looked at: one `ruled` holds (in the order of
/// [`super::SideMargins`]), or one across which the net is of degree 1. A side that bends on turns
/// its legs without a crossing.
///
/// The legs are the chords between stations of the side's row over `own` (the whole net as it was, of
/// which a face may use less; not what it was continued by past its other sides), four to a knot span,
/// each with its ends as they are and moved by `d` along the normals at the side. Each is followed over the net
/// as it goes on, weights and all: a line of a rational net does not run at one speed, and the
/// share of the parameter is not the share of the way ([`turns_at`]). The part of a leg along what it was
/// at the side goes to zero where it turns over. The side stops at the first place where a leg has come
/// down to the least it is to keep ([`Leg::least`]): `res`, the resolution, [`LEAST_ROW`] times over, as
/// two points nearer than that are one to whoever searches the net; a [`SHORT_OF_APEX`] of what it was
/// where that is more. It stops at the last parameter there is from the side on to that place: far from
/// zero the parameters stand apart by a share of a short knot span that may be more than what is left.
///
/// The legs are followed once more on the net as cut, over its last knot span. A side where one still
/// turns is not continued, nor is one with no parameter between it and the place.
///
/// An estimate, which chooses how far the net goes on and proves nothing: between stations nothing
/// is read, and the normal is taken to stay as it is along a line, which holds on a developable
/// net alone. On a general ruled one the net or its offset may turn over before the place or not at it.
///
/// `None` where a side that must be cut back cannot be.
///
/// # Errors
///
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`], asked before each knot, leg, piece and cut.
///
/// perf: a unit of the budget for each knot walked, each leg, each leg and knot span across and each cut,
/// and one more for every 64 control points read there; a leg reads two normals, and two rows of the
/// piece that went on. A side cut back reads its last knot span once more.
pub fn offset_short_of_crossing(
    grown: Arc<NurbsSurface<3>>,
    own: Extent2d,
    (d, res): (f64, Length),
    ruled: [bool; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<NurbsSurface<3>>>, SurfaceError> {
    let [u_min, u_max, v_min, v_max] = ruled;
    let mut turned = Vec::new();
    let short = drawn_in::<SurfaceError>(own, grown.domain(), |axis, side, end| {
        let straight = match axis {
            ParamAxis::U if end < side => u_min,
            ParamAxis::U => u_max,
            ParamAxis::V if end < side => v_min,
            ParamAxis::V => v_max,
        };
        if !straight && grown.degree(axis) != 1 {
            return Ok(None);
        }
        let past = (axis, side, end);
        let legs = legs_at(&grown, own, past, d, budget, stop)?;
        let way = first_turn(&grown, own, past, (&legs, Some(res.mm())), budget, stop)?;
        if way.is_some() {
            turned.push((past, legs));
        }
        Ok(way)
    })?;
    let Some(mut short) = short else {
        return Ok(None);
    };
    if turned.is_empty() {
        return Ok(cut_to(grown, short));
    }
    // each time round takes at least one of the four sides away
    loop {
        pay(grown.points().points().len(), budget, stop)?;
        let Some(cut) = cut_to(Arc::clone(&grown), short) else {
            return Ok(None);
        };
        let (mut kept, mut declined) = (Vec::with_capacity(turned.len()), false);
        for (past, legs) in turned {
            let (axis, side, end) = past;
            let at = end_of(short, axis, end < side);
            if at == side {
                continue;
            }
            if turns_at_end(&cut, own, (axis, side, at), &legs, budget, stop)? {
                let Some(less) = with_end(short, axis, end < side, side) else {
                    return Ok(None);
                };
                (short, declined) = (less, true);
            } else {
                kept.push((past, legs));
            }
        }
        turned = kept;
        if !declined {
            return Ok(Some(cut));
        }
    }
}

/// The end of `of` along `axis`, the low one or the high one.
fn end_of(of: Extent2d, axis: ParamAxis, low: bool) -> f64 {
    match (axis, low) {
        (ParamAxis::U, true) => of.x_min(),
        (ParamAxis::U, false) => of.x_max(),
        (ParamAxis::V, true) => of.y_min(),
        (ParamAxis::V, false) => of.y_max(),
    }
}

/// `of` with that end ([`end_of`]) at `at`.
fn with_end(of: Extent2d, axis: ParamAxis, low: bool, at: f64) -> Option<Extent2d> {
    let (mut x, mut y) = ([of.x_min(), of.x_max()], [of.y_min(), of.y_max()]);
    let [a, b] = match axis {
        ParamAxis::U => &mut x,
        ParamAxis::V => &mut y,
    };
    *(if low { a } else { b }) = at;
    Extent2d::from_bounds(x[0], y[0], x[1], y[1])
}

/// A chord of a side's row between two stations.
struct Leg {
    /// The stations.
    at: [f64; 2],
    /// The chord at the side.
    had: Vec3,
    /// What the moves along the normals of its ends add to it.
    turn: Vec3,
}

impl Leg {
    /// The least part along what it was that this leg with `turn` added is to keep, at a resolution of
    /// `res`: half of it where it is short already.
    fn least(&self, turn: Vec3, res: f64) -> f64 {
        let part = self.had.dot(self.had + turn) / self.had.length();
        (SHORT_OF_APEX * part).max(LEAST_ROW * res).min(0.5 * part)
    }
}

/// Work asked for before a piece of `points` control points is read.
fn pay(points: usize, budget: &mut Budget, stop: &Stop) -> Result<(), SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    let units = u64::try_from(points / 64).unwrap_or(u64::MAX);
    budget
        .charge(units.saturating_add(1))
        .map_err(SurfaceError::Exhausted)
}

/// The legs of the row of `grown` at `side` of `axis`, over `own`, for a move by `d`: the net goes on
/// from there to `end`. One that has no normal at an end is left out.
fn legs_at(
    grown: &Arc<NurbsSurface<3>>,
    own: Extent2d,
    (axis, side, end): (ParamAxis, f64, f64),
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Leg>, SurfaceError> {
    const CHORDS: u32 = 4;
    let s = Surface::Nurbs(Arc::clone(grown));
    let (run, over) = match axis {
        ParamAxis::U => (ParamAxis::V, own.y_interval()),
        ParamAxis::V => (ParamAxis::U, own.x_interval()),
    };
    // inward of the end the net was continued from
    let across = if end < side {
        Approach::Above
    } else {
        Approach::Below
    };
    let of = |along: f64, from: Approach| match axis {
        ParamAxis::U => (Point2::new(side, along), [across, from]),
        ParamAxis::V => (Point2::new(along, side), [from, across]),
    };
    let normal = |along: f64, from: Approach| {
        let (at, from) = of(along, from);
        s.normal(at, from).map(UnitVec3::as_vec)
    };
    let point = |along: f64| s.point(of(along, across).0);
    // the spans that meet `over`, found by index: what lies outside it is not walked
    let knots = grown.knots(run);
    let first = knots.partition_point(|&k| k <= over.min());
    let last = knots.partition_point(|&k| k < over.max());
    let spans = knots.get(first.saturating_sub(1)..=last).unwrap_or(knots);
    let mut legs = Vec::new();
    for w in spans.windows(2) {
        pay(0, budget, stop)?;
        let [a, b] = w else { continue };
        let (a, b) = (a.max(over.min()), b.min(over.max()));
        if a >= b {
            continue;
        }
        let mut from = a;
        for i in 1..=CHORDS {
            let to = if i == CHORDS {
                b
            } else {
                a + (b - a) * f64::from(i) / f64::from(CHORDS)
            };
            pay(0, budget, stop)?;
            // both normals from within the knot span
            let ends = normal(from, Approach::Above).zip(normal(to, Approach::Below));
            if let Some((p, q)) = ends {
                legs.push(Leg {
                    at: [from, to],
                    had: point(to) - point(from),
                    turn: (q - p) * d,
                });
            }
            from = to;
        }
    }
    Ok(legs)
}

/// The knots strictly between `lo` and `hi`, found by index.
fn between(knots: &[f64], lo: f64, hi: f64) -> &[f64] {
    let first = knots.partition_point(|&k| k <= lo);
    let last = knots.partition_point(|&k| k < hi);
    knots.get(first..last).unwrap_or(&[])
}

/// How far past `side`, toward `end`, the nearest place is where one of `legs`, as it is or moved, is
/// down to its least at that resolution ([`Leg::least`]), or to nothing with none, read on `grown` a knot span at a time from the side on. The way,
/// not the parameter: added to the side it may round past the place.
fn first_turn(
    grown: &NurbsSurface<3>,
    own: Extent2d,
    (axis, side, end): (ParamAxis, f64, f64),
    (legs, res): (&[Leg], Option<f64>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let inner = between(grown.knots(axis), side.min(end), side.max(end));
    let mut from = side;
    for i in 0..=inner.len() {
        pay(0, budget, stop)?;
        let next = if end < side {
            inner.len().checked_sub(i + 1).and_then(|k| inner.get(k))
        } else {
            inner.get(i)
        };
        let to = next.copied().unwrap_or(end);
        if to == from {
            continue;
        }
        if let Some(t) = turn_within(grown, own, (axis, from, to), (legs, res), budget, stop)? {
            return Ok(Some((from - side) + t * (to - from)));
        }
        from = to;
    }
    Ok(None)
}

/// Whether one of `legs`, as it is or moved, stands square to what it was at the side somewhere in the
/// last knot span of `cut` before its end `at`, past `side`.
fn turns_at_end(
    cut: &NurbsSurface<3>,
    own: Extent2d,
    (axis, side, at): (ParamAxis, f64, f64),
    legs: &[Leg],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let inner = between(cut.knots(axis), side.min(at), side.max(at));
    let nearest = if at < side {
        inner.first()
    } else {
        inner.last()
    };
    let from = nearest.copied().unwrap_or(side);
    Ok(turn_within(cut, own, (axis, from, at), (legs, None), budget, stop)?.is_some())
}

/// The share of the way from `from` to `to`, within one knot span of `grown`, at which the first of
/// `legs`, as it is or moved, is down to its least ([`first_turn`]); 0 where the net cannot be read there.
fn turn_within(
    grown: &NurbsSurface<3>,
    own: Extent2d,
    (axis, from, to): (ParamAxis, f64, f64),
    (legs, res): (&[Leg], Option<f64>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let (run, points) = match axis {
        ParamAxis::U => (ParamAxis::V, grown.points().ncols()),
        ParamAxis::V => (ParamAxis::U, grown.points().nrows()),
    };
    pay(grown.points().points().len(), budget, stop)?;
    let (a, b) = (from.min(to), from.max(to));
    let piece = match axis {
        ParamAxis::U => Extent2d::from_bounds(a, own.y_min(), b, own.y_max()),
        ParamAxis::V => Extent2d::from_bounds(own.x_min(), a, own.x_max(), b),
    };
    let Some(piece) = piece.and_then(|p| grown.restrict(&p).ok()) else {
        return Ok(Some(0.0));
    };
    // a line across the piece: its points and weights from the side on
    let line = |at: f64| -> Option<Vec<(Vec3, f64)>> {
        let c = piece.iso(run, at).ok()?;
        let weight = |i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
        let points = c.points().iter().enumerate();
        let mut line = points
            .map(|(i, &[x, y, z])| Some((Vec3::new(x, y, z), weight(i)?)))
            .collect::<Option<Vec<_>>>()?;
        if to < from {
            line.reverse();
        }
        Some(line)
    };
    let mut first: Option<f64> = None;
    let mut last: Option<(f64, Vec<(Vec3, f64)>)> = None;
    for leg in legs {
        pay(points, budget, stop)?;
        let [p, q] = leg.at;
        let had = last.take().filter(|(at, _)| *at == p).map(|(_, l)| l);
        let Some((a, b)) = had.or_else(|| line(p)).zip(line(q)) else {
            return Ok(Some(0.0));
        };
        for turn in [Vec3::new(0.0, 0.0, 0.0), leg.turn] {
            // a leg the offset has turned over at the side says nothing of what is past it
            if leg.had.dot(leg.had + turn) > 0.0
                && let Some(t) = turns_at(
                    [&a, &b],
                    leg.had,
                    turn,
                    res.map_or(0.0, |res| leg.least(turn, res)),
                )
            {
                first = Some(first.map_or(t, |f| f.min(t)));
            }
        }
        last = Some((q, b));
    }
    Ok(first)
}

/// The least parameter in `[0, 1]` where the leg from the Bezier line `a` to the line `b` (control points
/// and weights, of one degree), with `turn` added, has no longer a part of more than `least` along `had`;
/// `None` where it has one all along. Times the lines' own positive weights that part is a polynomial of
/// twice the degree, and it is read off its Bernstein coefficients: to rounding the place on the net
/// itself.
fn turns_at([a, b]: [&[(Vec3, f64)]; 2], had: Vec3, turn: Vec3, least: f64) -> Option<f64> {
    let least = least * had.length();
    let p = a.len().checked_sub(1).filter(|_| a.len() == b.len())?;
    let (row, twice) = (binomials(p), binomials(2 * p));
    let mut c = vec![0.0; 2 * p + 1];
    for (i, (&(x, w), m)) in a.iter().zip(&row).enumerate() {
        for (j, (&(y, v), n)) in b.iter().zip(&row).enumerate() {
            if let Some(c) = c.get_mut(i + j) {
                *c += m * n * w * v * (had.dot(y - x + turn) - least);
            }
        }
    }
    for (c, n) in c.iter_mut().zip(&twice) {
        *c /= n;
    }
    first_loss(&c, ROOT_HALVINGS)
}

/// The binomial coefficients of `n`.
fn binomials(n: usize) -> Vec<f64> {
    let mut row = vec![1.0];
    for _ in 0..n {
        let inner: Vec<f64> = row.windows(2).map(|w| w.iter().sum()).collect();
        row = core::iter::once(1.0).chain(inner).chain([1.0]).collect();
    }
    row
}

/// The least parameter in `[0, 1]` where the polynomial of Bernstein coefficients `c` is not positive, to
/// `halvings` halvings; where the coefficients do not tell that it stays positive in the last of
/// them, its start.
fn first_loss(c: &[f64], halvings: u32) -> Option<f64> {
    if c.iter().all(|&x| x > 0.0) {
        return None;
    }
    let Some(rest) = halvings.checked_sub(1) else {
        return Some(0.0);
    };
    let (mut low, mut high, mut row) = (Vec::new(), Vec::new(), c.to_vec());
    while let (Some(&x), Some(&y)) = (row.first(), row.last()) {
        low.push(x);
        high.push(y);
        row = row
            .windows(2)
            .map(|w| 0.5 * w.iter().sum::<f64>())
            .collect();
    }
    high.reverse();
    let near = first_loss(&low, rest).map(|t| 0.5 * t);
    near.or_else(|| first_loss(&high, rest).map(|t| 0.5 + 0.5 * t))
}

/// The share of the way past a side at which it stops: [`SHORT_OF_APEX`] of it before the place where the first
/// of `legs`, each at the side and at the continuation's end and linear between them, has turned
/// square to what it was; `None` where none does.
fn crossing(legs: impl Iterator<Item = (Vec3, Vec3)>) -> Option<f64> {
    legs.filter(|(a, b)| a.dot(*b) <= 0.0 && a.dot(*a) > 0.0)
        .map(|(a, b)| (1.0 - SHORT_OF_APEX) * a.dot(a) / (a.dot(a) - a.dot(b)))
        .reduce(f64::min)
}

/// The box `to`, `own` grown, each side that went on drawn in to the `way` past it that it is given
/// (`None` for all of it), asked with the parameter held at the side, where it was and where it ends.
/// `None` for no box.
fn drawn_in<E>(
    own: Extent2d,
    to: Extent2d,
    mut way: impl FnMut(ParamAxis, f64, f64) -> Result<Option<f64>, E>,
) -> Result<Option<Extent2d>, E> {
    let mut stop = |axis: ParamAxis, side: f64, end: f64| {
        if end == side {
            return Ok(end);
        }
        Ok(way(axis, side, end)?.map_or(end, |way| no_farther(side, way)))
    };
    Ok(Extent2d::from_bounds(
        stop(ParamAxis::U, own.x_min(), to.x_min())?,
        stop(ParamAxis::V, own.y_min(), to.y_min())?,
        stop(ParamAxis::U, own.x_max(), to.x_max())?,
        stop(ParamAxis::V, own.y_max(), to.y_max())?,
    ))
}

/// `side + way`, rounded toward `side`.
fn no_farther(side: f64, way: f64) -> f64 {
    let (at, rest) = two_sum(side, way);
    if way > 0.0 && rest < 0.0 {
        at.next_down()
    } else if way < 0.0 && rest > 0.0 {
        at.next_up()
    } else {
        at
    }
}

/// `net` over `short`, itself where that is all of it.
fn cut_to(net: Arc<NurbsSurface<3>>, short: Extent2d) -> Option<Arc<NurbsSurface<3>>> {
    if short == net.domain() {
        return Some(net);
    }
    net.restrict(&short).ok().map(Arc::new)
}

/// A net about an axis it goes round.
struct About<'a> {
    surface: &'a Surface,
    /// The surface's net.
    net: &'a NurbsSurface<3>,
    axis: &'a Frame,
    /// How far the net may stand off the surface the axis is of: nearer the axis than this a
    /// point is on it (a cone's apex), and has no angle.
    within: f64,
}

/// A direction round the axis, seen along it.
type Radial = [f64; 2];

/// A patch whose radial image is within an open half-plane: the angle of every point farther from
/// the axis than [`About::within`] is that of `middle` and from `least` to `most` more.
struct Wedge {
    over: Extent2d,
    middle: Radial,
    least: f64,
    most: f64,
}

/// A part of the net on which the angle is one continuous function: its patches, each with the
/// angle of its middle.
struct Turn {
    wedges: Vec<(Wedge, f64)>,
    /// The farthest a coefficient stands from the axis.
    radius: f64,
}

impl Turn {
    /// The least and the most angle on it.
    fn range(&self) -> (f64, f64) {
        self.wedges
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (w, at)| {
                (lo.min(at + w.least), hi.max(at + w.most))
            })
    }
}

impl About<'_> {
    /// The box `to`, `fb` grown, each side drawn in to where the net past it is proved to turn by
    /// no more than half of what the net over `fb` leaves of a turn; `None` where the turn over
    /// `fb` is not proved.
    fn stopped(&self, fb: Extent2d, to: Extent2d) -> Option<Extent2d> {
        let d = self.net.domain();
        // a direction with a period is taken whole: what is grown along it repeats
        let along = |axis: ParamAxis, e: Extent1d, whole: Extent1d| {
            if self.net.period(axis).is_some() {
                Some(whole)
            } else {
                e.intersect(whole)
            }
        };
        let u = along(ParamAxis::U, fb.x_interval(), d.x_interval())?;
        let v = along(ParamAxis::V, fb.y_interval(), d.y_interval())?;
        let mut had = boxed(u, v)?;
        let mid = had.mid();
        let face = self.turn(had, had.mid(), 0.0)?;
        let (least, most) = face.range();
        // each side is held back by an angle: sides that come all the way round run together
        // ([`crate::health::Flaw::SidesOverlap`])
        let half = (0.5 * (TAU - (most - least)) - self.clear(had)).max(0.0);
        // the angle the net's own distance off its surface takes up
        let slack = self.within / face.radius;
        let mut out = [to.x_min(), to.x_max(), to.y_min(), to.y_max()];
        for ((axis, high), end) in [
            (ParamAxis::U, false),
            (ParamAxis::U, true),
            (ParamAxis::V, false),
            (ParamAxis::V, true),
        ]
        .into_iter()
        .zip(&mut out)
        {
            if self.net.period(axis).is_some() {
                continue;
            }
            let (u, v) = (had.x_interval(), had.y_interval());
            let (across, own) = match axis {
                ParamAxis::U => (v, u),
                ParamAxis::V => (u, v),
            };
            let side = if high { own.max() } else { own.min() };
            let past = if high { *end > side } else { *end < side };
            if !past {
                continue;
            }
            let strip = |t: f64| {
                let e = Extent1d::new(side.min(t), side.max(t))?;
                match axis {
                    ParamAxis::U => boxed(e, across),
                    ParamAxis::V => boxed(across, e),
                }
            };
            // the middle of the face's own side, and its angle
            let at = match axis {
                ParamAxis::U => Point2::new(side, mid.y),
                ParamAxis::V => Point2::new(mid.x, side),
            };
            // a side is bounded once: one along `v` is as wide as what is grown along `u`, whose
            // ends are at the bound already
            let spare = match axis {
                ParamAxis::U => 0.0,
                ParamAxis::V => slack,
            };
            let angle = self.angle(&face, at);
            let fits = |t: f64| {
                angle
                    .and_then(|angle| self.turn(strip(t)?, at, angle))
                    .is_some_and(|turn| {
                        let (lo, hi) = turn.range();
                        lo >= least - half - spare && hi <= most + half + spare
                    })
            };
            if !fits(*end) {
                let (mut kept, mut lost) = (side, *end);
                for _ in 0..HALVINGS {
                    let t = 0.5 * (kept + lost);
                    if fits(t) {
                        kept = t;
                    } else {
                        lost = t;
                    }
                }
                // the length of the net's row across at `t`, by two chords
                let row = |t: f64| {
                    let at = |c: f64| match axis {
                        ParamAxis::U => self.surface.point(Point2::new(t, c)),
                        ParamAxis::V => self.surface.point(Point2::new(c, t)),
                    };
                    let mid = at(across.mid());
                    at(across.min()).distance(mid) + mid.distance(at(across.max()))
                };
                let own = row(side);
                let left = SHORT_OF_APEX.max(LEAST_ROW * self.within / own);
                *end = if row(kept) > left * own {
                    kept
                } else if left < 1.0 {
                    kept + left * (side - kept)
                } else {
                    side
                };
            }
            if *end != side {
                had = had.union(strip(*end)?);
            }
        }
        // a side not grown keeps the face's own
        let [u0, u1, v0, v1] = out;
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    /// The angle each side is held back by from the place half way round to the other:
    /// [`SECTION_TOL`] and [`About::within`] over the greatest distance from the axis of the four
    /// corners of `over`. An angle, not a length: the gap left at the distance `r` is
    /// `2 r sin` of it, so it shrinks toward a cone's narrow end and may be under the tolerance
    /// there.
    fn clear(&self, over: Extent2d) -> f64 {
        let (o, z) = (self.axis.origin(), self.axis.z().as_vec());
        let far = [
            (over.x_min(), over.y_min()),
            (over.x_max(), over.y_min()),
            (over.x_min(), over.y_max()),
            (over.x_max(), over.y_max()),
        ]
        .into_iter()
        .map(|(u, v)| z.cross(self.surface.point(Point2::new(u, v)) - o).length())
        .fold(0.0, f64::max);
        (SECTION_TOL + self.within) / far
    }

    /// The net over `over` with one continuous angle, `angle` at its point `at`; `None` where
    /// that is not proved.
    fn turn(&self, over: Extent2d, at: Point2, angle: f64) -> Option<Turn> {
        let (mut us, mut vs) = (
            self.lines(ParamAxis::U, over.x_interval()),
            self.lines(ParamAxis::V, over.y_interval()),
        );
        for _ in 0..=HALVED {
            match self.wedges(&us, &vs) {
                Ok((wedges, radius)) => {
                    return self.placed(wedges, radius, us.len() - 1, vs.len() - 1, at, angle);
                }
                Err((i, j)) => {
                    halve(&mut us, i);
                    halve(&mut vs, j);
                }
            }
        }
        None
    }

    /// The ends of `e` and the knots within it.
    fn lines(&self, axis: ParamAxis, e: Extent1d) -> Vec<f64> {
        let within = |k: &f64| e.min() < *k && *k < e.max();
        let knots = self.net.knots(axis).iter().copied().filter(within);
        let mut all: Vec<f64> = [e.min()]
            .into_iter()
            .chain(knots)
            .chain([e.max()])
            .collect();
        all.dedup();
        all
    }

    /// The patches between the lines `us` and `vs`, `u` outer, each proved within an open
    /// half-plane, and the farthest coefficient from the axis; the columns and rows with one that
    /// is not.
    #[allow(clippy::type_complexity)] // the lines to halve, once
    fn wedges(
        &self,
        us: &[f64],
        vs: &[f64],
    ) -> Result<(Vec<Wedge>, f64), (Vec<usize>, Vec<usize>)> {
        let (mut out, mut radius) = (Vec::new(), 0.0_f64);
        let (mut columns, mut rows) = (Vec::new(), Vec::new());
        for (i, u) in us.windows(2).enumerate() {
            for (j, v) in vs.windows(2).enumerate() {
                let over = match (u, v) {
                    (&[u0, u1], &[v0, v1]) => Extent2d::from_bounds(u0, v0, u1, v1),
                    _ => None,
                };
                if let Some((wedge, far)) = over.and_then(|over| self.wedge(over)) {
                    out.push(wedge);
                    radius = radius.max(far);
                } else {
                    columns.push(i);
                    rows.push(j);
                }
            }
        }
        if columns.is_empty() {
            return Ok((out, radius));
        }
        columns.dedup();
        rows.sort_unstable();
        rows.dedup();
        Err((columns, rows))
    }

    /// The patch over `over`, within one span each way, where its radial image is proved within
    /// an open half-plane, and the farthest coefficient from the axis: from all its coefficients,
    /// or with those near the axis taken as a disc about it ([`Self::cone`]), the narrower.
    ///
    /// The row of a cone's apex is on the axis but for rounding, and points any way from it: it
    /// says nothing of the other points' angles, and they are proved without it.
    fn wedge(&self, over: Extent2d) -> Option<(Wedge, f64)> {
        let patches = patches_within(self.net, &over)?;
        let [patch] = patches.as_slice() else {
            return None;
        };
        let images = patch.net.iter().map(|h| self.radial(h));
        let images = images.collect::<Option<Vec<_>>>()?;
        let weight = images
            .iter()
            .map(|(_, w)| w.lo)
            .fold(f64::INFINITY, f64::min);
        let (near, off): (Vec<&_>, Vec<&_>) = images
            .iter()
            .partition(|(image, w)| outer(image) < self.within * w.lo);
        let all = self.cone(over, &images.iter().collect::<Vec<_>>(), 0.0, weight);
        let disc = near
            .iter()
            .map(|(image, _)| outer(image))
            .fold(0.0, f64::max);
        let without = (!near.is_empty())
            .then(|| self.cone(over, &off, disc, weight))
            .flatten();
        match (all, without) {
            (Some(a), Some(b)) if b.0.most - b.0.least < a.0.most - a.0.least => Some(b),
            (a, b) => a.or(b),
        }
    }

    /// The angles of the points of the patch over `over` that are farther than `within` from the
    /// axis, its weights at least `weight`: `off` are weighted radial images of its coefficients,
    /// proved within an open half-plane, and the rest are no longer than `disc`.
    ///
    /// The numerator of such a point's radial image is longer than `within * weight`. The rest's
    /// share of it is at most `disc`, as the Bernstein polynomials sum to 1 at most, so what `off`
    /// gives is longer than `within * weight - disc`, within the cone of `off`. The rest turns it by
    /// no more than the angle whose sine is `disc` over that, which is widened by.
    fn cone(
        &self,
        over: Extent2d,
        off: &[&([Ivl; 2], Ivl)],
        disc: f64,
        weight: f64,
    ) -> Option<(Wedge, f64)> {
        let mut far = 0.0_f64;
        let mut sum = [0.0; 2];
        for (image, w) in off {
            let [x, y] = image.map(Ivl::mid);
            let rho = fmath::hypot(x, y);
            if rho > 0.0 {
                far = far.max(rho / w.mid());
                sum = [sum[0] + x / rho, sum[1] + y / rho];
            }
        }
        let long = fmath::hypot(sum[0], sum[1]);
        if off.is_empty() || long <= 0.0 {
            return None;
        }
        // the arc tangent's own rounding, and what the disc turns: `asin(x) <= x pi / 2`
        let mut give = 4.0 * f64::EPSILON;
        if disc > 0.0 {
            let left = Ivl::from(self.within) * Ivl::from(weight) - Ivl::from(disc);
            let sine = Ivl::from(disc) / left;
            if !(left.is_positive() && sine.hi < 1.0) {
                return None;
            }
            give += sine.hi * FRAC_PI_2 * (1.0 + 4.0 * f64::EPSILON);
        }
        let middle = sum.map(|x| x / long);
        let [mx, my] = middle.map(Ivl::from);
        let (mut least, mut most) = (0.0_f64, 0.0_f64);
        for &&([x, y], _) in off {
            let (ahead, aside) = (x * mx + y * my, y * mx - x * my);
            if !ahead.is_positive() {
                return None;
            }
            let slope = aside / ahead;
            least = least.min(fmath::atan(slope.lo));
            most = most.max(fmath::atan(slope.hi));
        }
        let (least, most) = (least - give, most + give);
        (least.is_finite() && most.is_finite()).then_some((
            Wedge {
                over,
                middle,
                least,
                most,
            },
            far,
        ))
    }

    /// The weighted radial image of a homogeneous point and its weight, proved positive.
    fn radial(&self, (h, e): &Hb) -> Option<([Ivl; 2], Ivl)> {
        let [x, y, z, w] = [0, 1, 2, 3].map(|k| {
            let (h, e) = (h.get(k), e.get(k));
            h.zip(e)
                .map_or_else(Ivl::whole, |(h, e)| Ivl::checked(h - e, h + e))
        });
        if !w.is_positive() {
            return None;
        }
        let o = self.axis.origin();
        let off = [
            x - w * Ivl::from(o.x),
            y - w * Ivl::from(o.y),
            z - w * Ivl::from(o.z),
        ];
        let along = |d: Vec3| {
            let [x, y, z] = off;
            x * Ivl::from(d.x) + y * Ivl::from(d.y) + z * Ivl::from(d.z)
        };
        let image = [along(self.axis.x().into()), along(self.axis.y().into())];
        image
            .iter()
            .all(|x| x.lo.is_finite() && x.hi.is_finite())
            .then_some((image, w))
    }

    /// The angle from `middle` to the net's point at `at`, in a patch about `middle`; `None` on
    /// the axis.
    fn past_middle(&self, middle: Radial, at: Point2) -> Option<f64> {
        let p = self.axis.to_local(self.surface.point(at));
        let [mx, my] = middle;
        let (ahead, aside) = (p.x * mx + p.y * my, p.y * mx - p.x * my);
        (fmath::hypot(p.x, p.y) > self.within).then(|| fmath::atan2(aside, ahead))
    }

    /// `wedges`, `nu` by `nv` of them, each placed from a neighbour by the middle of the side they
    /// share, from the one that holds `at`, whose angle is `angle`; `None` where one is not
    /// reached.
    fn placed(
        &self,
        wedges: Vec<Wedge>,
        radius: f64,
        nu: usize,
        nv: usize,
        at: Point2,
        angle: f64,
    ) -> Option<Turn> {
        let first = wedges.iter().position(|w| w.over.contains_point(at, 0.0))?;
        let mut angles: Vec<Option<f64>> = vec![None; wedges.len()];
        *angles.get_mut(first)? = Some(angle - self.past_middle(wedges.get(first)?.middle, at)?);
        let mut next = VecDeque::from([first]);
        while let Some(k) = next.pop_front() {
            let (i, j) = (k / nv, k % nv);
            let (from, turned) = (wedges.get(k)?, (*angles.get(k)?)?);
            let beside = [
                (i > 0).then(|| k - nv),
                (i + 1 < nu).then_some(k + nv),
                (j > 0).then(|| k - 1),
                (j + 1 < nv).then_some(k + 1),
            ];
            for n in beside.into_iter().flatten() {
                if angles.get(n)?.is_some() {
                    continue;
                }
                let to = wedges.get(n)?;
                let shared = from.over.intersect(to.over)?.mid();
                // a side on the axis places nothing
                let (Some(a), Some(b)) = (
                    self.past_middle(from.middle, shared),
                    self.past_middle(to.middle, shared),
                ) else {
                    continue;
                };
                *angles.get_mut(n)? = Some(turned + a - b);
                next.push_back(n);
            }
        }
        let angles = angles.into_iter().collect::<Option<Vec<f64>>>()?;
        Some(Turn {
            wedges: wedges.into_iter().zip(angles).collect(),
            radius,
        })
    }

    /// The angle of the net's point at `at` on `turn`.
    fn angle(&self, turn: &Turn, at: Point2) -> Option<f64> {
        turn.wedges
            .iter()
            .filter(|(w, _)| w.over.contains_point(at, 0.0))
            .find_map(|(w, middle)| Some(middle + self.past_middle(w.middle, at)?))
    }
}

/// The most a radial image is long.
fn outer([x, y]: &[Ivl; 2]) -> f64 {
    (x.square() + y.square()).sqrt().hi
}

fn boxed(u: Extent1d, v: Extent1d) -> Option<Extent2d> {
    (u.length() > 0.0 && v.length() > 0.0)
        .then(|| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()))?
}

/// `lines` with the middle of each of the parts `at` (in order) put in.
fn halve(lines: &mut Vec<f64>, at: Vec<usize>) {
    for i in at.into_iter().rev() {
        if let (Some(&a), Some(&b)) = (lines.get(i), lines.get(i + 1)) {
            lines.insert(i + 1, 0.5 * (a + b));
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    use super::*;
    use crate::Cone;

    /// A leg of 2 is to keep a thousandth of itself, one of a hundredth the resolution four times over,
    /// one shorter than eight of those half of what it is; one moved is read as moved.
    #[test]
    fn a_leg_keeps_what_can_be_told_apart() {
        let x = |x: f64| Vec3::new(x, 0.0, 0.0);
        for (had, turn, want) in [
            (2.0, 0.0, 2e-3),
            (2.0, -1.0, 1e-3),
            (1e-2, 0.0, 4e-5),
            (1e-2, -0.9999e-2, 5e-7),
            (4e-5, 0.0, 2e-5),
        ] {
            let leg = Leg {
                at: [0.0, 1.0],
                had: x(had),
                turn: x(turn),
            };
            let least = leg.least(leg.turn, 1e-5);
            assert!((least - want).abs() < 1e-12, "{had} {turn}: {least}");
        }
    }

    /// `side + way` as the last number from the side on that is not past it.
    #[test]
    fn a_way_past_a_side_is_rounded_toward_the_side() {
        let e = f64::EPSILON;
        for (side, way, want) in [
            (1.0, 0.9 * e, 1.0),
            (1.0, e, 1.0 + e),
            (1.0, 1.9 * e, 1.0 + e),
            (0.0, 0.3, 0.3),
            (1.0, 0.0, 1.0),
        ] {
            assert_eq!(no_farther(side, way), want, "{side} {way}");
            assert_eq!(no_farther(-side, -way), -want, "{side} {way}");
        }
        // below 1 the numbers stand half as far apart
        assert_eq!(no_farther(1.0, -0.9 * e), 1.0 - 0.5 * e);
    }

    /// The legs of a side over 16 of the 256 spans along it: each of those is a unit for its knot and
    /// four for its legs, a knot met twice one more, and the spans outside are not walked.
    #[test]
    fn the_legs_of_a_part_walk_its_own_spans_alone() {
        let mut along = vec![0.0; 3];
        // each inner knot twice
        along.extend((1..256).flat_map(|i| [f64::from(i); 2]));
        along.extend([256.0; 3]);
        let n = along.len() - 3;
        let points = [0.0, 1.0].map(|u| (0..n).map(move |j| [u, j as f64, 0.0]).collect());
        let points: [Vec<[f64; 3]>; 2] = points;
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs::KnotVector::new(2, along).unwrap(),
            scx_nurbs_surface::Net::new(2, n, points.concat()).unwrap(),
            None,
        );
        let net = Arc::new(net.unwrap());
        for from in [0.0, 100.0, 240.0] {
            let own = Extent2d::from_bounds(0.0, from, 0.5, from + 16.0).unwrap();
            let ask = |budget: &mut Budget| {
                let past = (ParamAxis::U, 0.5, 1.0);
                legs_at(&net, own, past, 0.1, budget, &Stop::new())
            };
            let mut budget = Budget::unlimited();
            assert_eq!(ask(&mut budget).unwrap().len(), 16 * 4);
            assert_eq!(budget.used(), 16 * 5 + 15, "{from}");
            assert!(ask(&mut Budget::new(16 * 5 + 15)).is_ok());
            let said = ask(&mut Budget::new(16 * 5 + 14)).err();
            assert!(matches!(said, Some(SurfaceError::Exhausted(_))), "{said:?}");
        }
    }

    /// A stop set once the legs are had, once the turn is, or before the cut is looked at again is that
    /// stop, and so is one while the knots are walked; a grant that runs out there is that too.
    #[test]
    fn each_step_to_a_turn_asks_the_stop_and_the_budget() {
        let knots = |v: Vec<f64>| scx_nurbs::KnotVector::new(1, v).unwrap();
        let points = [0.0, 1.0].map(|u| [0.0, 1.0, 3.0].map(|v: f64| [u * (1.8 - v), v, 0.0]));
        let net = NurbsSurface::new(
            knots(vec![0.0, 0.0, 1.0, 1.0]),
            knots(vec![0.0, 0.0, 1.0, 3.0, 3.0]),
            scx_nurbs_surface::Net::new(2, 3, points.concat()).unwrap(),
            None,
        );
        let net = Arc::new(net.unwrap());
        let own = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let past = (ParamAxis::V, 1.0, 3.0);
        let (clear, set) = (Stop::new(), Stop::new());
        set.set();
        let free = &mut Budget::unlimited();
        let legs = legs_at(&net, own, past, 0.1, free, &clear).unwrap();
        let way = first_turn(&net, own, past, (&legs, None), free, &clear).unwrap();
        assert!((way.unwrap() - 0.8).abs() < 1e-12, "{way:?}");
        let near = (ParamAxis::V, 1.0, 1.7);
        let cut = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.7).unwrap();
        let cut = net.restrict(&cut).unwrap();
        assert!(!turns_at_end(&cut, own, near, &legs, free, &clear).unwrap());
        // the net as it went on has turned by its end
        assert!(turns_at_end(&net, own, past, &legs, free, &clear).unwrap());
        for (budget, stop) in [(Budget::unlimited(), &set), (Budget::new(1), &clear)] {
            let said = [
                legs_at(&net, own, past, 0.1, &mut budget.clone(), stop).err(),
                first_turn(&net, own, past, (&legs, None), &mut budget.clone(), stop).err(),
                turns_at_end(&cut, own, near, &legs, &mut budget.clone(), stop).err(),
            ];
            for said in said {
                let right = match said {
                    Some(SurfaceError::Stopped) => stop.is_set(),
                    Some(SurfaceError::Exhausted(_)) => !stop.is_set(),
                    _ => false,
                };
                assert!(right, "{said:?}");
            }
        }
    }

    /// A cone's net, 286 degrees round, from `from` to 6 from its apex, continued half as far again
    /// past each side, past the apex to 3 beyond it and out to 9. The part past the apex is the other
    /// way from the axis: no angle is proved over both, so that side stops short of the apex, and the
    /// rest goes a turn round and out to 9. It stops a thousandth of its way there short, or where
    /// the row it ends in is still 4 of the net's accuracy long: a row shorter than that, and no
    /// point, is a side the health check names (`NearlySingular`). Where the face starts at the
    /// apex, a row there is one point.
    #[test]
    fn a_cone_s_net_stops_at_its_apex() {
        let axis = Frame::new(
            Point3::new(100.0, -20.0, 7.0),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let cone = Cone::new(axis, Length::from_mm(0.0), TAU / 8.0, Sense::Forward).unwrap();
        let turn = Surface::Cone(cone).domain().u.period().unwrap();
        for from in [1.0, 0.01, 1e-4, 0.0] {
            let fb = Extent2d::from_bounds(0.0, from, turn * 286.0 / 360.0, 6.0).unwrap();
            let s = Surface::Nurbs(Arc::new(cone.to_nurbs(&fb).unwrap()));
            let out = 0.5 * fb.x_interval().length();
            // a side at the apex is one point and is not asked for more
            let low = if from > 0.0 { -3.0 } else { from };
            let to = Extent2d::from_bounds(-out, low, fb.x_max() + out, 9.0).unwrap();
            let grown = extend(&s, to).unwrap().surface;
            let Surface::Nurbs(net) = &grown else {
                panic!("a net's continuation is a net");
            };
            let about = About {
                surface: &grown,
                net,
                axis: &axis,
                within: 1e-6,
            };
            let short = about.stopped(fb, to).unwrap();
            assert_eq!(short.y_max(), 9.0, "{from}");
            for u in [short.x_min(), 1.0, short.x_max()] {
                let up = axis.to_local(grown.point(Point2::new(u, short.y_min()))).z;
                // a thousandth of the way, and what the least row and the proof near the axis add
                assert!(up.abs() <= 1.1e-3 * from + 1e-5, "{from}: {up}");
            }
            let end = |u: f64| grown.point(Point2::new(u, short.y_min()));
            let [a, m, b] = [short.x_min(), short.x_interval().mid(), short.x_max()].map(end);
            let row = a.distance(m) + m.distance(b);
            assert!(from == 0.0 || row > 3e-6, "{from}: a side {row} long");
            let whole = about.turn(short, fb.mid(), 0.0).unwrap();
            let (lo, hi) = whole.range();
            // the net's distance off the cone, 1e-6, at 6 from the apex and more
            assert!((hi - lo - TAU).abs() < 1e-5, "{from}: {}", hi - lo);
        }
    }

    /// t2 1283Z: 60 degrees of a cone of 45 degrees, its apex row at one point 8e-7 off the axis, a
    /// quarter turn past the last generator: within 1e-6 of the cone, but its points beside the apex
    /// lie past that generator, 0.04 at 2e-5 up, twenty times the 1e-6 off the axis. The angles
    /// proved hold them, for that row as for one nearer the axis.
    #[test]
    fn a_row_near_the_axis_counts_in_the_angles_of_the_points_beside_it() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let axis = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let third = TAU / 6.0;
        for apart in [8e-7, 1e-7, 1e-9, 0.0] {
            let (ex, ey) = (-fmath::sin(third) * apart, fmath::cos(third) * apart);
            let (mut points, mut weights) = (Vec::new(), Vec::new());
            for (angle, w) in [
                (0.0, 1.0),
                (0.5 * third, fmath::cos(0.5 * third)),
                (third, 1.0),
            ] {
                points.push([ex, ey, 0.0]);
                points.push([
                    6.0 / w * fmath::cos(angle),
                    6.0 / w * fmath::sin(angle),
                    6.0,
                ]);
                weights.extend([w, w]);
            }
            let net = NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(3, 2, points).unwrap(),
                Some(Net::new(3, 2, weights).unwrap()),
            )
            .unwrap();
            let over = net.domain();
            let surface = Surface::Nurbs(Arc::new(net));
            let Surface::Nurbs(net) = &surface else {
                panic!("made a net");
            };
            let about = About {
                surface: &surface,
                net,
                axis: &axis,
                within: 1e-6,
            };
            // the angles from the last generator's at the top, 60 degrees
            let whole = about.turn(over, Point2::new(1.0, 1.0), third).unwrap();
            let (lo, hi) = whole.range();
            assert!(lo <= 0.0 && hi >= third, "{apart}: {lo} {hi}");
            let mut past = 0.0_f64;
            for u in [0.0, 0.3, 0.5, 0.9, 1.0] {
                for up in [1.5e-6, 2e-6, 5e-6, 2e-5, 1e-3, 1.0, 6.0] {
                    let p = axis.to_local(surface.point(Point2::new(u, up / 6.0)));
                    if fmath::hypot(p.x, p.y) <= about.within {
                        continue;
                    }
                    let angle = fmath::atan2(p.y, p.x);
                    assert!(lo <= angle && angle <= hi, "{apart}: {angle} at {u}, {up}");
                    past = past.max(angle - third);
                }
            }
            if apart > 5e-7 {
                assert!(past > 0.039, "{past}");
            }
            if apart < 1e-8 {
                assert!(hi - lo < third + 0.01, "{apart}: {lo} {hi}");
            }
        }
    }

    /// t2 1413L: the arc of radius 200 about (-197, 10) turned half way round an axis that leans by
    /// `lean` from z through (0, 0, 10), held against the same arc turned about z, read from the
    /// origin. The new centre is on the old axis, and the far end is still off by `40 lean` or so.
    #[test]
    fn an_axis_that_leans_through_a_far_point_of_the_old_one_is_no_match() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;

        let half = 0.5 * fmath::asin(0.1);
        let leaning = |lean: f64| {
            let axis = Vec3::new(-fmath::sin(lean), 0.0, fmath::cos(lean));
            let through = Vec3::new(0.0, 0.0, 10.0);
            let (mut points, mut weights) = (Vec::new(), Vec::new());
            let c = core::f64::consts::FRAC_1_SQRT_2;
            for (x, y, w) in [
                (1.0, 0.0, 1.0),
                (1.0, 1.0, c),
                (0.0, 1.0, 1.0),
                (-1.0, 1.0, c),
                (-1.0, 0.0, 1.0),
            ] {
                for (a, own) in [(-2.0 * half, 1.0), (-half, fmath::cos(half)), (0.0, 1.0)] {
                    let r = 200.0 / own;
                    let q = Vec3::new(-197.0 + r * fmath::cos(a), 0.0, r * fmath::sin(a));
                    let foot = axis * q.dot(axis);
                    let out = q - foot;
                    let p = through + foot + out * x + axis.cross(out) * y;
                    points.push([p.x, p.y, p.z]);
                    weights.push(w * own);
                }
            }
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 3, points).unwrap(),
                Some(Net::new(5, 3, weights).unwrap()),
            )
            .unwrap()
        };
        let upright = leaning(0.0);
        let read = NetRevolution {
            centre: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            meridian: upright.iso(ParamAxis::U, 0.0).unwrap(),
            turn: ParamAxis::U,
            gap: 0.0,
        };
        let at = Point3::new(-197.0, 0.0, 10.0);
        let frame = Frame::new(at, -Vec3::Y, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(200.0), Sense::Forward).unwrap();
        let within = Accuracy::new(Length::from_mm(1e-5)).unwrap();
        let held = |net: &NurbsSurface<3>| {
            on_the_turned_arc(net, (&read, 0.0, &circle), within, &mut |_| Some(()))
        };
        assert_eq!(held(&upright), Some(true));
        let leans = leaning(2.7e-7);
        let end = Surface::Nurbs(Arc::new(leans.clone())).point(Point2::new(2.0, 0.0));
        let off = (fmath::hypot(end.x.abs() + 197.0, end.z - 10.0) - 200.0).abs();
        assert!((off - 1.0638e-5).abs() < 1e-9, "{off}");
        assert_eq!(held(&leans), Some(false));
    }
}
