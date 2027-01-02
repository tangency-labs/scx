// Written for solidcorex. Apache-2.0.
//! A surface of revolution with any section against a surface on its axis (row PF12005: a groove
//! of elliptic section turned round a bar): the pair meets in whole parallels, the circles about
//! the axis through the places where the two meridians meet.
//!
//! [`super::coaxial`] meets the kinds whose meridians are lines and circles. Here one surface at
//! least is a procedural revolution or a net proved one ([`net_revolution_proved`]), its meridian
//! any curve in a half-plane of the axis (an ellipse, a spline, a conic's piece), and the other is
//! one too, or a cylinder, cone, sphere or torus on that axis, or a plane square to it.
//!
//! **Why the meridians tell all.** A turn about the axis carries either surface onto itself, and
//! two points of the surfaces stand no nearer one another than their places `(rho, h)` in the
//! half-plane do. So the surfaces come within `d` of each other exactly where the meridians do,
//! and a meeting of the meridians is a whole circle on both. The pair is one of two plane curves,
//! which [`super::swept::pair`] proves for two extrusions already: every meeting, crossing or touch,
//! each once, or no answer. The meridians are given to it in coordinates taken from the axis, so
//! that far from the world's origin they keep the digits they have.
//!
//! **What is not exact** is added up in `w`, which widens every bound there: how far a net stands
//! from the revolution it is read as, how far the generator stands off one half-plane, how far the
//! second surface moves when it is put on the first one's axis (its offset there, and its tilt over
//! its reach), and the rounding. Past a quarter of the tolerance the pair falls through.
//!
//! Each circle is cut to the angles both extents reach about the axis, over either seam, and to a
//! quadric's or plane's own extent. It runs along `n_a x n_b` where the surfaces cross, right-handed
//! about the axis where they touch, and states how far it stands off either surface at most where
//! that is more than the rounding of its place. That is no bound on how far the true branch of the
//! section runs from it: at a touch, and where the surfaces cross at a small angle, that may be more.
//!
//! **A lens beside the resolution.** What `w` leaves open is decided neither way: two surfaces
//! whose axes are a hair apart have a lens deeper on one side of the axis than on the other. Two
//! meetings stay two where the lens is the resolution deep or more all the way round, are one touch
//! where it is thinner all the way round, and else the pair falls through ([`sections`]).
//!
//! **What it costs** is not on the caller's meter, as for every closed form, and is bounded by one
//! allowance of its own for the pair ([`ALLOWANCE`]), which every step pays from before it is taken:
//! a net read whole to prove it a revolution, and copied first where it turns along `v`; the plane
//! problem's spans, pairs and halvings; the distances and the proof each lens between two meetings
//! asks; and the places of the surface read for each circle, at every quarter or knot of the turn and
//! between them. Where it does not reach, the pair is the general method's, which charges the caller
//! and looks at its stop. The ceiling is one pair's: many pairs cost many times as much, and a caller
//! looks at its own stop between them, which is not seen inside one.
//!
//! `None` (the general method's, as before) for a generator in no half-plane of the axis, meridians
//! that meet on the axis or run together, an extent whose turn is not told (past the end of one that
//! does not repeat, or so many periods out that what is left of its ends is open by more than a quarter of the
//! tolerance on the circle), and
//! what the plane problem leaves undecided.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::Stop;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Definition, Surface, net_revolution_proved};

use super::clip::{Axes, Clip, Part, Raw, Shape};
use super::coaxial::{self, Form};
use super::swept::pair::{Section, Work, pass, sections};
use super::{Contact, Intersection};

/// What one pair may take, in the units of a budget.
const ALLOWANCE: u64 = 1 << 18;

/// The passes over a meridian's control points that are not one circle's: made or copied, its reach
/// and axis read, split, placed and measured.
const PASSES: u64 = 12;

/// The passes over a net to prove it a revolution, copied first where it turns along `v`.
const PROVED: u64 = 4;

/// The passes over a turn's marks: the window's steps, and the arc about either end, each in two
/// parts at most.
const WALKS: u64 = 6;

/// The rounding of a parameter relative to its size, in its own domain.
const STORED: f64 = 4.0 * f64::EPSILON;

/// The rounding of a coordinate relative to its size, for the few operations that place a
/// meridian's point in the half-plane.
const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// The share of the tolerance under which a circle's distance from the surfaces is its place's
/// rounding and not told, as in [`super::coaxial`].
const TOLD: f64 = 1.0 / 1024.0;

/// A surface of the pair with a section of its own.
struct Turned<'a> {
    surface: &'a Surface,
    /// A point of the axis and its unit direction.
    centre: Point3,
    axis: Vec3,
    /// The meridian in space, in the parameter that does not turn.
    meridian: NurbsCurve<3>,
    /// That parameter's window, from where it starts in its own domain, and its period where it has
    /// one.
    window: [f64; 2],
    period: Option<f64>,
    /// The parameter that turns, and what of the turn the extent holds.
    turn: ParamAxis,
    held: Held,
    /// How far the surface stands from the revolution of the meridian.
    gap: f64,
    /// The farthest it reaches from its point of the axis.
    reach: f64,
    /// The pair's tolerance.
    tol: f64,
}

impl<'a> Turned<'a> {
    /// `s` over `e`, `None` where it is no revolution by its definition or its net, or where `e` is
    /// not carried into its own domain or `work` does not reach.
    fn of(s: &'a Surface, e: &Extent2d, tol: f64, work: &mut Work<'_>) -> Option<Self> {
        let (u, v) = ([e.min().x, e.max().x], [e.min().y, e.max().y]);
        match s {
            Surface::Procedural(p) => {
                let Definition::Revolution(r) = p.definition() else {
                    return None;
                };
                work.pay(PASSES * pass(r.generator_points()) + WALKS)?;
                // The turn is the pin's quarter-arc parameter: a quarter turn each quarter.
                let held = Held::of(u, &[0.0, 0.25, 0.5, 0.75, 1.0], p.domain().u.period())?;
                let meridian = r.generator_nurbs()?;
                Some(Self {
                    surface: s,
                    centre: r.origin(),
                    axis: r.axis().as_vec(),
                    held,
                    window: own_window(v, &meridian, p.domain().v.period())?,
                    reach: reach(&meridian, r.origin()),
                    meridian,
                    period: p.domain().v.period(),
                    tol,
                    turn: ParamAxis::U,
                    gap: 0.0,
                })
            }
            Surface::Nurbs(n) => {
                work.pay((PROVED + PASSES) * pass(n.points().points().len()))?;
                let r = net_revolution_proved(n)?;
                let (turn, window, across) = match r.turn {
                    ParamAxis::U => (u, v, ParamAxis::V),
                    ParamAxis::V => (v, u, ParamAxis::U),
                };
                // Each rational quadratic piece turns by less than a half.
                let marks = n.knot_vector(r.turn).knots();
                work.pay(WALKS * pass(marks.len()))?;
                let held = Held::of(turn, marks, n.period(r.turn))?;
                Some(Self {
                    surface: s,
                    centre: r.centre,
                    axis: r.axis,
                    held,
                    window: own_window(window, &r.meridian, n.period(across))?,
                    reach: reach(&r.meridian, r.centre),
                    meridian: r.meridian,
                    period: n.period(across),
                    tol,
                    turn: r.turn,
                    gap: r.gap,
                })
            }
            _ => None,
        }
    }

    fn uv(&self, t: f64, p: f64) -> Point2 {
        match self.turn {
            ParamAxis::U => Point2::new(t, p),
            ParamAxis::V => Point2::new(p, t),
        }
    }

    /// The surface's normal at the meridian's `p`, read from inside the window, along the way out
    /// from the axis and along `z`.
    fn normal(&self, p: f64, on: &Axes) -> Option<[f64; 2]> {
        // `p` is in the generator's own domain, whichever period of it the window is over.
        let [_, end] = self.window;
        let turns = self.period.map_or(0.0, |l| l * ((end - p) / l).round());
        let last = p + turns >= end - STORED * (end.abs() + p.abs());
        let (lo, hi) = self.meridian.knot_vector().ends();
        let (side, p) = match last {
            true if p <= lo && self.period.is_some() => (Approach::Below, hi),
            true => (Approach::Below, p),
            false => (Approach::Above, p),
        };
        let sides = match self.turn {
            ParamAxis::U => [Approach::Above, side],
            ParamAxis::V => [side, Approach::Above],
        };
        let at = self.uv(*self.held.steps.first()?, p);
        let n = self.surface.normal(at, sides)?.as_vec();
        Some(seen(on, self.surface.point(at), n))
    }

    /// The angles about `on` the extent reaches on the parallel of `p`: from where the window
    /// starts, all the way round where it holds a whole turn, else step by step to where it ends.
    /// `None` where the steps do not all go one way round, or are not told to be less than a half
    /// turn, or do not come to a whole turn where the window holds one, and where an end of the
    /// window is not told to a quarter of the tolerance on the circle: all the arc it may lie on is
    /// gone along, knot by knot, for a span may turn by a quarter however short it is, and two places
    /// near one another may have most of the turn between them.
    ///
    /// `rho` is the meridian's distance from the axis there. A place of the surface stands within `w` of
    /// the circle of that radius about `on` (the axes, the net and the rounding: what the meridians
    /// were met with), and so anywhere between two that are read.
    // perf: a surface point at each quarter or knot the window holds and between them, for each
    // circle; not on the caller's meter (module docs).
    fn angles(
        &self,
        p: f64,
        on: &Axes,
        [rho, w]: [f64; 2],
        work: &mut Work<'_>,
    ) -> Option<[f64; 2]> {
        // Of a circle no larger the angles tell nothing.
        let wide = rho >= 8.0 * w;
        if !wide {
            return None;
        }
        // Two places are seen under an angle this much off the turn's own between them at most: `w`
        // each, from as near as `rho - w`, and the arc for its sine.
        let lean = 4.0 * w / rho;
        // An angle rounds as its place does, over its distance from the axis.
        let stored = ROUNDING * (self.centre.to_vec().length() + self.reach);
        // Where it starts, how far it goes on and back, and how loosely that is told.
        let mut along = |steps: &[f64]| -> Option<(f64, [f64; 2], f64)> {
            work.pay(steps.len() as u64)?;
            let mut at = steps.iter().map(|&t| {
                let [x, y, _] = on.local(self.surface.point(self.uv(t, p)));
                (fmath::atan2(y, x), stored / fmath::hypot(x, y))
            });
            let (first, mut loose) = at.next()?;
            let (mut last, mut ahead, mut back) = (first, 0.0_f64, 0.0_f64);
            for (a, by) in at {
                let step = wrap_angle(a - last);
                loose += 2.0 * by;
                if step.is_nan() || step.abs() >= PI - loose - lean {
                    return None;
                }
                (ahead, back) = (ahead + step.max(0.0), back + (-step).max(0.0));
                last = a;
            }
            Some((first, [ahead, back], loose))
        };
        for arc in self.held.open.as_ref()? {
            let (_, [ahead, back], loose) = along(arc)?;
            // The surface's own turn between the arc's ends is the angle seen with its rounding and
            // lean, on a radius of `rho + w` at most; and either place stands `w` off that circle.
            // A whole turn ends nowhere: where it starts cuts nothing off its circle, so what the place
            // stands off the circle is not asked of it, only that the start is told.
            let (lean, stands) = if self.held.whole {
                (0.0, 0.0)
            } else {
                (lean, 2.0 * w)
            };
            let far = (ahead + back + loose + lean) * (rho + w) + stands;
            let told = far * (1.0 + ROUNDING) <= 0.25 * self.tol;
            if !told {
                return None;
            }
        }
        let (first, [ahead, back], loose) = along(&self.held.steps)?;
        let turned = ahead - back;
        if ahead.min(back) > loose || turned.abs() > TAU + loose {
            return None;
        }
        if self.held.whole {
            return (turned.abs() >= TAU - loose).then_some([first, first + TAU]);
        }
        Some([first.min(first + turned), first.max(first + turned)])
    }
}

/// The farthest `meridian` reaches from the point `o` of its axis.
fn reach(meridian: &NurbsCurve<3>, o: Point3) -> f64 {
    let far = |&p: &[f64; 3]| (Point3::from_array(p) - o).length();
    meridian.points().iter().map(far).fold(0.0, f64::max)
}

/// A window carried back to the own domain of a parameter that repeats.
struct Carried {
    /// Its ends there, the second after the seam where `over`, and how far off each may be.
    ends: [(f64, f64); 2],
    over: bool,
    /// Whether it is as long as the period.
    whole: bool,
}

/// `[t0, t1]` in the domain `[lo, hi]` of a parameter with the period `l`. `t0`, `t1` and `l` are
/// taken as the numbers they are: the window is whole by its own width alone, and what is left of an
/// end when the periods are taken off it is that end's exact remainder, or its error is told. A knot
/// span may be as short as a rounding far out and still hold a quarter of a circle.
fn carried([t0, t1]: [f64; 2], [lo, hi]: [f64; 2], l: f64) -> Option<Carried> {
    let (width, under) = two_sum(t1, -t0);
    if !(width > 0.0 && width.is_finite() && l > 0.0) {
        return None;
    }
    let whole = width > l || (width.to_bits() == l.to_bits() && under >= 0.0);
    // The domain's length and the period may be two numbers, a rounding apart: told each time round.
    let (length, rest) = two_sum(hi, -lo);
    let uneven = (length - l).abs() + rest.abs();
    let own = |t: f64| -> Option<(f64, f64, f64)> {
        let mut k = ((t - lo) / l).floor();
        let mut past = false;
        // a quotient that rounds onto a whole number names the turn beside
        for _ in 0..4 {
            let (whole_turns, low) = two_prod(k, l);
            let (r, e0) = two_sum(t, -whole_turns);
            let (r, e1) = two_sum(r, -low);
            // (more than the sum, by its own rounding; none for an exact remainder)
            let off = (e0.abs() + e1.abs() + k.abs() * uneven) * (1.0 + 4.0 * f64::EPSILON);
            if r >= hi {
                past = true;
                k += 1.0;
            } else if r >= lo {
                return Some((k, r, off));
            } else if past {
                // Before this turn's start, and in the turn before it rounds to the end: a hair
                // short of the seam, so on it, by what is short.
                return Some((k, lo, (lo - r) + off));
            } else {
                k -= 1.0;
            }
        }
        None
    };
    let (k0, from, off) = own(t0)?;
    let start = (from, off);
    if whole {
        return Some(Carried {
            ends: [start, start],
            over: true,
            whole,
        });
    }
    let (k1, to, off) = own(t1)?;
    // how many seams it passes, a whole number
    let turns = k1 - k0;
    let next = (turns - 1.0).abs() < 0.5;
    if next && to <= lo {
        return Some(Carried {
            ends: [start, (hi, off)],
            over: false,
            whole,
        });
    }
    let over = next;
    let ordered = if over {
        to < from
    } else {
        turns == 0.0 && to > from
    };
    ordered.then_some(Carried {
        ends: [start, (to, off)],
        over,
        whole,
    })
}

/// The window of a meridian, carried back so that it starts in the meridian's own domain; it may run
/// on into the next copy. `None` where it leaves a domain with no period, or the periods taken off
/// leave more open than a parameter's rounding there.
fn own_window(window: [f64; 2], c: &NurbsCurve<3>, period: Option<f64>) -> Option<[f64; 2]> {
    let Some(l) = period else {
        return Some(window);
    };
    let (lo, hi) = c.knot_vector().ends();
    let carried = carried(window, [lo, hi], l)?;
    let [(from, o0), (to, o1)] = carried.ends;
    let slack = STORED * (lo.abs() + hi.abs());
    let to = match (carried.whole, carried.over) {
        (true, _) => from + l,
        (false, true) => hi + (to - lo),
        (false, false) => to,
    };
    (o0.max(o1) <= slack).then_some([from, to])
}

/// What a window holds of a turn.
struct Held {
    /// The places in the turn's own domain its angle is read at, in order: the window's start, the
    /// marks it passes, the middles between, and its end; over the seam where it runs over it.
    steps: Vec<f64>,
    /// Whether it holds a whole turn.
    whole: bool,
    /// The arc each end that is not told exactly may lie on ([`about`]), read for every circle;
    /// `None` where one may be a whole turn.
    open: Option<Vec<Vec<f64>>>,
}

impl Held {
    /// What `[t0, t1]` holds of a turn whose domain runs over `marks`, from the first to the last,
    /// less than a half turn from each to the next, again and again where it has the `period`. The
    /// window may be whole periods off the domain: it is carried back to where it starts there.
    /// `None` for no window, and for one that leaves a domain with no period.
    fn of([t0, t1]: [f64; 2], marks: &[f64], period: Option<f64>) -> Option<Self> {
        let (&lo, &hi) = marks.first().zip(marks.last())?;
        let over = |ends: [f64; 2]| through(ends, marks.iter().copied());
        let Some(l) = period else {
            return (t1 > t0 && t0 >= lo && t1 <= hi).then(|| Self {
                steps: over([t0, t1]),
                whole: false,
                open: Some(Vec::new()),
            });
        };
        let carried = carried([t0, t1], [lo, hi], l)?;
        let [start, end] = carried.ends;
        let ((from, _), (to, _)) = (start, end);
        // (a whole window is held by its start alone)
        let ends = [Some(start), (!carried.whole).then_some(end)];
        let loose = ends.into_iter().flatten().filter(|(_, by)| *by != 0.0);
        let open = loose.map(|(t, by)| about(marks, t, by)).collect();
        let steps = if carried.over {
            // the seam once, as the end of the first part
            let mut steps = over([from, hi]);
            if to > lo {
                steps.extend(over([lo, to]).into_iter().skip(1));
            }
            steps
        } else {
            over([from, to])
        };
        Some(Self {
            steps,
            whole: carried.whole,
            open,
        })
    }
}

/// The places from `by` before the end `t` of a turn that repeats over `marks` to `by` after it,
/// rounded outward, with the marks between and the middles, over the seam where that lies between.
/// `None` where they are a whole turn or more: nothing of the end is told then.
fn about(marks: &[f64], t: f64, by: f64) -> Option<Vec<f64>> {
    let (&lo, &hi) = marks.first().zip(marks.last())?;
    let (a, b) = ((t - by).next_down(), (t + by).next_up());
    let part = |a: f64, b: f64| through([a, b], marks.iter().copied());
    let short = (b - a).next_up() < (hi - lo).next_down();
    if !short || (a < lo && b > hi) {
        return None;
    }
    let (before, after) = if a < lo {
        (part((hi - (lo - a)).next_down().max(lo), hi), part(lo, b))
    } else if b > hi {
        (part(a, hi), part(lo, (lo + (b - hi)).next_up().min(hi)))
    } else {
        return Some(part(a, b));
    };
    // the seam once
    Some(
        before
            .into_iter()
            .chain(after.into_iter().skip(1))
            .collect(),
    )
}

/// The window `[t0, t1]` with the marks inside it, given in order, and the middles between.
fn through([t0, t1]: [f64; 2], marks: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut out = vec![t0];
    let mut last = t0;
    for t in marks.filter(|&t| t < t1).chain([t1]) {
        if t > last {
            out.extend([0.5 * (last + t), t]);
            last = t;
        }
    }
    out
}

/// The vector `n` at the point `p` along the way out from the axis of `on`, and along the axis.
fn seen(on: &Axes, p: Point3, n: Vec3) -> [f64; 2] {
    let [x, y, _] = on.local(p);
    let [a, b, c] = on.local_vec(n);
    let rho = fmath::hypot(x, y);
    [(a * x + b * y) / rho, c]
}

/// One of the pair.
enum Member<'a> {
    /// A revolution with a section of its own.
    Turned(Box<Turned<'a>>),
    /// A cylinder, cone, sphere or torus.
    Round(coaxial::Revolution, Part<'a>),
    /// A plane: a point of it and its unit normal.
    Flat(Point3, Vec3, Part<'a>),
}

/// A member's meridian on the pair's axis, and how far the member stands off its turn about it.
struct Placed {
    section: Section,
    off: f64,
}

impl<'a> Member<'a> {
    fn of(s: &'a Surface, e: &Extent2d, tol: f64, work: &mut Work<'_>) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Flat(p.frame().origin(), *p.frame().z(), Part::plane(p, e)),
            Surface::Procedural(_) | Surface::Nurbs(_) => {
                Self::Turned(Box::new(Turned::of(s, e, tol, work)?))
            }
            _ => Self::Round(coaxial::Revolution::of(s, e)?, Part::of(s, e)?),
        })
    }

    /// The axis it stands on alone; a sphere and a plane have none of their own.
    fn axes(&self) -> Option<Axes> {
        match self {
            // The circles start where the surface's own turn does, on its seam.
            Self::Turned(t) => {
                let out = |&p: &[f64; 3]| {
                    let d = Point3::from_array(p) - t.centre;
                    d - t.axis * d.dot(t.axis)
                };
                let radial = t.meridian.points().iter().map(out);
                let x = radial.max_by(|p, q| p.length().total_cmp(&q.length()))?;
                let f = Frame::new(t.centre, t.axis, x)?;
                Some(Axes::new(&f, Sense::Forward))
            }
            Self::Round(r, _) if !matches!(r.form, Form::Sphere { .. }) => Some(r.axes),
            _ => None,
        }
    }

    /// The farthest it reaches from its own point of the axis; none for a plane.
    fn reach(&self) -> f64 {
        match self {
            Self::Turned(t) => t.reach,
            Self::Round(r, _) => r.reach,
            Self::Flat(..) => 0.0,
        }
    }

    /// Its meridian on `on`, a plane's out to `far` from the axis; `None` where it does not stand on
    /// that axis by a direction or its generator lies in no half-plane of it.
    fn placed(&self, on: &Axes, far: f64) -> Option<Placed> {
        let whole = |curve: NurbsCurve<3>, off: f64| {
            let (lo, hi) = curve.knot_vector().ends();
            Placed {
                section: Section {
                    curve,
                    window: [lo, hi],
                    period: None,
                },
                off,
            }
        };
        match self {
            Self::Flat(o, n, _) => {
                let along = n.dot(on.z);
                if along.abs() < 0.5 {
                    return None;
                }
                let h = (*o - on.o).dot(*n) / along;
                let lean = far * n.cross(on.z).length() / along.abs();
                let line = straight([0.0, h], [far, h])?;
                Some(whole(line, lean))
            }
            Self::Round(r, _) => {
                let ball = matches!(r.form, Form::Sphere { .. });
                let (h, off) = coaxial::on_axis(on, r.axes.o);
                let along = r.axes.z.dot(on.z);
                if !ball && along.abs() < 0.5 {
                    return None;
                }
                let dir = along.signum();
                let tilt = (r.axes.z - on.z * dir).length();
                let own = tilt == 0.0;
                let up = |[rho, v]: [f64; 2]| [rho, h + dir * v];
                let [v0, v1] = r.along;
                let curve = match r.form {
                    Form::Cylinder { r } => straight(up([r, v0]), up([r, v1]))?,
                    Form::Cone { r, k } => {
                        // A wall ends at its apex.
                        let (a, b) = (r + k * v0, r + k * v1);
                        let apex = [0.0, -r / k];
                        let end = |rho: f64, v: f64| if rho < 0.0 { apex } else { [rho, v] };
                        straight(up(end(a, v0)), up(end(b, v1)))?
                    }
                    Form::Sphere { r } => {
                        // Its latitudes are the axis's only where that is its own.
                        let [a, b] = if own {
                            [v0.max(-FRAC_PI_2), v1.min(FRAC_PI_2)]
                        } else {
                            [-FRAC_PI_2, FRAC_PI_2]
                        };
                        arc([0.0, 0.0], r, [a, b], up)?
                    }
                    Form::Torus { big, small } => arc([big, 0.0], small, [v0, v1], up)?,
                };
                let lean = if ball { 0.0 } else { tilt * r.reach };
                Some(whole(curve, off + lean))
            }
            Self::Turned(t) => {
                let along = t.axis.dot(on.z);
                if along.abs() < 0.5
                    || t.meridian
                        .weights()
                        .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
                {
                    return None;
                }
                let (h, off) = coaxial::on_axis(on, t.centre);
                let dir = along.signum();
                let tilt = (t.axis - on.z * dir).length();
                // About its own axis: what the generator leaves of one half-plane is no lean.
                let split = |&p: &[f64; 3]| {
                    let d = Point3::from_array(p) - t.centre;
                    let v = d.dot(t.axis);
                    (d - t.axis * v, v)
                };
                let parts: Vec<(Vec3, f64)> = t.meridian.points().iter().map(split).collect();
                let out = parts
                    .iter()
                    .map(|(r, _)| *r)
                    .max_by(|p, q| p.length().total_cmp(&q.length()))?;
                let g = out.normalized()?.as_vec();
                let across = t.axis.cross(g);
                let mut aside = 0.0_f64;
                let mut points = Vec::with_capacity(parts.len());
                for (r, v) in parts {
                    let rho = r.dot(g);
                    aside = aside.max(r.dot(across).abs()).max(-rho);
                    points.push([rho, h + dir * v, 0.0]);
                }
                let curve = NurbsCurve::new(
                    t.meridian.knot_vector().clone(),
                    points,
                    t.meridian.weights().map(<[f64]>::to_vec),
                )
                .ok()?;
                Some(Placed {
                    section: Section {
                        curve,
                        window: t.window,
                        period: t.period,
                    },
                    off: t.gap + aside + off + tilt * t.reach,
                })
            }
        }
    }

    /// Its normal at the place `q` of the half-plane, its meridian's `p`, along the way out from the
    /// axis and along the axis.
    fn normal(&self, on: &Axes, q: [f64; 2], p: f64) -> Option<[f64; 2]> {
        match self {
            Self::Turned(t) => t.normal(p, on),
            Self::Round(_, part) | Self::Flat(_, _, part) => {
                let at = on.point([q[0], 0.0, q[1]]);
                Some(seen(on, at, part.normal(at)?))
            }
        }
    }

    /// Its extent, as a clip takes it, at its meridian's `p`, a place `rho` from the axis that is read
    /// `w` off at most.
    fn part(&self, on: &Axes, p: f64, [rho, w]: [f64; 2], work: &mut Work<'_>) -> Option<Part<'a>> {
        Some(match self {
            Self::Turned(t) => Part::turn(*on, t.angles(p, on, [rho, w], work)?),
            Self::Round(_, part) | Self::Flat(_, _, part) => *part,
        })
    }

    /// The size of the numbers its place is stored in.
    fn stored(&self) -> f64 {
        let o = match self {
            Self::Turned(t) => t.centre,
            Self::Round(r, _) => r.axes.o,
            Self::Flat(o, ..) => *o,
        };
        o.to_vec().length() + self.reach()
    }
}

/// The segment from `p` to `q` of the half-plane.
fn straight(p: [f64; 2], q: [f64; 2]) -> Option<NurbsCurve<3>> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let flat = |[x, y]: [f64; 2]| [x, y, 0.0];
    NurbsCurve::new(knots, vec![flat(p), flat(q)], None).ok()
}

/// The arc of radius `r` about `c` between two angles from the way out, in rational quadratic pieces
/// of a quarter turn at most, each point put in its place by `up`.
fn arc(
    c: [f64; 2],
    r: f64,
    [t0, t1]: [f64; 2],
    up: impl Fn([f64; 2]) -> [f64; 2],
) -> Option<NurbsCurve<3>> {
    let turn = t1 - t0;
    let whole = turn > 0.0 && turn <= TAU * (1.0 + 4.0 * f64::EPSILON);
    let pieces = if whole {
        (1..=4_u32).find(|&k| turn <= f64::from(k) * FRAC_PI_2 * (1.0 + 4.0 * f64::EPSILON))?
    } else {
        return None;
    };
    let half = 0.5 * turn / f64::from(pieces);
    let wide = fmath::cos(half);
    let (mut points, mut weights, mut knots) = (Vec::new(), Vec::new(), vec![0.0; 3]);
    for i in 0..=2 * pieces {
        let (sn, cs) = fmath::sin_cos(t0 + half * f64::from(i));
        let (rho, w) = if i % 2 == 0 {
            (r, 1.0)
        } else {
            (r / wide, wide)
        };
        let [x, y] = up([c[0] + rho * cs, c[1] + rho * sn]);
        points.push([x, y, 0.0]);
        weights.push(w);
        if i % 2 == 0 && i > 0 {
            let at = f64::from(i / 2) / f64::from(pieces);
            knots.extend([at, at]);
        }
    }
    knots.push(1.0);
    let knots = KnotVector::new(2, knots).ok()?;
    NurbsCurve::new(knots, points, Some(weights)).ok()
}

/// Where `a` over `ae` and `b` over `be` meet, one of them at least a revolution with a section of
/// its own and both on one axis (module docs). `None` falls through to the general method.
pub(super) fn meet(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
    zone: f64,
) -> Option<Intersection> {
    let stop = Stop::new();
    meet_within(
        (a, ae),
        (b, be),
        tol,
        zone,
        &mut Work::new(ALLOWANCE, &stop),
    )
}

/// [`meet`] with what `work` has left.
// perf: a definition match, or one pass over a net of degree 2 one way, per pair that no closed form
// before this one took; the plane problem where both stand on one axis.
fn meet_within(
    (a, ae): (&Surface, &Extent2d),
    (b, be): (&Surface, &Extent2d),
    tol: f64,
    zone: f64,
    work: &mut Work<'_>,
) -> Option<Intersection> {
    let general = |s: &Surface| matches!(s, Surface::Procedural(_) | Surface::Nurbs(_));
    if !general(a) && !general(b) {
        return None;
    }
    let (ma, mb) = (Member::of(a, ae, tol, work)?, Member::of(b, be, tol, work)?);
    // A kind's own axis and frame before those of a section's turn.
    let on = [&ma, &mb]
        .into_iter()
        .filter(|m| matches!(m, Member::Round(..)))
        .chain([&ma, &mb])
        .find_map(Member::axes)?;
    // A plane is asked as far out as the other reaches, and past it by the tolerance.
    let far = ma.reach().max(mb.reach()) + tol;
    let (pa, pb) = (ma.placed(&on, far)?, mb.placed(&on, far)?);
    let size = |s: &Section| {
        let most = |m: f64, x: &f64| m.max(x.abs());
        s.curve.points().iter().flatten().fold(0.0_f64, most)
    };
    let w = pa.off
        + pb.off
        + ROUNDING * (ma.stored() + mb.stored() + size(&pa.section) + size(&pb.section));
    let met = sections([pa.section, pb.section], w, tol, zone, work)?;
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    for m in met {
        // its normals and its clip
        work.pay(4)?;
        let [p, q] = m.points;
        // A touch across a gap not proved less than the resolution: whether it is one is not told
        // (what stands exactly the resolution apart stays apart).
        if m.contact == Contact::Tangent && (p - q).length() + w >= zone {
            return None;
        }
        let mut at = [0.5 * (p.x + q.x), 0.5 * (p.y + q.y)];
        // Where they cross, a cylinder's radius and a plane's height are the circle's own; where they
        // touch, it runs half-way between the two.
        let own = [(&ma, p), (&mb, q)];
        for (member, x) in own
            .into_iter()
            .filter(|_| m.contact == Contact::Transversal)
        {
            match member {
                Member::Round(r, _) if matches!(r.form, Form::Cylinder { .. }) => at[0] = x.x,
                Member::Flat(..) => at[1] = x.y,
                _ => {}
            }
        }
        let [rho, h] = at;
        // On the axis no circle is left, and the normals there tell nothing.
        if rho <= tol {
            return None;
        }
        let [s, t] = m.at;
        // Along `n_a x n_b`: `turn = z x out`, `out x z = -turn`.
        let back = m.contact == Contact::Transversal && {
            let (na, nb) = (ma.normal(&on, at, s)?, mb.normal(&on, at, t)?);
            let along = na[1] * nb[0] - na[0] * nb[1];
            if along.is_nan() || along == 0.0 {
                return None;
            }
            along < 0.0
        };
        let shape = Shape::Conic {
            c: on.o + on.z * h,
            a: on.x * rho,
            b: if back { on.y * -rho } else { on.y * rho },
            circle: true,
        };
        // The turn has no normal, so the clip leaves the sense given here.
        let part_a = ma.part(&on, s, [p.x, w], work)?;
        let part_b = mb.part(&on, t, [q.x, w], work)?;
        let clip = Clip::new(part_a, part_b, tol);
        let first = curves.len();
        clip.clip(vec![Raw::new(shape, m.contact)], &mut curves, &mut points)?;
        let stand = (p - q).length() + w;
        // Of the circle from the surfaces alone: where they touch within the resolution, or cross at
        // a small angle, their true branches may run farther off.
        if stand > TOLD * tol {
            let stand = Length::from_mm(stand);
            for c in curves.iter_mut().skip(first) {
                c.near = stand;
                c.on_surfaces = Some(stand);
            }
        }
    }
    Some(Intersection::pieces(curves, points))
}

#[cfg(test)]
mod tests;
