// Written for solidcorex. Apache-2.0.
//! How far a turned or extruded wall is read past its end, where the flat face it ends on moves
//! outward (issue 2987): one turned from another curve than an arc, or on the extrusion of a curve.
//!
//! The wall stays, so it goes on by its own definition: a turned ellipse along its ellipse
//! ([`scx_surface::extend`]). The replacement continues a net along its rows' end tangents, which is
//! right for a net, but is not what a net read for a definition stands for. So the net is read from the
//! definition already run on past the moved plane, and the replacement stays within it. A turned arc is
//! continued round its circle there (row `PF12664`) and isn't asked here.
//!
//! **Which end.** Only one whose row is an edge the wall shares with the moved face; both, where both lie on it. The
//! other end, or a side of a part turn, bounds nothing there and is left as it is, and so is an edge that leans
//! over the rows.
//!
//! **How far** is read from the rows across the generator before anything is moved: the wall's end
//! row stands nearer the new plane than the row before it and is short of it; the generator is run on
//! by the slope between the two, then by twice as much, until its end row is past the plane. Where it bends
//! back first, the place where it comes nearest is looked for: it may reach the plane there. It
//! goes on by [`MOST`] of its own range at most; what it does not reach is the replacement's to continue or
//! to refuse. The rows choose a length and prove nothing.
//!
//! A turned wall stops where its generator comes to the axis: past it the surface runs through
//! itself. A plane it has not come to by then cuts nothing of it: the face that moves there has
//! closed to nothing on the way, and is named. So is the edge of a wall that bends back short of the plane.

use std::sync::Arc;

use scx_brep::{Edge, EdgeId, Face};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Plane, Procedural, Surface};

/// The places across the generator a row is read at.
const ACROSS: u32 = 8;

/// The places along a stretch run on where the generator's side of the axis is read.
const ALONG: u32 = 16;

/// The most a generator is run on past an end, in its own range.
const MOST: f64 = 8.0;

/// The part of the face's range the slope at its end is read over.
const STEP: f64 = 1.0 / 64.0;

/// A wall read past its end.
pub(super) enum RunOn {
    /// It reaches the plane as it is, does not run toward it, or has no end on the moved face.
    AsItIs,
    /// The same definition over a longer generator.
    To(Arc<Procedural>),
    /// It comes to its axis before it comes to the plane.
    Closes,
    /// It bends back before it comes to the plane, from this edge.
    Misses(EdgeId),
}

/// A wall and the box of the face on it.
struct Wall {
    surface: Arc<Procedural>,
    over: Extent2d,
    /// Whether the generator runs along `u` (an extrusion's) and not along `v` (a revolution's).
    along_u: bool,
}

impl Wall {
    /// The generator's range over the face.
    fn range(&self) -> Extent1d {
        if self.along_u {
            self.over.x_interval()
        } else {
            self.over.y_interval()
        }
    }

    /// The least and the most height of the row at `t` over `plane`.
    fn row(&self, t: f64, plane: &Plane) -> (f64, f64) {
        let across = if self.along_u {
            self.over.y_interval()
        } else {
            self.over.x_interval()
        };
        let (z, o) = (plane.frame().z().as_vec(), plane.frame().origin());
        (0..=ACROSS)
            .map(|i| {
                let s = across.min() + across.length() * f64::from(i) / f64::from(ACROSS);
                let at = if self.along_u {
                    Point2::new(t, s)
                } else {
                    Point2::new(s, t)
                };
                (self.surface.point(at) - o).dot(z)
            })
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
                (lo.min(h), hi.max(h))
            })
    }

    /// Whether `edge` lies on the row at `t`, read at its two ends and its middle.
    fn has_row(&self, t: f64, edge: Edge<'_>, zone: f64) -> bool {
        let a = if self.along_u {
            Point2::new(t, self.over.y_interval().min())
        } else {
            Point2::new(self.over.x_interval().min(), t)
        };
        let a = self.surface.point(a);
        let on = |q: Point3| match self.surface.definition() {
            Definition::Revolution(r) => {
                let z = r.axis().as_vec();
                let place = |p: Point3| {
                    let w = p - r.origin();
                    let h = w.dot(z);
                    ((w - z * h).length(), h)
                };
                let ((ra, ha), (rq, hq)) = (place(a), place(q));
                (ra - rq).abs() <= zone && (ha - hq).abs() <= zone
            }
            Definition::Extrusion(e) => {
                let (w, d) = (q - a, e.along());
                (w - d * (w.dot(d) / d.dot(d))).length() <= zone
            }
            _ => false,
        };
        let ends = [edge.start().point(), edge.end().point()];
        ends.into_iter().all(on) && edge.middle().is_some_and(on)
    }

    /// Whether the generator, run on from `from` to `to`, comes to the axis on the way. Never for a wall
    /// that is not turned.
    fn meets_axis(&self, from: f64, to: f64) -> bool {
        let Definition::Revolution(r) = self.surface.definition() else {
            return false;
        };
        let u = self.over.x_interval().min();
        let radial = |t: f64| -> Vec3 {
            let w = self.surface.point(Point2::new(u, t)) - r.origin();
            let z = r.axis().as_vec();
            w - z * w.dot(z)
        };
        let out = radial(from);
        (1..=ALONG).any(|i| {
            let t = from + (to - from) * f64::from(i) / f64::from(ALONG);
            radial(t).dot(out) <= 0.0
        })
    }

    /// Whether the row at `t` lies all past `plane`, which the wall stands on the side `side` of.
    fn through(&self, t: f64, plane: &Plane, side: f64) -> bool {
        let (lo, hi) = self.row(t, plane);
        if side > 0.0 { hi < 0.0 } else { lo > 0.0 }
    }

    /// Whether the wall, run on from `from` to `to`, comes no nearer to `plane` from some place on.
    fn turns_back(&self, (from, to): (f64, f64), plane: &Plane, side: f64) -> bool {
        let mut last = f64::INFINITY;
        (0..=ALONG).any(|i| {
            let t = from + (to - from) * f64::from(i) / f64::from(ALONG);
            let (lo, hi) = self.row(t, plane);
            let short = if side > 0.0 { hi } else { -lo };
            let back = short >= last;
            last = short;
            back
        })
    }

    /// A place from `from` to `to` where the wall is through `plane`; `None` where there is none. Near the farthest
    /// place of an arc it is through only over a short stretch, so where no row read is, the least far from the
    /// plane is looked for between the two rows beside the least of those.
    fn reaches(&self, (from, to): (f64, f64), plane: &Plane, side: f64) -> Option<f64> {
        let place = |i: f64| from + (to - from) * i / f64::from(ALONG);
        let short = |t: f64| {
            let (lo, hi) = self.row(t, plane);
            if side > 0.0 { hi } else { -lo }
        };
        let (_, least) = (0..=ALONG)
            .map(|i| (short(place(i.into())), f64::from(i)))
            .min_by(|a, b| a.0.total_cmp(&b.0))?;
        let mut lo = place((least - 1.0).max(0.0));
        let mut hi = place((least + 1.0).min(ALONG.into()));
        for _ in 0..f64::MANTISSA_DIGITS {
            let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            let (at_p, at_q) = (short(p), short(q));
            let (t, at) = if at_p < at_q { (p, at_p) } else { (q, at_q) };
            if at < 0.0 {
                return Some(t);
            }
            if at_p < at_q {
                hi = q;
            } else {
                lo = p;
            }
        }
        None
    }

    /// The wall with its generator run on to `to`; `None` where its definition does not go there.
    fn run_to(&self, to: f64) -> Option<Self> {
        let range = self.range();
        let range = Extent1d::new(range.min().min(to), range.max().max(to))?;
        let (u, v) = (self.over.x_interval(), self.over.y_interval());
        let to = if self.along_u {
            Extent2d::from_intervals(range, v)
        } else {
            Extent2d::from_intervals(u, range)
        };
        let whole = Surface::Procedural(Arc::clone(&self.surface));
        let Surface::Procedural(surface) = scx_surface::extend(&whole, to).ok()?.surface else {
            return None;
        };
        Some(Self {
            surface,
            over: self.over,
            along_u: self.along_u,
        })
    }
}

/// The wall of `face`, on `p`, run on past each of its ends that is one of the edges `shared` with a face beside it
/// and short of `plane`, where that face has moved to. An edge within `zone` of the wall's end row is that end.
pub(super) fn onto(
    face: Face<'_>,
    p: &Arc<Procedural>,
    (plane, shared): (&Plane, &[Edge<'_>]),
    zone: f64,
) -> RunOn {
    let along_u = match p.definition() {
        Definition::Revolution(_) => false,
        Definition::Extrusion(_) => true,
        _ => return RunOn::AsItIs,
    };
    let Some(over) = face
        .uv_box()
        .map(|uv| scx_surface::one_period(face.surface(), uv))
    else {
        return RunOn::AsItIs;
    };
    let mut wall = Wall {
        surface: Arc::clone(p),
        over,
        along_u,
    };
    let range = wall.range();
    let length = range.length();
    let mut on = RunOn::AsItIs;
    for (end, way) in [(range.min(), -1.0), (range.max(), 1.0)] {
        let Some(edge) = shared.iter().find(|e| wall.has_row(end, **e, zone)) else {
            continue;
        };
        let (lo, hi) = wall.row(end, plane);
        let before = wall.row(end - way * STEP * length, plane);
        // the row's farthest place from the plane, on the side the wall stands on
        let (short, was) = if lo + hi > 0.0 {
            (hi, before.1)
        } else {
            (-lo, -before.0)
        };
        let gain = was - short;
        let side = if lo + hi > 0.0 { 1.0 } else { -1.0 };
        // it leads away from the plane, along it, or is through it already
        if !(gain > 0.0 && short > 0.0) {
            continue;
        }
        let most = MOST * length;
        let mut by = (1.25 * STEP * length * short / gain).clamp(STEP * length, most);
        let run = loop {
            let to = end + way * by;
            let Some(run) = wall.run_to(to) else {
                break None;
            };
            if run.meets_axis(end, to) {
                match short_of_axis(&wall, &run, (end, to), plane, side) {
                    Ok(run) => break run,
                    Err(Short::Closes) => return RunOn::Closes,
                    Err(Short::Misses) => return RunOn::Misses(edge.id()),
                }
            }
            if run.through(to, plane, side) {
                break Some(run);
            }
            if run.turns_back((end, to), plane, side) {
                match run.reaches((end, to), plane, side) {
                    Some(at) => break wall.run_to(at),
                    None => return RunOn::Misses(edge.id()),
                }
            }
            if by >= most {
                break None;
            }
            by = (2.0 * by).min(most);
        };
        if let Some(run) = run {
            on = RunOn::To(Arc::clone(&run.surface));
            wall = run;
        }
    }
    on
}

/// Why a wall run on to its axis is short of the plane.
enum Short {
    /// It comes to the axis first.
    Closes,
    /// It bends back first.
    Misses,
}

/// `run`, which is `wall` run on and comes to its axis between `end` and `to`: `wall` run on to a place
/// short of the axis that is through `plane`, or why there is none; no wall where the definition does not go there.
fn short_of_axis(
    wall: &Wall,
    run: &Wall,
    (end, to): (f64, f64),
    plane: &Plane,
    side: f64,
) -> Result<Option<Wall>, Short> {
    let (mut kept, mut lost) = (end, to);
    for _ in 0..f64::MANTISSA_DIGITS {
        let mid = 0.5 * (kept + lost);
        if run.meets_axis(end, mid) {
            lost = mid;
        } else if run.through(mid, plane, side) {
            return Ok(wall.run_to(mid));
        } else {
            kept = mid;
        }
    }
    if !run.turns_back((end, kept), plane, side) {
        return Err(Short::Closes);
    }
    let at = run.reaches((end, kept), plane, side);
    at.map(|at| wall.run_to(at)).ok_or(Short::Misses)
}
