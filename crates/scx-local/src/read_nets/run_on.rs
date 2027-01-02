// Written for solidcorex. Apache-2.0.
//! How far a turned or extruded wall is read past its end, where the flat face it ends on moves
//! outward (issue 2987): one turned from a conic other than an arc, or on the extrusion of a conic.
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
//! row stands nearer the new plane than the row before it and is short of it. The generator is run on
//! by the slope between the two, then by twice as much. Each stretch is read from
//! the end on, and the first thing that happens on it counts: a row past the plane (a later crossing is another one),
//! the place where the wall bends back, or the axis. Just before either of these the wall may still reach the plane, so
//! the place where it comes nearest is looked for. The rows choose a length and prove nothing. A spline run on is compared with
//! the conic it is, all the way ([`Conic::holds`]), and goes no farther than the two are one.
//!
//! **Where it ends first** the move is refused ([`Ends`]), with the farthest the wall's own curve reaches: past its
//! axis a turned wall runs through itself, and past the place where it bends back it has nothing on the plane. A
//! definition that does not go on at all leaves the wall as it is.

use std::sync::Arc;

use scx_brep::{Edge, Face};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Plane, Procedural, Surface};

use super::conic::Conic;
use crate::WallEnd;

/// The places across the generator a row is read at.
const ACROSS: u32 = 8;

/// The places along a stretch run on that are read.
const ALONG: u32 = 64;

/// The most a generator is run on past an end, in its own range, so that the doubling ends.
const MOST: f64 = 1_073_741_824.0;

/// The part of the face's range the slope at its end is read over.
const STEP: f64 = 1.0 / 64.0;

/// A wall read past its end.
pub(super) enum RunOn {
    /// It reaches the plane as it is, does not run toward it, or has no end on the moved face.
    AsItIs,
    /// The same definition over a longer generator.
    To(Arc<Procedural>),
    /// It ends before it comes to the plane.
    Ends(Ends),
}

/// Why a wall run on does not come to the plane, and how far short of it the wall's farthest row is.
pub(super) struct Ends {
    pub(super) at: WallEnd,
    pub(super) short: f64,
}

/// A wall and the box of the face on it.
struct Wall {
    surface: Arc<Procedural>,
    over: Extent2d,
    /// Whether the generator runs along `u` (an extrusion's) and not along `v` (a revolution's).
    along_u: bool,
    conic: Conic,
    zone: f64,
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

    /// Whether the generator stands at `t` on the axis or on its other side, as told from its place at `from`. Never for
    /// a wall that is not turned.
    fn past_axis(&self, from: f64, t: f64) -> bool {
        let Definition::Revolution(r) = self.surface.definition() else {
            return false;
        };
        let u = self.over.x_interval().min();
        let radial = |t: f64| -> Vec3 {
            let w = self.surface.point(Point2::new(u, t)) - r.origin();
            let z = r.axis().as_vec();
            w - z * w.dot(z)
        };
        radial(t).dot(radial(from)) <= 0.0
    }

    /// How far the row at `t` is short of lying all past `plane`, which the wall stands on the side `side` of; below 0
    /// past it.
    fn short(&self, t: f64, plane: &Plane, side: f64) -> f64 {
        let (lo, hi) = self.row(t, plane);
        if side > 0.0 { hi } else { -lo }
    }

    /// The place from `lo` to `hi` where the wall comes nearest to `plane`, or past it, and how far short it is there.
    fn nearest(&self, (mut lo, mut hi): (f64, f64), plane: &Plane, side: f64) -> (f64, f64) {
        let at = |t: f64| (t, self.short(t, plane, side));
        let mut best = [at(lo), at(hi)]
            .into_iter()
            .fold((lo, f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a });
        for _ in 0..f64::MANTISSA_DIGITS {
            let (p, q) = (at(lo + (hi - lo) / 3.0), at(hi - (hi - lo) / 3.0));
            if p.1 < q.1 {
                hi = q.0;
            } else {
                lo = p.0;
            }
            for x in [p, q] {
                if x.1 < best.1 {
                    best = x;
                }
            }
        }
        best
    }

    /// What this wall, run on from `from` to `to`, comes to first. A row less than `zone` short of the nearest one is that
    /// one.
    fn first(&self, (from, to): (f64, f64), (plane, side): (&Plane, f64), zone: f64) -> First {
        let place = |i: u32| from + (to - from) * f64::from(i) / f64::from(ALONG);
        let mut last = self.short(from, plane, side);
        for i in 1..=ALONG {
            let (before, was, mut t) = (place(i.max(2) - 2), place(i - 1), place(i));
            let axis = self.past_axis(from, t);
            if axis {
                // the last place short of the axis
                let mut lost = t;
                t = was;
                for _ in 0..f64::MANTISSA_DIGITS {
                    let mid = 0.5 * (t + lost);
                    if self.past_axis(from, mid) {
                        lost = mid;
                    } else {
                        t = mid;
                    }
                }
            }
            let short = self.short(t, plane, side);
            if short >= last || axis {
                let (at, least) = self.nearest((before, t), plane, side);
                if least >= 0.0 {
                    // an ellipse comes to the axis level, so that rounding alone may put its nearest row before it
                    let at = if axis && short - least <= zone {
                        WallEnd::Axis
                    } else {
                        WallEnd::BendsBack
                    };
                    return First::Ends(Ends { at, short: least });
                }
                return First::Past(self.midway((before, at), plane, side));
            }
            if short < 0.0 {
                // a little farther where it still goes that way, so that the plane doesn't meet the net at its very end
                let on = 0.5 * (t + place((i + 1).min(ALONG)));
                let goes = !self.past_axis(from, on) && self.short(on, plane, side) < short;
                return First::Past(if goes { on } else { t });
            }
            last = short;
        }
        First::Short(last)
    }

    /// Midway between the place where the wall comes through `plane` and `past`, where it is through: `from` is short.
    fn midway(&self, (from, past): (f64, f64), plane: &Plane, side: f64) -> f64 {
        let (mut lo, mut hi) = (from, past);
        for _ in 0..f64::MANTISSA_DIGITS {
            let mid = 0.5 * (lo + hi);
            if self.short(mid, plane, side) < 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (hi + past)
    }

    /// The wall with its generator run on to `to`; `None` where its definition does not go there, or not as the
    /// same conic.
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
        self.conic.holds(&surface, self.zone).then_some(Self {
            surface,
            over: self.over,
            along_u: self.along_u,
            conic: self.conic,
            zone: self.zone,
        })
    }
}

/// The wall of `face`, on `p`, of the curve `conic`, run on past each of its ends that is one of the edges `shared` with a face beside it
/// and short of `plane`, where that face has moved to. An edge within `zone` of the wall's end row is that end.
pub(super) fn onto(
    face: Face<'_>,
    (p, conic): (&Arc<Procedural>, Conic),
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
        conic,
        zone,
    };
    let range = wall.range();
    let length = range.length();
    let mut on = RunOn::AsItIs;
    // of two ends that stop, the one that reaches least far
    let mut ends: Option<Ends> = None;
    for (end, way) in [(range.min(), -1.0), (range.max(), 1.0)] {
        if !shared.iter().any(|e| wall.has_row(end, *e, zone)) {
            continue;
        }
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
        // the most the definition went on by, how far short the wall was there, and the least it did not go on by
        let (mut went, mut fails) = (None, f64::INFINITY);
        let run = loop {
            let to = end + way * by;
            match wall
                .run_to(to)
                .map(|run| run.first((end, to), (plane, side), zone))
            {
                Some(First::Past(t)) => break Ok(wall.run_to(t)),
                Some(First::Ends(ends)) => break Err(ends),
                Some(First::Short(short)) => went = Some((by, short)),
                None => fails = by,
            }
            let far = went.map_or(0.0, |(by, _)| by);
            if far >= most || fails - far <= STEP * length {
                match went {
                    Some((_, short)) => {
                        let at = WallEnd::NotFarther;
                        break Err(Ends { at, short });
                    }
                    // it does not go on at all
                    None => break Ok(None),
                }
            }
            by = if fails.is_finite() {
                0.5 * (far + fails)
            } else {
                (2.0 * by).min(most)
            };
        };
        match run {
            Ok(Some(run)) => {
                on = RunOn::To(Arc::clone(&run.surface));
                wall = run;
            }
            Ok(None) => {}
            Err(e) => {
                if ends.as_ref().is_none_or(|least| e.short > least.short) {
                    ends = Some(e);
                }
            }
        }
    }
    ends.map_or(on, RunOn::Ends)
}

/// What a wall run on comes to first.
enum First {
    /// The plane, all of a row past it: at this place.
    Past(f64),
    /// Its own end.
    Ends(Ends),
    /// Neither: its last row is this far short of the plane.
    Short(f64),
}
