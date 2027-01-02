// Written for solidcorex. Apache-2.0.
//! An end face's surface carried on as the one sheet that ends a region run along a straight
//! edge (row `PF7157`): the region of a round past a net side face runs on past the edge's
//! end, and the end face's own surface, continued, cuts it back
//! ([`crate::on_edge::cut_ends`]). A plane, a net proved a graph, or the near side of a
//! cylindrical bore ([`bore`]). A closed surface without such a proof is not taken: a line
//! along the edge can cross it twice where the trimmed end is crossed once.
//!
//! **What is proved**, before anything is cut ([`end_sheet`]). Project the continued net along
//! the edge onto the section square to it. With `J` the projection's derivative and `M` its
//! value at one point, `|J M^-1 - 1| <= q < 1` over the whole continued domain, a convex box,
//! makes the projection one to one, and the image of a disc of radius `rho` about a point holds
//! the disc of radius `(1 - q) rho` about that point's image. Both are read on the continued
//! net itself, the point's image enclosed and its miss taken off. So:
//!
//! - the sheet is a graph along the edge: each line along the edge crosses it exactly once;
//! - it reaches across the whole section, so it parts the region.
//!
//! **One exit.** The region need not run along the edge: its sides lean off it by at most `m`
//! (the tangent of the angle), and a side that leans as the sheet rises can meet it twice, or
//! almost. Over every piece of the sheet the region can meet (where the region reaches no farther
//! off the edge before the piece's height than short of it, it cannot), past the end face's trim
//! as much as inside it, the sheet's slope is at most `h`, and `h m < 1` is asked. Then with `g` the
//! height over the sheet along the edge, `g` falls all the way back along each side and each
//! rail, so it has no least value on the region but on the section it started from: what is
//! kept, `g < 0`, is one piece, left once. That section is the one through the middle of the
//! edge, which both ends' sheets must clear, so the two ends do not meet each other.
//!
//! **What is charged.** The sheet is not the end face's surface bit for bit: a net continued,
//! or a net read as its plane, lies within a certified distance `d` of it
//! ([`scx_nurbs_surface::NurbsSurface::moved_by`], [`EndCut::read`]). Along a side that leans by
//! `m` on a sheet no steeper than `h` that moves the crossing by at most
//! `d sqrt(1 + h^2) sqrt(1 + m^2) / (1 - h m)`, wherever on the sheet it is, and the move must
//! stay within what the caller's other distances leave of the tolerance. The edges the Boolean
//! then makes are held to the body's resolution with all of it together ([`restated`]).
//!
//! [`crate::run_on`] proves another thing, that a face run on past its side does not pass
//! through itself: such a sheet may still be crossed several times by one line along the edge.
//!
//! An end this does not prove is not cut: the caller's refusal stands.

// `!(x <= bound)` is the test that refuses a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, Changes, Document, Edge, EdgeId, EdgeShape, Face, FaceId, Stage};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Surface};

use crate::InsertError;
use crate::on_edge::EndCut;

/// The pieces each direction of a surface's box, and a curve's span, is enclosed in: the pin
/// has no such proof; the count changes only how curved an end is still proved, never what is.
const PIECES: u32 = 8;

/// How many times a part of a side, or of a sheet, is quartered before it is taken as it reads.
const DEEP: u32 = 5;

/// How far the projection may turn from its value at the foot for the domain grown here to
/// reach across the section (the module docs' `q`).
const TURN: f64 = 0.5;

/// Relative room for the rounding of a handful of products of bounds.
const ROOM: f64 = 1e-12;

/// How far past the zone a restated distance may stand in all, as a part of the zone, on an edge the Boolean ended
/// at a merged point the zone off its curve ([`restated`], row `PF9311`): 1e-9 at a zone of 1e-5. A cap on what
/// passes, whatever it comes from: it does not show that the excess is rounding alone.
const MERGED_PAST: f64 = 1e-4;

/// The directions in the section the region is bounded along.
const WAYS: [[f64; 2]; 16] = {
    // the sines of the multiples of a sixteenth of a turn, to rounding: any vectors serve
    const S: f64 = 0.382_683_432_365_089_8;
    const C: f64 = 0.923_879_532_511_286_7;
    const H: f64 = core::f64::consts::FRAC_1_SQRT_2;
    [
        [1.0, 0.0],
        [C, S],
        [H, H],
        [S, C],
        [0.0, 1.0],
        [-S, C],
        [-H, H],
        [-C, S],
        [-1.0, 0.0],
        [-C, -S],
        [-H, -H],
        [-S, -C],
        [0.0, -1.0],
        [S, -C],
        [H, -H],
        [C, -S],
    ]
};

/// The region an end sheet must cross, run along an edge out of the body past `foot`.
#[derive(Debug, Clone)]
pub(crate) struct Swath {
    foot: Point3,
    /// The section's two axes, and the unit way along the edge out of the body.
    axes: [Vec3; 3],
    /// No point of the region is farther from the edge's line.
    radius: f64,
    /// The most a side or a rail leans off the edge (the tangent of the angle).
    lean: f64,
    /// How far back from `foot` the section the region is known to be whole on is.
    back: f64,
    /// The farthest the region reaches along each of [`WAYS`] up to a height past the foot: by
    /// height, each entry the most of all that begins no higher.
    reach: Vec<(f64, [f64; 16])>,
    /// How much farther than that it may be: how far a side is from the plane it was read on.
    slack: f64,
}

impl Swath {
    /// The region swept along the edge itself, within `radius` of its line, out past `foot`
    /// the way of `out`; whole on the section `back` behind it.
    pub(crate) fn along(foot: Point3, out: Vec3, radius: f64, back: f64) -> Option<Self> {
        let out = out.normalized()?.as_vec();
        let frame = Frame::toward_first(foot, out, &[Vec3::X, Vec3::Y, Vec3::Z])?;
        Some(Self {
            foot,
            axes: [frame.x().into(), frame.y().into(), frame.z().into()],
            radius,
            lean: 0.0,
            back,
            // (each of the ways is a unit vector to rounding)
            reach: vec![(f64::NEG_INFINITY, [radius * (1.0 + ROOM); 16])],
            slack: 0.0,
        })
    }

    /// [`Swath::along`] of the region `w`, which leans off the edge: how far, and where it
    /// reaches, read from its own faces and edges but its `caps` and what bounds them. `None`
    /// where one is not enclosed, or runs back or across.
    ///
    /// Each piece is read along the swath's own axes, never in a box on the world's (row
    /// `PF9155`): a side 4 long that leans from the world's axes fills a box as wide as it is
    /// long, and the region then seemed to reach the end sheet where it does not.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, in the reading of the faces' leans ([`tilts`]).
    // perf: per end net, 64 enclosures of each edge of the region and of its derivative, 64 of each
    // curved face and its partials, and its normal over parts quartered until none leans more than
    // the rails do
    pub(crate) fn of(
        &self,
        w: &Brep,
        caps: &[FaceId],
        near: f64,
        end: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(mut lean) = self.rails_lean(w, caps) else {
            return Ok(None);
        };
        let mut pay = |units: u64| -> Result<(), InsertError> {
            stop.check()?;
            budget.charge(units).map_err(InsertError::from)
        };
        for f in w.faces().filter(|f| !caps.contains(&f.id())) {
            let Some(uv) = f.uv_cover() else {
                return Ok(None);
            };
            let Some(t) = tilts(f.surface(), uv, &self.axes, lean, &mut pay)? else {
                return Ok(None);
            };
            lean = lean.max(t);
        }
        Ok(self.reaching(w, caps, near, end, lean))
    }

    /// The most an edge of `w` leans off the edge, but those that bound its `caps`; `None` where one may
    /// run back or across.
    fn rails_lean(&self, w: &Brep, caps: &[FaceId]) -> Option<f64> {
        let capped: Vec<EdgeId> = caps
            .iter()
            .filter_map(|c| w.face(*c))
            .flat_map(|c| c.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect();
        let mut lean: f64 = 0.0;
        for e in w.edges().filter(|e| !capped.contains(&e.id())) {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            lean = lean.max(leans(curve, *interval, &self.axes)?);
        }
        Some(lean)
    }

    /// [`Swath::of`] once the most its sides lean, `lean`, is read: how far the region reaches.
    fn reaching(
        &self,
        w: &Brep,
        caps: &[FaceId],
        near: f64,
        end: &Surface,
        lean: f64,
    ) -> Option<Self> {
        let mut reach: Vec<(f64, [f64; 16])> = Vec::new();
        let mut slack: f64 = 0.0;
        let mut far: f64 = 0.0;
        let mut held = |[x, y, z]: [Ivl; 3], bound_radius: bool| {
            let to = WAYS.map(|[a, b]| (x * Ivl::from(a) + y * Ivl::from(b)).hi);
            let whole = z.is_finite() && to.iter().all(|r| r.is_finite());
            if bound_radius {
                far = far.max((x.square() + y.square()).sqrt().hi);
            }
            reach.push((z.lo, to));
            whole.then_some(())
        };
        for e in w.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            for (a, b) in fine(*interval) {
                held(self.run(curve, a, b), true)?;
            }
        }
        for f in w.faces().filter(|f| !caps.contains(&f.id())) {
            let (s, uv) = (f.surface(), f.uv_cover()?);
            // a plane goes farthest on its edges
            if matches!(s, Surface::Plane(_)) {
                continue;
            }
            // and a side in a layer no thicker than `near`, faced one way through it, goes no
            // more than the thickness farther
            if let Some(thick) = layer(s, uv).filter(|t| *t <= near) {
                slack = slack.max(thick);
                continue;
            }
            // For a bore only the radius is needed. Distance from the edge
            // line is convex along each cone ruling, so its maximum is on
            // the trim, already read above. The whole uv box can be many
            // times wider at the other end. Still enclose it for the
            // height-dependent reaches.
            let ruled = matches!((end, s), (Surface::Cylinder(_), Surface::Cone(_)));
            for c in cells(uv)? {
                let form = s.along_form(c)?;
                let [x, y, z] = self.axes.map(|a| {
                    let foot = dot([self.foot.x, self.foot.y, self.foot.z].map(Ivl::from), a);
                    form.range_along(a).map(|r| r - foot)
                });
                held([x?, y?, z?], !ruled)?;
            }
        }
        // what the region reaches up to a height only grows with it
        reach.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut most = [f64::NEG_INFINITY; 16];
        for (_, to) in &mut reach {
            for (m, r) in most.iter_mut().zip(to) {
                *m = m.max(*r);
                *r = *m;
            }
        }
        // (a plane's points are no farther off than its edges', a thin side's by its thickness)
        let radius = self.radius.min((far + slack) * (1.0 + ROOM));
        lean.is_finite().then_some(Self {
            lean,
            reach,
            slack,
            foot: self.foot,
            axes: self.axes,
            radius,
            back: self.back,
        })
    }

    /// The points of `c` over `[a, b]` from the foot along the axes: from its middle by its
    /// derivative there, met with its box.
    fn run(&self, c: &Curve, a: f64, b: f64) -> [Ivl; 3] {
        let t = Ivl::new(a, b);
        let mid = Ivl::from(t.mid());
        let (p, m) = (c.enclose_over(a, b), c.point_over(mid));
        let [d] = c.enclose_derivs_over::<1>(t).d;
        let boxed = self.local([p.x, p.y, p.z]);
        let from = self.local([m.x, m.y, m.z]);
        let along = self.axes.map(|x| dot([d.x, d.y, d.z], x));
        let [i, j, k] = from;
        let [di, dj, dk] = along.map(|d| d * (t - mid));
        let [bi, bj, bk] = boxed;
        // (a derivative that is not enclosed leaves the box)
        let met = |b: Ivl, near: Ivl| {
            let (lo, hi) = (b.lo.max(near.lo), b.hi.min(near.hi));
            if near.is_finite() && lo <= hi {
                Ivl::new(lo, hi)
            } else {
                b
            }
        };
        [met(bi, i + di), met(bj, j + dj), met(bk, k + dk)]
    }

    /// A point's place from the foot along the axes.
    fn local(&self, p: [Ivl; 3]) -> [Ivl; 3] {
        let [x, y, z] = p;
        let d = [
            x - Ivl::from(self.foot.x),
            y - Ivl::from(self.foot.y),
            z - Ivl::from(self.foot.z),
        ];
        self.axes.map(|a| dot(d, a))
    }

    /// Whether the region is proved to stay off the part `(x, y)` of the section by more than
    /// `by`, all along the edge up to the height `up`.
    fn clears(&self, x: Ivl, y: Ivl, up: f64, by: f64) -> bool {
        let by = by + self.slack;
        let begun = self.reach.partition_point(|(z, _)| *z <= up + by);
        // nothing of the region begins so low
        let Some((_, reach)) = begun.checked_sub(1).and_then(|k| self.reach.get(k)) else {
            return true;
        };
        (x.square() + y.square()).sqrt().lo > self.radius + by
            || reach
                .iter()
                .zip(WAYS)
                .any(|(r, [a, b])| (x * Ivl::from(a) + y * Ivl::from(b)).lo > r + by)
    }

    /// How far, at most, a sheet no steeper than `steep` that is moved by `moved` moves where a
    /// side of the region crosses it; `None` where a side may cross it more than once.
    fn shift(&self, steep: f64, moved: f64) -> Option<f64> {
        let clear = 1.0 - steep * self.lean * (1.0 + ROOM);
        let longer = ((1.0 + steep * steep) * (1.0 + self.lean * self.lean)).sqrt();
        (clear > 0.0).then_some(moved * longer / clear * (1.0 + ROOM))
    }
}

fn dot(w: [Ivl; 3], a: Vec3) -> Ivl {
    w[0] * Ivl::from(a.x) + w[1] * Ivl::from(a.y) + w[2] * Ivl::from(a.z)
}

/// How thick a layer between two parallel planes holds `s` over `uv`, where `s` is proved to face
/// one way through it: its projection onto the planes is then open, so it goes farthest along
/// them on the edge of whatever part of it is taken. `None` where that is not proved.
fn layer(s: &Surface, uv: Extent2d) -> Option<f64> {
    let m = uv.mid();
    let [x, y, z] = {
        let n = s.normal_direction_over(Extent2d::from_bounds(m.x, m.y, m.x, m.y)?)?;
        [n.x.mid(), n.y.mid(), n.z.mid()]
    };
    let n = Vec3::new(x, y, z).normalized()?.as_vec();
    let all = s.normal_direction_over(uv)?;
    let across = s.range_along(n, uv)?;
    (dot([all.x, all.y, all.z], n).lo > 0.0).then_some((across.hi - across.lo) * (1.0 + ROOM))
}

/// `k` of [`PIECES`] steps from `lo` to `hi`.
fn step(lo: f64, hi: f64, k: u32) -> f64 {
    if k == PIECES {
        hi
    } else {
        lo + (hi - lo) * f64::from(k) / f64::from(PIECES)
    }
}

fn pieces(o: Extent1d) -> impl Iterator<Item = (f64, f64)> {
    (0..PIECES).map(move |k| (step(o.min(), o.max(), k), step(o.min(), o.max(), k + 1)))
}

/// [`pieces`] of each of them.
fn fine(o: Extent1d) -> impl Iterator<Item = (f64, f64)> {
    pieces(o).flat_map(|(a, b)| (0..PIECES).map(move |k| (step(a, b, k), step(a, b, k + 1))))
}

/// `d` in [`PIECES`] by as many.
pub(crate) fn cells(d: Extent2d) -> Option<Vec<Extent2d>> {
    let mut out = Vec::with_capacity(64);
    for (u0, u1) in pieces(d.x_interval()) {
        for (v0, v1) in pieces(d.y_interval()) {
            out.push(Extent2d::from_bounds(u0, v0, u1, v1)?);
        }
    }
    Some(out)
}

/// The four quarters of `c`.
fn quarters(c: Extent2d) -> Option<[Extent2d; 4]> {
    let (l, m, h) = (c.min(), c.mid(), c.max());
    Some([
        Extent2d::from_bounds(l.x, l.y, m.x, m.y)?,
        Extent2d::from_bounds(m.x, l.y, h.x, m.y)?,
        Extent2d::from_bounds(l.x, m.y, m.x, h.y)?,
        Extent2d::from_bounds(m.x, m.y, h.x, h.y)?,
    ])
}

/// The most `c` leans off the edge over `o`, from its derivative as it is stored (a rational
/// curve's from its homogeneous points); `None` where a piece may stand still or turn back.
fn leans(c: &Curve, o: Extent1d, axes: &[Vec3; 3]) -> Option<f64> {
    let mut most: f64 = 0.0;
    let mut way: f64 = 0.0;
    for (a, b) in fine(o) {
        let [d] = c.enclose_derivs_over::<1>(Ivl::new(a, b)).d;
        let [x, y, z] = axes.map(|a| dot([d.x, d.y, d.z], a));
        // (a NaN is refused too)
        if !(z.mig() > 0.0) || z.lo * way < 0.0 {
            return None;
        }
        way = z.lo;
        most = most.max((x.square() + y.square()).sqrt().hi / z.mig() * (1.0 + ROOM));
    }
    Some(most)
}

/// What a walk over a net's knot rectangles asks before each: it pays that many units and hears a stop.
type Pay<'a> = dyn FnMut(u64) -> Result<(), InsertError> + 'a;

/// The most the nearest direction in `s` over `uv` leans off the edge: that of the edge's own
/// projection onto the tangent plane, `|n . a| / |n x a|`.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each knot rectangle of a net, before it is read, and where the
/// net's own reading has no answer one for each that its normals are enclosed over instead.
fn tilt(
    s: &Surface,
    uv: Extent2d,
    axes: &[Vec3; 3],
    pay: &mut Pay<'_>,
) -> Result<Option<f64>, InsertError> {
    // (a round's is the net its points are, held as the blend it is)
    let normal = match s.exact_net() {
        Some(n) => {
            if let Some(t) = net_tilt(n, uv, axes, pay)? {
                return Ok(Some(t));
            }
            net_normal(s, n, uv, pay)?
        }
        None => s.normal_direction_over(uv),
    };
    let Some(n) = normal else {
        return Ok(None);
    };
    let [x, y, z] = axes.map(|a| dot([n.x, n.y, n.z], a));
    let across = (x.square() + y.square()).sqrt().lo;
    Ok((across > 0.0 && z.is_finite()).then(|| z.mag() / across * (1.0 + ROOM)))
}

/// [`Surface::normal_direction_over`] of `s`, whose net is `n`, read a knot rectangle at a time: the same
/// boxes joined in the same order, other copies of a period and parts of no width among them.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each rectangle, before it is read.
fn net_normal(
    s: &Surface,
    n: &NurbsSurface<3>,
    uv: Extent2d,
    pay: &mut Pay<'_>,
) -> Result<Option<Vec3<Ivl>>, InsertError> {
    let (us, vs) = (uv.x_interval(), uv.y_interval());
    let (Some(us), Some(vs)) = (home(n, ParamAxis::U, us), home(n, ParamAxis::V, vs)) else {
        return Ok(None);
    };
    let mut all: Option<Vec3<Ivl>> = None;
    for &u in &us {
        for &v in &vs {
            for (u0, u1) in between_knots(n, ParamAxis::U, u) {
                for (v0, v1) in between_knots(n, ParamAxis::V, v) {
                    pay(1)?;
                    let Some(one) = Extent2d::from_bounds(u0, v0, u1, v1)
                        .and_then(|r| s.normal_direction_over(r))
                    else {
                        return Ok(None);
                    };
                    all = Some(all.map_or(one, |a| {
                        Vec3::new(a.x.hull(one.x), a.y.hull(one.y), a.z.hull(one.z))
                    }));
                }
            }
        }
    }
    Ok(all)
}

/// Where on `n`'s own knots `over` is read along `axis`: a few parts at most, however many periods off it
/// lies. `None` where that cannot be told.
fn home(n: &NurbsSurface<3>, axis: ParamAxis, over: Extent1d) -> Option<Vec<Ivl>> {
    let (lo, hi) = (over.min(), over.max());
    if n.read_in_place(axis, lo, hi) {
        Some(vec![Ivl::new(lo, hi)])
    } else {
        n.parts_read(axis, Ivl::new(lo, hi))
    }
}

/// `over` cut at the knots of `n` along `axis` inside it, each part found as it is asked for; one of no
/// width is one part.
fn between_knots(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    over: Ivl,
) -> impl Iterator<Item = (f64, f64)> + '_ {
    let knots = n.knots(axis);
    let mut from = Some(over.lo);
    core::iter::from_fn(move || {
        let lo = from?;
        let next = knots.get(knots.partition_point(|k| *k <= lo)).copied();
        from = next.filter(|k| *k < over.hi);
        Some((lo, from.unwrap_or(over.hi)))
    })
}

/// The knot spans of `n` along `axis` that `over` has a part of, each by its knot's index with that part.
fn spans(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    over: Extent1d,
) -> impl Iterator<Item = (usize, Ivl)> + '_ {
    let knots = n.knots(axis);
    let (min, max) = (over.min(), over.max());
    let first = knots.partition_point(|k| *k <= min).saturating_sub(1);
    (first..)
        .map_while(|k| Some((k, *knots.get(k)?, *knots.get(k + 1)?)))
        .take_while(move |(_, a, _)| *a < max)
        .filter_map(move |(k, a, b)| {
            #[cfg(test)]
            tests::visited();
            let (lo, hi) = (a.max(min), b.min(max));
            (lo < hi).then(|| (k, Ivl::new(lo, hi)))
        })
}

/// [`tilt`] of a net, its points taken along `axes` before any box is put about them: a rounded side
/// that runs along the edge keeps its narrow lean whichever way the part lies, where boxes on the
/// world's axes read a tenth and more on a tilted one (row PF13414). `None` where a piece has no such
/// form, `uv` runs past the net or it has no width one way.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each knot rectangle, before it is read.
// perf: a few times a box on the world's axes, for far fewer of them
fn net_tilt(
    n: &NurbsSurface<3>,
    uv: Extent2d,
    axes: &[Vec3; 3],
    pay: &mut Pay<'_>,
) -> Result<Option<f64>, InsertError> {
    let rows = axes.map(|a| [a.x, a.y, a.z]);
    let (us, vs) = (uv.x_interval(), uv.y_interval());
    let on = |axis, over: Extent1d| {
        let d = n.knot_vector(axis).domain();
        d.min() <= over.min() && over.max() <= d.max()
    };
    // (of no width one way it meets no rectangle, and the spans the other way are not walked to find out)
    let thin = us.min() >= us.max() || vs.min() >= vs.max();
    if thin || !(on(ParamAxis::U, us) && on(ParamAxis::V, vs)) {
        return Ok(None);
    }
    let mut most = None;
    for (ku, u) in spans(n, ParamAxis::U, us) {
        for (kv, v) in spans(n, ParamAxis::V, vs) {
            pay(1)?;
            let Some(t) = piece_tilt(n, [ku, kv], [u, v], &rows) else {
                return Ok(None);
            };
            most = Some(t.max(most.unwrap_or(0.0)));
        }
    }
    Ok(most)
}

/// [`net_tilt`] over the part `uv` of one knot rectangle, `at`.
fn piece_tilt(
    n: &NurbsSurface<3>,
    at: [usize; 2],
    uv: [Ivl; 2],
    rows: &[[f64; 3]; 3],
) -> Option<f64> {
    let jet = n.partials_over_piece_mapped::<1>(at, uv, rows)?;
    let ([ax, ay, az], [bx, by, bz]) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (x, y, z) = (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx);
    let across = (x.square() + y.square()).sqrt().lo;
    (across > 0.0 && z.is_finite()).then(|| z.mag() / across * (1.0 + ROOM) + ROOM)
}

/// A part that reads no more than this over the most so far is taken as it reads: parting it further
/// would lessen the bound by less than a 64th, or by less than 1e-9 where nothing leans.
const NEAR: f64 = 1.0 + 1.0 / 64.0;
const UPRIGHT: f64 = 1e-9;

/// The most [`tilt`] is over `uv`, where that is more than `least`, else `least`: a part that is
/// not proved below it is quartered, [`DEEP`] times at most, and then taken as it reads.
///
/// # Errors
///
/// [`tilt`]'s, for each part again.
fn tilts(
    s: &Surface,
    uv: Extent2d,
    axes: &[Vec3; 3],
    least: f64,
    pay: &mut Pay<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut most = least;
    let mut open = vec![(uv, 0)];
    while let Some((c, deep)) = open.pop() {
        match tilt(s, c, axes, pay)? {
            Some(t) if t <= most * NEAR + UPRIGHT => most = most.max(t),
            Some(t) if deep == DEEP => most = most.max(t),
            None if deep == DEEP => return Ok(None),
            _ => {
                let Some(four) = quarters(c) else {
                    return Ok(None);
                };
                open.extend(four.map(|c| (c, deep + 1)));
            }
        }
    }
    Ok(Some(most))
}

/// A cylindrical bore crossed on the way out along `out`. In the plane square
/// to the cylinder axis, x points against the projected run and y across it.
/// The cap is square to the run. From it back into the region x only grows
/// along each line parallel to the run. Keeping the entire cap on x > 0
/// excludes the other half of the cylinder, even on an oblique crossing.
///
/// Over the section |y| < R, the near sheet x = sqrt(R² - y²) is a graph.
/// Its normal has component at least `up` along the run, so [`Swath::shift`]
/// checks a single exit on the leaning sides too. The whole middle section
/// must start outside the bore. The split checks that no cap remains.
fn bore(c: &Cylinder, s: &Swath, left: f64) -> Option<f64> {
    let out = s.axes[2];
    let axis = c.frame().z().as_vec();
    let (speed, side) = axis.cross(out).length_and_unit()?;
    let y = side.as_vec();
    let x = axis.cross(y);
    let at = s.foot - c.frame().origin();
    let r = c.radius().mm();
    // Allow for rounding the frame, including the normalization of the
    // projected direction. A nearly axial run gives no useful bound.
    let slack = ROOM * (at.length() + r + s.back + s.radius) / speed;
    let across = at.dot(y).abs() + s.radius + slack;
    let near = at.dot(x) - s.radius * axis.dot(out).abs() - slack;
    if !(near > 0.0 && across < r && near + speed * s.back > r + left) {
        return None;
    }
    let ratio = across / r;
    let up = speed * ((1.0 - ratio) * (1.0 + ratio)).sqrt() - ROOM;
    if !(up > 0.0) {
        return None;
    }
    let steep = (1.0 - up * up).max(0.0).sqrt() / up;
    s.shift(steep, 0.0)
}

/// The end `cut` carried on until it is proved to part `s` as one sheet (the module docs), and
/// how far that moves the region's end, at most: no more than `left`. `None` where it is not
/// proved, or the end is not a plane, a net or a cylindrical bore.
// perf: five times PIECES^2 enclosures of a net's first partials per net end, and up to 4^DEEP for a piece
// the region may just reach; only for a region that ends on a net
pub(crate) fn end_sheet(cut: &EndCut, s: &Swath, left: f64) -> Option<(Surface, f64)> {
    let out = s.axes[2];
    let net = match &cut.by {
        Surface::Nurbs(net) => net,
        Surface::Cylinder(c) => {
            let shift = bore(c, s, left)?;
            return (shift <= left).then(|| (cut.by.clone(), shift));
        }
        Surface::Plane(p) => {
            let n: Vec3 = p.frame().z().into();
            let up = n.dot(out).abs();
            let steep = n.cross(out).length() / up * (1.0 + ROOM);
            // the plane's lowest over the region's circle, clear of the middle section
            let low = (p.frame().origin() - s.foot).dot(n) / n.dot(out) - steep * s.radius;
            let shift = s.shift(steep, cut.read)?;
            return (low > left - s.back && shift <= left).then(|| (cut.by.clone(), shift));
        }
        _ => return None,
    };
    let d = net.domain();
    // the projection's derivative at the domain's middle, and its inverse
    let mid = [d.x_interval().mid(), d.y_interval().mid()];
    let jet = first(net, mid.map(Ivl::from), &s.axes)?;
    let m = jet.map(|w| w.map(Ivl::mid));
    let det = m[0][0] * m[1][1] - m[1][0] * m[0][1];
    let inverse = [
        [m[1][1] / det, -m[1][0] / det],
        [-m[0][1] / det, m[0][0] / det],
    ];
    if !inverse.iter().flatten().all(|x| x.is_finite()) {
        return None;
    }
    let long = inverse.map(|r| (r[0] * r[0] + r[1] * r[1]).sqrt() * (1.0 + ROOM));
    // the parameters over the foot, to first order (a proposal: the proof below measures the
    // miss), and the box about them holding the disc the section needs
    let at = |n: &NurbsSurface<3>, uv: [f64; 2]| {
        let p = n.point_over(uv.map(Ivl::from), [scx_nurbs::Approach::Above; 2]);
        s.local(p)
    };
    let miss = at(net, mid);
    let step = |row: [f64; 2]| row[0] * miss[0].mid() + row[1] * miss[1].mid();
    let foot = [mid[0] - step(inverse[0]), mid[1] - step(inverse[1])];
    let off = |n: &NurbsSurface<3>| {
        let [x, y, _] = at(n, foot);
        (x.square() + y.square()).sqrt().hi
    };
    let first_off = off(net);
    let holding = |turn: f64| {
        // (a hundredth more than the turn asks: it is read again on the net this grows)
        let rho = (s.radius + first_off + left) / (1.0 - turn) * 1.01;
        Some(d.union(Extent2d::from_bounds(
            foot[0] - rho * long[0],
            foot[1] - rho * long[1],
            foot[0] + rho * long[0],
            foot[1] + rho * long[1],
        )?))
    };
    // the widest box the projection's turn may need, then the one it does: a part of it, and
    // the shorter the continuation the less it moves
    let (wide, _) = net.extended_ruled_bounded(holding(TURN)?).ok()?;
    let (turned, _) = graph(&wide, s, inverse, None)?;
    let (grown, bound) = net.extended_ruled_bounded(holding(turned)?).ok()?;
    let moved = grown.moved_by(bound)?;
    // one sheet over the whole continuation, and how steep it is where the region is
    let (turned, steep) = graph(&grown, s, inverse, Some((moved, left)))?;
    // it reaches across the region: the disc about the foot's image that the grown domain holds
    let g = grown.domain();
    let holds = [
        (foot[0] - g.x_min()).min(g.x_max() - foot[0]) / long[0],
        (foot[1] - g.y_min()).min(g.y_max() - foot[1]) / long[1],
    ];
    let across = holds[0].min(holds[1]) * (1.0 - turned) * (1.0 - ROOM) - off(&grown);
    if !(across >= s.radius + moved) {
        return None;
    }
    let shift = s.shift(steep, moved)?;
    // (a NaN is refused too)
    if !(moved <= left && shift <= left) {
        return None;
    }
    Some((Surface::Nurbs(Arc::new(grown)), shift))
}

/// `body` with what the edges `changes` made state of themselves true of its own faces. The
/// Boolean states how far an edge is from where the surfaces it was given meet, and those are up
/// to `carried` from the body's (`rests` is what that distance owes, if anything): it is added to
/// each accuracy stated, and where the distance or the Boolean's own is sampled the sum is recorded
/// sampled, never as a certificate. A use's bound is of the edge on the face's own surface, which the body
/// kept, and stands as it is.
///
/// Each sum must stay within the body's resolution, but for an edge the Boolean ended at a merged point that
/// stands off its curve past that ([`ends_off`], row `PF9311`). The whole sum may then stand past the resolution by
/// [`MERGED_PAST`] and no more, whatever share of it is the end's and whatever is carried. That caps the excess and
/// proves nothing of where it comes from: far from the origin a small distance carried can pass under it. The sum is recorded whole, with its basis, as every other. Not within the half of it a fitted surface
/// or curve is held to: the Boolean's own march may use all of that half, on any body. An edge
/// that states nothing ([`Recorded::stated`]) still states nothing. `None` where a sum does not stay within, or the body does not
/// finish.
pub(crate) fn restated(
    body: Brep,
    changes: &Changes,
    carried: f64,
    rests: Option<Basis>,
    doc: Document,
) -> Option<Brep> {
    if carried == 0.0 {
        return Some(body);
    }
    let zone = doc.resolution().zone().mm();
    let made: BTreeSet<EdgeId> = changes.edges.created.iter().map(|(e, _)| *e).collect();
    let mut changed = Vec::new();
    for e in body.edges().filter(|e| made.contains(&e.id())) {
        let Some((r, acc)) = e.accuracy().and_then(|r| Some((r, r.stated()?))) else {
            continue;
        };
        let sum = (acc.length().mm() + carried) * (1.0 + ROOM);
        // (a NaN is refused too)
        let own = acc.length().mm();
        let by_its_end = own > zone && own <= ends_off(e) && sum - zone <= zone * MERGED_PAST;
        if !(sum <= zone || by_its_end) {
            return None;
        }
        let acc = Accuracy::new(Length::from_mm(sum))?;
        // a certificate states the bound itself
        let more = |c: Cert| Cert {
            bound: acc.length(),
            ..c
        };
        let basis = rests.map_or(r.basis, |b| r.basis.join(b)).map_cert(more);
        changed.push((e.id(), Arc::new(Recorded { acc, basis })));
    }
    if changed.is_empty() {
        return Some(body);
    }
    let mut draft = body.edit();
    for (e, r) in changed {
        draft.edge_mut(e)?.accuracy = Some(r);
    }
    draft.finish(&doc).ok().map(|(b, _)| b)
}

/// The farthest an end of `e`'s curve stands off its vertex, with the rounding the Boolean adds where it records
/// that distance on an edge ended at a merged point past the zone.
fn ends_off(e: Edge<'_>) -> f64 {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return 0.0;
    };
    [(e.start(), interval.min()), (e.end(), interval.max())]
        .into_iter()
        .map(|(v, t)| {
            let p = v.point();
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
            p.distance(curve.point(t)) + gamma(64) * size
        })
        .fold(0.0, f64::max)
}

/// The first partials of `n` over the box `uv`, continued past its domain, each by its
/// components along `axes`.
fn first(n: &NurbsSurface<3>, uv: [Ivl; 2], axes: &[Vec3; 3]) -> Option<[[Ivl; 3]; 2]> {
    let jet = n.partials_over_continued::<1>(uv, 0, About::Middle).ok()?;
    let along = |w: [Ivl; 3]| axes.map(|a| dot(w, a));
    Some([along(jet.get(1, 0)?), along(jet.get(0, 1)?)])
}

/// How far the net of `face` is, at most, from the plane through `p` square to the unit `n`, over
/// all of the face ([`scx_brep::Face::uv_whole`], the box [`crate::own_plane::of_net`] reads, on both sides
/// of a closed net's cut and past an open end): `0` for a surface that is no net, `None` where the net is not enclosed.
///
/// The lesser of two bounds: by pieces of the box, near on a curved net, and by the control points as
/// [`crate::own_plane::of_net`] reads them, near on a flat one. The pieces hold each partial as a box of its own, so on a
/// flat patch that is no parallelogram and lies askew to the axes they leave 0.2 mm where nothing departs
/// (row `PF9311`, a sloped basin's walls, turned).
// perf: 64 enclosures of a net along `n`, and one pass over its control points
pub(crate) fn departs<S: Stage>(face: Face<'_, S>, p: Point3, n: Vec3) -> Option<f64> {
    let s = face.surface();
    let Surface::Nurbs(net) = s else {
        return Some(0.0);
    };
    let at = dot([p.x, p.y, p.z].map(Ivl::from), n);
    let off = |h: Ivl| Some((h - at).mag()).filter(|x| x.is_finite());
    let by_pieces = |d: Extent2d| {
        (cells(d)?.into_iter()).try_fold(0.0_f64, |most, c| {
            Some(most.max(off(s.range_along(n, c)?)?))
        })
    };
    let whole = face.uv_whole()?;
    let by_points = || {
        let inside = crate::flat::clipped(s, whole);
        let mut most = 0.0_f64;
        if let Some(i) = &inside {
            net.visit_hulls_over(i, |h| {
                most = most.max(off(h.range_along(n))?);
                Some(())
            })?;
        }
        (crate::own_plane::past_ends(&whole, inside.as_ref()).into_iter())
            .try_fold(most, |most, part| Some(most.max(by_pieces(part)?)))
    };
    let most = match (by_pieces(whole), by_points()) {
        (Some(a), Some(b)) => a.min(b),
        (a, b) => a.or(b)?,
    };
    Some(most * (1.0 + ROOM))
}

/// How much the projection of the sheet `n` turns over its whole domain from the map whose
/// inverse is `inverse`, at most [`TURN`], and, where `held` is given, the steepest `n` is where
/// the region `s` may meet it; `None` where it turns more, comes back there as far as the section
/// the region is whole on, or a side may meet it twice. `held` is how far the sheet is moved and
/// how far that may move a crossing. A piece not proved is quartered, [`DEEP`] times at most:
/// read whole, a steep one pairs its nearest place with its lowest.
fn graph(
    n: &NurbsSurface<3>,
    s: &Swath,
    inverse: [[f64; 2]; 2],
    held: Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    let (mut turned, mut steep): (f64, f64) = (0.0, 0.0);
    let mut open: Vec<(Extent2d, u32)> = cells(n.domain())?.into_iter().map(|c| (c, 0)).collect();
    while let Some((c, deep)) = open.pop() {
        let uv = [
            Ivl::new(c.x_min(), c.x_max()),
            Ivl::new(c.y_min(), c.y_max()),
        ];
        let [su, sv] = first(n, uv, &s.axes)?;
        // each axis' row of the derivative taken back through the map's inverse
        let mut back = [[0.0; 2]; 3];
        for (k, row) in back.iter_mut().enumerate() {
            for (c, slot) in row.iter_mut().enumerate() {
                let one = Ivl::from(if k == c { 1.0 } else { 0.0 });
                let got = *su.get(k)? * Ivl::from(*inverse[0].get(c)?)
                    + *sv.get(k)? * Ivl::from(*inverse[1].get(c)?)
                    - one;
                *slot = got.mag();
            }
        }
        let [x, y, z] = back.map(|r| (r[0] * r[0] + r[1] * r[1]) * (1.0 + ROOM));
        // the Frobenius norm holds the operator's (a NaN is refused too)
        let q = (x + y).sqrt() * (1.0 + ROOM);
        if !(q <= TURN) {
            return None;
        }
        // (a quarter's is no more than its whole's, which was taken)
        if deep == 0 {
            turned = turned.max(q);
        }
        let Some((moved, left)) = held else { continue };
        let by = left.max(moved);
        // the piece's own points, from its middle's: the middle is rounded, so the piece may reach
        // farther from it one way than the other
        let mid = uv.map(|x| Ivl::from(x.mid()));
        let off = [uv[0] - mid[0], uv[1] - mid[1]];
        let m = s.local(n.point_over(mid, [scx_nurbs::Approach::Above; 2]));
        let at = |k: usize| Some(*m.get(k)? + *su.get(k)? * off[0] + *sv.get(k)? * off[1]);
        let (px, py, pz) = (at(0)?, at(1)?, at(2)?);
        if s.clears(px, py, pz.hi.max(-s.back), by) {
            continue;
        }
        let h = z.sqrt() / (1.0 - q) * (1.0 + ROOM);
        if pz.lo > by - s.back && s.shift(h, moved).is_some_and(|x| x <= left) {
            steep = steep.max(h);
        } else if deep < DEEP {
            open.extend(quarters(c)?.map(|c| (c, deep + 1)));
        } else {
            return None;
        }
    }
    steep.is_finite().then_some((turned, steep))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::{Mutex, PoisonError};
    use std::thread::{self, ThreadId};

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::on_edge::Reach;

    /// A block 30 wide from `(x, 0, 0)` whose edge along y at `x + 30`, `z = 0` runs `off` above its two vertices and
    /// states `own`, then [`restated`] with `carried`: what the edge records after, `None` where it is refused.
    fn restating(x: f64, off: f64, own: f64, carried: f64) -> Option<Recorded> {
        use scx_testkit::bodies::made;
        let doc = Document::default();
        let frame = Frame::from_axes(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
        let block = made::block(&frame, [30.0; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let id = (block.edges())
            .find(|e| {
                (e.ends().into_iter().filter_map(|v| block.vertex(v)))
                    .all(|v| v.point().x == x + 30.0 && v.point().z == 0.0)
            })
            .unwrap()
            .id();
        let mut d = block.edit();
        let g = d.edge_mut(id).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a block's edge");
        };
        let line = curve.as_line().unwrap();
        let line = scx_curve::Line::new(line.origin() + Vec3::Z * off, line.direction());
        *curve = Curve::Line(line.unwrap());
        g.accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(own)).unwrap(),
            basis: Basis::Measured,
        }));
        let (body, _) = d.finish(&doc).unwrap();
        let e = body.edge(id).unwrap();
        assert!(
            own <= ends_off(e),
            "{own}: past the end's own {}",
            ends_off(e)
        );
        let changes = Changes::made(&body);
        let out = restated(body, &changes, carried, None, doc)?;
        out.edge(id).unwrap().accuracy().copied()
    }

    /// Row `PF9311` (t2 1322S): an edge that states its merged end's distance, the zone and 2e-13 of rounding, takes the
    /// 3.5e-13 a flat net's plane carries, and records the whole sum, measured. It takes no real distance: 4e-6
    /// is refused, though the end is as far off.
    #[test]
    fn an_end_the_zone_off_its_edge_takes_a_rounding_and_no_more() {
        let own = 1e-5 + 2e-13;
        let r = restating(0.0, 1e-5, own, 3.5e-13).unwrap();
        let sum = r.acc.length().mm();
        assert!(sum >= own + 3.5e-13 && sum - own < 3.6e-13, "{sum:e}");
        assert_eq!(r.basis, Basis::Measured);
        for carried in [4e-6, 1e-8] {
            assert_eq!(restating(0.0, 1e-5, own, carried), None, "{carried:e}");
        }
    }

    /// At 2^31 the rounding of the coordinates alone reads an end that stands on its edge as 1.5e-5 off
    /// (t2 1322S). It excuses no record of 1.2e-5 the edge has of something else.
    #[test]
    fn an_end_on_its_edge_far_out_excuses_nothing() {
        let far = scx_num::fmath::powi(2.0, 31);
        assert_eq!(restating(far, 0.0, 1.2e-5, 3.5e-13), None);
    }

    /// A net held to its plane past the cut of a closed net is read there by [`departs`] too, however far
    /// the knots are (t2 1254T): bowed by 1e-6 in the first span past the cut, its poles 4e-6 off, and
    /// flat before it. Where the trims end on the cut the bow is not the face's.
    #[test]
    fn a_bow_a_little_past_the_cut_is_counted_however_far_the_knots_are() {
        use crate::own_plane::{OwnPlane, of_net, tests::passing};
        use scx_nurbs_surface::ParamAxis;
        let (far, tol) = (scx_num::fmath::powi(2.0, 34), 5e-6);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, far, -far] {
                for (past, bow) in [(1.0 / 128.0, 1e-6), (1.0 / 128.0, 0.0), (0.0, 1e-6)] {
                    let what = format!("{axis:?} from {base}, {past} past, bow {bow}");
                    let (body, id) = passing([8.0; 3], axis, base, past, bow);
                    let f = body.face(id).unwrap();
                    let at = f.uses().next().unwrap().edge().start().point();
                    let own = of_net(&body, id, at, None, Vec3::Z, tol).unwrap();
                    assert!(matches!(own, OwnPlane::On { .. }), "{what}: {own:?}");
                    let (at, n) = own.plane();
                    let off = departs(f, at, n).unwrap();
                    // the net itself in the middle of the first span
                    let over = f.uv_cover().unwrap();
                    let (run, mid) = (base + 1.0 / 256.0, over.mid());
                    let q = match axis {
                        ParamAxis::U => scx_num::vector2d::Point2::new(run, mid.y),
                        ParamAxis::V => scx_num::vector2d::Point2::new(mid.x, run),
                    };
                    let there = (f.surface().point(q) - at).dot(n).abs();
                    assert!((there - bow).abs() < 1e-9, "{what}: the net is {there} off");
                    if past > 0.0 {
                        assert!(there <= off + 1e-12 && off <= tol, "{what}: {off}, {there}");
                    } else {
                        assert!(off < 1e-9, "{what}: {off}");
                    }
                }
            }
        }
    }

    /// The sheet over y in [-10, 10] and v in [0, 1] of the cubic Bezier `c` in (x, z).
    fn swept(c: [[f64; 2]; 4]) -> Surface {
        let knots = |d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![1.0; d + 1]);
            KnotVector::new(d, k).unwrap()
        };
        let points = [-10.0, 10.0]
            .iter()
            .flat_map(|y| c.map(|[x, z]| [x, *y, z]))
            .collect();
        let net = Net::new(2, 4, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(1), knots(3), net, None).unwrap(),
        ))
    }

    /// The region about a line along x, leaning by `lean`, whole 60 behind `foot`.
    fn swath(foot: Point3, radius: f64, lean: f64) -> Swath {
        let s = Swath::along(foot, Vec3::X, radius, 60.0).unwrap();
        Swath { lean, ..s }
    }

    fn cut(by: Surface) -> EndCut {
        EndCut {
            by,
            read: 0.0,
            front: true,
            reach: Reach::Within(0.0),
        }
    }

    /// The parabola `x = 3 (1 - (2 z / 10 - 1)^2)` over z in [0, 10].
    fn bow() -> EndCut {
        cut(swept([
            [0.0, 0.0],
            [4.0, 10.0 / 3.0],
            [4.0, 20.0 / 3.0],
            [0.0, 10.0],
        ]))
    }

    /// A flat sheet of slope 5 over z in [0, 24], in a chart 24 roundings wide at 2^46: each
    /// of the eight pieces across is 3 wide, and its middle is rounded to 1 or 2 from its ends. A
    /// region that leans by 0.5 runs along the sheet, so it is refused wherever it may meet it.
    /// Reaching up to z = 0.25 it meets the first piece only at the end the middle is farther from;
    /// a hair below z = 0 it meets none.
    #[test]
    fn a_piece_is_read_to_both_its_ends() {
        let (from, ulp) = (70_368_744_177_664.0_f64, 1.0 / 64.0);
        assert_eq!(from.next_up() - from, ulp);
        let to = from + 24.0 * ulp;
        let points = [-10.0, 10.0]
            .iter()
            .flat_map(|y| [[0.0, *y, 0.0], [120.0, *y, 24.0]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![from, from, to, to]).unwrap(),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap();
        for (top, meets) in [(0.25, true), (-0.25, false)] {
            let s = swath(Point3::new(0.0, 0.0, top - 5.0), 5.0, 0.5);
            // the chart's derivative over the section, and its inverse
            let [du, dv] = [Vec3::Y * 20.0, Vec3::new(320.0, 0.0, 64.0)];
            let [x, y, _] = s.axes;
            let (a, b, c, d) = (du.dot(x), dv.dot(x), du.dot(y), dv.dot(y));
            let det = a * d - b * c;
            let inverse = [[d / det, -b / det], [-c / det, a / det]];
            let got = graph(&n, &s, inverse, Some((0.0, 0.0)));
            assert_eq!(got.is_none(), meets, "up to {top}: {got:?}");
        }
    }

    /// The parabola runs on past z = 0 and z = 10 as itself and is one sheet over a section
    /// wider than it.
    #[test]
    fn a_bowed_end_carried_on_is_one_sheet() {
        let s = swath(Point3::new(0.0, 0.0, 10.0), 14.0, 0.1);
        let (on, shift) = end_sheet(&bow(), &s, 5e-6).unwrap();
        assert!(shift < 1e-9, "{shift}");
        let Surface::Nurbs(n) = &on else {
            unreachable!()
        };
        let d = n.domain();
        // it covers the circle of radius 14 about (0, 0, 10): z from -4 to 24, y from -14 to 14
        let p = on.point(scx_num::vector2d::Point2::new(d.x_min(), d.y_min()));
        let q = on.point(scx_num::vector2d::Point2::new(d.x_max(), d.y_max()));
        assert!(p.y.min(q.y) <= -14.0 && p.y.max(q.y) >= 14.0, "{p:?} {q:?}");
        assert!(p.z.min(q.z) <= -4.0 && p.z.max(q.z) >= 24.0, "{p:?} {q:?}");
        for r in [p, q] {
            let up = 2.0 * r.z / 10.0 - 1.0;
            let want = 3.0 * (1.0 - up * up);
            assert!((r.x - want).abs() < 1e-9 * want.abs(), "{r:?}");
        }
    }

    /// Inside its trim, z in [0, 10], the parabola is no steeper than 1.2; carried on to z = 24 it is
    /// 4.56 steep. A side that leans by 0.3 crosses it once inside the trim and may run along it
    /// past the trim, so where the region reaches there it is not taken; where the region stays
    /// under z = 11 it is.
    #[test]
    fn a_side_that_may_run_along_the_sheet_past_its_trim_is_not_taken() {
        let foot = Point3::new(0.0, 0.0, 10.0);
        let wide = swath(foot, 14.0, 0.3);
        assert!(end_sheet(&bow(), &wide, 5e-6).is_none());
        let up = wide.axes.map(|a| a.dot(Vec3::Z));
        let mut low = wide;
        for (r, [a, b]) in low.reach[0].1.iter_mut().zip(WAYS) {
            // the half disc from z = -4 to 11
            if a * up[0] + b * up[1] > 0.99 {
                *r = 1.0;
            }
        }
        assert!(end_sheet(&bow(), &low, 5e-6).is_some());
    }

    /// A net read as its plane from `read` away moves the crossing by that over the plane's and
    /// the side's slopes: at 45 degrees and a lean of 0.5, `read sqrt(2) sqrt(1.25) / 0.5`.
    #[test]
    fn a_plane_read_from_a_net_is_charged_for_its_distance() {
        let n = Vec3::new(1.0, 0.0, 1.0);
        let frame = Frame::toward_first(Point3::ORIGIN, n, &[Vec3::X, Vec3::Y]).unwrap();
        let plane = |read: f64| EndCut {
            read,
            ..cut(Surface::Plane(scx_surface::Plane::new(frame)))
        };
        let s = swath(Point3::ORIGIN, 5.0, 0.5);
        let (_, shift) = end_sheet(&plane(1e-6), &s, 5e-6).unwrap();
        assert!((shift - 1e-6 * 10.0_f64.sqrt()).abs() < 1e-15, "{shift}");
        assert!(end_sheet(&plane(2e-6), &s, 5e-6).is_none());
        assert!(end_sheet(&plane(0.0), &swath(Point3::ORIGIN, 5.0, 1.0), 5e-6).is_none());
    }

    /// The near side of a bore can cut the whole strip. Its other side,
    /// a tangent generator or a rail that might double back cannot.
    #[test]
    fn only_a_single_crossing_of_the_near_cylinder_wall_is_taken() {
        let c = Cylinder::new(
            Frame::WORLD,
            Length::from_mm(2.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap();
        let end = cut(Surface::Cylinder(c));
        let takes = |x, y, lean| {
            let s = swath(Point3::new(x, y, 0.0), 0.5, lean);
            end_sheet(&end, &s, 5e-6).is_some()
        };
        assert!(takes(-1.0, 0.0, 0.1));
        assert!(!takes(3.0, 0.0, 0.1));
        assert!(!takes(-1.0, 1.5, 0.1));
        assert!(!takes(-1.0, 1.0, 1.0));
        let short = Swath::along(Point3::new(-1.0, 0.0, 0.0), Vec3::X, 0.5, 0.75).unwrap();
        assert!(end_sheet(&end, &short, 5e-6).is_none());
        let axial = Swath::along(Point3::ORIGIN, Vec3::Z, 0.5, 60.0).unwrap();
        assert!(end_sheet(&end, &axial, 5e-6).is_none());
    }

    /// A line along the edge leaves a sphere and comes back to it: no one sheet, though it may
    /// cross the trimmed end once.
    #[test]
    fn a_sphere_is_not_taken() {
        let ball = scx_surface::Sphere::new(
            Frame::WORLD,
            Length::from_mm(20.0),
            scx_num::frame::Sense::Forward,
        )
        .unwrap();
        let s = swath(Point3::new(20.0, 0.0, 0.0), 1.0, 0.0);
        assert!(end_sheet(&cut(Surface::Sphere(ball)), &s, 5e-6).is_none());
    }

    /// The end `z = (x - 1) (x - 2) (x - 3)`: a line along the edge at z = 0 leaves the
    /// material at 1, comes back at 2 and leaves again at 3, all of it one connected piece. A
    /// point inside and a clear cap do not tell the exits apart, so it is not taken.
    #[test]
    fn an_end_a_line_along_the_edge_leaves_twice_is_not_taken() {
        // the graph over x in [0, 4], its Bezier ordinates from its values and slopes there
        let f = |x: f64| (x - 1.0) * (x - 2.0) * (x - 3.0);
        let slope = 11.0;
        let c = [
            [0.0, f(0.0)],
            [4.0 / 3.0, f(0.0) + slope * 4.0 / 3.0],
            [8.0 / 3.0, f(4.0) - slope * 4.0 / 3.0],
            [4.0, f(4.0)],
        ];
        let s = swath(Point3::new(1.0, 0.0, 0.0), 1.0, 0.0);
        assert!(end_sheet(&cut(swept(c)), &s, 5e-6).is_none());
    }

    /// The end of a section cut along the edge itself has no crossing to find.
    #[test]
    fn an_end_along_the_edge_is_not_taken() {
        let flat = swept([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]]);
        let s = swath(Point3::ORIGIN, 1.0, 0.0);
        assert!(end_sheet(&cut(flat), &s, 5e-6).is_none());
    }

    /// A quarter cylinder 28 long along the edge does not lean off it, whichever way the two lie, and one
    /// that runs `b` off the edge leans by `tan b` where its normal stands in their plane.
    #[test]
    fn a_rounds_lean_is_its_own_whichever_way_it_lies() {
        let knots = |p: usize| {
            let ends = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, ends).unwrap()
        };
        let lies = [
            (Vec3::Z, Vec3::X),
            (Vec3::new(1.0, -2.0, 3.0), Vec3::X),
            (Vec3::new(-5.0, 1.0, 0.3), Vec3::Y),
        ];
        for (z, x) in lies {
            let at = Frame::new(Point3::new(7.0, -3.0, 2.0), z, x).unwrap();
            let [x, y, z]: [Vec3; 3] = [at.x().into(), at.y().into(), at.z().into()];
            let corners = [[0.9, 0.0], [0.9, 0.9], [0.0, 0.9]];
            let points = [0.0, 28.0].into_iter().flat_map(|h| {
                corners.map(|[a, b]| {
                    let p = at.origin() + x * a + y * b + z * h;
                    [p.x, p.y, p.z]
                })
            });
            let half = core::f64::consts::FRAC_1_SQRT_2;
            let n = NurbsSurface::new(
                knots(1),
                knots(2),
                Net::new(2, 3, points.collect()).unwrap(),
                Some(Net::new(2, 3, [1.0, half, 1.0].repeat(2)).unwrap()),
            )
            .unwrap();
            let uv = n.domain();
            let s = Surface::Nurbs(Arc::new(n));
            let lean =
                |axes: &[Vec3; 3]| tilts(&s, uv, axes, 0.0, &mut |_| Ok(())).unwrap().unwrap();
            let own = lean(&[x, y, z]);
            assert!(own <= UPRIGHT, "{own}");
            let (sin, cos) = (scx_num::fmath::sin(0.1), scx_num::fmath::cos(0.1));
            let off = [x * cos - z * sin, y, z * cos + x * sin];
            let got = lean(&off);
            let want = sin / cos;
            assert!((want..1.05 * want).contains(&got), "{got}, not {want}");
        }
    }

    /// The test watching one thread's walks: the thread, and how many knot spans [`spans`] has come to.
    static WATCH: Mutex<Option<(ThreadId, u64)>> = Mutex::new(None);

    /// Counts a span come to, if this thread is watched.
    pub(super) fn visited() {
        let mut w = WATCH.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, n)) = w.as_mut().filter(|w| w.0 == thread::current().id()) {
            *n += 1;
        }
    }

    /// How many spans `f` came to on this thread, and its answer.
    fn watching<T>(f: impl FnOnce() -> T) -> (u64, T) {
        let set = |w| {
            let mut watch = WATCH.lock().unwrap_or_else(PoisonError::into_inner);
            core::mem::replace(&mut *watch, w)
        };
        set(Some((thread::current().id(), 0)));
        let got = f();
        (set(None).unwrap().1, got)
    }

    /// A net of degree one on `[0, 1]` each way, `spans` by as many, through `at` of its knots.
    fn squares(spans: u32, at: impl Fn(f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
        let part = |k: u32| f64::from(k) / f64::from(spans);
        let inner = (0..=spans).map(part);
        let knots: Vec<f64> = [0.0].into_iter().chain(inner).chain([1.0]).collect();
        let k = KnotVector::new(1, knots).unwrap();
        let count = spans as usize + 1;
        let mut points = Vec::with_capacity(count * count);
        for i in 0..=spans {
            points.extend((0..=spans).map(|j| at(part(i), part(j))));
        }
        let points = Net::new(count, count, points).unwrap();
        NurbsSurface::new(k.clone(), k, points, None).unwrap()
    }

    /// What [`tilts`] read on a budget of `grant` with a stop set once `halt` units are paid, and the
    /// units paid.
    fn tilts_paid(
        s: &Surface,
        uv: Extent2d,
        axes: &[Vec3; 3],
        grant: u64,
        halt: u64,
    ) -> (Result<Option<f64>, InsertError>, u64) {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut pay = |units: u64| -> Result<(), InsertError> {
            stop.check()?;
            budget.charge(units)?;
            if budget.charged() >= halt {
                stop.set();
            }
            Ok(())
        };
        let got = tilts(s, uv, axes, 0.0, &mut pay);
        (got, budget.charged())
    }

    /// Every knot rectangle of a net is paid for before it is read, in each part a face is quartered in
    /// again: as many units as rectangles on a side that stands along the edge, a budget one short of that
    /// spent at the last, and a stop heard at the next.
    #[test]
    fn a_net_sides_lean_is_paid_by_the_rectangle() {
        let upright = [Vec3::X, Vec3::Y, Vec3::Z];
        let (sin, cos) = (scx_num::fmath::sin(0.1), scx_num::fmath::cos(0.1));
        let leaning = [Vec3::new(cos, 0.0, -sin), Vec3::Y, Vec3::new(sin, 0.0, cos)];
        for spans in [4_u32, 64] {
            let n = squares(spans, |u, v| [0.0, u, v]);
            let (uv, s) = (n.domain(), Surface::Nurbs(Arc::new(n)));
            let all = u64::from(spans * spans);
            let read = |axes: &[Vec3; 3], grant, halt| tilts_paid(&s, uv, axes, grant, halt);
            let (got, paid) = read(&upright, all, u64::MAX);
            assert!(got.unwrap().unwrap() <= UPRIGHT);
            assert_eq!(paid, all, "{spans}");
            let (got, _) = read(&upright, all - 1, u64::MAX);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
            let (got, paid) = read(&upright, all, all / 2);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
            assert_eq!(paid, all / 2, "{spans}");
            // on a part that leans the whole is read, then its quarters
            let (got, more) = read(&leaning, u64::MAX, u64::MAX);
            assert!(got.unwrap().unwrap() >= 0.99 * sin / cos);
            assert!(more >= 2 * all, "{spans}: {more}");
            let (got, _) = read(&leaning, more - 1, u64::MAX);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
            let (got, _) = read(&leaning, u64::MAX, all + 1);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        }
    }

    /// Where a net's own reading has no answer, on a line across it or on another copy of its period, the
    /// rectangles its normals are enclosed over are paid one by one: a budget of none or one short is
    /// spent, a stop is heard half way, a second read costs what the first did, and the enclosure is the
    /// surface's own.
    #[test]
    fn a_net_read_by_its_normals_is_paid_by_the_rectangle() {
        let upright = [Vec3::X, Vec3::Y, Vec3::Z];
        let over = |u0, u1| Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap();
        // once around a square tube, a quarter of the way on each side
        let around = |u: f64, v: f64| {
            let t = 4.0 * u;
            let x = (t - 1.0).clamp(0.0, 1.0) - (t - 3.0).clamp(0.0, 1.0);
            let y = t.clamp(0.0, 1.0) - (t - 2.0).clamp(0.0, 1.0);
            [0.25 * x, 0.25 * y, v]
        };
        for spans in [64_u32, 256] {
            let flat = squares(spans, |u, v| [0.0, u, v]);
            let tube = squares(spans, around).with_period(ParamAxis::U).unwrap();
            let [flat, tube] = [flat, tube].map(|n| Surface::Nurbs(Arc::new(n)));
            let line = u64::from(spans);
            // 7/64 of the way around, on the knots' own copy and on the next
            let side = line * 7 / 64 * line;
            for (s, uv, all) in [
                (&flat, over(0.0, 0.0), line),
                (&flat, over(0.5, 0.5), line),
                (&flat, over(1.0, 1.0), line),
                (&tube, over(1.0 / 64.0, 0.125), side),
                (&tube, over(1.0 + 1.0 / 64.0, 1.125), side),
            ] {
                let read = |grant, halt| tilts_paid(s, uv, &upright, grant, halt);
                let (cold, paid) = read(all, u64::MAX);
                let cold = cold.unwrap().unwrap();
                assert!(cold <= UPRIGHT, "{cold}");
                assert_eq!(paid, all, "{spans} {uv:?}");
                let (warm, paid) = read(all, u64::MAX);
                assert_eq!((warm.unwrap(), paid), (Some(cold), all));
                for grant in [0, all - 1] {
                    let (got, paid) = read(grant, u64::MAX);
                    assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
                    // the unit that overran it is counted, and nothing after it
                    assert_eq!(paid, grant + 1);
                }
                let (got, paid) = read(all, all / 2);
                assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
                assert_eq!(paid, all / 2);
                let n = s.exact_net().unwrap();
                let parts = net_normal(s, n, uv, &mut |_| Ok(())).unwrap();
                assert_eq!(parts, s.normal_direction_over(uv));
            }
        }
        // over the cut, from inside one span to inside another
        let tube = squares(64, around).with_period(ParamAxis::U).unwrap();
        let (s, uv) = (Surface::Nurbs(Arc::new(tube.clone())), over(0.99, 1.01));
        let mut paid = 0;
        let parts = net_normal(&s, &tube, uv, &mut |units| {
            paid += units;
            Ok(())
        });
        assert_eq!(parts.unwrap(), s.normal_direction_over(uv));
        assert_eq!(Some(paid as usize), s.normal_pieces(uv, 1 << 20));
    }

    /// A part of no width either way has no knot rectangle to read a lean in: no span is come to before
    /// the first is paid for, however many there are the other way.
    #[test]
    fn a_line_across_a_net_is_not_walked_unpaid() {
        let upright = [Vec3::X, Vec3::Y, Vec3::Z];
        let over = |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]);
        let (all, line) = ([0.0, 1.0], [0.5, 0.5]);
        for spans in [64_u32, 256] {
            let s = Surface::Nurbs(Arc::new(squares(spans, |u, v| [0.0, u, v])));
            // a whole part comes to its first span each way
            for (uv, visits) in [
                (over(all, line), 0),
                (over(line, all), 0),
                (over(line, line), 0),
                (over(all, all), 2),
            ] {
                let uv = uv.unwrap();
                let (come, (got, paid)) = watching(|| tilts_paid(&s, uv, &upright, 0, u64::MAX));
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
                assert_eq!((come, paid), (visits, 1), "{spans} {uv:?}");
            }
            let n = u64::from(spans);
            let (got, paid) = tilts_paid(&s, over(all, line).unwrap(), &upright, n, u64::MAX);
            assert!(got.unwrap().unwrap() <= UPRIGHT);
            assert_eq!(paid, n);
        }
    }

    /// A rail's lean is its steepest, read from its derivative; one that turns back has none.
    /// The parabola's is 0.5, at its start, whatever its weights.
    #[test]
    fn a_rails_lean_is_its_steepest() {
        let axes = swath(Point3::ORIGIN, 1.0, 0.0).axes;
        let o = Extent1d::new(0.0, 1.0).unwrap();
        let rail = |c: [[f64; 3]; 3], w: Option<Vec<f64>>| {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(k, c.to_vec(), w).unwrap(),
            ))
        };
        let up = [[0.0, 0.0, 0.0], [2.0, 1.0, 0.0], [4.0, 1.5, 0.0]];
        for w in [None, Some(vec![1.0, 4.0, 1.0])] {
            let got = leans(&rail(up, w), o, &axes).unwrap();
            assert!((0.5..0.7).contains(&got), "{got}");
        }
        let back = [[0.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.5, 0.0]];
        assert!(leans(&rail(back, None), o, &axes).is_none());
    }
}
