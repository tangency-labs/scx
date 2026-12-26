// Written for solidcorex. Apache-2.0.
//! An end face's surface carried on as the one sheet that ends a region run along a straight
//! edge (row `PF7157`): the region of a round past a net side face runs on past the edge's
//! end, and the end face's own surface, continued, cuts it back
//! ([`crate::on_edge::cut_ends`]). A plane, or a net proved a graph; no other surface is taken
//! (a line along the edge may cross a sphere twice where the trimmed end is crossed once).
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
use scx_num::cert::{Basis, Cert, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{About, NurbsSurface};
use scx_surface::Surface;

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
/// at a merged point the zone off its curve ([`restated`], row `PF9311`): 1e-9 at a zone of 1e-5. The rounding of
/// that distance and of a flat net's own plane is under it; a distance that carries anything is not.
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
    // perf: per end net, 64 enclosures of each edge of the region and of its derivative, 64 of each
    // curved face and its partials, and its normal over parts quartered until none leans more than
    // the rails do
    pub(crate) fn of(&self, w: &Brep, caps: &[FaceId], near: f64) -> Option<Self> {
        let capped: Vec<EdgeId> = caps
            .iter()
            .filter_map(|c| w.face(*c))
            .flat_map(|c| c.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect();
        let mut reach: Vec<(f64, [f64; 16])> = Vec::new();
        let mut lean: f64 = 0.0;
        let mut slack: f64 = 0.0;
        let mut far: f64 = 0.0;
        let mut held = |[x, y, z]: [Ivl; 3]| {
            let to = WAYS.map(|[a, b]| (x * Ivl::from(a) + y * Ivl::from(b)).hi);
            let whole = z.is_finite() && to.iter().all(|r| r.is_finite());
            far = far.max((x.square() + y.square()).sqrt().hi);
            reach.push((z.lo, to));
            whole.then_some(())
        };
        for e in w.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            for (a, b) in fine(*interval) {
                held(self.run(curve, a, b))?;
            }
            if !capped.contains(&e.id()) {
                lean = lean.max(leans(curve, *interval, &self.axes)?);
            }
        }
        for f in w.faces().filter(|f| !caps.contains(&f.id())) {
            let (s, uv) = (f.surface(), f.uv_cover()?);
            lean = lean.max(tilts(s, uv, &self.axes, lean)?);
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
            for c in cells(uv)? {
                let form = s.along_form(c)?;
                let [x, y, z] = self.axes.map(|a| {
                    let foot = dot([self.foot.x, self.foot.y, self.foot.z].map(Ivl::from), a);
                    form.range_along(a).map(|r| r - foot)
                });
                held([x?, y?, z?])?;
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

/// The most the nearest direction in `s` over `uv` leans off the edge: that of the edge's own
/// projection onto the tangent plane, `|n . a| / |n x a|`.
fn tilt(s: &Surface, uv: Extent2d, axes: &[Vec3; 3]) -> Option<f64> {
    let n = s.normal_direction_over(uv)?;
    let [x, y, z] = axes.map(|a| dot([n.x, n.y, n.z], a));
    let across = (x.square() + y.square()).sqrt().lo;
    (across > 0.0 && z.is_finite()).then(|| z.mag() / across * (1.0 + ROOM))
}

/// The most [`tilt`] is over `uv`, where that is more than `least`, else `least`: a part that is
/// not proved below it is quartered, [`DEEP`] times at most, and then taken as it reads.
fn tilts(s: &Surface, uv: Extent2d, axes: &[Vec3; 3], least: f64) -> Option<f64> {
    let mut most = least;
    let mut open = vec![(uv, 0)];
    while let Some((c, deep)) = open.pop() {
        match tilt(s, c, axes) {
            Some(t) if t <= most => {}
            read if deep == DEEP => most = most.max(read?),
            _ => {
                open.extend(quarters(c)?.map(|c| (c, deep + 1)));
            }
        }
    }
    Some(most)
}

/// The end `cut` carried on until it is proved to part `s` as one sheet (the module docs), and
/// how far that moves the region's end, at most: no more than `left`. `None` where it is not
/// proved, or its surface is neither a plane nor a net.
// perf: five times PIECES^2 enclosures of a net's first partials per net end, and up to 4^DEEP for a piece
// the region may just reach; only for a region that ends on a net
pub(crate) fn end_sheet(cut: &EndCut, s: &Swath, left: f64) -> Option<(Surface, f64)> {
    let out = s.axes[2];
    let net = match &cut.by {
        Surface::Nurbs(net) => net,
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
/// stands off its curve past that ([`ends_off`], row `PF9311`): what it states is that end's distance, the zone and its
/// rounding, which the faces do not move. The whole sum may then stand past the resolution by a rounding
/// ([`MERGED_PAST`]) and no more, whatever share of it is the end's and whatever is carried: neither a distance truly
/// carried nor an end read loosely far from the origin passes. The sum is recorded whole, with its basis, as every other. Not within the half of it a fitted surface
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
        let basis = match rests.map_or(r.basis, |b| r.basis.join(b)) {
            Basis::Certified(c) => Basis::Certified(more(c)),
            Basis::Unproven(c) => Basis::Unproven(more(c)),
            b @ (Basis::Measured
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Decided { .. }
            | Basis::Several(_)) => b,
        };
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
/// all of the face ([`crate::flat::whole`], the box [`crate::own_plane::of_net`] reads, on both sides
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
    let whole = crate::flat::whole(face)?;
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
