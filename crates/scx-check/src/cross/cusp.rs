// Written for solidcorex. Apache-2.0.
//! Two pole charts meeting at a cusp (row `PF5556`; the `cross` module doc, "Corners decided
//! first").
//!
//! Two faces collapsed to a vertex they share, each a pole chart whose every iso line leaves
//! the vertex along one direction `e` (the source's tangents there parallel, so no tangent
//! plane: no pole factor, and the corner ball's pole routes do not apply), meet along a
//! smooth joint into the vertex. Beside the joint the edge's tangent and both faces'
//! across-partials all lie along `e` to first order, so the tube bound along the joint
//! degenerates and the intersector cannot settle the faces lying within the allowance of each
//! other there. This module decides the pair over a neighbourhood of the vertex on its
//! second-order, "blown-up" reading.
//!
//! **The reading.** In one frame for both faces, its origin the vertex and its first axis
//! `e`, write a point as `(X, eta)`, `eta` its two coordinates across `e`. On each face put
//! `s` the radial parameter, inward from the collapsed side (`s = 0`), and `t` along it. Where
//! `X(0, t) = 0`, `eta(0, t) = eta_s(0, t) = 0` and `X_s >= m > 0` over the radial sweep, a
//! point at `s > 0` has `X > 0` and, by Taylor's theorem with the integral remainder over the
//! whole segment from 0 to `s`, `Q = eta / X^2` lies in `(hull eta_ss / 2) / (hull X_s)^2`,
//! the hulls over `[0, s] x t`. Where the frame or the vertex leave a constant or linear
//! residual (`eta(0, t)`, `eta_s(0, t)`, `X(0, t)` enclosed but not zero), it is kept, never
//! dropped before the division: over `s` in `[s0, s1]`, `s0 > 0`,
//! `Q = (eta(0)/s^2 + eta_s(0)/s + eta_ss/2) / (X(0)/s + X_s)^2`, and a cell reaching
//! `s = 0` is left open.
//!
//! **Cells.** A common point of the two faces at positive `X` has equal `X` and equal `Q`.
//! A pair of cells (one of each face) is decided where (1) their `X` ranges are apart, or
//! (2) their `Q` boxes are apart in a component: no common point (the exact crossing
//! question only; a `Q` gap gives no clearance at the vertex), or (3) every point of one
//! face's cell lies within the room (the allowance less that face's accuracy) of the shared
//! edge: for each `X` in the two cells' overlap the face's own iso line along the edge (its
//! pcurve, a straight line at the joint's `t`) has a point at that same `X` (its `X` is
//! continuous from 0 and reaches past the overlap), whose `Q` lies in the line's enclosure
//! over the radial stretch where its `X` can be in the overlap, so the two points lie within
//! `X^2 |Q_cell - Q_edge|`, read through the frame's distortion; the image lies within the
//! face's accuracy of the edge. One face suffices: a common point is within the allowance of
//! the joint, the faces' touch there. Else one cell is halved: radially toward the vertex
//! where a residual leaves its `Q` open there, otherwise along, the one whose `Q` box is the
//! wider (a `Q` reading is taken over the radial sweep from 0, so only halving along narrows
//! it), and the pairs it makes decided, to [`DEPTH`] halvings; a pair left at the last is
//! undecided, and nothing is taken.
//!
//! **What is taken.** A face's chart (its uv box from its collapsed side to the radial depth)
//! may be decided **alone**: every cell, read on its own `X` range, within the allowance of
//! the vertex (0) or within the room of the joint (3). A common point there lies within the
//! allowance of that face's boundary, the score the verdict reads being the lesser of the two
//! faces' (as a corner ball's hole, taken from each face on its own), so the chart is taken out
//! of every ask of that face, whatever the other face's point (a return from elsewhere on it
//! too). Where neither face's chart is decided alone, the pairs of cells are decided as above
//! and only the product `A0 x B0` is taken: an ask of the pair is cut so that its part in
//! `A0` against its part in `B0` is not asked, while `A0` against the rest of `B` and the rest
//! of `A` against `B0` stay asked (a `Q` gap says nothing of a return from elsewhere). Each
//! core's depth is chosen from the geometry before anything is asked, on its own: the depth
//! to which the whole chart's `Q` reading puts it within the room of the joint ([`sized`]),
//! never the runs' (a deeper core would lose its own proof); within the stretch of the
//! joint's pcurve and short of a radial break of continuity (a hull of second partials across
//! a break of the first misses the jump).
//!
//! **The transition** (review 1218zz61). Past the cores the tubes' dropped runs reach far
//! (on `equal` to `X` ~0.12), where no `Q` hull from 0 is narrow enough. There the faces are
//! read on first partials: `X = e . (P - V)` and `Y = y . (P - V)`, `y` across the pair
//! (from the first face's far side to the second's, read blown up at the cores' depth, less
//! its part along `e`; the joint's own across direction can turn back on a face). Where `X_s > 0`,
//! at a fixed `X` the face's `Y` moves along `t` as `J / X_s`, `J = X_s Y_t - X_t Y_s`; with `J`
//! of one sign over a face's region (cells halved to a sign, the partials hulled over knot
//! pieces), its `Y` at a fixed `X` lies strictly on one side of its joint's, the side given by
//! the sign and the direction of `t` from the joint into the face. Taken is the product of
//! each face's region `[core, outer]` over its whole `t` range, `outer` twice its run's depth,
//! only where (1) the regions' `X` range `[x_lo, x_hi]` is bracketed on each face, for every
//! `t`, by an inner depth (its line's `X` at most `x_lo`) and, piece by piece along `t`, a far
//! one (at least `x_hi`),
//! the sign proved over all of it, so each point's fixed-`X` path runs to the joint within
//! it; (2) the two joint lines are one curve exactly: each a row the net holds (the joint at
//! a clamped end of the knot vector across it, no knot inserted), its homogeneous controls
//! (`w P`, `w`) and its knots' depths (each offset from the collapsed side exact) equal, so at
//! one `X` the joints' `Y` agree (review 1218zz93: quotients equal once rounded say nothing);
//! and (3) the faces lie on
//! opposite sides. A common point then lies on the joint. The cores are cut from their own
//! asks; every other product (a region against the rest of the other face, a remote return)
//! stays asked. An exact crossing question only: monotone `Y` gives no clearance.
// perf: two jet enclosures per cell read (four more where it is read against the joint),
// each charged one unit with the stop checked, as are the frame's, the sizing sweeps' and the
// transition's chord reads; only at a vertex both faces of a pair are collapsed to with their
// charts cusped there.

use scx_brep::{EdgeId, Face, UseGeom, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::patch::Jet;

/// How many times a pair of cells is halved before it is left undecided.
const DEPTH: usize = 24;

/// How many pairs of cells are read at most before the pair is left undecided.
const CELLS: usize = 4096;

/// One face's pole chart at the vertex: its radial parameter `s` along `radial`, from the
/// collapsed side `s0` inward by `inward` (+-1) to `depth`, and its other parameter over
/// `along`; the joint's iso line at `joint`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Chart {
    radial: ParamAxis,
    s0: f64,
    inward: f64,
    depth: f64,
    along: (f64, f64),
    joint: f64,
    /// How far the joint's pcurve runs from the collapsed side: its witnesses' stretch.
    reach: f64,
    /// How far the surface runs from the collapsed side short of a radial break of continuity
    /// of its first partials ([`smooth_depth`]): kept through [`Chart::to_depth`], so no
    /// witness reads a hull of second partials across the break.
    smooth: f64,
}

/// The uv box of depths `[lo, hi]` along `radial` from `s0` by `inward`, and `t` over `t`.
fn uv_box(
    radial: ParamAxis,
    (s0, inward): (f64, f64),
    (lo, hi): (f64, f64),
    (t0, t1): (f64, f64),
) -> Option<Extent2d> {
    let (a, b) = (s0 + inward * lo, s0 + inward * hi);
    let (s_lo, s_hi) = (a.min(b), a.max(b));
    match radial {
        ParamAxis::U => Extent2d::from_bounds(s_lo, t0, s_hi, t1),
        ParamAxis::V => Extent2d::from_bounds(t0, s_lo, t1, s_hi),
    }
}

/// The side of a face's box that is collapsed to a vertex: its radial parameter along
/// `radial`, from the side `s0` inward by `inward` (+-1), `depth` the whole box's, and its
/// other parameter over `along`.
#[derive(Clone, Copy, Debug)]
pub(super) struct PoleSide {
    pub(super) radial: ParamAxis,
    s0: f64,
    inward: f64,
    pub(super) depth: f64,
    pub(super) along: (f64, f64),
}

impl PoleSide {
    /// The unit square's side `u = 0`.
    #[cfg(test)]
    pub(super) fn unit() -> Self {
        Self {
            radial: ParamAxis::U,
            s0: 0.0,
            inward: 1.0,
            depth: 1.0,
            along: (0.0, 1.0),
        }
    }

    /// The uv box of radial depths `s` and `t` over `t`.
    pub(super) fn uv(&self, s: (f64, f64), t: (f64, f64)) -> Option<Extent2d> {
        uv_box(self.radial, (self.s0, self.inward), s, t)
    }

    /// The radial first partial of `j`, inward.
    pub(super) fn inward_of(&self, j: &Jet) -> Vec3<Ivl> {
        let d = match self.radial {
            ParamAxis::U => j.su,
            ParamAxis::V => j.sv,
        };
        if self.inward > 0.0 { d } else { -d }
    }
}

/// The side of face `f`'s box `uv` collapsed to `vertex`; `None` where its loop passes no
/// collapsed use there, or passes it off the box's sides.
pub(super) fn pole_side(f: Face<'_>, uv: Extent2d, vertex: VertexId) -> Option<PoleSide> {
    let radial = match super::corner::collapsed_along(f, vertex)? {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let foot = super::corner::foot(f, vertex)?;
    let (s_foot, lo, hi, along) = match radial {
        ParamAxis::U => (foot.x, uv.x_min(), uv.x_max(), (uv.y_min(), uv.y_max())),
        ParamAxis::V => (foot.y, uv.y_min(), uv.y_max(), (uv.x_min(), uv.x_max())),
    };
    let (s0, inward) = if s_foot == lo {
        (lo, 1.0)
    } else if s_foot == hi {
        (hi, -1.0)
    } else {
        return None;
    };
    Some(PoleSide {
        radial,
        s0,
        inward,
        depth: hi - lo,
        along,
    })
}

impl Chart {
    /// The uv box of radial depths `[lo, hi]` and `t` over `t`.
    fn uv(&self, s: (f64, f64), t: (f64, f64)) -> Option<Extent2d> {
        uv_box(self.radial, (self.s0, self.inward), s, t)
    }

    /// The face's neighbourhood of the vertex this chart decides.
    pub(super) fn region(&self) -> Option<Extent2d> {
        self.uv((0.0, self.depth), self.along)
    }

    /// The radial partials of `j` (`S_s` and `S_ss`, inward).
    fn radial_of(&self, j: &Jet) -> ([Ivl; 3], [Ivl; 3]) {
        let (d1, d2) = match self.radial {
            ParamAxis::U => (j.su, j.suu),
            ParamAxis::V => (j.sv, j.svv),
        };
        let sign = |x: Ivl| {
            if self.inward > 0.0 {
                x
            } else {
                Ivl::new(-x.hi, -x.lo)
            }
        };
        ([sign(d1.x), sign(d1.y), sign(d1.z)], [d2.x, d2.y, d2.z])
    }
}

/// Face `f`'s pole chart at `vertex` over its box `uv`, on its surface `s` (a NURBS surface),
/// with the joint along the pcurve of a shared edge in `shared` into the vertex: a straight
/// line along `s` at one `t`, from the collapsed side. `None` where the face is not so.
pub(super) fn chart(
    f: Face<'_>,
    s: &Surface,
    uv: Extent2d,
    vertex: VertexId,
    shared: &[EdgeId],
) -> Option<Chart> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let PoleSide {
        radial,
        s0,
        inward,
        depth: whole,
        along: t_range,
    } = pole_side(f, uv, vertex)?;
    let pick = |p: scx_num::vector2d::Point2| match radial {
        ParamAxis::U => (p.x, p.y),
        ParamAxis::V => (p.y, p.x),
    };
    // The joint: a shared edge's use into the vertex, a straight pcurve at one `t`.
    let mut joint = None;
    for u in f.loops().flat_map(scx_brep::Loop::uses) {
        if !shared.contains(&u.edge().id()) {
            continue;
        }
        if u.start().id() != vertex && u.end().id() != vertex {
            continue;
        }
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        if !matches!(curve, Curve2::Line(_)) {
            continue;
        }
        let (p, q) = (
            pick(curve.point(interval.min())),
            pick(curve.point(interval.max())),
        );
        if p.1 != q.1 {
            continue;
        }
        // From the collapsed side inward: the far end's depth.
        let (near, far) = if (p.0 - s0).abs() <= (q.0 - s0).abs() {
            (p.0, q.0)
        } else {
            (q.0, p.0)
        };
        if near != s0 {
            continue;
        }
        joint = Some((p.1, (far - s0) * inward));
    }
    let (joint, reach) = joint?;
    let smooth = smooth_depth(n, radial, s0, inward);
    let depth = reach.min(smooth).min(whole);
    (depth.is_finite() && depth > 0.0).then_some(Chart {
        radial,
        s0,
        inward,
        depth,
        along: t_range,
        joint,
        reach,
        smooth,
    })
}

/// The radial depth from the collapsed side `s0` (inward `inward`) of the first break of
/// continuity of `n`'s first partials across `radial`: a knot of multiplicity at least the
/// degree, its multiplicity read at the knot's own value. The depth is the knot's offset,
/// lowered where it rounds so that the box it gives back (`s0 + inward * depth`, as
/// [`Chart::uv`] forms it) would reach past the knot; infinite where there is none.
fn smooth_depth(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    radial: ParamAxis,
    s0: f64,
    inward: f64,
) -> f64 {
    let kv = n.knot_vector(radial);
    let degree = n.degree(radial);
    kv.knots()
        .iter()
        .filter(|&&k| (k - s0) * inward > 0.0 && kv.multiplicity(k) >= degree)
        .map(|&k| {
            let mut d = (k - s0) * inward;
            while d > 0.0 && (s0 + inward * d - k) * inward > 0.0 {
                d = d.next_down();
            }
            d
        })
        .filter(|&d| d > 0.0)
        .fold(f64::INFINITY, f64::min)
}

impl Chart {
    /// This chart with its depth cut to `depth` where shallower.
    pub(super) fn to_depth(mut self, depth: f64) -> Self {
        self.depth = self.depth.min(depth);
        self
    }

    /// The radial depth of `bx` from the collapsed side, as far as it reaches.
    pub(super) fn depth_of(&self, bx: Extent2d) -> f64 {
        let (lo, hi) = match self.radial {
            ParamAxis::U => (bx.x_min(), bx.x_max()),
            ParamAxis::V => (bx.y_min(), bx.y_max()),
        };
        ((lo - self.s0) * self.inward).max((hi - self.s0) * self.inward)
    }
}

/// The frame: its origin, and its rows (the first `e`), with the bound `1 / sigma_min` of
/// its distortion, rounded up.
struct Frame {
    origin: [Ivl; 3],
    rows: [[f64; 3]; 3],
    stretch: f64,
}

/// One enclosure's charge: the stop checked, one unit of the budget spent.
pub(super) fn tick(budget: &mut Budget, stop: &Stop) -> Result<(), Open> {
    stop.check().map_err(|_| Open::Cancelled)?;
    budget.charge(1).map_err(|_| Open::Exhausted)
}

/// The frame of the cusp at `at`, `e` the first face's radial direction at its pole's middle,
/// where both faces' radial partials there lie along `e`, the same way. `Ok(None)` where
/// there is none; each enclosure charged.
fn frame(
    at: Point3,
    s: [&Surface; 2],
    c: [&Chart; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Frame>, Open> {
    let mut dir = |s: &Surface, c: &Chart| -> Result<Option<[f64; 3]>, Open> {
        tick(budget, stop)?;
        let mid = 0.5 * (c.along.0 + c.along.1);
        let Some(j) = c.uv((0.0, 0.0), (mid, mid)).and_then(|uv| s.jet_over(uv)) else {
            return Ok(None);
        };
        let (d, _) = c.radial_of(&j);
        Ok(Some([d[0].mid(), d[1].mid(), d[2].mid()]))
    };
    let [sa, sb] = s;
    let [ca, cb] = c;
    let (Some(da), Some(db)) = (dir(sa, ca)?, dir(sb, cb)?) else {
        return Ok(None);
    };
    Ok(frame_of(at, da, db))
}

/// The frame of [`frame`] from the two faces' radial directions `da` and `db` at the vertex.
fn frame_of(at: Point3, da: [f64; 3], db: [f64; 3]) -> Option<Frame> {
    let len = scx_num::fmath::hypot(scx_num::fmath::hypot(da[0], da[1]), da[2]);
    if !(len.is_finite() && len > 0.0) {
        return None;
    }
    let e = da.map(|x| x / len);
    // the same way along `e`, and no turn between the two to first order
    let dot = e[0] * db[0] + e[1] * db[1] + e[2] * db[2];
    if dot <= 0.0 {
        return None;
    }
    // A second axis square to `e`, off the coordinate axis least along it, and the third
    // their cross product: exact where `e` is a coordinate axis.
    let k = (0..3)
        .min_by(|&i, &j| {
            let at = |k: usize| e.get(k).map_or(f64::INFINITY, |x| x.abs());
            at(i).total_cmp(&at(j))
        })
        .unwrap_or(0);
    let mut w = [0.0; 3];
    if let Some(x) = w.get_mut(k) {
        *x = 1.0;
    }
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let unit = |v: [f64; 3]| {
        let l = scx_num::fmath::hypot(scx_num::fmath::hypot(v[0], v[1]), v[2]);
        (l.is_finite() && l > 0.0).then(|| v.map(|x| x / l))
    };
    let e2 = unit(cross(e, w))?;
    let e3 = unit(cross(e, e2))?;
    let rows = [e, e2, e3];
    // Distortion: |M M^T - I| entrywise, enclosed; sigma_min^2 >= 1 - (row sum).
    let iv = |x: f64| Ivl::new(x, x);
    let mut off = 0.0_f64;
    for (i, r) in rows.iter().enumerate() {
        let mut sum = 0.0;
        for (j, q) in rows.iter().enumerate() {
            let d = (0..3).fold(Ivl::new(0.0, 0.0), |acc, k| {
                acc + iv(r.get(k).copied().unwrap_or(0.0)) * iv(q.get(k).copied().unwrap_or(0.0))
            });
            let d = if i == j { d - iv(1.0) } else { d };
            sum = round_up(sum + d.mag());
        }
        off = off.max(sum);
    }
    if off >= 0.5 {
        return None;
    }
    let low = (Ivl::new(1.0, 1.0) - Ivl::new(off, off)).sqrt();
    let stretch = round_up(1.0 / low.lo);
    let p = [at.x, at.y, at.z];
    let origin = rows.map(|r| {
        (0..3).fold(Ivl::new(0.0, 0.0), |acc, k| {
            acc + iv(r.get(k).copied().unwrap_or(0.0)) * iv(p.get(k).copied().unwrap_or(0.0))
        })
    });
    Some(Frame {
        origin,
        rows,
        stretch,
    })
}

/// A cell of one face: radial `[lo, hi]`, along `t`.
#[derive(Clone, Copy, Debug)]
struct Cell {
    s: (f64, f64),
    t: (f64, f64),
}

/// What is known of a cell: its `X` range and its `Q` box; `None` where not enclosed (or
/// open at the vertex).
#[derive(Clone, Copy, Debug)]
struct Read {
    x: Ivl,
    /// `None` at the vertex where a residual leaves `Q` unbounded.
    q: Option<[Ivl; 2]>,
    /// A bound on the distance of the cell's points from the vertex.
    far: f64,
}

/// One face's surface and chart in the frame.
struct Side<'s> {
    s: &'s Surface,
    c: Chart,
    /// `X(0, t)`, `eta(0, t)` and `eta_s(0, t)` over the whole pole side.
    pole: [Ivl; 5],
    acc: f64,
}

fn sq(x: Ivl) -> Ivl {
    if x.lo >= 0.0 {
        x * x
    } else if x.hi <= 0.0 {
        Ivl::new(-x.hi, -x.lo) * Ivl::new(-x.hi, -x.lo)
    } else {
        let m = x.mag();
        Ivl::new(0.0, (Ivl::new(m, m) * Ivl::new(m, m)).hi)
    }
}

fn zero(x: Ivl) -> bool {
    x.lo == 0.0 && x.hi == 0.0
}

impl Side<'_> {
    /// The jet over the chart's box of `s x t`, in the frame (its rows applied to each
    /// vector; the point not yet less the origin). Enclosed in space and mapped, so a box
    /// of no width (the pole side, the joint's line) is read as any other.
    /// Each enclosure charged ([`tick`]); `Ok(None)` where it is not enclosed.
    fn jet(
        &self,
        f: &Frame,
        s: (f64, f64),
        t: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Jet>, Open> {
        tick(budget, stop)?;
        let Some(j) = self.c.uv(s, t).and_then(|uv| self.s.jet_over(uv)) else {
            return Ok(None);
        };
        let map = |v: Vec3<Ivl>| {
            let [x, y, z] = f.rows.map(|[a, b, c]| {
                Ivl::new(a, a) * v.x + Ivl::new(b, b) * v.y + Ivl::new(c, c) * v.z
            });
            Vec3::new(x, y, z)
        };
        Ok(Some(Jet {
            p: map(j.p),
            su: map(j.su),
            sv: map(j.sv),
            suu: map(j.suu),
            suv: map(j.suv),
            svv: map(j.svv),
        }))
    }
}

impl<'s> Side<'s> {
    /// The face's side of the pair, read at its pole side; `Ok(None)` where it is not enclosed,
    /// or where the face's radial axis is periodic (review 1218zz9b): [`smooth_depth`] scans
    /// the stored knots only, while [`Surface::jet_over`] wraps a shifted box to the base
    /// domain, so a witness could read across a repeated crease. Every core is read through
    /// a side (sizing, a face alone, the cores' product), so such a chart is declined before
    /// either core is sized or taken and its product stays asked.
    fn new(
        s: &'s Surface,
        c: Chart,
        f: &Frame,
        acc: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Open> {
        if let Surface::Nurbs(n) = s
            && n.period(c.radial).is_some()
        {
            return Ok(None);
        }
        let mut side = Side {
            s,
            c,
            pole: [Ivl::new(0.0, 0.0); 5],
            acc,
        };
        let Some(j) = side.jet(f, (0.0, 0.0), c.along, budget, stop)? else {
            return Ok(None);
        };
        let (d1, _) = c.radial_of(&j);
        let [o0, o1, o2] = f.origin;
        side.pole = [j.p.x - o0, j.p.y - o1, j.p.z - o2, d1[1], d1[2]];
        Ok(Some(side))
    }
}

impl Side<'_> {
    /// The cell's `X` range and `Q` box.
    /// Each enclosure charged; `Ok(None)` where the cell is not enclosed.
    fn read(
        &self,
        f: &Frame,
        cell: Cell,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Read>, Open> {
        let (s0, s1) = cell.s;
        let Some(whole) = self.jet(f, (0.0, s1), cell.t, budget, stop)? else {
            return Ok(None);
        };
        let (d1, d2) = self.c.radial_of(&whole);
        let xs = d1[0];
        if xs.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        let Some(here) = self.jet(f, cell.s, cell.t, budget, stop)? else {
            return Ok(None);
        };
        let [o0, o1, o2] = f.origin;
        let (x, y, z) = (here.p.x - o0, here.p.y - o1, here.p.z - o2);
        let far = round_up(
            round_up(scx_num::fmath::hypot(
                scx_num::fmath::hypot(x.mag(), y.mag()),
                z.mag(),
            )) * f.stretch,
        );
        let [x0, e0y, e0z, e1y, e1z] = self.pole;
        let half = Ivl::new(0.5, 0.5);
        let q = if s0 == 0.0 {
            if ![x0, e0y, e0z, e1y, e1z].into_iter().all(zero) {
                return Ok(x.is_finite().then_some(Read { x, q: None, far }));
            }
            let den = sq(xs);
            [d2[1] * half / den, d2[2] * half / den]
        } else {
            let inv = Ivl::new(1.0, 1.0) / Ivl::new(s0, s1);
            let den = sq(x0 * inv + xs);
            let inv2 = sq(inv);
            [
                (e0y * inv2 + e1y * inv + d2[1] * half) / den,
                (e0z * inv2 + e1z * inv + d2[2] * half) / den,
            ]
        };
        let q = q.iter().all(|v| v.is_finite()).then_some(q);
        Ok(x.is_finite().then_some(Read { x, q, far }))
    }

    /// How far `cell`'s points (read `r`) at an `X` in `over` may lie from the joint's iso
    /// line's point at the same `X` (module doc, "Cells", (3)): the bound in space, and the
    /// least gap of the two `Q` readings (a cell whose points at the overlap's top lie past
    /// the room on it cannot be proved near by halving it along). `None` where the line gives
    /// no witness over `over`.
    fn joint_gap(
        &self,
        f: &Frame,
        r: &Read,
        over: Ivl,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, Open> {
        let c = &self.c;
        let [x0, ..] = self.pole;
        if over.lo < x0.hi {
            return Ok(None);
        }
        let line = (c.joint, c.joint);
        // The line out past the chart's depth (twice it, within the joint's reach and short of
        // a radial break: the hull of second partials across one misses the jump of the
        // first), where the line's X runs on past the cells'.
        let far_end = c.reach.min(c.smooth).min(2.0 * c.depth);
        let Some(whole) = self.jet(f, (0.0, far_end), line, budget, stop)? else {
            return Ok(None);
        };
        let (d1, _) = c.radial_of(&whole);
        let xs = d1[0];
        if xs.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        // the line reaches past the overlap's top: its X at its far end
        let Some(end) = self.jet(f, (far_end, far_end), line, budget, stop)? else {
            return Ok(None);
        };
        if (end.p.x - f.origin[0])
            .lo
            .partial_cmp(&over.hi)
            .is_none_or(core::cmp::Ordering::is_lt)
        {
            return Ok(None);
        }
        // the radial stretch where the line's X can be in `over`
        let lo = ((Ivl::new(over.lo, over.lo) - x0) / xs).lo.max(0.0);
        let hi = ((Ivl::new(over.hi, over.hi) - x0) / xs).hi.min(far_end);
        if lo.partial_cmp(&hi).is_none_or(core::cmp::Ordering::is_gt) {
            return Ok(None);
        }
        let Some(rq) = r.q else {
            return Ok(None);
        };
        let cell = Cell {
            s: (lo, hi),
            t: line,
        };
        let Some(e) = self.read(f, cell, budget, stop)?.and_then(|r| r.q) else {
            return Ok(None);
        };
        let x2 = sq(over).hi;
        let gap = |a: Ivl, b: Ivl| (a - b).mag();
        let apart = |a: Ivl, b: Ivl| (a.lo - b.hi).max(b.lo - a.hi).max(0.0);
        let g = scx_num::fmath::hypot(gap(rq[0], e[0]), gap(rq[1], e[1]));
        let least = scx_num::fmath::hypot(apart(rq[0], e[0]), apart(rq[1], e[1]));
        let bound = round_up(round_up(round_up(x2 * round_up(g)) * f.stretch) + self.acc);
        Ok(Some((bound, least)))
    }

    /// Whether every point of `cell` (read `r`) at an `X` in `over` lies within the room
    /// `room` of the joint's iso line's point at the same `X` (module doc, "Cells", (3)).
    fn near_joint(
        &self,
        f: &Frame,
        r: &Read,
        over: Ivl,
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Open> {
        Ok(self
            .joint_gap(f, r, over, budget, stop)?
            .is_some_and(|(bound, _)| bound <= room))
    }

    /// Whether every point of the chart lies within the allowance of the vertex or within the
    /// room of the joint on its own (module doc, "What is taken", a face alone): its cells
    /// read on their own `X` ranges, halved along (radially toward the vertex while `Q` is
    /// open there, or where the cell's points at its top `X` lie past the room in `Q`), to
    /// [`DEPTH`] halvings and [`CELLS`] cells in all. A cell left at the last, or one reaching
    /// no nearer the vertex whose least `Q` gap at its own least `X` is past the room, leaves
    /// the face undecided alone.
    fn alone(
        &self,
        f: &Frame,
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Open> {
        let room = allowed - self.acc;
        let mut work = vec![(
            Cell {
                s: (0.0, self.c.depth),
                t: self.c.along,
            },
            0_usize,
        )];
        let mut read = 0_usize;
        while let Some((cell, level)) = work.pop() {
            read += 1;
            if read > CELLS {
                return Ok(false);
            }
            let Some(r) = self.read(f, cell, budget, stop)? else {
                return Ok(false);
            };
            // (0) within the allowance of the vertex
            if r.far + self.acc <= allowed {
                continue;
            }
            let over = Ivl::new(r.x.lo.max(0.0), r.x.hi);
            let gap = match r.q {
                Some(_) => self.joint_gap(f, &r, over, budget, stop)?,
                None => None,
            };
            if gap.is_some_and(|(bound, _)| bound <= room) {
                continue;
            }
            if level >= DEPTH {
                return Ok(false);
            }
            // Radially where `Q` is open at the vertex, or where the cell's top `X` alone
            // keeps it from the room (its lower half reaches nearer the vertex); along
            // otherwise. A cell off the vertex past the room at its own least `X` is not near.
            let past = |x: f64, least: f64| round_up(sq(Ivl::new(x, x)).lo * least) > room;
            let radial = match gap {
                None => true,
                Some((_, least)) => {
                    if past(over.lo, least) {
                        return Ok(false);
                    }
                    cell.s.0 == 0.0 && past(over.hi, least)
                }
            };
            for h in halves(cell, radial) {
                work.push((h, level + 1));
            }
        }
        Ok(true)
    }
}

/// Halves of `cell`: radially where its radial span is the wider in `X` terms, else along.
fn halves(cell: Cell, radial: bool) -> [Cell; 2] {
    if radial {
        let m = 0.5 * (cell.s.0 + cell.s.1);
        [
            Cell {
                s: (cell.s.0, m),
                ..cell
            },
            Cell {
                s: (m, cell.s.1),
                ..cell
            },
        ]
    } else {
        let m = 0.5 * (cell.t.0 + cell.t.1);
        [
            Cell {
                t: (cell.t.0, m),
                ..cell
            },
            Cell {
                t: (m, cell.t.1),
                ..cell
            },
        ]
    }
}

/// Why the cusp pair is not decided.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Open {
    /// No frame, or a face not enclosed.
    Unread,
    /// A pair of cells left at the last halving.
    Cells,
    /// The budget ran out.
    Exhausted,
    /// Cancelled.
    Cancelled,
}

/// Whether the faces on `s` with pole charts `c` at the vertex `at` meet in their charts'
/// neighbourhoods only along the joint (module doc): every pair of cells decided. `allowed`
/// the pair's allowance, `accs` each face's accuracy.
pub(super) fn decided(
    at: Point3,
    s: [&Surface; 2],
    c: [Chart; 2],
    accs: [f64; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Open> {
    let f = frame(at, s, [&c[0], &c[1]], budget, stop)?.ok_or(Open::Unread)?;
    let [sa, sb] = s;
    let [ca, cb] = c;
    let sides = [
        Side::new(sa, ca, &f, accs[0], budget, stop)?.ok_or(Open::Unread)?,
        Side::new(sb, cb, &f, accs[1], budget, stop)?.ok_or(Open::Unread)?,
    ];
    let whole = |c: &Chart| Cell {
        s: (0.0, c.depth),
        t: c.along,
    };
    let mut work = vec![(whole(&ca), whole(&cb), 0_usize)];
    let mut read = 0_usize;
    while let Some((a, b, level)) = work.pop() {
        read += 1;
        if read > CELLS {
            return Err(Open::Cells);
        }
        let reads = [
            sides[0].read(&f, a, budget, stop)?,
            sides[1].read(&f, b, budget, stop)?,
        ];
        let mut bounded = false;
        if let [Some(ra), Some(rb)] = &reads {
            // (0) one face's cell within the allowance of the vertex, on the joint
            if ra.far + sides[0].acc <= allowed || rb.far + sides[1].acc <= allowed {
                continue;
            }
            // (1) apart in X
            if ra.x.hi < rb.x.lo || rb.x.hi < ra.x.lo {
                continue;
            }
            bounded = ra.q.is_some() && rb.q.is_some();
            // (2) apart in Q
            if let (Some(qa), Some(qb)) = (ra.q, rb.q)
                && qa.iter().zip(&qb).any(|(x, y)| x.hi < y.lo || y.hi < x.lo)
            {
                continue;
            }
            // (3) one face's cell within the room of the joint at the same X
            let over = Ivl::new(ra.x.lo.max(rb.x.lo).max(0.0), ra.x.hi.min(rb.x.hi));
            if bounded {
                let [sd0, sd1] = &sides;
                if sd0.near_joint(&f, ra, over, allowed - sd0.acc, budget, stop)?
                    || sd1.near_joint(&f, rb, over, allowed - sd1.acc, budget, stop)?
                {
                    continue;
                }
            }
        }
        if level >= DEPTH {
            return Err(Open::Cells);
        }
        // Halve one cell: radially toward the vertex where a residual leaves its `Q`
        // unbounded there (each such cell), else along the cell whose `Q` box is the wider
        // (along is what narrows a `Q` reading; it is taken over the radial sweep from 0).
        let [ra, rb] = reads;
        let open = |r: &Option<Read>| r.is_some_and(|r| r.q.is_none());
        let wide = |r: &Option<Read>| {
            r.and_then(|r| r.q).map_or(f64::INFINITY, |q| {
                scx_num::fmath::hypot(q[0].hi - q[0].lo, q[1].hi - q[1].lo)
            })
        };
        let (split_a, split_b, radial) = if !bounded && (open(&ra) || open(&rb)) {
            (open(&ra), open(&rb), true)
        } else if !bounded {
            (true, true, true)
        } else {
            let a_wider = wide(&ra) >= wide(&rb);
            (a_wider, !a_wider, false)
        };
        let xs = if split_a {
            halves(a, radial).to_vec()
        } else {
            vec![a]
        };
        let ys = if split_b {
            halves(b, radial).to_vec()
        } else {
            vec![b]
        };
        for x in &xs {
            for y in &ys {
                work.push((*x, *y, level + 1));
            }
        }
    }
    Ok(())
}

/// Each chart's radial depth out to which its points lie within `room` of the joint on the
/// whole chart's `Q` reading: `X_d = sqrt(room / w)`, `w` the larger diameter of either
/// chart's `Q` hull over its whole sweep (its core, `(hull eta_ss / 2) / (hull X_s)^2`),
/// each face's depth where its `X` is at most `X_d`. Sizing only, chosen from the geometry
/// before anything is asked: the proof ([`decided`]) holds at any depth it decides.
// perf: up to 32 sweeps per face (the whole sweep halved from the vertex), each charged.
fn sized(
    at: Point3,
    s: [&Surface; 2],
    c: [Chart; 2],
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, Open> {
    let Some(f) = frame(at, s, [&c[0], &c[1]], budget, stop)? else {
        return Ok(None);
    };
    // Over the whole sweep, or the least halving of it from the vertex where `X_s` is
    // bounded away from 0 (sizing only).
    let mut core = |s: &Surface, c: Chart| -> Result<Option<(f64, f64, f64)>, Open> {
        let Some(side) = Side::new(s, c, &f, 0.0, budget, stop)? else {
            return Ok(None);
        };
        for k in 0..32 {
            let d = c.depth * scx_num::fmath::powi(0.5, k);
            let Some(j) = side.jet(&f, (0.0, d), c.along, budget, stop)? else {
                continue;
            };
            let (d1, d2) = c.radial_of(&j);
            let xs = d1[0];
            if xs.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                continue;
            }
            let den = sq(xs);
            let half = Ivl::new(0.5, 0.5);
            let (qy, qz) = (d2[1] * half / den, d2[2] * half / den);
            let w = scx_num::fmath::hypot(qy.hi - qy.lo, qz.hi - qz.lo);
            return Ok(Some((w, xs.hi, d)));
        }
        Ok(None)
    };
    let [sa, sb] = s;
    let [ca, cb] = c;
    let (Some((wa, xa, ka)), Some((wb, xb, kb))) = (core(sa, ca)?, core(sb, cb)?) else {
        return Ok(None);
    };
    let w = wa.max(wb);
    let x_d = if w > 0.0 {
        (room / w).sqrt()
    } else {
        f64::INFINITY
    };
    let out = [(x_d / xa).min(ka), (x_d / xb).min(kb)];
    Ok(out.iter().all(|v| v.is_finite() && *v > 0.0).then_some(out))
}

/// How many cells of one face's transition its sign proof reads at most.
const SIGN_CELLS: usize = 8192;

/// How many times a cell of the transition's sign proof is halved at most.
const SIGN_DEPTH: usize = 24;

/// How many pieces along `t` the transition's lines of constant depth, and its brackets, are
/// read in.
const LINE_PIECES: u32 = 16;

/// The dot product of `v` with the enclosed vector `w`.
pub(super) fn dot(v: [f64; 3], w: Vec3<Ivl>) -> Ivl {
    let [a, b, c] = v.map(|x| Ivl::new(x, x));
    a * w.x + b * w.y + c * w.z
}

/// The two projections of the transition (module doc, "The transition"): `X = e . (P - V)`
/// and `Y = y . (P - V)`, `V` the vertex enclosed.
struct Proj {
    x: [f64; 3],
    /// `e`, `y` and a third row: the map their partials are enclosed under.
    map: [[f64; 3]; 3],
    ox: Ivl,
}

impl Chart {
    /// The partials `(S_s, S_t)` over a box of this chart, `s` inward, of `(S_u, S_v)`.
    fn st(&self, (su, sv): (Vec3<Ivl>, Vec3<Ivl>)) -> (Vec3<Ivl>, Vec3<Ivl>) {
        let neg = |v: Vec3<Ivl>| {
            if self.inward > 0.0 {
                v
            } else {
                let n = |x: Ivl| Ivl::new(-x.hi, -x.lo);
                Vec3::new(n(v.x), n(v.y), n(v.z))
            }
        };
        match self.radial {
            ParamAxis::U => (neg(su), sv),
            ParamAxis::V => (neg(sv), su),
        }
    }

    /// The direction along `t` from the joint into the face: `+1` where the joint is the
    /// chart's least `t`, `-1` where its greatest; `None` where it is neither.
    fn inward_t(&self) -> Option<f64> {
        if self.joint == self.along.0 {
            Some(1.0)
        } else if self.joint == self.along.1 {
            Some(-1.0)
        } else {
            None
        }
    }

    /// The joint's iso line on `n`, read inward: its knots as depths from the collapsed side
    /// and its homogeneous controls (`w P` and `w`, `w = 1` for a polynomial net) in order of
    /// depth, exactly as stored (review 1218zz93). Only a copied row of the net: the joint at
    /// a clamped end of the knot vector across it (no knot inserted, nothing rounded), on a
    /// net with no period; and only where every knot's offset from the collapsed side is
    /// exact (its rounding error, `two_sum`'s, zero), so equal depths are equal parameters.
    /// `None` otherwise: the product stays asked.
    fn joint_line(&self, n: &scx_nurbs_surface::NurbsSurface<3>) -> Option<JointLine> {
        if n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some() {
            return None;
        }
        let across = match self.radial {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let kv = n.knot_vector(across);
        let ends = kv.degree() + 1;
        let ks = kv.knots();
        let at = |k: &f64| *k == self.joint;
        let count = ks.len().checked_sub(ends)?;
        let index = if ks.iter().take(ends).all(at) {
            0
        } else if ks.iter().rev().take(ends).all(at) {
            count.checked_sub(1)?
        } else {
            return None;
        };
        let net = n.points();
        let homogeneous = |i: usize, j: usize| -> Option<([f64; 3], f64)> {
            match (n.weighted_points(), n.weights()) {
                (Some(wp), Some(w)) => Some((*wp.get(i, j)?, *w.get(i, j)?)),
                (None, None) => Some((*net.get(i, j)?, 1.0)),
                _ => None,
            }
        };
        let radial = n.knot_vector(self.radial);
        let along = radial.knots().len().checked_sub(radial.degree() + 1)?;
        let mut controls = (0..along)
            .map(|r| match self.radial {
                ParamAxis::U => homogeneous(r, index),
                ParamAxis::V => homogeneous(index, r),
            })
            .collect::<Option<Vec<_>>>()?;
        let mut knots = radial
            .knots()
            .iter()
            .map(|&k| exact_difference(k, self.s0).map(|d| d * self.inward))
            .collect::<Option<Vec<f64>>>()?;
        if self.inward < 0.0 {
            knots.reverse();
            controls.reverse();
        }
        Some(JointLine { knots, controls })
    }
}

/// `a - b` where it is exact in `f64` (the error of Knuth's `two_sum` zero); `None` where it
/// rounds or is not finite.
fn exact_difference(a: f64, b: f64) -> Option<f64> {
    let nb = -b;
    let s = a + nb;
    let bp = s - a;
    let ap = s - bp;
    let err = (a - ap) + (nb - bp);
    (s.is_finite() && err == 0.0).then_some(s)
}

/// A joint's iso line read inward (`Chart::joint_line`): knots as depths, homogeneous
/// controls.
#[derive(PartialEq)]
struct JointLine {
    knots: Vec<f64>,
    controls: Vec<([f64; 3], f64)>,
}

/// One face of the transition: its surface and chart.
struct Leg<'a> {
    s: &'a Surface,
    c: Chart,
}

impl Leg<'_> {
    /// The chart's `t` range cut in [`LINE_PIECES`] pieces.
    fn pieces(&self) -> Vec<(f64, f64)> {
        let (t0, t1) = self.c.along;
        let n = f64::from(LINE_PIECES);
        (0..LINE_PIECES)
            .map(|k| {
                let a = t0 + (t1 - t0) * f64::from(k) / n;
                let b = if k + 1 == LINE_PIECES {
                    t1
                } else {
                    t0 + (t1 - t0) * f64::from(k + 1) / n
                };
                (a, b)
            })
            .collect()
    }

    /// `X`'s range over the line of depth `d` and `t` over `t`, enclosed.
    fn line(
        &self,
        p: &Proj,
        d: f64,
        t: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Ivl, Open> {
        stop.check().map_err(|_| Open::Cancelled)?;
        budget.charge(1).map_err(|_| Open::Exhausted)?;
        let j = self
            .c
            .uv((d, d), t)
            .and_then(|uv| self.s.jet1_over(uv))
            .ok_or(Open::Unread)?;
        let x = dot(p.x, j.p) - p.ox;
        x.is_finite().then_some(x).ok_or(Open::Unread)
    }

    /// `X`'s range over the line of depth `d` across the chart's whole `t` range: the hull of
    /// its pieces' enclosures.
    fn across(&self, p: &Proj, d: f64, budget: &mut Budget, stop: &Stop) -> Result<Ivl, Open> {
        let mut out: Option<Ivl> = None;
        for t in self.pieces() {
            let x = self.line(p, d, t, budget, stop)?;
            out = Some(out.map_or(x, |o| o.hull(x)));
        }
        out.ok_or(Open::Unread)
    }

    /// The least of the depths `from`, doubled in turn, and the chart's depth, whose line over
    /// `t` has its least `X` at least `x`: the far side of the bracket there. `None` where none
    /// within the chart.
    fn far(
        &self,
        p: &Proj,
        from: f64,
        x: f64,
        t: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Open> {
        let mut d = from;
        loop {
            let at = d.min(self.c.depth);
            if self.line(p, at, t, budget, stop)?.lo >= x {
                return Ok(Some(at));
            }
            if at >= self.c.depth {
                return Ok(None);
            }
            d *= 2.0;
        }
    }

    /// The sign of `J = X_s Y_t - X_t Y_s` over the chart's depths `[lo, hi]` and `t` over `t`,
    /// with `X_s > 0` there: each cell's first partials enclosed (the hull over its knot
    /// pieces, `Surface::jet1_over`), halved where `X_s` or `J` is not of one sign, to
    /// [`SIGN_DEPTH`] halvings and [`SIGN_CELLS`] cells. `None` where a cell is left at the last,
    /// or two cells' signs differ.
    fn sign(
        &self,
        p: &Proj,
        (lo, hi): (f64, f64),
        t: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Open> {
        // The depths cut at octaves from `lo`: `J` grows like `s^2` from the pole.
        let mut work = Vec::new();
        let mut a = lo;
        while a < hi {
            let b = (2.0 * a).min(hi);
            work.push((Cell { s: (a, b), t }, 0_usize));
            a = b;
        }
        let mut sign = None;
        let mut read = 0_usize;
        while let Some((cell, level)) = work.pop() {
            read += 1;
            if read > SIGN_CELLS {
                return Ok(None);
            }
            stop.check().map_err(|_| Open::Cancelled)?;
            budget.charge(1).map_err(|_| Open::Exhausted)?;
            // Mapped onto `X` and `Y` before it is enclosed, so their partials stay narrow.
            let j = self
                .c
                .uv(cell.s, cell.t)
                .and_then(|uv| self.s.jet_over_mapped(uv, &p.map))
                .ok_or(Open::Unread)?;
            let (ds, dt) = self.c.st((j.su, j.sv));
            let (xs, xt, ys, yt) = (ds.x, dt.x, ds.y, dt.y);
            let jac = xs * yt - xt * ys;
            let here = if xs.lo > 0.0 && jac.lo > 0.0 {
                Some(1.0)
            } else if xs.lo > 0.0 && jac.hi < 0.0 {
                Some(-1.0)
            } else {
                None
            };
            match (here, sign) {
                (Some(h), Some(g)) if h != g => return Ok(None),
                (Some(h), _) => {
                    sign = Some(h);
                    continue;
                }
                (None, _) => {}
            }
            if level >= SIGN_DEPTH {
                return Ok(None);
            }
            // Halve along and radially in turn.
            for h in halves(cell, level % 2 == 1) {
                work.push((h, level + 1));
            }
        }
        Ok(sign)
    }
}

/// The transition from the cores to past the tubes' dropped runs (module doc, "The
/// transition"): the product of each face's region `[core, outer] x t`, over its whole `t`
/// range, `outer` twice its run's depth `runs` (within the chart), proved to meet the other's
/// only along the joint. `Ok(None)` where it is not proved: no common joint image, no depths
/// bracketing the regions' `X` range within the charts, `J` not of one sign, or the two faces
/// on one side of the joint.
fn transition(
    at: Point3,
    s: [&Surface; 2],
    c: [Chart; 2],
    core: [f64; 2],
    runs: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Extent2d; 2]>, Open> {
    let Some(f) = frame(at, s, [&c[0], &c[1]], budget, stop)? else {
        return Ok(None);
    };
    let [sa, sb] = s;
    let [ca, cb] = c;
    // (2) one image of the joint: the two iso lines the same curve, exactly.
    let (Surface::Nurbs(na), Surface::Nurbs(nb)) = (sa, sb) else {
        return Ok(None);
    };
    let (ja, jb) = (ca.joint_line(na), cb.joint_line(nb));
    if ja.is_none() || ja != jb {
        return Ok(None);
    }
    let legs = [Leg { s: sa, c: ca }, Leg { s: sb, c: cb }];
    // `Y` across the pair, chosen from the geometry: from the first face's far side to the
    // second's, each read blown up (`(P - V) / X^2`, less its part along `e`) at its core's
    // depth, so that `Y` runs across both faces as their `Q` readings do.
    let e = f.rows[0];
    let mut blown = |leg: &Leg<'_>, d: f64| -> Result<Option<[f64; 3]>, Open> {
        tick(budget, stop)?;
        let far = if leg.c.joint == leg.c.along.0 {
            leg.c.along.1
        } else {
            leg.c.along.0
        };
        let Some(j) = leg
            .c
            .uv((d, d), (far, far))
            .and_then(|uv| leg.s.jet1_over(uv))
        else {
            return Ok(None);
        };
        let v = [j.p.x.mid() - at.x, j.p.y.mid() - at.y, j.p.z.mid() - at.z];
        let x = v[0] * e[0] + v[1] * e[1] + v[2] * e[2];
        Ok((x > 0.0).then(|| {
            let x2 = x * x;
            let [v0, v1, v2] = v;
            let [e0, e1, e2] = e;
            [(v0 - x * e0) / x2, (v1 - x * e1) / x2, (v2 - x * e2) / x2]
        }))
    };
    let (Some(qa), Some(qb)) = (blown(&legs[0], core[0])?, blown(&legs[1], core[1])?) else {
        return Ok(None);
    };
    let y = {
        let w = [qb[0] - qa[0], qb[1] - qa[1], qb[2] - qa[2]];
        let len = scx_num::fmath::hypot(scx_num::fmath::hypot(w[0], w[1]), w[2]);
        if !(len.is_finite() && len > 0.0) {
            return Ok(None);
        }
        w.map(|x| x / len)
    };
    let origin = Vec3::new(
        Ivl::new(at.x, at.x),
        Ivl::new(at.y, at.y),
        Ivl::new(at.z, at.z),
    );
    let third = [
        e[1] * y[2] - e[2] * y[1],
        e[2] * y[0] - e[0] * y[2],
        e[0] * y[1] - e[1] * y[0],
    ];
    let p = Proj {
        x: e,
        map: [e, y, third],
        ox: dot(e, origin),
    };
    // Each region's outer depth: its run's doubled, so the joint at its rim lies past the
    // run and the run's strip lies apart in `X` from the other face's points past the region
    // beside the joint.
    let [oa, ob] = [(core[0], runs[0], ca), (core[1], runs[1], cb)]
        .map(|(k, r, c): (f64, f64, Chart)| (2.0 * k.max(r)).min(c.depth));
    let outer = [oa, ob];
    // (1) the regions' common `X` range, bracketed on every `t` of each face by an inner depth
    // and, piece by piece along `t`, a far one.
    let (mut x_lo, mut x_hi) = (f64::INFINITY, 0.0_f64);
    for (leg, (&k, &o)) in legs.iter().zip(core.iter().zip(&outer)) {
        x_lo = x_lo.min(leg.across(&p, k, budget, stop)?.lo);
        x_hi = x_hi.max(leg.across(&p, o, budget, stop)?.hi);
    }
    if !(x_lo > 0.0 && x_lo < x_hi) {
        return Ok(None);
    }
    let mut regions = Vec::new();
    let mut sides = Vec::new();
    for (leg, (&k, &o)) in legs.iter().zip(core.iter().zip(&outer)) {
        let mut inner = None;
        let mut d = k;
        for _ in 0..16 {
            d *= 0.5;
            if leg.across(&p, d, budget, stop)?.hi <= x_lo {
                inner = Some(d);
                break;
            }
        }
        let (Some(inner), Some(into)) = (inner, leg.c.inward_t()) else {
            return Ok(None);
        };
        // `J` of one sign over the bracket, piece by piece, and the side of the joint it puts
        // the face on.
        let mut sign = None;
        for t in leg.pieces() {
            let Some(far) = leg.far(&p, o, x_hi, t, budget, stop)? else {
                return Ok(None);
            };
            match (leg.sign(&p, (inner, far), t, budget, stop)?, sign) {
                (None, _) => return Ok(None),
                (Some(h), Some(g)) if h != g => return Ok(None),
                (h, _) => sign = h,
            }
        }
        let Some(sign) = sign else {
            return Ok(None);
        };
        sides.push(sign * into);
        let Some(region) = leg.c.uv((k, o), leg.c.along) else {
            return Ok(None);
        };
        regions.push(region);
    }
    // Opposite sides of the joint.
    match (sides.as_slice(), regions.as_slice()) {
        (&[sa, sb], &[ra, rb]) if sa == -sb => Ok(Some([ra, rb])),
        _ => Ok(None),
    }
}

/// What the cusp proof takes out of the asks (module doc, "What is taken").
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Taken {
    /// Each face's core whose every point lies within the allowance of the vertex or of the
    /// joint on its own (`None` for a face not so): taken out of every ask, as a corner ball's
    /// hole is (a common point there is within the allowance of that face's boundary).
    alone: [Option<Extent2d>; 2],
    /// Products of the two faces' regions proved to meet only along the joint: each taken out
    /// of that product only.
    products: Vec<[Extent2d; 2]>,
}

impl Taken {
    /// Takes what is taken out of the asks `asked`: each core alone out of every box of its
    /// face, then each product out of the pairs it covers ([`super::asks::Asks::cut_product`]).
    pub(super) fn cut(&self, asked: &mut super::asks::Asks) {
        let [ha, hb] = self.alone;
        let less = |bx: Extent2d, h: Option<Extent2d>| match h {
            Some(h) => super::corner::less(bx, h),
            None => vec![bx],
        };
        let (cut_a, cut_b) = (|x| less(x, ha), |y| less(y, hb));
        asked.cut([&cut_a, &cut_b]);
        for &[pa, pb] in &self.products {
            asked.cut_product(pa, pb);
        }
    }
}

/// What is proved of the two faces' neighbourhoods of the corner `k` (module doc), each face
/// given with its box and its tubes' dropped end runs at the vertex. The cores, each sized on
/// its own from the geometry ([`sized`]), never from the runs: a face whose core lies near the
/// vertex or the joint on its own is taken alone; where neither does, the cores' product, its
/// pairs of cells decided. Past the cores, out past the runs, the transition's product
/// ([`transition`]). `None` where the faces are not cusped pole charts there or nothing is
/// decided.
// perf: the pair's cells are read only where neither face's core is decided alone (that
// face's hole would take the product whole); the transition's enclosures only where a run
// reaches past a core.
pub(super) fn taken(
    faces: [(Face<'_>, Extent2d, &[Extent2d]); 2],
    k: &super::Corner,
    shared: &[EdgeId],
    accs: [f64; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Taken>, Open> {
    let [(fa, ea, ta), (fb, eb, tb)] = faces;
    let read = |f: Face<'_>, uv: Extent2d| chart(f, f.surface(), uv, k.vertex, shared);
    let (Some(ca), Some(cb)) = (read(fa, ea), read(fb, eb)) else {
        return Ok(None);
    };
    // Each face's run's depth, read on its own chart.
    let reach =
        |c: &Chart, runs: &[Extent2d]| runs.iter().map(|r| c.depth_of(*r)).fold(0.0_f64, f64::max);
    let room = (allowed - accs[0].max(accs[1])).max(0.0);
    let surfaces = [fa.surface(), fb.surface()];
    let Some(core) = sized(k.at, surfaces, [ca, cb], room, budget, stop)? else {
        return Ok(None);
    };
    let runs = [reach(&ca, ta), reach(&cb, tb)];
    let cores = [ca.to_depth(core[0]), cb.to_depth(core[1])];
    let Some(f) = frame(k.at, surfaces, [&cores[0], &cores[1]], budget, stop)? else {
        return Ok(None);
    };
    let mut taken = Taken {
        alone: [None, None],
        products: Vec::new(),
    };
    for (j, (s, c)) in surfaces.iter().zip(cores).enumerate() {
        let Some(acc) = accs.get(j).copied() else {
            return Ok(None);
        };
        let Some(side) = Side::new(s, c, &f, acc, budget, stop)? else {
            return Ok(None);
        };
        if side.alone(&f, allowed, budget, stop)?
            && let (Some(slot), Some(region)) = (taken.alone.get_mut(j), c.region())
        {
            *slot = Some(region);
        }
    }
    if taken.alone.iter().all(Option::is_none) {
        match decided(k.at, surfaces, cores, accs, allowed, budget, stop) {
            Ok(()) => {
                if let (Some(ra), Some(rb)) = (cores[0].region(), cores[1].region()) {
                    taken.products.push([ra, rb]);
                }
            }
            Err(Open::Unread | Open::Cells) => {}
            Err(e @ (Open::Exhausted | Open::Cancelled)) => return Err(e),
        }
    }
    let depths = [cores[0].depth, cores[1].depth];
    if runs.iter().zip(&depths).any(|(r, d)| r > d) {
        // A transition not read leaves its product asked; the cores stand on their own.
        match transition(k.at, surfaces, [ca, cb], depths, runs, budget, stop) {
            Ok(Some(product)) => taken.products.push(product),
            Ok(None) | Err(Open::Unread | Open::Cells) => {}
            Err(e @ (Open::Exhausted | Open::Cancelled)) => return Err(e),
        }
    }
    Ok((taken.alone.iter().any(Option::is_some) || !taken.products.is_empty()).then_some(taken))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Surface;

    use scx_num::extent2d::Extent2d;

    use super::{
        Chart, Open, Side, Taken, decided, exact_difference, frame, sized, smooth_depth, transition,
    };

    /// `S(X, t) = (X + slope X t, X^2 Q(t))` over the unit square, `X` along `u` (degree
    /// 2), `t` along `v` (degree 3), `Q`'s two components given by their cubic Bernstein
    /// coefficients; `lean` adds `lean X t` to the second component (a first row not along
    /// `e`). Collapsed to the origin at `u = 0`; its iso line `v = 0` is `(X, 0, 0)` where
    /// `Q(0) = 0`. `flip` runs `X` from `u = 1` down.
    fn graph(q: [[f64; 4]; 2], lean: f64, flip: bool) -> Surface {
        let k = |p: usize| {
            let mut ks = vec![0.0; p + 1];
            ks.extend(vec![1.0; p + 1]);
            KnotVector::new(p, ks).unwrap()
        };
        // X's and X^2's quadratic Bernstein coefficients; X t's are X's times t's.
        let (x, x2) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0]);
        let t = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let mut points = Vec::new();
        for i in 0..3 {
            let i_at = if flip { 2 - i } else { i };
            for j in 0..4 {
                points.push([
                    x[i_at],
                    x2[i_at] * q[0][j] + lean * x[i_at] * t[j],
                    x2[i_at] * q[1][j],
                ]);
            }
        }
        let n = NurbsSurface::new(k(2), k(3), Net::new(3, 4, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// `Q_A(t) = (t, 0)`.
    const QA: [[f64; 4]; 2] = [[0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], [0.0; 4]];
    /// `Q_B(t) = (t (t - 1/4), t^2 (t - 3/4))` (review 1218zz9): meets `Q_A` at `t_A = 3/8`,
    /// `t_B = 3/4`, a transverse crossing, besides the joint at `t = 0`.
    const QB: [[f64; 4]; 2] = [[0.0, -1.0 / 12.0, 1.0 / 6.0, 0.75], [0.0, 0.0, -0.25, 0.25]];

    fn chart(depth: f64, flip: bool) -> Chart {
        Chart {
            radial: ParamAxis::U,
            s0: if flip { 1.0 } else { 0.0 },
            inward: if flip { -1.0 } else { 1.0 },
            depth,
            along: (0.0, 1.0),
            joint: 0.0,
            reach: 1.0,
            smooth: 1.0,
        }
    }

    fn run(a: &Surface, b: &Surface, c: [Chart; 2], allowed: f64) -> Result<(), Open> {
        decided(
            Point3::ORIGIN,
            [a, b],
            c,
            [0.0, 0.0],
            allowed,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The adversarial pair: out to `X = 1` its crossing (at depth `3 X^2 / 8` from the
    /// joint) lies past the allowance and is left undecided (the cut takes nothing); out to
    /// `X = 1/512` every point lies within the allowance of the joint, and the pair is
    /// decided. Its charts reversed (`X` from `u = 1`) read alike.
    #[test]
    fn a_crossing_past_the_allowance_survives_the_cut() {
        for flip in [false, true] {
            let (a, b) = (graph(QA, 0.0, flip), graph(QB, 0.0, flip));
            let wide = run(&a, &b, [chart(1.0, flip), chart(1.0, flip)], 1e-5);
            assert_eq!(wide, Err(Open::Cells), "flip {flip}");
            let near = run(
                &a,
                &b,
                [chart(1.0 / 512.0, flip), chart(1.0 / 512.0, flip)],
                1e-5,
            );
            assert_eq!(near, Ok(()), "flip {flip}");
        }
    }

    /// Two charts apart in `Q` but for the joint: `Q_A = (t, 0)` against `Q_C = (-t, t)`,
    /// meeting only along `t = 0`, are decided out to `X = 1/16`, where at `t = 1` they lie
    /// `X^2 sqrt(5)`, up to 1.4e-2, apart: far past the allowance.
    #[test]
    fn charts_apart_in_q_but_at_the_joint_are_decided() {
        let qc = [
            [0.0, -1.0 / 3.0, -2.0 / 3.0, -1.0],
            [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0],
        ];
        let (a, c) = (graph(QA, 0.0, false), graph(qc, 0.0, false));
        let c16 = || chart(1.0 / 16.0, false);
        assert_eq!(run(&a, &c, [c16(), c16()], 1e-5), Ok(()));
    }

    /// A first row not along `e` (`eta_s(0, t) = lean t`): `Q` is unbounded at the vertex,
    /// the cells there are left open and nothing is decided.
    #[test]
    fn a_leaning_first_row_is_left_open() {
        let qc = [
            [0.0, -1.0 / 3.0, -2.0 / 3.0, -1.0],
            [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0],
        ];
        let (a, c) = (graph(QA, 0.0, false), graph(qc, 1e-9, false));
        assert!(run(&a, &c, [chart(1.0, false), chart(1.0, false)], 1e-5).is_err());
    }

    /// Whether `a`'s chart is decided alone at the vertex, against `b`'s for the frame.
    fn alone(a: &Surface, b: &Surface, c: [Chart; 2], allowed: f64) -> bool {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let f = frame(Point3::ORIGIN, [a, b], [&c[0], &c[1]], budget, stop)
            .unwrap()
            .unwrap();
        let side = Side::new(a, c[0], &f, 0.0, budget, stop).unwrap().unwrap();
        side.alone(&f, allowed, budget, stop).unwrap()
    }

    /// A chart alone: `Q_A = (t, 0)` lies within `X^2` of its joint `t = 0`, so out to
    /// `X = 1/512` (`X^2` 3.8e-6) every point is within the allowance 1e-5 of the joint and
    /// the chart is decided alone, both ways round; out to `X = 1/16` its points at `t = 1`
    /// lie 3.9e-3 from the joint, and it is not.
    #[test]
    fn a_chart_within_the_allowance_of_its_joint_is_decided_alone() {
        for flip in [false, true] {
            let (a, b) = (graph(QA, 0.0, flip), graph(QB, 0.0, flip));
            let near = [chart(1.0 / 512.0, flip), chart(1.0 / 512.0, flip)];
            assert!(alone(&a, &b, near, 1e-5), "flip {flip}");
            let wide = [chart(1.0 / 16.0, flip), chart(1.0 / 16.0, flip)];
            assert!(!alone(&a, &b, wide, 1e-5), "flip {flip}");
        }
    }

    /// A leaning first row (`eta_s(0, t) = 1e-9 t`) leaves `Q` open at the vertex: the cells
    /// there are halved radially until they lie within the allowance of the vertex, and those
    /// past it keep the residual in their `Q` reading. Out to `X = 1/512` the chart's points
    /// lie within `X^2 + 1e-9 X` of the joint, inside the allowance, and it is decided alone.
    #[test]
    fn a_leaning_chart_keeps_its_residual_alone() {
        let (a, b) = (graph(QA, 1e-9, false), graph(QA, 0.0, false));
        let c = [chart(1.0 / 512.0, false), chart(1.0 / 512.0, false)];
        assert!(alone(&a, &b, c, 1e-5));
    }
    /// The transition of `a` and `b` on unit-square charts of depth `depth`: cores to 1/512,
    /// runs to 1/16.
    fn across(a: &Surface, b: &Surface, depth: f64, flip: bool) -> Option<[Extent2d; 2]> {
        transition(
            Point3::ORIGIN,
            [a, b],
            [chart(depth, flip), chart(depth, flip)],
            [1.0 / 512.0; 2],
            [1.0 / 16.0; 2],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// `Q_C = (-t, t)`: at a fixed `X` the second face's `Y` falls from the joint as the
    /// first's (`Q_A = (t, 0)`) rises, so the two lie on opposite sides and meet only along it.
    const QC: [[f64; 4]; 2] = [
        [0.0, -1.0 / 3.0, -2.0 / 3.0, -1.0],
        [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0],
    ];

    /// Faces on opposite sides of their common joint: the transition is the product of each
    /// face's depths from its core (1/512) to twice its run's (1/16), over its whole `t` range;
    /// both ways round.
    #[test]
    fn faces_on_opposite_sides_of_one_joint_take_the_transition() {
        for flip in [false, true] {
            let (a, c) = (graph(QA, 0.0, flip), graph(QC, 0.0, flip));
            let want = chart(1.0, flip)
                .uv((1.0 / 512.0, 0.125), (0.0, 1.0))
                .unwrap();
            assert_eq!(across(&a, &c, 1.0, flip), Some([want; 2]), "flip {flip}");
        }
    }

    /// The adversarial pair: `Q_B`'s `Y` turns at `t = 1/8`, so `J` changes sign on it and its
    /// crossing with `Q_A` (at `t_A = 3/8`, `t_B = 3/4`) is not taken: nothing is.
    #[test]
    fn a_crossing_survives_the_transition() {
        for flip in [false, true] {
            let (a, b) = (graph(QA, 0.0, flip), graph(QB, 0.0, flip));
            assert_eq!(across(&a, &b, 1.0, flip), None, "flip {flip}");
        }
    }

    /// Two faces on the same side of the joint (`Q = (t, 0)` and `(2 t, 0)`, one inside the
    /// other along it): no proof.
    #[test]
    fn faces_on_one_side_of_the_joint_are_not_taken() {
        let q2 = [[0.0, 2.0 / 3.0, 4.0 / 3.0, 2.0], [0.0; 4]];
        let (a, b) = (graph(QA, 0.0, false), graph(q2, 0.0, false));
        assert_eq!(across(&a, &b, 1.0, false), None);
    }

    /// A shortened edge: with the joint's stretch (and so the charts) only 1/32 deep, short of
    /// the runs (1/16), nothing past it is taken.
    #[test]
    fn a_shortened_edge_takes_nothing_past_it() {
        let (a, c) = (graph(QA, 0.0, false), graph(QC, 0.0, false));
        let short = chart(1.0 / 32.0, false);
        let got = across(&a, &c, 1.0 / 32.0, false);
        assert!(
            got.is_none_or(|r| r.iter().all(|r| short.depth_of(*r) <= 1.0 / 32.0)),
            "{got:?}"
        );
    }

    /// Two joint lines that are not one curve (the second's at `Q = (1e-3, 0)`, off the first's
    /// by `1e-3 X^2`): opposite sides of two different lines say nothing of a common point.
    #[test]
    fn joints_of_two_images_are_left_open() {
        let qd = [[1e-3, -1.0 / 3.0, -2.0 / 3.0, -1.0], QC[1]];
        let (a, d) = (graph(QA, 0.0, false), graph(qd, 0.0, false));
        assert_eq!(across(&a, &d, 1.0, false), None);
    }

    /// The cut keeps a remote return: a product taken leaves each region asked against the
    /// rest of the other face, and the cores alone are cut from every ask of their face.
    #[test]
    fn the_cut_keeps_the_rest_of_each_face() {
        let bx = |x0: f64, x1: f64| Extent2d::from_bounds(x0, 0.0, x1, 1.0).unwrap();
        let taken = Taken {
            alone: [Some(bx(0.0, 0.1)), None],
            products: vec![[bx(0.1, 0.5), bx(0.0, 0.5)]],
        };
        let mut asks = super::super::asks::Asks::new([(vec![bx(0.0, 1.0)], vec![bx(0.0, 1.0)])]);
        taken.cut(&mut asks);
        // no image is had, so no pair is apart: every pair
        let asked = asks.pairs(0.0, |_, _| None);
        let has = |u: f64, v: f64| {
            asked
                .iter()
                .any(|(x, y)| x.x_min() < u && u < x.x_max() && y.x_min() < v && v < y.x_max())
        };
        // the core alone, against anything; the product
        assert!(!has(0.05, 0.9) && !has(0.3, 0.3));
        // a region against the rest of the other face, both ways; the rest of both
        assert!(has(0.3, 0.9) && has(0.9, 0.3) && has(0.9, 0.9));
    }

    /// A clamped biquadratic on the unit square, all weights 3, collapsed at `u = 0`
    /// (review 1218zz93): homogeneous `X = 1.5 i` in row `i`, `Y` and `Z` zero but on row 2,
    /// where they are `y` and `z`.
    fn weighted(y: [f64; 3], z: [f64; 3]) -> Surface {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for (i, x) in [0.0, 1.5, 3.0].into_iter().enumerate() {
            for (&yy, &zz) in y.iter().zip(&z) {
                let row = i == 2;
                points.push([x, if row { yy } else { 0.0 }, if row { zz } else { 0.0 }]);
            }
        }
        let n = NurbsSurface::from_homogeneous(
            k(),
            k(),
            Net::new(3, 3, points).unwrap(),
            Net::new(3, 3, vec![3.0; 9]).unwrap(),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    const A0: f64 = 3.000_000_000_000_000_4;
    const B0: f64 = 3.000_000_000_000_001;

    /// Review 1218zz93's counterexample: the joints' homogeneous `Y` numerators differ
    /// (`A0` against `B0`), their quotients by the weight 3 both round to 1.0000000000000002.
    /// The faces' `Y` at equal `t` differ by `s^2 / 3 (-2^-51 (1 - t)^2 + 6 t)`, which changes
    /// sign inside `[1/512, 1/8] x [0, 1]`: they meet off the joint. The product stays asked.
    #[test]
    fn joints_equal_only_once_divided_are_left_open() {
        assert_eq!(A0 / 3.0, B0 / 3.0);
        let a = weighted([A0, 4.5, 6.0], [0.0, 0.0, 3.0]);
        let b = weighted([B0, 1.5, 0.0], [0.0, 0.0, 3.0]);
        assert_eq!(across(&a, &b, 1.0, false), None);
    }

    /// Its ill-conditioned variant (review 1218zz93): `Y` numerators `A0 + j 2^-34` and
    /// `B0 - j 2^-34`, the last `Z` numerator `3 2^38`. The faces coincide at `t = 2^-19`
    /// with `Z = s^2`, at `s = 1/16` 0.0039 from both joints: a small numerator error does
    /// not bound the overlap. The product stays asked.
    #[test]
    fn an_ill_conditioned_joint_pair_is_left_open() {
        let h = scx_num::fmath::powi(2.0, -34);
        let z = [0.0, 0.0, 3.0 * scx_num::fmath::powi(2.0, 38)];
        let a = weighted([A0, A0 + h, A0 + 2.0 * h], z);
        let b = weighted([B0, B0 - h, B0 - 2.0 * h], z);
        assert_eq!(across(&a, &b, 1.0, false), None);
    }

    /// A joint read off a row the net does not hold (a trim box's end inside the surface's
    /// domain, where an iso line inserts knots with rounding) is no joint line: the product
    /// stays asked, even between a face and itself.
    #[test]
    fn a_joint_inside_the_domain_is_not_read() {
        let a = graph(QA, 0.0, false);
        let Surface::Nurbs(n) = &a else { panic!() };
        let inside = Chart {
            joint: 0.25,
            along: (0.25, 1.0),
            ..chart(1.0, false)
        };
        assert!(inside.joint_line(n).is_none());
        assert!(chart(1.0, false).joint_line(n).is_some());
    }

    /// Knot offsets from the collapsed side are read only where exact: from `s0 = -1` the
    /// knots 0 and `2^-55` would both lie at depth 1.
    #[test]
    fn an_offset_that_rounds_is_not_a_depth() {
        let tiny = scx_num::fmath::powi(2.0, -55);
        assert_eq!(exact_difference(0.0, -1.0), Some(1.0));
        assert_eq!(exact_difference(tiny, -1.0), None);
        assert_eq!(exact_difference(0.75, 0.25), Some(0.5));
    }

    /// Review 1218zz93's crease: `X = s (1 + 1.5 t (1 - t))`, `Y = max(s - 1/2, 0)`,
    /// `Z = 2^-20 s^2 t`, radial knots `[0, 0, 0, 1/2, 1/2, 1, 1, 1]`. Its joint `t = 0`
    /// bends at `X = 1/2`; at `s = 7/16`, `t = 1/2` the face lies over 0.07 from it. The
    /// chart to its break (1/2) is not decided alone: no witness reads across the crease.
    #[test]
    fn a_core_does_not_look_past_a_crease() {
        let ks = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let kt = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // B-spline coefficients of s, max(s - 1/2, 0) and s^2 along s; of 1 + 1.5 t (1 - t)
        // and t along t.
        let (sx, ym, s2) = (
            [0.0, 0.25, 0.5, 0.75, 1.0],
            [0.0, 0.0, 0.0, 0.25, 0.5],
            [0.0, 0.0, 0.25, 0.5, 1.0],
        );
        let (g, t) = ([1.0, 1.75, 1.0], [0.0, 0.5, 1.0]);
        let z = scx_num::fmath::powi(2.0, -20);
        let mut points = Vec::new();
        for ((x, y), w) in sx.into_iter().zip(ym).zip(s2) {
            for (gj, tj) in g.into_iter().zip(t) {
                points.push([x * gj, y, z * w * tj]);
            }
        }
        let n = NurbsSurface::new(ks, kt, Net::new(5, 3, points).unwrap(), None).unwrap();
        let smooth = smooth_depth(&n, ParamAxis::U, 0.0, 1.0);
        assert_eq!(smooth, 0.5);
        let a = Surface::Nurbs(Arc::new(n));
        let c = Chart {
            smooth,
            ..chart(0.5, false)
        };
        assert!(!alone(&a, &a, [c, c], 1e-5));
    }

    /// The crease case closed (review 1218zz9b): radial knots
    /// `[0, 0, 0, 1/2, 1/2, 1, 1, 2, 2, 2]`, seven rows (`X` coefficients
    /// `[0, 1/4, 1/2, 3/4, 1, 1/2, 0]`, `Y` `[0, 0, 0, 1/4, 1/2, 1, 0]`, `Z` `2^-16`
    /// `[0, 0, 1/4, 1/2, 1, 1, 0]` times `t`), `X` times `1 + 1.5 t (1 - t)`, periodic along
    /// the radial axis. Charted from `s0 = 0, 4, 6, -2` (one width inward): the stored knots
    /// give no crease past `s0 = 4, 6` and none short of 2 from `-2`, but the surface wraps
    /// there and bends at `s0 + 1/2` as at 0, with points over 0.07 from the joint at depth
    /// 7/16. A periodic radial axis is declined before sizing: every chart's product is left
    /// asked (no core sized, alone or decided).
    #[test]
    fn a_periodic_radial_axis_is_declined() {
        let ks =
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let kt = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let (sx, ym, s2) = (
            [0.0, 0.25, 0.5, 0.75, 1.0, 0.5, 0.0],
            [0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 0.0],
            [0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 0.0],
        );
        let (g, t) = ([1.0, 1.75, 1.0], [0.0, 0.5, 1.0]);
        let z = scx_num::fmath::powi(2.0, -16);
        let mut points = Vec::new();
        for ((x, y), w) in sx.into_iter().zip(ym).zip(s2) {
            for (gj, tj) in g.into_iter().zip(t) {
                points.push([x * gj, y, z * w * tj]);
            }
        }
        let n = NurbsSurface::new(ks, kt, Net::new(7, 3, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        let a = Surface::Nurbs(Arc::new(n.clone()));
        for s0 in [0.0, 4.0, 6.0, -2.0] {
            let smooth = smooth_depth(&n, ParamAxis::U, s0, 1.0);
            let c = Chart {
                s0,
                depth: smooth.min(1.0),
                smooth,
                ..chart(1.0, false)
            };
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let asked = match sized(Point3::ORIGIN, [&a, &a], [c, c], 1e-5, budget, stop) {
                Ok(None) => true,
                Ok(Some([da, db])) => {
                    let cores = [c.to_depth(da), c.to_depth(db)];
                    !alone(&a, &a, cores, 1e-5) && run(&a, &a, cores, 1e-5).is_err()
                }
                Err(e) => panic!("s0 {s0}: {e:?}"),
            };
            assert!(asked, "s0 {s0}: a core taken on a periodic radial axis");
        }
    }
}
