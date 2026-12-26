// Written for solidcorex. Apache-2.0.
//! The trims of the faces along an edge, where they may stand off it (PF7697).
//!
//! A face ends at its trims, the images of its edges' pcurves on its surface. The search sets a face's
//! cells aside for its boundary ([`super::no_inner_least`]), and the stored edges are that boundary only
//! where their uses carry no gap. Where one does, the edge joins the search as a [`Rim`]: the edge and
//! the trims along it together. It is bounded by the edge less the gap where the gap is proved, and by a
//! box of them all where it is not. What that box does not part is parted by a proof of the gap, made once
//! an edge ([`Rim::measured`]). Then it is cut into the edge's own piece and a [`Trim`] for each face,
//! whose bounds are read from the surface and the pcurve and whose points are points of the face.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::{Brep, Edge, Face, FaceId, Use, UseGeom, UvSide};
use scx_curve::{Circle, Curve, Curve2, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::BodyqError;

use super::cylinder::curve_radii;
use super::{
    Cell, Entity, Of, Part, Piece, ROUND, Spot, piece, proved_gap, range, scale, surface_astray,
    whole_edge,
};

/// The steps a point is moved along a trim towards the foot of another.
const FOOT_STEPS: usize = 4;

/// The width a gap with no proof on record is measured to, as a share of the body's zone: the share the
/// writer of a pcurve measures to where it records a proof.
const GAP_SHARE: f64 = 1.0 / 64.0;

/// The work a gap's proof may take for one trim: a bound on the work, not a tolerance. The median proof takes 29
/// units.
const GAP_WORK: u64 = 4096;

/// An edge and the trims along it that may stand off it.
#[derive(Clone, Copy)]
pub(super) struct Rim<'a> {
    /// The whole edge.
    pub(super) edge: Piece<'a>,
    /// The most a trim stands off the edge, where that is proved.
    gap: Option<f64>,
    /// A box of the edge and the trims.
    pub(super) bx: Extent3d,
    /// The faces searched; every face of the body for `None`.
    faces: Option<&'a [FaceId]>,
}

/// A stretch `t0..t1` of the trim of a face along an edge.
#[derive(Clone, Copy)]
pub(super) struct Trim<'a> {
    at: Use<'a>,
    curve: &'a Curve2,
    t0: f64,
    t1: f64,
    /// The same stretch of the edge, and the most this is proved to stand off it: the gap is between points of
    /// one parameter.
    near: Option<(Piece<'a>, f64)>,
    /// A box of its uv.
    uv: Extent2d,
    pub(super) bx: Extent3d,
}

/// The uses of `edge` in `faces` whose trims are not the edge to rounding.
fn apart<'a>(edge: Edge<'a>, faces: Option<&'a [FaceId]>) -> impl Iterator<Item = Use<'a>> {
    edge.uses().filter(move |u| {
        faces.is_none_or(|f| f.contains(&u.face().id()))
            && matches!(u.geom(), UseGeom::Pcurve { .. })
            && proved_gap(*u).is_none_or(|g| g > 0.0)
    })
}

/// How far a point of the edges of `faces` (of all of `body` for `None`) may stand off every one of those faces: the
/// most, over the edges, of the least any of its uses there is proved to carry. Infinite where one has no proof.
/// A search of the faces alone holds the edges no nearer than its own bound less this.
// perf: a read of every use's record, once a search and body
pub(super) fn stray(body: &Brep, faces: Option<&[FaceId]>) -> f64 {
    super::edges_of(body, faces)
        .into_iter()
        .map(|e| stray_of(e, faces))
        .fold(0.0, f64::max)
}

/// [`stray`] of one edge.
pub(super) fn stray_of(edge: Edge<'_>, faces: Option<&[FaceId]>) -> f64 {
    edge.uses()
        .filter(|u| faces.is_none_or(|f| f.contains(&u.face().id())))
        .map(|u| match u.geom() {
            UseGeom::Pcurve { .. } => proved_gap(u).unwrap_or(f64::INFINITY),
            UseGeom::Point(_) => 0.0,
        })
        .fold(f64::INFINITY, f64::min)
}

/// The part that stands for `edge` and its trims in `faces`: its piece alone where none stands off it.
/// `None` where one of them has no box.
pub(super) fn rim<'a>(edge: Edge<'a>, faces: Option<&'a [FaceId]>) -> Option<Part<'a>> {
    let whole = whole_edge(edge)?;
    // (a collapsed edge's box holds its uses' own points)
    if whole.span.is_none() || apart(edge, faces).next().is_none() {
        return Some(Part::Piece(whole));
    }
    let gap = apart(edge, faces).try_fold(0.0_f64, |most, u| Some(most.max(proved_gap(u)?)));
    let bx = if let Some(g) = gap {
        whole.bx.expanded(g + ROUND * scale(&whole.bx))?
    } else {
        let union = |bx: Extent3d, u| {
            let of = whole_trim(u, proved_gap(u))?;
            Some(of.iter().fold(bx, |bx, t| bx.union(t.bx)))
        };
        apart(edge, faces).try_fold(whole.bx, union)?
    };
    Some(Part::Rim(Rim {
        edge: whole,
        gap,
        bx,
        faces,
    }))
}

impl<'a> Rim<'a> {
    pub(super) fn edge(&self) -> Option<Edge<'a>> {
        match self.edge.of {
            Of::Edge(edge) => Some(edge),
            Of::Probe(..) => None,
        }
    }

    /// Whether how far the trims stand off the edge is not proved yet.
    pub(super) fn unmeasured(&self) -> bool {
        self.gap.is_none()
    }

    /// The most the trims stand off the edge, proved here for those whose records do not. `None` where one is
    /// not proved within [`GAP_WORK`].
    // perf: a proof for each edge with a mark or an estimate that the search comes to, once a search
    pub(super) fn measure(
        &self,
        zone: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let (Some(edge), Some((curve, t0, t1))) = (self.edge(), self.edge.span) else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(t0, t1) else {
            return Ok(None);
        };
        let mut most = 0.0_f64;
        for u in apart(edge, self.faces) {
            let gap = if let Some(g) = proved_gap(u) {
                g
            } else {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    return Ok(None);
                };
                let mut own = Budget::new(GAP_WORK.min(budget.remaining()));
                let aim = scx_surface::Aim::Width(GAP_SHARE * zone.mm());
                let s = u.face().surface();
                let got = scx_surface::pcurve_edge_gap(s, pc, curve, &over, aim, &mut own, stop);
                budget.charge(own.used().max(1))?;
                stop.check()?;
                match got {
                    Ok(b) => b.upper(),
                    // (a search that ended short of the width holds the gap all the same)
                    Err(scx_surface::GapError::Undecided { reached, .. })
                        if reached.upper().is_finite() =>
                    {
                        reached.upper()
                    }
                    Err(_) => return Ok(None),
                }
            };
            most = most.max(gap);
        }
        Ok(Some(most))
    }

    /// The same edge and trims, proved to stand apart by `gap` at most.
    pub(super) fn measured(&self, gap: f64) -> Self {
        let near = self
            .edge
            .bx
            .expanded(gap + ROUND * scale(&self.edge.bx))
            .and_then(|b| b.intersect(self.bx));
        Self {
            gap: Some(gap),
            bx: near.unwrap_or(self.bx),
            ..*self
        }
    }

    /// The edge's piece and each trim's; `None` where one has no box.
    pub(super) fn parts(&self) -> Option<Vec<Part<'a>>> {
        let edge = self.edge()?;
        let mut parts = vec![Part::Piece(self.edge)];
        for u in apart(edge, self.faces) {
            let of = whole_trim(u, proved_gap(u).or(self.gap))?;
            parts.extend(of.into_iter().map(Part::Trim));
        }
        Some(parts)
    }

    /// The edge, and how far its trims are proved to stand off it at most.
    pub(super) fn off_edge(&self) -> Option<(Part<'a>, f64)> {
        Some((Part::Piece(self.edge), self.gap?))
    }

    /// A range holding `n . p` over the edge and its trims.
    pub(super) fn range(&self, n: Vec3) -> Option<Ivl> {
        match self.gap {
            Some(g) => widened(range(&Part::Piece(self.edge), n)?, g, n),
            None => Some(across(self.bx, n)),
        }
    }
}

/// The most times a trim with no box over all of it is halved for stretches that have one.
const BOX_HALVINGS: u32 = 8;

/// The trim of the whole of `u`, proved to stand off its edge by `gap` at most: in stretches where it has no box as
/// one, as a curve right round an axis has no enclosure in uv that is told from the axis.
fn whole_trim(u: Use<'_>, gap: Option<f64>) -> Option<Vec<Trim<'_>>> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let near = gap.and_then(|g| Some((whole_edge(u.edge())?, g)));
    let mut out = Vec::new();
    let mut left = vec![(interval.min(), interval.max(), 0)];
    while let Some((a, b, depth)) = left.pop() {
        if let Some(t) = trim(u, curve, (a, b), near) {
            out.push(t);
            continue;
        }
        let m = 0.5 * (a + b);
        if depth == BOX_HALVINGS || !(a < m && m < b) {
            return None;
        }
        left.extend([(m, b, depth + 1), (a, m, depth + 1)]);
    }
    Some(out)
}

/// The stretch `t0..t1` of the trim `curve` of `at`; `near` is a stretch of the edge that holds the same one, with
/// the gap.
fn trim<'a>(
    at: Use<'a>,
    curve: &'a Curve2,
    (t0, t1): (f64, f64),
    near: Option<(Piece<'a>, f64)>,
) -> Option<Trim<'a>> {
    let uv = over(at.face(), curve, t0, t1)?;
    let mut bx = at.face().surface().box_over(uv)?;
    let near = near.and_then(|(e, g)| {
        let (c, _, _) = e.span?;
        Some((piece(e.of, Some((c, t0, t1)))?, g))
    });
    // (two boxes of one stretch that miss each other by rounding: the surface's is kept)
    if let Some((e, g)) = near
        && let Some(b) = e.bx.expanded(g + ROUND * scale(&e.bx))
        && let Some(both) = bx.intersect(b)
    {
        bx = both;
    }
    Some(Trim {
        at,
        curve,
        t0,
        t1,
        near,
        uv,
        bx,
    })
}

/// A box of the uv of `curve` over `t0..t1`, met with the face's.
fn over(face: Face<'_>, curve: &Curve2, t0: f64, t1: f64) -> Option<Extent2d> {
    let p = curve.enclose_over(t0, t1);
    let uv = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
    Some(face.uv_box().and_then(|f| uv.intersect(f)).unwrap_or(uv))
}

impl<'a> Trim<'a> {
    pub(super) fn face(&self) -> Face<'a> {
        self.at.face()
    }

    pub(super) fn edge(&self) -> Edge<'a> {
        self.at.edge()
    }

    /// Its two halves; `None` where it cannot be cut or a half has no box.
    pub(super) fn halves(&self) -> Option<[Self; 2]> {
        let m = 0.5 * (self.t0 + self.t1);
        if !(self.t0 < m && m < self.t1) {
            return None;
        }
        Some([
            trim(self.at, self.curve, (self.t0, m), self.near)?,
            trim(self.at, self.curve, (m, self.t1), self.near)?,
        ])
    }

    /// The same stretch of the edge, and how far this is proved to stand off it at most.
    pub(super) fn off_edge(&self) -> Option<(Part<'a>, f64)> {
        self.near.map(|(e, g)| (Part::Piece(e), g))
    }

    /// The part of the surface over a box of the stretch's uv, which holds it: a wall about another's axis is at one
    /// distance from it all over, and so is every trim of it.
    pub(super) fn cell(&self) -> Part<'a> {
        Part::Cell(Cell {
            face: self.face(),
            uv: self.uv,
            bx: self.bx,
            // (all of the box is read, not what the face has of it)
            side: UvSide::Inside,
        })
    }

    /// The circle the stretch is, to rounding, with its angles there and that rounding: a circle drawn on a
    /// plane, or one across the axis of a turned surface. A circle keeps its distance from its own axis,
    /// which closes at once on a wall about it, where ranges close only as the stretch shrinks.
    pub(super) fn circle(&self) -> Option<(Circle, [f64; 2], f64)> {
        let s = self.face().surface();
        // the point at an angle about the centre, and the angles of the stretch
        let (on, from, to): (Box<dyn Fn(f64) -> Point3>, f64, f64) = match (s, self.curve) {
            (Surface::Plane(_), Curve2::Circle(k)) => {
                (Box::new(|a| s.point(k.point(a))), self.t0, self.t1)
            }
            (
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
                Curve2::Line(_),
            ) => {
                let (a, b) = (self.curve.point(self.t0), self.curve.point(self.t1));
                if a.y != b.y {
                    return None;
                }
                (
                    Box::new(move |u| s.point(Point2::new(u, a.y))),
                    a.x.min(b.x),
                    a.x.max(b.x),
                )
            }
            _ => return None,
        };
        let [p, up, q] = [0.0, FRAC_PI_2, PI].map(&on);
        let centre = p + (q - p) * 0.5;
        let (x, y) = (p - centre, up - centre);
        let k = Circle::new(
            Frame::new(centre, x.cross(y), x)?,
            Length::from_mm(x.length()),
            Sense::Forward,
        )
        .ok()?;
        // it is the circle where it says the same points, to rounding
        let slack = 16.0 * ROUND * (scale(&self.bx) + centre.to_vec().max_dimension() + x.length());
        [from, 0.5 * (from + to), to]
            .iter()
            .all(|&a| k.point(a).distance(on(a)) <= slack)
            .then_some((k, [from, to], slack))
    }

    /// A range holding `n . p` over the stretch: the mean value form about its middle, met with the
    /// surface's range over its uv and with the edge's grown by the gap.
    pub(super) fn range(&self, n: Vec3) -> Option<Ivl> {
        let (face, s) = (self.at.face(), self.at.face().surface());
        let (t0, t1) = (self.t0, self.t1);
        let whole = s.along(n, self.uv)?;
        let [d] = self.curve.enclose_jet_over(t0, t1).d;
        let m = 0.5 * (t0 + t1);
        let at = self.curve.point_over(Ivl::from(m));
        let at = Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi)?;
        let at = face.uv_box().and_then(|f| at.intersect(f)).unwrap_or(at);
        let h = (Ivl::from(t0) - Ivl::from(m)).hull(Ivl::from(t1) - Ivl::from(m));
        let mean = s.range_along(n, at)? + (whole.du * d.x + whole.dv * d.y) * h;
        let near = self
            .off_edge()
            .and_then(|(e, g)| widened(range(&e, n)?, g, n));
        [Some(mean), near]
            .into_iter()
            .flatten()
            .filter(|r| r.is_finite())
            .try_fold(whole.range, |all, r| {
                let (lo, hi) = (all.lo.max(r.lo), all.hi.min(r.hi));
                (lo <= hi).then(|| Ivl::new(lo, hi))
            })
    }

    /// The least and greatest distance from the line through `o` along the unit `d` over the stretch, for the image of
    /// a NURBS curve through a cylinder's chart; `None` for any other trim.
    ///
    /// That image is the curve moved square to the cylinder onto it, `P = C + (r - rho) e` for `rho` the distance of
    /// `C` from the cylinder's axis and `e` the way from it. The distance `g` from the line is convex, with the unit
    /// slope `n` at `C`, so `g(P) >= g(C) + (r - rho) (n . e)`, and it is at most `g(C) + |r - rho|`. The ranges of
    /// `rho` and `g` are as narrow as they are however long the stretch ([`curve_radii`]), and the move is a fit's
    /// error, so its product with the spread of `n . e` closes at once: a cope's rims against the tube it goes round.
    pub(super) fn radii(&self, o: Point3, d: Vec3) -> Option<(f64, f64)> {
        charted_radii(self.face().surface(), self.curve, [self.t0, self.t1], o, d)
    }

    /// The point of the face at the parameter `t`.
    fn point(&self, t: f64) -> Point3 {
        self.face().surface().point(self.curve.point(t))
    }

    fn spot(&self, t: f64) -> Spot {
        let q = self.point(t);
        Spot::body(Entity::Face(self.face().id()), q, self.rounding(t, q))
    }

    /// The most the computed point `q` at `t` may lie from the stored one, the curve's rounding on
    /// the surface and the surface's own; infinite where they are not enclosed ([`surface_astray`]).
    fn rounding(&self, t: f64, q: Point3) -> f64 {
        let uv = self.curve.point_over(Ivl::from(t));
        surface_astray(self.face().surface(), [uv.x, uv.y], self.curve.point(t), q)
    }

    /// The point at its middle.
    pub(super) fn middle(&self) -> Spot {
        self.spot(0.5 * (self.t0 + self.t1))
    }

    /// The uv at its middle.
    pub(super) fn mid_uv(&self) -> Point2 {
        self.curve.point(0.5 * (self.t0 + self.t1))
    }

    /// The way it runs at its middle; `None` where the surface has no partials there.
    pub(super) fn run(&self) -> Option<Vec3> {
        let (_, v) = self.velocity(0.5 * (self.t0 + self.t1))?;
        v.is_finite().then_some(v)
    }

    /// The point at `t` and the derivative there.
    fn velocity(&self, t: f64) -> Option<(Point3, Vec3)> {
        let uv = self.curve.jet::<1>(t, Approach::Above);
        let s = self.face().surface();
        let on = s.jet::<1>(uv.point, [Approach::Above; 2]);
        let [d] = uv.d;
        let v = on.get(1, 0)? * d.x + on.get(0, 1)? * d.y;
        Some((s.point(uv.point), v))
    }

    /// A point of the stretch near `p`: from its middle a few steps to the foot on the tangent, the
    /// nearest of them kept. Any point of the stretch is one of the face, so a witness needs no more.
    pub(super) fn near(&self, p: Point3) -> Spot {
        let mut t = 0.5 * (self.t0 + self.t1);
        let mut best = (self.point(t).distance(p), t);
        for _ in 0..FOOT_STEPS {
            let Some((at, v)) = self.velocity(t) else {
                break;
            };
            let step = (p - at).dot(v) / v.dot(v);
            if !step.is_finite() {
                break;
            }
            t = (t + step).clamp(self.t0, self.t1);
            let d = self.point(t).distance(p);
            if d >= best.0 {
                break;
            }
            best = (d, t);
        }
        self.spot(best.1)
    }
}

/// [`Trim::radii`] of the image of `curve` on `s` over `t0..t1`.
fn charted_radii(
    s: &Surface,
    curve: &Curve2,
    [t0, t1]: [f64; 2],
    o: Point3,
    d: Vec3,
) -> Option<(f64, f64)> {
    let (Surface::Cylinder(own), Curve2::OnChart(c)) = (s, curve) else {
        return None;
    };
    if !matches!(c.curve(), Curve::Nurbs(_)) {
        return None;
    }
    if s.chart().as_ref() != Some(c.chart()) {
        return None;
    }
    // the stretch at the curve's own parameter, past its last knots too where the stretch is: its end pieces run on
    // there, and so do both ranges
    let at = if c.shift() == ParamShift::NONE {
        Ivl::new(t0, t1)
    } else {
        Ivl::new(t0, t1) * Ivl::from(c.shift().stretch()) - Ivl::from(c.shift().by())
    };
    let (a, b) = (at.lo, at.hi);
    let of = piece(
        Of::Probe(c.curve(), Extent1d::new(a, b)?),
        Some((c.curve(), a, b)),
    )?;
    let (oc, dc) = (own.frame().origin(), own.frame().z().as_vec());
    let (g0, g1) = curve_radii(&of, &of.bx, o, d)?;
    let (r0, r1) = curve_radii(&of, &of.bx, oc, dc)?;
    let off = Ivl::from(own.radius().mm()) - Ivl::new(r0, r1);
    let hull = c.curve().enclose_over(a, b);
    let across = |o: Point3, d: Vec3| {
        let (o, d) = (o.map(Ivl::from), d.map(Ivl::from));
        let w = Vec3::new(hull.x - o.x, hull.y - o.y, hull.z - o.z);
        w - d * w.dot(d)
    };
    let turn = across(o, d).dot(across(oc, dc)) / (Ivl::new(g0, g1) * Ivl::new(r0, r1));
    let turn = if turn.is_finite() {
        Ivl::new(turn.lo.clamp(-1.0, 1.0), turn.hi.clamp(-1.0, 1.0))
    } else {
        Ivl::new(-1.0, 1.0)
    };
    let (lo, hi) = (g0 + (off * turn).lo, g1 + off.mag());
    (lo.is_finite() && hi.is_finite()).then_some((lo.max(0.0), hi))
}

/// `r`, a range along `n`, over points within `g` of those it holds.
fn widened(r: Ivl, g: f64, n: Vec3) -> Option<Ivl> {
    let pad = g * n.length() * (1.0 + ROUND) + ROUND * (r.lo.abs() + r.hi.abs());
    let r = Ivl::new(r.lo - pad, r.hi + pad);
    r.is_finite().then_some(r)
}

/// The range of `bx` along `n`.
fn across(bx: Extent3d, n: Vec3) -> Ivl {
    crate::range_along::box_along(bx, n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::OnChart;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, pcurve_of_projection};
    use scx_testkit::bodies::{Kind, generate};

    /// The box and the ranges of a stretch hold the face's points along it, down to a sixteenth of the trim,
    /// and its circle, where it is one, passes through them.
    #[test]
    fn a_stretch_of_a_trim_is_held_by_its_bounds() {
        let (mut stretches, mut round) = (0, 0);
        for kind in [
            Kind::Prism,
            Kind::Cylinder,
            Kind::Cone,
            Kind::Sphere,
            Kind::Torus,
        ] {
            let body = generate(kind, 7, 3).unwrap().draft;
            let (body, _) = body.finish(&Document::default()).unwrap();
            for u in body.faces().flat_map(Face::uses) {
                let mut of: Vec<Trim<'_>> = whole_trim(u, proved_gap(u))
                    .into_iter()
                    .flatten()
                    .filter(|_| whole_edge(u.edge()).is_some_and(|e| e.span.is_some()))
                    .collect();
                for _ in 0..4 {
                    of = of.iter().filter_map(Trim::halves).flatten().collect();
                }
                for t in of {
                    stretches += 1;
                    let slack = 64.0 * ROUND * (1.0 + scale(&t.bx));
                    let circle = t.circle();
                    round += i32::from(circle.is_some());
                    for i in 0..=8 {
                        let p = t.point(t.t0 + (t.t1 - t.t0) * f64::from(i) / 8.0);
                        assert!(t.bx.min_distance_to_point(p) <= slack, "{kind:?}");
                        for n in [
                            Vec3::X,
                            Vec3::Z,
                            Vec3::new(0.6, -0.8, 0.0),
                            t.run().unwrap(),
                        ] {
                            let (r, at) = (t.range(n).unwrap(), n.dot(p.to_vec()));
                            let slack = slack * n.length();
                            assert!(r.lo - slack <= at && at <= r.hi + slack, "{kind:?} {n:?}");
                        }
                        if let Some((k, _, off)) = circle {
                            let (o, r) = (k.frame().origin(), k.radius().mm());
                            assert!((p.distance(o) - r).abs() <= off + slack, "{kind:?}");
                        }
                    }
                }
            }
        }
        assert!(stretches > 100 && round > 50, "{stretches} {round}");
    }

    /// The image on a cylinder of radius 20 of a cubic near where one of radius 22 about a line square to its axis
    /// crosses it, on it, outside it and inside it by 2e-3: its distance from that line is held, over all of it and
    /// over a quarter, and no looser than the cubic stands off the cylinder.
    #[test]
    fn an_image_s_distance_from_an_axis_holds_its_points() {
        let own = Cylinder::new(Frame::WORLD, Length::from_mm(20.0), Sense::Forward).unwrap();
        let s = Surface::Cylinder(own);
        let (from, to) = (0.3, 0.7);
        let at = |a: f64, k: f64| {
            let (sin, cos) = scx_num::fmath::sin_cos(a);
            let z = (22.0 * 22.0 - 400.0 * sin * sin).sqrt();
            let p = Point3::new(20.0 * k * cos, 20.0 * k * sin, z);
            let v = Vec3::new(-20.0 * k * sin, 20.0 * k * cos, -400.0 * sin * cos / z);
            (p, v * ((to - from) / 3.0))
        };
        for k in [1.0, 1.0 + 1e-4, 1.0 - 1e-4] {
            let ((p, v), (q, w)) = (at(from, k), at(to, k));
            let net = [p, p + v, q - w, q].map(|p| [p.x, p.y, p.z]).to_vec();
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let cubic = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let res = Document::default().resolution();
            let within = Length::from_mm(0.1);
            let pc = pcurve_of_projection(&cubic, &s, over, res, within).unwrap();
            assert!(matches!(pc, Curve2::OnChart(_)));
            for [a, b] in [[0.0, 1.0], [0.25, 0.5]] {
                let (lo, hi) = charted_radii(&s, &pc, [a, b], Point3::ORIGIN, Vec3::X).unwrap();
                let (mut least, mut most, mut off) = (f64::INFINITY, 0.0_f64, 0.0_f64);
                for i in 0..=64 {
                    let t = a + (b - a) * f64::from(i) / 64.0;
                    let (p, c) = (s.point(pc.point(t)), cubic.point(t));
                    let g = scx_num::fmath::hypot(p.y, p.z);
                    (least, most) = (least.min(g), most.max(g));
                    off = off.max((scx_num::fmath::hypot(c.x, c.y) - 20.0).abs());
                }
                let what = format!("{k}, {a} to {b}: {least} to {most} in {lo} to {hi}, off {off}");
                assert!(lo <= least + 1e-12 && most <= hi + 1e-12, "{what}");
                assert!(least - lo <= 2.0 * off, "{what}");
            }
        }
    }

    /// The image of a line that runs on past the end of its NURBS curve: `C(t) = (10, t, 0)` over `-0.001..0`, its
    /// image on the cylinder of radius 10 taken to `t = 1e-6`. The end is 9.49e-7 nearer the parallel line through
    /// `(0, 30, 0)` than the image at the last knot, and the range holds it.
    #[test]
    fn an_image_s_distance_from_an_axis_holds_its_tail_past_the_last_knot() {
        let r = Length::from_mm(10.0);
        let s = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
        let knots = KnotVector::new(1, vec![-0.001, -0.001, 0.0, 0.0]).unwrap();
        let net = vec![[10.0, -0.001, 0.0], [10.0, 0.0, 0.0]];
        let line = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()));
        let over = Extent1d::new(-0.001, 1e-6).unwrap();
        let ends = [-0.001, 1e-6].map(|t| s.chart().unwrap().inverse(Point3::new(10.0, t, 0.0)));
        let pc = OnChart::new(line, s.chart().unwrap(), over, ends).unwrap();
        let pc = Curve2::OnChart(Arc::new(pc));
        let o = Point3::new(0.0, 30.0, 0.0);
        let far = |t: f64| {
            let p = s.point(pc.point(t));
            scx_num::fmath::hypot(p.x, p.y - 30.0)
        };
        assert!(far(0.0) - far(1e-6) > 9e-7, "{} {}", far(0.0), far(1e-6));
        for [a, b] in [[-0.001, 1e-6], [-1e-6, 1e-6], [0.0, 1e-6]] {
            let (lo, hi) = charted_radii(&s, &pc, [a, b], o, Vec3::Z).unwrap();
            assert!(lo <= far(b) + 1e-13, "{a} to {b}: {} under {lo}", far(b));
            assert!(far(a) <= hi + 1e-13, "{a} to {b}: {} over {hi}", far(a));
        }
    }
}
