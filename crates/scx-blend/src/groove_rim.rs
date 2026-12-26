// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, its contact on the groove's wall past the
//! groove's sharp rim (row PF6362, beyond the pin, which refuses it by size): a concave round
//! turned about the axis of a torus wall and a sphere centred on it, the wall ending at flat
//! faces along the axis.
//!
//! Keeping the edges (the default) the ball rolls on the rim where the wall has run out; rolled
//! past ([`crate::EdgeOverflow::RollPast`]) the round keeps its torus, on the wall continued
//! past its rim, and the flat faces cut it. Both are written into the body's faces by
//! [`crate::groove_ring`]. A rim rounded before is no sharp edge: under either option the ball
//! rolls on from the wall onto that round, over the smooth edge between them, and back (row
//! `PF6364`). A chamfered rim is refused, naming the size that stays on the wall.
//!
//! **How far.** Past the size at which the contact reaches a corner of the rim no wall is left
//! at that corner and neither body is derived: refused, naming that size. In closed form: the
//! ball of radius `r` touching the wall at `q` (`n` the unit normal there towards the ball)
//! has its centre at `q + r n`, and touches the sphere (centre `s`, radius `R`) from outside
//! where `|q + r n - s| = R + r`, so `r = (|q - s|^2 - R^2) / (2 (R - (q - s).n))`; the least
//! over the rim's corners.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::AXIS_TOLERANCE;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chain::Chain;
use crate::groove_net::Flat;
use crate::{Bend, BlendAsk, InsertError, Plan, Planned, TraceError};

/// An edge between the two pieces of an outer face the wall's seam cuts ([`Groove::joints`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Joint {
    pub(crate) edge: EdgeId,
    /// The pieces, each with where the edge runs on it.
    pub(crate) sides: [(FaceId, Stand); 2],
}

impl Joint {
    pub(crate) fn faces(&self) -> [FaceId; 2] {
        self.sides.map(|s| s.0)
    }

    /// Where the edge runs on the piece `f`.
    pub(crate) fn on(&self, f: FaceId) -> Option<Stand> {
        self.sides.iter().find(|s| s.0 == f).map(|s| s.1)
    }
}

/// Where a [`Joint`]'s edge runs on one piece: the parameter line `axis` = `at`, the piece on
/// the side `above` it or below.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Stand {
    pub(crate) axis: ParamAxis,
    pub(crate) at: f64,
    pub(crate) above: bool,
}

impl Stand {
    /// The parameter line the pcurve `curve` runs along over all of `interval` on `surface`, no
    /// point of it farther than `off` from the line's (the pcurve's enclosure across the line,
    /// by the most the surface moves there per unit), the face's box `fbox` to one side of it as
    /// closely, by the most the surface moves over what the box has past the line. `None` where the pcurve bends or leans off both parameters' lines, or the face
    /// is on both sides.
    fn of(
        curve: &Curve2,
        interval: Extent1d,
        fbox: Extent2d,
        surface: &Surface,
        off: f64,
    ) -> Option<Self> {
        let across = [ParamAxis::U, ParamAxis::V].map(|axis| {
            across(curve, interval, surface, axis, None).filter(|(x, by)| (x.hi - x.lo) * by <= off)
        });
        let mid = curve.point(interval.mid());
        let (axis, at, [lo, hi]) = match across {
            [Some(_), None] => (ParamAxis::U, mid.x, [fbox.x_min(), fbox.x_max()]),
            [None, Some(_)] => (ParamAxis::V, mid.y, [fbox.y_min(), fbox.y_max()]),
            _ => return None,
        };
        // a blend's face is carried on across its section alone, along its `u` lines
        if matches!(surface, Surface::Procedural(_)) && axis == ParamAxis::V {
            return None;
        }
        // whether the face has nothing farther than `off` past the line, on to `end`
        let clear = |end: f64, past: f64| {
            let (x, y) = match axis {
                ParamAxis::U => ([at.min(end), at.max(end)], [fbox.y_min(), fbox.y_max()]),
                ParamAxis::V => ([fbox.x_min(), fbox.x_max()], [at.min(end), at.max(end)]),
            };
            past <= 0.0
                || Extent2d::from_bounds(x[0], y[0], x[1], y[1])
                    .and_then(|over| speed(surface, over, axis))
                    .is_some_and(|by| past * by <= off)
        };
        let sides = [clear(lo, at - lo), clear(hi, hi - at)];
        (sides[0] != sides[1]).then_some(Self {
            axis,
            at,
            above: sides[0],
        })
    }

    /// Whether the pcurve `curve` runs along this line over all of `interval` on `surface`,
    /// within `off`: by the most the surface moves from the pcurve on to the line, which the
    /// pcurve's own box need not reach.
    pub(crate) fn holds(
        &self,
        curve: &Curve2,
        interval: Extent1d,
        surface: &Surface,
        off: f64,
    ) -> bool {
        across(curve, interval, surface, self.axis, Some(self.at))
            .is_some_and(|(x, by)| (x.hi - self.at).max(self.at - x.lo) * by <= off)
    }

    /// `over` cut at the line, to the piece's side of it.
    pub(crate) fn keep(&self, over: Extent2d) -> Option<Extent2d> {
        let (mut x, mut y) = ((over.x_min(), over.x_max()), (over.y_min(), over.y_max()));
        let cut = match self.axis {
            ParamAxis::U => &mut x,
            ParamAxis::V => &mut y,
        };
        if self.above {
            cut.0 = self.at;
        } else {
            cut.1 = self.at;
        }
        Extent2d::from_bounds(x.0, y.0, x.1, y.1)
    }
}

/// The parameter `axis` over all of `curve` on `interval`, enclosed, and the most a point of
/// `surface` moves per unit of it, there and on the way to the parameter `to`.
fn across(
    curve: &Curve2,
    interval: Extent1d,
    surface: &Surface,
    axis: ParamAxis,
    to: Option<f64>,
) -> Option<(Ivl, f64)> {
    let hull = curve.enclose_over(interval.min(), interval.max());
    let (mut x, mut y) = ([hull.x.lo, hull.x.hi], [hull.y.lo, hull.y.hi]);
    if let Some(to) = to {
        let along = match axis {
            ParamAxis::U => &mut x,
            ParamAxis::V => &mut y,
        };
        *along = [along[0].min(to), along[1].max(to)];
    }
    let by = speed(
        surface,
        Extent2d::from_bounds(x[0], y[0], x[1], y[1])?,
        axis,
    )?;
    let on = match axis {
        ParamAxis::U => hull.x,
        ParamAxis::V => hull.y,
    };
    (by > 0.0).then_some((on, by))
}

/// The most a point of `surface` moves per unit of the parameter `axis`, over all of `over`.
fn speed(surface: &Surface, over: Extent2d, axis: ParamAxis) -> Option<f64> {
    // a blend's face is its net, on the same parameters
    let net = match surface {
        Surface::Procedural(p) => {
            p.exact_net()?;
            Some(Surface::Nurbs(std::sync::Arc::clone(p.shared_net())))
        }
        _ => None,
    };
    let jet = net.as_ref().unwrap_or(surface).jet1_over(over)?;
    let d = match axis {
        ParamAxis::U => jet.su,
        ParamAxis::V => jet.sv,
    };
    let by = d.dot(d).hi.sqrt().next_up();
    by.is_finite().then_some(by)
}

/// Whether the two faces at `edge` are proved to meet within `off` and one tangent plane, to
/// [`TANGENT`](crate::touching_faces::TANGENT), all along it.
fn smooth_along(
    body: &Brep,
    edge: EdgeId,
    off: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let within = scx_bodyq::JoinTolerances {
        gap: scx_num::units::Length::from_mm(off),
        angle: crate::touching_faces::TANGENT,
        // no bound on the curvature is asked
        curvature: 1.0 / off,
    };
    match scx_bodyq::join(body, edge, &within, budget, stop) {
        Ok(j) => Ok(j.tangent()),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(InsertError::Exhausted(Exhausted { limit }))
        }
        Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The groove's two faces at a turned edge: its wall, a torus about the axis, and the ball in
/// it, a sphere centred on the axis.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Groove {
    /// The wall.
    pub(crate) face: FaceId,
    pub(crate) centre: Point3,
    pub(crate) axis: Vec3,
    /// The tube's circle: its radius, and the tube's radius.
    pub(crate) major: f64,
    pub(crate) minor: f64,
    pub(crate) ball: (Point3, f64),
    /// The side of the tube's circle the edge rounded is on along the axis, 1 or -1: the rim
    /// there bounds the round, not the one across the groove.
    pub(crate) up: f64,
}

impl Groove {
    /// The groove of `chain`'s round, its two faces read as what the plan reads them as (a NURBS
    /// face's torus or sphere); `None` where they are not one, or the chain's edges are not all
    /// between the same two faces.
    pub(crate) fn of(body: &Brep, plan: &Plan, chain: &Planned, tol: f64) -> Option<Self> {
        let read = |f: FaceId, own: &Surface| plan.surface_of(f, own).clone();
        Self::on(body, chain.chain(), read, tol)
    }

    /// [`Self::of`] of a chain not planned yet, its faces' surfaces as `read` reads them.
    pub(crate) fn on(
        body: &Brep,
        chain: &Chain,
        read: impl Fn(FaceId, &Surface) -> Surface,
        tol: f64,
    ) -> Option<Self> {
        let faces_at = |e: EdgeId| -> Option<[FaceId; 2]> {
            let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
            let &[a, b] = faces.as_slice() else {
                return None;
            };
            Some(if a < b { [a, b] } else { [b, a] })
        };
        let links = chain.links();
        // any edge of the rim will do for its faces and its side of the tube
        let first = links.first()?.lead();
        let faces = faces_at(first)?;
        let at = body.edge(first)?.start().point();
        let mut edges = links.iter().flat_map(|l| l.pieces().iter());
        if !edges.all(|e| faces_at(e) == Some(faces)) {
            return None;
        }
        let read = |f: FaceId| Some((f, read(f, body.face(f)?.surface())));
        let [a, b] = [read(faces[0])?, read(faces[1])?];
        let (((face, Surface::Torus(torus)), (_, Surface::Sphere(sphere)))
        | ((_, Surface::Sphere(sphere)), (face, Surface::Torus(torus)))) = (a, b)
        else {
            return None;
        };
        let (centre, axis) = (torus.frame().origin(), Vec3::from(torus.frame().z()));
        let ball = sphere.frame().origin();
        let w = ball - centre;
        if (w - axis * w.dot(axis)).length() > tol {
            return None;
        }
        Some(Self {
            face,
            centre,
            axis,
            major: torus.major().mm(),
            minor: torus.minor().mm(),
            ball: (ball, sphere.radius().mm()),
            up: (at - centre).dot(axis).signum(),
        })
    }

    /// The size up to which a ball fits between the sphere and the tube, touching both, the
    /// sphere's centre read as on the axis at height `h` over the tube's circle: its diameter is
    /// the widest gap there, `sqrt(major^2 + h^2) + minor - R`. For the size a refusal names;
    /// [`Self::holds_none`] is the proof that a size is too large.
    pub(crate) fn widest(&self) -> f64 {
        let h = (self.ball.0 - self.centre).dot(self.axis);
        0.5 * (scx_num::fmath::hypot(self.major, h) + self.minor - self.ball.1)
    }

    /// Whether no ball of radius `r` touches both the sphere and the tube from between them, each
    /// surface within `off` in all of the face it is read for. Its centre is `R + r` from the
    /// sphere's and `minor - r` from a point of the tube's circle, so `2 r <= reach + minor - R`
    /// with `reach` the most between the sphere's centre and that circle:
    /// `hypot(major + d, h)` for a centre `d` off the axis ([`Self::on`] takes one within its
    /// tolerance), rounded up.
    fn holds_none(&self, r: f64, off: f64) -> bool {
        let (c, o, k) = (self.ball.0, self.centre, self.axis);
        // per coordinate, from the tube's centre to the sphere's, and the axis
        let w = [(c.x, o.x, k.x), (c.y, o.y, k.y), (c.z, o.z, k.z)]
            .map(|(c, o, k)| (Ivl::from(c).sub_ulp(o.into()), Ivl::from(k)));
        let sum = |v: [Ivl; 3]| v.into_iter().fold(Ivl::from(0.0), Ivl::add_ulp);
        let h = sum(w.map(|(w, k)| w.mul_ulp(k)));
        let d = sum(w.map(|(w, k)| w.sub_ulp(k.mul_ulp(h)).square())).sqrt_ulp();
        let out = Ivl::from(self.major).add_ulp(d);
        // axes within `T` of unit and square lengthen it by at most `3 T` of itself
        let axes = Ivl::from(1.0).add_ulp(Ivl::from(4.0 * AXIS_TOLERANCE));
        let reach = out.square().add_ulp(h.square()).sqrt_ulp().mul_ulp(axes);
        let most = reach
            .add_ulp(self.minor.into())
            .sub_ulp(self.ball.1.into())
            .add_ulp(off.into());
        most.is_finite() && 2.0 * r > most.hi
    }

    /// Whether the void beside `edge` is the groove, inside the tube and outside the sphere: a
    /// ball beside a torus's own bulge has it on the tube's other side.
    fn is_void(
        &self,
        body: &Brep,
        edge: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let sides = crate::query::outward(body, edge, budget, stop)?;
        let Some(m) = body.edge(edge).and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        }) else {
            return Ok(false);
        };
        let w = m - self.centre;
        let Some(x) = crate::crease::unit(w - self.axis * w.dot(self.axis)) else {
            return Ok(false);
        };
        Ok(sides.iter().all(|(f, n)| {
            let to = if *f == self.face {
                x * self.major - w
            } else {
                m - self.ball.0
            };
            n.dot(to) > 0.0
        }))
    }

    /// `p`'s distance from the axis and its height over the tube's circle.
    pub(crate) fn half(&self, p: Point3) -> [f64; 2] {
        let w = p - self.centre;
        let h = w.dot(self.axis);
        [(w - self.axis * h).length(), h]
    }

    /// The largest size that touches the wall short of every corner of its rims, and the
    /// corner it reaches, `to` the size whose foot on the wall is at a point ([`Self::touching`]
    /// for a round); `None` where no corner bounds it. The corners are the wall's
    /// vertices, off the sphere, where its rim passes from one face to another (not where the
    /// wall's own seam ends on the rim).
    pub(crate) fn limit(
        &self,
        body: &Brep,
        flats: &BTreeMap<FaceId, Flat>,
        joints: &BTreeMap<VertexId, Joint>,
        tol: f64,
        to: impl Fn(Point3) -> Option<f64>,
    ) -> Option<(f64, Point3)> {
        let mut least: Option<(f64, Point3)> = None;
        for u in body.face(self.face)?.uses() {
            let e = body.edge(u.record().edge)?;
            for v in [e.start(), e.end()] {
                let q = v.point();
                if !self.off_ball(q, tol) || !self.beside(q) || !self.corner(v, flats, joints) {
                    continue;
                }
                if let Some(r) = to(q)
                    && least.is_none_or(|(l, _)| r < l)
                {
                    least = Some((r, q));
                }
            }
        }
        least
    }

    /// Whether `q`, on the wall, is off the sphere.
    fn off_ball(&self, q: Point3, tol: f64) -> bool {
        ((q - self.ball.0).length() - self.ball.1).abs() > tol
    }

    /// The radius of the ball touching the wall at `q` and the sphere (module docs); `None`
    /// where none does.
    pub(crate) fn touching(&self, q: Point3) -> Option<f64> {
        let (s, big) = self.ball;
        // towards the tube's circle: the groove is the void inside the tube
        let w = q - self.centre;
        let x = crate::crease::unit(w - self.axis * w.dot(self.axis))?;
        let n = (self.centre + x * self.major - q) * (1.0 / self.minor);
        let d = q - s;
        let below = 2.0 * (big - d.dot(n));
        let r = (d.dot(d) - big * big) / below;
        (below > 0.0 && r > 0.0).then_some(r)
    }

    /// The largest round whose contact stays on the wall short of the sharp rim at every one of
    /// `flats`, and the point of the rim it reaches there, nearest the axis.
    pub(crate) fn reaches_rim(&self, flats: &BTreeMap<FaceId, Flat>) -> Option<(f64, Point3)> {
        let mut least: Option<(f64, Point3)> = None;
        for f in flats.values().filter(|f| f.lead <= 0.0) {
            let h = f.off - self.major;
            let z = (self.minor * self.minor - h * h).sqrt();
            let q = self.centre + f.out * f.off + self.axis * (z * self.up);
            if let Some(r) = self.touching(q)
                && least.is_none_or(|(l, _)| r < l)
            {
                least = Some((r, q));
            }
        }
        least
    }

    /// Whether `q` is on the edge's side of the tube's circle ([`Self::up`]).
    pub(crate) fn beside(&self, q: Point3) -> bool {
        (q - self.centre).dot(self.axis) * self.up > 0.0
    }

    /// The [`Joint`]s of the rim beside the edge rounded, by the vertices where the wall's own seam
    /// ends on it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: PF7079: only where the wall's seam ends at an edge between two faces neither of them
    // flat: one continuity proof of that edge (G1), and the enclosures of its two pcurves.
    // Chamfer 0.2 cut at the seam, round 1.2 rolled past: 12M instructions of 2.43G under Sample
    // and Prove alike; the refusal at 1.4, 17M -> 28M
    pub(crate) fn joints(
        &self,
        body: &Brep,
        flats: &BTreeMap<FaceId, Flat>,
        off: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeMap<VertexId, Joint>, InsertError> {
        let mut out = BTreeMap::new();
        let ends = body
            .face(self.face)
            .into_iter()
            .flat_map(scx_brep::Face::uses)
            .flat_map(|u| [u.edge().start(), u.edge().end()])
            .filter(|v| self.beside(v.point()));
        let mut read = BTreeSet::new();
        for v in ends {
            if !read.insert(v.id()) {
                continue;
            }
            let Some(joint) = self.joint(v, flats, off) else {
                continue;
            };
            if smooth_along(body, joint.edge, off, budget, stop)? {
                out.insert(v.id(), joint);
            }
        }
        Ok(out)
    }

    /// The edge between two outer faces that the wall's own seam cut one face into, by the
    /// vertex `v` where the seam ends on the rim (a rim's chamfer, cut there; row `PF7079`): on
    /// each face the edge is one parameter line all along, within `off`, the face to one side of
    /// it ([`Stand`]). `None` where `v` is no such point. Whether the faces are smooth across it
    /// is [`smooth_along`]'s.
    fn joint(
        &self,
        v: scx_brep::Vertex<'_>,
        flats: &BTreeMap<FaceId, Flat>,
        off: f64,
    ) -> Option<Joint> {
        let on_wall = |f: FaceId| f == self.face;
        let seam =
            |e: &scx_brep::Edge<'_>| e.fins().count() == 2 && e.fins().all(|f| on_wall(f.face));
        if !v.edges().any(|e| seam(&e)) {
            return None;
        }
        let mut between = v.edges().filter(|e| !e.fins().any(|f| on_wall(f.face)));
        let (edge, None) = (between.next()?, between.next()) else {
            return None;
        };
        let stand = |u: scx_brep::Use<'_>| {
            let face = u.face();
            if flats.contains_key(&face.id()) {
                return None;
            }
            let UseGeom::Pcurve { curve, interval } = &u.record().geom else {
                return None;
            };
            let stand = Stand::of(curve, *interval, face.uv_box()?, face.surface(), off)?;
            Some((face.id(), stand))
        };
        let uses: Vec<_> = edge.uses().map(stand).collect::<Option<_>>()?;
        let mut sides: [(FaceId, Stand); 2] = uses.try_into().ok()?;
        // by the faces, not by the order of the edge's fins
        sides.sort_by_key(|s| s.0);
        (sides[0].0 != sides[1].0).then_some(Joint {
            edge: edge.id(),
            sides,
        })
    }

    /// Whether two or more faces other than the wall meet at `v`, the rounds of one flat
    /// face's rim taken as one, and the two pieces of a face the wall's seam cuts (`joints`,
    /// [`Self::joints`]).
    fn corner(
        &self,
        v: scx_brep::Vertex<'_>,
        flats: &BTreeMap<FaceId, Flat>,
        joints: &BTreeMap<VertexId, Joint>,
    ) -> bool {
        let mut others: Vec<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|f| *f != self.face)
            .map(|f| flats.get(&f).map_or(f, |x| x.face))
            .collect();
        others.sort_unstable();
        others.dedup();
        others.len() > 1 && !joints.contains_key(&v.id())
    }
}

/// Where every one of `chains` (each with its ask and whether it is concave) runs in a groove,
/// the round's edge and wall at each no ball of its size touches with the sphere
/// ([`Groove::holds_none`]): it is off its wall from the start, which a march would only find by
/// failing. `None` elsewhere. `read` gives a face's surface as read and how far that is at most
/// from the face's own.
///
/// # Errors
///
/// [`TraceError::Exhausted`], [`TraceError::Stopped`]; an edge's faces not read.
pub(crate) fn too_wide(
    body: &Brep,
    chains: &[(&Chain, Option<&BlendAsk>, bool)],
    read: impl Fn(FaceId, &Surface) -> (Surface, f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Option<(EdgeId, FaceId)>>, TraceError> {
    let mut out = Vec::with_capacity(chains.len());
    for (chain, ask, concave) in chains {
        let groove = concave
            .then(|| Groove::on(body, chain, |f, own| read(f, own).0, tol))
            .flatten();
        let (Some(g), Some(link)) = (groove, chain.links().first()) else {
            return Ok(vec![None; chains.len()]);
        };
        // every edge of the chain lies between the wall and the ball ([`Groove::on`]), on one
        // circle about the axis, so the first one's faces and middle answer for the whole rim
        let edge = link.lead();
        let off = body.edge(edge).map_or(f64::INFINITY, |e| {
            let of = |f: FaceId| body.face(f).map(|x| read(f, x.surface()).1);
            e.fins()
                .map(|f| of(f.face).unwrap_or(f64::INFINITY))
                .fold(0.0, |a, b| scx_num::interval::round_up(a + b))
        });
        let size = ask.filter(|a| a.section == Section::Circle);
        let wide = match size.map(|a| &a.size) {
            Some(crate::Size::Radius(r)) => g.holds_none(r.mm(), off),
            _ => false,
        };
        let none = wide && g.is_void(body, edge, budget, stop)?;
        out.push(none.then_some((edge, g.face)));
    }
    Ok(out)
}

/// Whether every chain of `plan` is a concave one on a groove's wall and the ball in it: the
/// plan whose rim [`crate::EdgeOverflow`] decides.
pub(crate) fn takes(body: &Brep, plan: &Plan, tol: f64) -> bool {
    !plan.chains().is_empty()
        && plan
            .chains()
            .iter()
            .all(|c| c.bend() == Bend::Concave && Groove::of(body, plan, c, tol).is_some())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::Line2;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Cylinder;

    use super::*;

    /// The parameter line an edge runs along on a piece, read over all of it (row PF7079, t2
    /// 1230J), on a cylinder of radius 2: a mm along its axis is one of `v`, and one of `u` is at
    /// most two of them. A line of either parameter is one, the face on the side of it its box is
    /// on. The bent trim `u = v^2 / 8` meets both ends' lines, and its ends' and middle's
    /// directions pass a test at the vertex; it is none, and nor is a leaning line, nor a line
    /// with the face on both sides.
    #[test]
    fn a_line_of_the_piece_is_read_all_along_the_edge() {
        let on = Surface::Cylinder(
            Cylinder::new(
                Frame::WORLD,
                Length::from_mm(2.0),
                scx_num::frame::Sense::Forward,
            )
            .unwrap(),
        );
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let line = |p: [f64; 2], d: [f64; 2]| {
            let at = Point2::new(p[0], p[1]);
            Curve2::Line(Line2::new(at, Vec2::new(d[0], d[1])).unwrap())
        };
        let fbox = |x: [f64; 2], y: [f64; 2]| Extent2d::from_bounds(x[0], y[0], x[1], y[1]);
        let of = |c: &Curve2, x: [f64; 2], y: [f64; 2]| {
            Stand::of(c, whole, fbox(x, y).unwrap(), &on, 1e-6)
        };
        let stand = |axis, at, above| Some(Stand { axis, at, above });
        let up = line([0.5, 0.0], [0.0, 1.0]);
        let along = line([0.0, 0.5], [1.0, 0.0]);
        let (u, v) = (ParamAxis::U, ParamAxis::V);
        assert_eq!(of(&up, [0.5, 0.9], [0.0, 1.0]), stand(u, 0.5, true));
        assert_eq!(of(&up, [0.1, 0.5], [0.0, 1.0]), stand(u, 0.5, false));
        assert_eq!(of(&along, [0.0, 1.0], [0.5, 0.9]), stand(v, 0.5, true));
        assert_eq!(of(&along, [0.0, 1.0], [0.1, 0.5]), stand(v, 0.5, false));
        assert_eq!(of(&up, [0.1, 0.9], [0.0, 1.0]), None);
        assert_eq!(
            of(&line([0.5, 0.0], [0.01, 1.0]), [0.5, 0.9], [0.0, 1.0]),
            None
        );
        let bent = |a: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0], [0.0, 0.5], [a, 1.0]];
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        assert_eq!(of(&bent(0.125), [0.0, 0.9], [0.0, 1.0]), None);
        assert_eq!(of(&bent(0.0), [0.0, 0.9], [0.0, 1.0]), stand(u, 0.0, true));
        let at = Stand {
            axis: u,
            at: 0.0,
            above: true,
        };
        assert!(at.holds(&bent(0.0), whole, &on, 1e-6));
        assert!(!at.holds(&bent(0.125), whole, &on, 1e-6));
        assert!(!at.holds(&up, whole, &on, 1e-6));
        let over = fbox([-1.0, 1.0], [-1.0, 1.0]).unwrap();
        assert_eq!(at.keep(over), fbox([0.0, 1.0], [-1.0, 1.0]));
        let below = Stand {
            axis: v,
            at: 0.5,
            above: false,
        };
        assert_eq!(below.keep(over), fbox([-1.0, 1.0], [-1.0, 0.5]));
    }

    /// t2 1246V: on the net `(u^2 + 1e-6 u, v, 0)` the speed across `u = 0` is 1e-6 and the
    /// whole square is 1 wide: the distance to a line, and what a face has past one, are
    /// measured by the speed all the way there, not beside the pcurve. In either parameter.
    #[test]
    fn the_way_to_a_line_is_measured_by_the_speed_all_along_it() {
        const SLOW: f64 = 1e-6;
        const OFF: f64 = 1e-5;
        let ends = |d: usize| {
            let knots = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
            KnotVector::new(d, knots).unwrap()
        };
        // `t^2 + SLOW t` on its three poles
        let slow = [0.0, 0.5 * SLOW, 1.0 + SLOW];
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let swap = axis == ParamAxis::V;
            let net = if swap {
                let poles = [0.0, 1.0].iter();
                let poles = poles.flat_map(|&u| slow.map(|x| [x, u, 0.0])).collect();
                NurbsSurface::new(ends(1), ends(2), Net::new(2, 3, poles).unwrap(), None)
            } else {
                let poles = slow.iter();
                let poles = poles
                    .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
                    .collect();
                NurbsSurface::new(ends(2), ends(1), Net::new(3, 2, poles).unwrap(), None)
            };
            let on = Surface::Nurbs(Arc::new(net.unwrap()));
            // the line at `t` across the slow parameter
            let line = |t: f64| {
                let (at, d) = if swap {
                    ([0.0, t], [1.0, 0.0])
                } else {
                    ([t, 0.0], [0.0, 1.0])
                };
                let at = Point2::new(at[0], at[1]);
                Curve2::Line(Line2::new(at, Vec2::new(d[0], d[1])).unwrap())
            };
            let stand = |at: f64| Stand {
                axis,
                at,
                above: false,
            };
            let holds = |at: f64, t: f64| stand(at).holds(&line(t), whole, &on, OFF);
            assert!(!holds(1.0, 0.0), "1.000001 mm off, {axis:?}");
            assert!(!holds(0.0, 1.0), "{axis:?}");
            assert!(!holds(0.01, 0.0), "1e-4 off, {axis:?}");
            assert!(holds(0.001, 0.0), "1e-6 off, {axis:?}");
            assert!(holds(1.0, 1.0), "{axis:?}");
            let of = |lo: f64, hi: f64| {
                let fbox = if swap {
                    Extent2d::from_bounds(0.0, lo, 1.0, hi)
                } else {
                    Extent2d::from_bounds(lo, 0.0, hi, 1.0)
                };
                Stand::of(&line(0.0), whole, fbox.unwrap(), &on, OFF)
            };
            let above = Stand {
                axis,
                at: 0.0,
                above: true,
            };
            assert_eq!(of(0.0, 1.0), Some(above), "the face is 1 mm wide, {axis:?}");
            assert_eq!(of(0.0, 0.001), None, "1e-6 wide, no side known, {axis:?}");
        }
    }

    /// The groove 12/5 with a sphere R 10 whose centre is `d` off the axis.
    fn groove(d: f64) -> Groove {
        Groove {
            face: FaceId::from_raw(0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            major: 12.0,
            minor: 5.0,
            ball: (Point3::new(d, 0.0, 0.0), 10.0),
            up: 1.0,
        }
    }

    /// The widest ball is `(12 + d + 5 - 10) / 2`, on the side the sphere is moved from.
    #[test]
    fn a_ball_held_beside_a_displaced_sphere_is_not_ruled_out() {
        assert!(!groove(0.0).holds_none(3.5, 0.0), "touches both");
        assert!(groove(0.0).holds_none(3.5 + 1e-12, 0.0));
        let d = 1e-5;
        let r = 3.5 + 0.4 * d;
        assert!(!groove(d).holds_none(r, 0.0));
        // and there is room for it: from the tube's far side at x = -17 to the sphere's
        assert!((d - 10.0) - (-17.0) > 2.0 * r);
        assert!(groove(d).holds_none(3.5 + 0.6 * d, 0.0));
        assert!(
            !groove(d).holds_none(3.5 + 0.6 * d, 0.3 * d),
            "within the reading"
        );
        assert!(!groove(d).holds_none(4.0, f64::INFINITY));
        assert!(!groove(d).holds_none(f64::NAN, 0.0));
    }
}
