// Written for solidcorex. Apache-2.0.
//! Which cuts of a trim or a sheet split are touches (PF6582): a tool that rests on the
//! target along a line, or dips past it and back by no more than their coincidence, does not
//! pass through it there, so the line parts nothing. Beyond the pin, whose `trim_sheet` and
//! `split_sheet` cut there (docs/12 `trim-cuts-at-a-touch`). [`split_faces`](crate::split_faces)
//! is an imprint and keeps every line.
//!
//! Each cut is judged against its own tool face alone, not the tool's nearest: another part
//! of the tool, however near, says nothing of it. The tool goes on past that face only over a
//! join the reading itself walks over, or one within the coincidence of the cut ([`Patch`]),
//! the faces turned to agree over it.
//!
//! 1. **Two walks.** From the cut, on either side, the target is walked straight away from it
//!    ([`walk`]), over the cuts of other parts of the tool, until a point stands farther from
//!    the patch than the coincidence. Its side of the tool is the side the target leaves on. A
//!    walk that comes to another cut of the same patch first has gone through a shallow piece
//!    and goes on: it came back. It passes from face to face only over the edge it comes to
//!    ([`come_to`]), bending with the target there, and ends at the target's rim: another part
//!    of the target past the rim, however near, is not where the target goes on.
//! 2. **Opposite sides**: the tool passes through, a cut. Where a walk went through shallow
//!    pieces, or ended at the rim, the cut the target changes side at is told by the side of
//!    the shallow piece beside it, read past rounding and accuracy: a crossing that ends
//!    within the coincidence is still a crossing.
//! 3. **One side**: a touch or a dip, dropped only where it is proved that nothing beside it
//!    goes past the coincidence on the other side ([`no_deeper`]): the target past the
//!    patch's surfaces, or the patch past the target's, boxes halved until each one's
//!    enclosed distance shows. The proof covers the pieces, not samples of them. Past a net
//!    the distance is read from the net itself ([`Beside`], row PF6666): the feet of a whole
//!    box are enclosed on it and their distance taken along its normals there. A point seen
//!    deeper makes it a crossing, where the tool is proved to have no point within the
//!    coincidence of it ([`Against::clear`]).
//!
//! A tool's open edge lying in the target has no other side and stays a cut (PF5167). What is
//! none of these is [`BooleanUnsupported::TouchDepth`], at the cut.
//!
//! The coincidence is [`coincident`](scx_num::units::coincident) of the document's resolution
//! and the two faces' accuracies, with the rounding of coordinates (docs/09 §3.1).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::seam::plane_crossings_at;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_up};
use scx_num::tol::{coincidence_reach_3d, rounding_of_copies};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Along, AlongForm, Surface};

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{Side, edge_foot, face_foot, surface_foot};
use crate::split_faces::{Cut, Held};
use crate::trim::Joined;
use crate::trim_dropped::curve_box;

/// The most uv boxes one proof halves its faces into before the depth is left unproved.
const BOXES: usize = 4096;

/// The most doublings of a step across a cut: from the coincidence past any body's size.
const STEPS: usize = 40;

/// The most steps to a foot on a net: a near one is come to in two or three, and one not come
/// to only leaves a part unproved.
const FOOT_STEPS: usize = 8;

/// The most uv boxes of a net tried for one part's feet, each grown by what the last was short:
/// what the last one is still short of widens the reading.
const COVER_TRIES: usize = 4;

/// The most uv boxes one point's distance from the tool is read in ([`clear`]), of [`BOXES`]: a
/// point not told by then is no witness, and the search goes on to the next.
const NEAR_BOXES: usize = 256;

/// The most parts of one edge its distance from a point is read in ([`near_edge`]): one not told
/// far by then counts as near.
const EDGE_PARTS: usize = 256;

/// The even steps a walk is read again at, where its doubled ones passed over a cut.
const ACROSS: u32 = 24;

/// The parts a stretch of an edge is boxed in.
const STRETCH_PARTS: u32 = 8;

/// Where along a cut it is walked from: the first, and the others where that one shows no
/// side. Not the middle, which two crossing cuts of one tool may share.
const FROM: [f64; 3] = [0.45, 0.2, 0.7];

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A sheet as distances from it are read: its faces turned to agree, and its joins.
struct Sheet<'a> {
    body: &'a Brep,
    side: Side,
    /// The sign each face's normal takes so that the normals agree across shared edges: two
    /// uses of one edge in one sense are of faces turned opposite ways.
    turned: BTreeMap<FaceId, f64>,
    /// Each face's joins: the edge and the face past it.
    joins: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>>,
}

impl<'a> Sheet<'a> {
    fn new(body: &'a Brep, side: Side) -> Self {
        let mut joins: BTreeMap<FaceId, Vec<(EdgeId, FaceId)>> = BTreeMap::new();
        let mut agree: BTreeMap<(FaceId, FaceId), f64> = BTreeMap::new();
        for e in body.edges() {
            let mut fins = e.fins();
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            if a.face == b.face {
                continue;
            }
            let way = if a.sense == b.sense { -1.0 } else { 1.0 };
            for (f, g) in [(a.face, b.face), (b.face, a.face)] {
                joins.entry(f).or_default().push((e.id(), g));
                agree.insert((f, g), way);
            }
        }
        let mut turned = BTreeMap::new();
        for f in body.faces() {
            if turned.contains_key(&f.id()) {
                continue;
            }
            turned.insert(f.id(), 1.0);
            let mut open = vec![f.id()];
            while let Some(g) = open.pop() {
                let own = turned.get(&g).copied().unwrap_or(1.0);
                for &(_, next) in joins.get(&g).into_iter().flatten() {
                    if let Entry::Vacant(free) = turned.entry(next) {
                        free.insert(own * agree.get(&(g, next)).copied().unwrap_or(1.0));
                        open.push(next);
                    }
                }
            }
        }
        Self {
            body,
            side,
            turned,
            joins,
        }
    }

    fn face(&self, f: FaceId) -> Result<Face<'a>, BooleanError> {
        self.body.face(f).ok_or_else(defect)
    }

    fn turn(&self, f: FaceId) -> f64 {
        self.turned.get(&f).copied().unwrap_or(1.0)
    }

    /// The signed distance of `p` from the face of `patch` nearest it among those its foot
    /// lies inside, and that foot; `None` where it lies inside none.
    fn height(
        &self,
        patch: &Patch,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, Point3)>, BooleanError> {
        let mut best: Option<(f64, Point3)> = None;
        for &f in &patch.0 {
            stop.check()?;
            let face = self.face(f)?;
            let foot = face_foot(face, self.side, p, budget, stop)?;
            if foot.side != Some(UvSide::Inside)
                || best.is_some_and(|(h, _)| h.abs() <= foot.distance)
            {
                continue;
            }
            // No normal at the foot (a pole): it says no side.
            let Some(n) = face.surface().normal(foot.uv, [Approach::Above; 2]) else {
                continue;
            };
            let up = self.turn(f) * n.as_vec().dot(p - foot.point);
            best = Some((foot.distance.copysign(up), foot.point));
        }
        Ok(best)
    }

    /// Adds to `patch` the faces over its joins, but for the joins proved farther than `near`
    /// from `p`; whether any.
    fn widen(
        &self,
        patch: &mut Patch,
        p: Point3,
        near: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let mut more = Vec::new();
        for f in &patch.0 {
            for &(e, g) in self.joins.get(f).into_iter().flatten() {
                if patch.0.contains(&g) || more.contains(&g) {
                    continue;
                }
                let edge = self.body.edge(e).ok_or_else(defect)?;
                let near = round_up(near + self.spare(edge));
                if near_edge(edge, p, near, budget, stop)? {
                    more.push(g);
                }
            }
        }
        let grew = !more.is_empty();
        patch.0.extend(more);
        Ok(grew)
    }

    /// How far the faces at `edge` may meet from its curve and end points: the records of the
    /// edge, of its images on them and of its ends, and the resolution, rounded up.
    fn spare(&self, edge: Edge<'_>) -> f64 {
        let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        let worst = |a: f64, r: Option<&Recorded>| a.max(mm(r));
        let images = edge.uses().fold(0.0, |a, u| worst(a, u.bound()));
        let ends = worst(mm(edge.start().accuracy()), edge.end().accuracy());
        [images, ends, self.body.resolution().zone().mm()]
            .into_iter()
            .fold(mm(edge.accuracy()), |a, b| round_up(a + b))
    }
}

/// The distance of `p` from the points of a box, enclosed.
fn apart([x, y, z]: [Ivl; 3], p: Point3) -> Ivl {
    let along = |a: Ivl, p: f64| (a - Ivl::from(p)).square();
    (along(x, p.x) + along(y, p.y) + along(z, p.z)).sqrt()
}

/// [`apart`] of a box as `box_over` gives it.
fn apart_of(b: &Extent3d, p: Point3) -> Ivl {
    let (lo, hi) = (b.min(), b.max());
    let sides = [
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ];
    apart(sides, p)
}

/// Whether `edge`, its curve or an end point, is not proved farther than `near` from `p`: its
/// interval halved until each part's box is, the nearer half first. A part whose middle is
/// within `near`, or that is not told in [`EDGE_PARTS`], makes it near. Not by
/// [`edge_foot`](crate::geom::edge_foot), which leaves a foot near an end to that end's vertex:
/// the vertex may stand off the curve by its record.
fn near_edge(
    edge: Edge<'_>,
    p: Point3,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let from = |q: Point3| apart([q.x, q.y, q.z].map(Ivl::from), p).lo;
    if [edge.start().point(), edge.end().point()]
        .into_iter()
        .any(|v| from(v) <= near)
    {
        return Ok(true);
    }
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let part = |a: f64, b: f64| {
        let q = curve.enclose_over(a, b);
        (apart([q.x, q.y, q.z], p).lo, a, b)
    };
    let mut open = vec![part(interval.min(), interval.max())];
    for _ in 0..EDGE_PARTS {
        let Some((far, a, b)) = open.pop() else {
            return Ok(false);
        };
        stop.check()?;
        budget.charge(1)?;
        if far > near {
            continue;
        }
        let m = 0.5 * (a + b);
        if !(a < m && m < b) || from(curve.point(m)) <= near {
            return Ok(true);
        }
        let (x, y) = (part(a, m), part(m, b));
        open.extend(if x.0 < y.0 { [y, x] } else { [x, y] });
    }
    Ok(!open.is_empty())
}

/// The faces of a sheet a cut is read against: the one it lies on, and those past the joins
/// its reading went over.
#[derive(Clone)]
struct Patch(BTreeSet<FaceId>);

/// A dot product of a direction with a point, enclosed.
fn dot(d: Vec3, p: Point3) -> Ivl {
    Ivl::from(d.x) * Ivl::from(p.x)
        + Ivl::from(d.y) * Ivl::from(p.y)
        + Ivl::from(d.z) * Ivl::from(p.z)
}

/// `v` at unit length, `None` without a length.
fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l.is_finite() && l > 0.0).then(|| v * (1.0 / l))
}

/// How much `(a^2 + b^2 + c^2)^(1/2)` is past `a` for `a > 0`: at least 0 and at most
/// `(b^2 + c^2) / 2a`, second order in `b` and `c`.
fn past(a: Ivl, b: Ivl, c: Ivl) -> Option<Ivl> {
    if a.lo <= 0.0 {
        return None;
    }
    let over = (b.square() + c.square()) / (Ivl::from(2.0) * a);
    let out = Ivl::new(0.0, over.hi.max(0.0));
    out.is_finite().then_some(out)
}

/// `(a^2 + b^2 + c^2)^(1/2)` for `a > 0`, by [`past`].
fn norm(a: Ivl, b: Ivl, c: Ivl) -> Option<Ivl> {
    Some(a + past(a, b, c)?)
}

/// The frame about whose z axis a kind is turned, its `u` the angle.
fn turned_about(s: &Surface) -> Option<&Frame> {
    match s {
        Surface::Cylinder(c) => Some(c.frame()),
        Surface::Sphere(b) => Some(b.frame()),
        Surface::Cone(k) => Some(k.frame()),
        Surface::Torus(g) => Some(g.frame()),
        _ => None,
    }
}

/// How far the distance of a point of `s` over `uv` from `t` can change as the point is turned
/// about `s`'s axis, where both are turned about nearly one axis; `None` for other kinds.
///
/// A turn about `t`'s axis changes no distance from `t`. With `s`'s origin `e` off that axis,
/// the two directions `k` apart and the point `q` from `s`'s origin, the turns by one angle
/// about the two axes part the point by at most `2 e + 2 k q`: `e` is turned at most `2 e`
/// away, and the turns are conjugate by one that moves no unit vector farther than `k`.
fn off_axis(t: &Surface, s: &Surface, uv: Extent2d) -> Option<f64> {
    let (f, g) = (turned_about(t)?, turned_about(s)?);
    let (z, own) = (f.z().as_vec(), g.z().as_vec());
    let w = g.origin() - f.origin();
    let e = z.cross(w).length();
    let k = (z - own).length().min((z + own).length());
    let q = s.box_over(uv)?.max_distance_to_point(g.origin());
    // The cross product's and the difference's own rounding.
    let slack = 8.0 * f64::EPSILON * (w.length() + q);
    Some(2.0 * (e + k * q) + slack)
}

/// The signed distance from the analytic surface `t` of every point of `s` over `uv`, enclosed
/// (positive on the side [`outward`] points to). Each kind's distance is read along its own
/// direction at the box's middle, so the enclosure's width is second order in the box's size
/// across it, and nothing along a shared ruling. `None` for other kinds, and where the box
/// reaches `t`'s axis or centre, or a cone's far half.
///
/// The directions are rounded: how far they are from square to each other and from unit length
/// is enclosed and widens every reading, times the box's distance from `t`'s origin.
fn heights(t: &Surface, s: &Surface, uv: Extent2d) -> Option<Ivl> {
    let whole = || heights_over(t, s, uv);
    let Some(off) = off_axis(t, s, uv) else {
        return whole();
    };
    // About one axis every meridian of the box is alike: one stands for all.
    let m = 0.5 * (uv.min().x + uv.max().x);
    let one = Extent2d::from_bounds(m, uv.min().y, m, uv.max().y)?;
    let one = heights_over(t, s, one).map(|h| Ivl::new(h.lo - off, h.hi + off));
    match (one, whole()) {
        (Some(a), Some(b)) if a.hi - a.lo > b.hi - b.lo => Some(b),
        (Some(a), _) => Some(a),
        (None, b) => b,
    }
}

/// [`heights`] with each point of the box read for itself.
fn heights_over(t: &Surface, s: &Surface, uv: Extent2d) -> Option<Ivl> {
    let o = match t {
        Surface::Plane(p) => p.frame().origin(),
        Surface::Cylinder(c) => c.frame().origin(),
        Surface::Sphere(b) => b.frame().origin(),
        Surface::Cone(k) => k.frame().origin(),
        Surface::Torus(g) => g.frame().origin(),
        _ => return None,
    };
    let far = Ivl::from(s.box_over(uv)?.max_distance_to_point(o)).hi;
    // What the directions `d` are from orthonormal, times the farthest point: with `D` their
    // rows, `|D w|^2 - |w|^2 = w (D^T D - 1) w`, and that matrix's norm is at most the sum of
    // the products' errors, so a length read off them is off by no more than this.
    let skew = |d: &[Vec3]| {
        let mut off = 0.0;
        for (i, a) in d.iter().enumerate() {
            let own = dot(*a, Point3::ORIGIN + *a) - Ivl::from(1.0);
            off += own.mag();
            for b in d.iter().skip(i + 1) {
                off += dot(*a, Point3::ORIGIN + *b).mag();
            }
        }
        off * far
    };
    let at = |d: Vec3, o: Point3, w: f64| {
        let r = s.range_along(d, uv)? - dot(d, o);
        Some(Ivl::new(r.lo - w, r.hi + w))
    };
    let mid = s.point(Point2::new(
        0.5 * (uv.min().x + uv.max().x),
        0.5 * (uv.min().y + uv.max().y),
    ));
    let zero = Ivl::from(0.0);
    // About an axis: the unit radial at the middle, the one square to it, and their skew.
    let radial = |f: &Frame| {
        let z = f.z().as_vec();
        let w = mid - o;
        let e = unit(w - z * w.dot(z))?;
        let side = z.cross(e);
        Some((z, e, side, skew(&[z, e, side])))
    };
    match t {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            at(n, o, skew(&[n]))
        }
        Surface::Cylinder(c) => {
            let (_, e, side, w) = radial(c.frame())?;
            Some(norm(at(e, o, w)?, at(side, o, w)?, zero)? - Ivl::from(c.radius().mm()))
        }
        Surface::Sphere(b) => {
            let e = unit(mid - o)?;
            let x = if e.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            let p = unit(x - e * x.dot(e))?;
            let q = e.cross(p);
            let w = skew(&[e, p, q]);
            Some(norm(at(e, o, w)?, at(p, o, w)?, at(q, o, w)?)? - Ivl::from(b.radius().mm()))
        }
        Surface::Cone(k) => {
            // `cos a (rho - r - z tan a)`, `rho` the distance from the axis: a cone's
            // distance on either side of its near half, while that half has a radius there.
            let (z, e, side, w) = radial(k.frame())?;
            let slope = k.slope();
            let r = Ivl::from(k.radius().mm());
            if (r + Ivl::from(slope) * at(z, o, w)?).lo <= 0.0 {
                return None;
            }
            let cos = 1.0 / scx_num::fmath::hypot(slope, 1.0);
            let out = at(e, o, w)?;
            // The direction's own error is within the skew's: two products of rounded
            // factors no larger than one.
            let along = at(e * cos - z * (cos * slope), o, w)?;
            let more = past(out, at(side, o, w)?, zero)? * Ivl::from(cos);
            Some(along + more - Ivl::from(cos) * r)
        }
        Surface::Torus(g) => {
            let (z, e, side, w) = radial(g.frame())?;
            let (big, r) = (g.major().mm(), g.minor().mm());
            if r >= big {
                return None;
            }
            let c = o + e * big;
            let d = unit(mid - c)?;
            let (cs, sn) = (d.dot(e), d.dot(z));
            let across = z * cs - e * sn;
            let w = w + skew(&[d, across, side]);
            let out = at(e, o, w)?;
            let more = past(out, at(side, o, w)?, zero)?;
            let a = at(d, c, w)? + Ivl::from(cs) * more;
            let b = at(across, c, w)? - Ivl::from(sn) * more;
            Some(norm(a, b, zero)? - Ivl::from(r))
        }
        _ => None,
    }
}

/// Where a surface no closed form gives distances from (a NURBS or procedural one) is read
/// beside a box: a point of it near the foot of the box's middle, and the frame there. The
/// point is a guess, and only sizes what [`Beside::heights`] proves.
struct Beside<'a> {
    on: &'a Surface,
    foot: Point2,
    /// Two vectors whose products with the partials at the foot are 1 and 0, to rounding: a
    /// step from the foot has the uv parts its products with them are, to first order.
    dual: [Vec3; 2],
    /// The unit normal.
    normal: Vec3,
    /// The signed distance of the box's middle, where the foot is square to the surface;
    /// `None` where the surface ends short of it.
    height: Option<f64>,
    /// How far from the foot's normal the box's middle stands.
    aside: f64,
}

/// What [`Beside::heights`] proves of a box.
struct Read {
    /// The signed distances of its points from the sheet over `on`.
    heights: Ivl,
    /// A uv box of the surface that holds the point of the sheet each is read from.
    on: Extent2d,
}

impl<'a> Beside<'a> {
    /// The frame near the foot of `p` on `on`, stepped to from `near`; `None` where the surface
    /// has no tangent plane.
    fn new(on: &'a Surface, p: Point3, near: Point2) -> Option<Self> {
        let domain = on.domain();
        let held = |x: f64, dom: ParamDomain| match dom {
            ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
            ParamDomain::AtLeast { from, .. } => x.max(from),
            ParamDomain::AtMost { to, .. } => x.min(to),
            _ => x,
        };
        let mut foot = near;
        let mut left = FOOT_STEPS;
        let dual = loop {
            let jet = on.jet::<1>(foot, [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let c = su.cross(sv);
            let area = c.length_squared();
            (area.is_finite() && area > 0.0).then_some(())?;
            let dual = [sv.cross(c) * (1.0 / area), c.cross(su) * (1.0 / area)];
            let w = p - on.point(foot);
            let next = Point2::new(
                held(foot.x + dual[0].dot(w), domain.u),
                held(foot.y + dual[1].dot(w), domain.v),
            );
            let still = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (1.0 + a.abs());
            left -= 1;
            if left == 0 || still(next.x, foot.x) && still(next.y, foot.y) {
                break dual;
            }
            foot = next;
        };
        let normal = on.normal(foot, [Approach::Above; 2])?.as_vec();
        let w = p - on.point(foot);
        let up = normal.dot(w);
        let aside = (w - normal * up).length();
        // The foot's own rounding, and its search's gap.
        let square = aside <= 1e-6 * w.length() + 1e-9;
        Some(Self {
            on,
            foot,
            dual,
            normal,
            height: square.then_some(up),
            aside,
        })
    }

    /// The signed distance of every point of `s`, a part of a surface, from the sheet of this one
    /// beside it, enclosed (positive on its normal's side); `None` where it is not proved.
    ///
    /// Read along one direction `c`, the cross product of the two `dual`: a box `W` of the
    /// surface's uv is found such that for every point `p` of the part some `w` in `W` has
    /// `S(w) - p` square to both, so `p` stands off `S(w)` along `c` alone. That is Miranda's
    /// theorem: over `W`'s side at its least `u` the product of `S` with `dual[0]` is no more
    /// than the part's least, over the side at its greatest no less than its greatest, and the
    /// same for `v`. The distance is then at most the difference of the two along `c`.
    ///
    /// **One sheet.** The partials' products with `dual`, enclosed over `W`, make only matrices
    /// with a positive diagonal and determinant ([`one_graph`]). So the two products take no pair
    /// of values twice over `W`: the surface there is one graph over the plane across `c`, its
    /// normal within a quarter turn of `c`, and `p` has one height and one side. With `linked`, a
    /// uv box of the surface where a neighbouring part was read, that is proved over the box
    /// holding both, so this part is read from the sheet the neighbour was, never from another
    /// that comes near.
    ///
    /// Where `W` is cut short by the surface's own end, the theorem gives a `w` whose products are
    /// off by no more than they lack there: a step square to `c`, which widens the reading by its
    /// length.
    fn heights(&self, s: &AlongForm<'_>, linked: Option<Extent2d>) -> Option<Read> {
        let [d0, d1] = self.dual;
        let (on, over, short) = self.cover(s)?;
        if let Some(l) = linked {
            let both = on.union(l);
            if both != on {
                let both = self.on.along_form(both)?;
                one_graph(&both.along(d0)?, &both.along(d1)?).then_some(())?;
            }
        }
        let square = Square::new([d0, d1], self.normal)?;
        let k = s.range_along(square.along)? - over.range_along(square.along)?;
        let heights = square.read(k, short.map(Ivl::from))?;
        Some(Read { heights, on })
    }

    /// [`Beside::heights`]'s box `W` for `s`, the surface's terms over it, and the most each of
    /// the two products is short of the part's at `W`'s sides.
    fn cover(&self, s: &AlongForm<'_>) -> Option<(Extent2d, AlongForm<'a>, [f64; 2])> {
        let [d0, d1] = self.dual;
        let at = self.on.along_form(Extent2d::from_point(self.foot)?)?;
        let domain = self.on.domain();
        let way = |d, foot, dom| Way::new(s, &at, d, foot, dom);
        let mut u = way(d0, self.foot.x, domain.u)?;
        let mut v = way(d1, self.foot.y, domain.v)?;
        let mut tries = COVER_TRIES;
        loop {
            let ((u0, u1), (v0, v1)) = (u.held()?, v.held()?);
            let on = Extent2d::from_bounds(u0, v0, u1, v1)?;
            let over = self.on.along_form(on)?;
            let (g0, g1) = (over.along(d0)?, over.along(d1)?);
            one_graph(&g0, &g1).then_some(())?;
            u.read(g0.du, g0.dv * v.steps((v0, v1)));
            v.read(g1.dv, g1.du * u.steps((u0, u1)));
            tries -= 1;
            // Both grow where they can; the box read last is the one answered.
            if tries > 0 && [u.grow(g0.du.lo), v.grow(g1.dv.lo)].contains(&true) {
                continue;
            }
            let side = |d, e: Option<Extent2d>| self.on.range_along(d, e?);
            let e0 = u.lack(|t| side(d0, Extent2d::from_bounds(t, v0, t, v1)))?;
            let e1 = v.lack(|t| side(d1, Extent2d::from_bounds(u0, t, u1, t)))?;
            return Some((on, over, [e0, e1]));
        }
    }
}

/// One parameter of [`Beside::cover`]'s box: the product that goes with it, and how far the
/// box goes.
struct Way {
    /// The product of the surface at the foot, and that of the part less it.
    own: Ivl,
    want: Ivl,
    foot: f64,
    /// The surface's own ends.
    ends: (f64, f64),
    lo: f64,
    hi: f64,
    /// What the product is short of the part's least at the low side, and of its greatest at the
    /// high one.
    short: [f64; 2],
}

impl Way {
    /// The part's image to first order, an eighth of it more on each side.
    fn new(
        s: &AlongForm<'_>,
        at: &AlongForm<'_>,
        d: Vec3,
        foot: f64,
        dom: ParamDomain,
    ) -> Option<Self> {
        let own = at.range_along(d)?;
        let want = s.range_along(d)? - own;
        let pad = 0.125 * (want.hi - want.lo) + 1e-9 * (1.0 + foot.abs());
        Some(Self {
            own,
            want,
            foot,
            ends: match dom {
                ParamDomain::Bounded(e) => (e.min(), e.max()),
                ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY),
                ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to),
                _ => (f64::NEG_INFINITY, f64::INFINITY),
            },
            lo: (foot + want.lo - pad).min(foot),
            hi: (foot + want.hi + pad).max(foot),
            short: [0.0; 2],
        })
    }

    /// The box's bounds, within the surface's ends.
    fn held(&self) -> Option<(f64, f64)> {
        let (lo, hi) = (self.lo.max(self.ends.0), self.hi.min(self.ends.1));
        (lo < hi).then_some((lo, hi))
    }

    /// The steps from the foot over the box.
    fn steps(&self, (lo, hi): (f64, f64)) -> Ivl {
        let foot = Ivl::from(self.foot);
        Ivl::new((Ivl::from(lo) - foot).lo, (Ivl::from(hi) - foot).hi)
    }

    /// What is short by the mean value from the foot, which is in the box: `slope` the product's
    /// partial over it, `cross` what the other parameter adds.
    fn read(&mut self, slope: Ivl, cross: Ivl) {
        let (lo, hi) = (self.lo.max(self.ends.0), self.hi.min(self.ends.1));
        let foot = Ivl::from(self.foot);
        self.short = [
            self.below(slope * (Ivl::from(lo) - foot) + cross),
            self.above(slope * (Ivl::from(hi) - foot) + cross),
        ];
    }

    fn below(&self, side: Ivl) -> f64 {
        (Ivl::from(side.hi) - Ivl::from(self.want.lo)).hi.max(0.0)
    }

    fn above(&self, side: Ivl) -> f64 {
        (Ivl::from(self.want.hi) - Ivl::from(side.lo)).hi.max(0.0)
    }

    /// Moves the sides the surface goes on past out by what is short there and half more;
    /// whether any.
    fn grow(&mut self, slope: f64) -> bool {
        let [low, high] = self.short;
        let (low, high) = (
            if self.lo > self.ends.0 { low } else { 0.0 },
            if self.hi < self.ends.1 { high } else { 0.0 },
        );
        self.lo -= 1.5 * low / slope;
        self.hi += 1.5 * high / slope;
        low > 0.0 || high > 0.0
    }

    /// The most that is short, a side at the surface's end read by its own product `along`: the
    /// partial over the whole box blurs it (a rational net's holds its weight's change times
    /// the box's length).
    fn lack(&self, along: impl Fn(f64) -> Option<Ivl>) -> Option<f64> {
        let [mut low, mut high] = self.short;
        if low > 0.0 && self.lo <= self.ends.0 {
            low = low.min(self.below(along(self.ends.0)? - self.own));
        }
        if high > 0.0 && self.hi >= self.ends.1 {
            high = high.min(self.above(along(self.ends.1)? - self.own));
        }
        let most = low.max(high);
        most.is_finite().then_some(most)
    }
}

/// Whether two products with a surface, their partials enclosed over a box of its uv, take no
/// pair of values twice there: every matrix the enclosures hold has a positive diagonal and
/// determinant, and by the mean value along the segment between two places (the box holds it)
/// the products differ by one of those matrices times the step.
fn one_graph(a: &Along, b: &Along) -> bool {
    a.du.lo > 0.0 && b.dv.lo > 0.0 && (a.du * b.dv - a.dv * b.du).lo > 0.0
}

/// The direction square to two vectors as they are stored, with what its rounding and theirs
/// can do to a reading along it, however skew the two are.
struct Square {
    /// The stored direction, of unit length to rounding.
    along: Vec3,
    /// How far it stands from the exact one.
    lean: Ivl,
    /// The lengths of the pair dual to the two in their plane.
    dual: [Ivl; 2],
}

impl Square {
    /// The direction square to `d`, on the side of `up`; `None` where rounding leaves none.
    fn new(d: [Vec3; 2], up: Vec3) -> Option<Self> {
        let [a, b] = d;
        let along = unit(a.cross(b))?;
        let along = if along.dot(up) < 0.0 {
            along * -1.0
        } else {
            along
        };
        let minor = |p: f64, q: f64, r: f64, s: f64| {
            Ivl::from(p) * Ivl::from(q) - Ivl::from(r) * Ivl::from(s)
        };
        let cross = [
            minor(a.y, b.z, a.z, b.y),
            minor(a.z, b.x, a.x, b.z),
            minor(a.x, b.y, a.y, b.x),
        ];
        let length = |v: [Ivl; 3]| (v[0].square() + v[1].square() + v[2].square()).sqrt();
        let whole = length(cross);
        (whole.lo > 0.0).then_some(())?;
        let lean = |turn: f64| {
            let [x, y, z] = cross.map(|c| c * Ivl::from(turn) / whole);
            let off = [
                Ivl::from(along.x) - x,
                Ivl::from(along.y) - y,
                Ivl::from(along.z) - z,
            ];
            length(off).hi
        };
        let lean = lean(1.0).min(lean(-1.0));
        let size = |v: Vec3| length([Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]);
        let dual = [size(b) / whole, size(a) / whole];
        (lean < 0.5 && dual.iter().all(|l| l.is_finite())).then_some(Self {
            along,
            lean: Ivl::new(-lean, lean),
            dual,
        })
    }

    /// The signed distance of a point from another it is told by: `k` the reading of the step
    /// between them along the stored direction, `e` the most its products with the two vectors
    /// come to. The step is `h` along the exact direction and a part of length at most
    /// `e0 |dual0| + e1 |dual1|` in the plane of the two, so `k` is `h` times 1 within the lean,
    /// and that part times the lean.
    fn read(&self, k: Ivl, [e0, e1]: [Ivl; 2]) -> Option<Ivl> {
        let aside = (e0 * self.dual[0] + e1 * self.dual[1]).hi;
        let aside = Ivl::new(-aside, aside);
        let h = (k + self.lean * aside) / (Ivl::from(1.0) + self.lean);
        let out = h + aside;
        out.is_finite().then_some(out)
    }
}

/// The sign of the normal of the face `f` along the direction its [`heights`] grow in, read
/// at the middle of its uv box: a kind's normal keeps one side. [`Beside::heights`] grow along
/// the surface's own normal.
fn outward(f: Face<'_>) -> Option<f64> {
    let b = f.uv_box()?;
    let uv = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    let n = f.surface().normal(uv, [Approach::Above; 2])?.as_vec();
    let p = f.surface().point(uv);
    let radial = |f: &Frame| {
        let (z, w) = (f.z().as_vec(), p - f.origin());
        w - z * w.dot(z)
    };
    let d = match f.surface() {
        Surface::Plane(p) => p.frame().z().as_vec(),
        Surface::Cylinder(c) => radial(c.frame()),
        Surface::Sphere(b) => p - b.frame().origin(),
        Surface::Cone(k) => radial(k.frame()),
        Surface::Torus(g) => p - (g.frame().origin() + unit(radial(g.frame()))? * g.major().mm()),
        Surface::Nurbs(_) | Surface::Procedural(_) => return Some(1.0),
        _ => return None,
    };
    let up = d.dot(n);
    (up != 0.0).then(|| up.signum())
}

/// `b` halved across `u`, or across `v`; `None` where floating point cannot.
fn halves(b: Extent2d, along_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (b.min(), b.max());
    if along_u {
        let m = 0.5 * (lo.x + hi.x);
        (m > lo.x && m < hi.x).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, m, hi.y)?,
            Extent2d::from_bounds(m, lo.y, hi.x, hi.y)?,
        ])
    } else {
        let m = 0.5 * (lo.y + hi.y);
        (m > lo.y && m < hi.y).then_some(())?;
        Some([
            Extent2d::from_bounds(lo.x, lo.y, hi.x, m)?,
            Extent2d::from_bounds(lo.x, m, hi.x, hi.y)?,
        ])
    }
}

/// The sheet a face is held against, and how far past it is too far.
struct Against<'a> {
    from: &'a Sheet<'a>,
    /// Its faces beside the cut.
    by: &'a BTreeSet<FaceId>,
    /// The sign the distances past the surface have.
    past: f64,
    reach: f64,
    band: &'a Extent3d,
}

impl Against<'_> {
    /// Whether every distance of `h` is within the reach on the side asked of.
    fn holds(&self, h: Ivl) -> bool {
        if self.past > 0.0 {
            h.hi <= self.reach
        } else {
            h.lo >= -self.reach
        }
    }

    /// Whether every distance of `h` is past the reach on that side.
    fn beyond(&self, h: Ivl) -> bool {
        if self.past > 0.0 {
            h.lo > self.reach
        } else {
            h.hi < -self.reach
        }
    }

    /// Whether the sheet is proved to have no point within the reach of `p`, which stands `h`
    /// from one of its faces along one line. That line's own reading says nothing of the sheet
    /// beside it, which may rise to `p` there. Read are the faces beside the cut and those over
    /// joins of two faces not proved farther than twice `h` from `p`, as a walk's step takes them
    /// ([`Sheet::widen`]); a face only past an edge of three or more is not. `p` is within `off`
    /// of the point meant ([`rounding_at`]), and every distance is held past that too. `seen`
    /// counts the boxes read.
    ///
    /// perf: a split of two nets told by it takes 2.2 to 2.5 times what one told by the walks
    /// alone took, and one of planes over a fold 3.3 times (row PF6666).
    fn clear(
        &self,
        p: Point3,
        off: f64,
        h: f64,
        seen: &mut usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let mut patch = Patch(self.by.clone());
        let near = round_up(2.0 * h.abs() + off);
        while self.from.widen(&mut patch, p, near, budget, stop)? {}
        let reach = round_up(self.reach + off);
        let last = *seen + NEAR_BOXES;
        for &f in &patch.0 {
            let face = self.from.face(f)?;
            if !clear_of(face, p, reach, (seen, last), budget, stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// How far `p`, evaluated at `uv` of `s`, may be from the point there; infinite where that
/// cannot be enclosed.
fn rounding_at(s: &Surface, uv: Point2, p: Point3) -> f64 {
    Extent2d::from_point(uv)
        .and_then(|b| s.box_over(b))
        .map_or(f64::INFINITY, |b| apart_of(&b, p).hi)
}

/// Whether `face` is proved to have no point within `reach` of `p`: its uv box halved until each
/// part is off the face or farther than that, by its box or along the line to `p` from the
/// part's middle or from the nearest middle yet. Not where a middle that is not off the face is
/// within the reach, nor where `seen` comes to `last`.
fn clear_of(
    face: Face<'_>,
    p: Point3,
    reach: f64,
    (seen, last): (&mut usize, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(whole) = face.uv_box() else {
        return Ok(false);
    };
    let s = face.surface();
    let mut open = vec![whole];
    let mut nearest = (f64::INFINITY, Vec3::new(0.0, 0.0, 0.0));
    while let Some(b) = open.pop() {
        stop.check()?;
        budget.charge(1)?;
        *seen += 1;
        if *seen > last {
            return Ok(false);
        }
        if s.box_over(b).is_some_and(|x| apart_of(&x, p).lo > reach) {
            continue;
        }
        let mid = b.mid();
        let to = p - s.point(mid);
        let far = to.length();
        if far < nearest.0 {
            nearest = (far, to);
        }
        // Every point of the part is at least as far from `p` as along any one direction.
        let past = |to: Vec3| {
            let Some(d) = unit(to) else { return false };
            let own = dot(d, Point3::ORIGIN + d).sqrt();
            s.range_along(d, b)
                .is_some_and(|r| ((dot(d, p) - r) / own).lo > reach)
        };
        if past(to) || past(nearest.1) || off_face(face, b) {
            continue;
        }
        if far <= reach && face.contains_uv(mid) != Some(UvSide::Outside) {
            return Ok(false);
        }
        let along_u = longer_in_u(s, b);
        let Some(mut parts) = halves(b, along_u).or_else(|| halves(b, !along_u)) else {
            return Ok(false);
        };
        // The nearer half first.
        parts.sort_by(|x, y| {
            let far = |b: &Extent2d| s.point(b.mid()).distance(p);
            far(y).total_cmp(&far(x))
        });
        open.extend(parts);
    }
    Ok(true)
}

/// Whether `s` over `b` is no shorter across its middle along `u` than along `v`.
fn longer_in_u(s: &Surface, b: Extent2d) -> bool {
    let (lo, hi, mid) = (b.min(), b.max(), b.mid());
    let across = |a: Point2, b: Point2| s.point(a).distance(s.point(b));
    across(Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y))
        >= across(Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y))
}

/// What is proved of how far faces go past a surface.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    /// Nowhere past the reach.
    Holds,
    /// This point is past it, and the sheet has no point within the reach of it
    /// ([`Against::clear`]); read from this uv of a net's sheet at the cut.
    Past(Point3, Option<Point2>),
    /// Neither.
    Unproved,
}

/// Whether the box `b` of `face`'s surface is proved to hold no point of the face, by its
/// trims in uv and what closes them where one ends short of the next. Never by the edges: a trim
/// may stand off its edge by its record, so a box farther from every edge than its own
/// size may still cross the trim. A box not told is not off.
fn off_face(face: Face<'_>, b: Extent2d) -> bool {
    face.side_of_cell(b) == Some(UvSide::Outside)
}

/// Whether no point of `face` within the band stands past the reach from `t`, the surface of one
/// of `than`'s faces, on the side its [`heights`] have the sign asked of: its uv box halved until
/// each part's do, a part past the reach is seen at a point of the face, or the part is off the
/// face or the band. A part is halved the way its heights vary more.
fn bound(
    face: Face<'_>,
    t: &Surface,
    than: &Against<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    let Some(whole) = face.uv_box() else {
        return Ok(Bound::Unproved);
    };
    let s = face.surface();
    let mut open = vec![whole];
    let mut seen = 0_usize;
    while let Some(b) = open.pop() {
        budget.charge(1)?;
        stop.check()?;
        seen += 1;
        if seen > BOXES {
            return Ok(Bound::Unproved);
        }
        if heights(t, s, b).is_some_and(|h| than.holds(h))
            || s.box_over(b)
                .is_some_and(|x| x.min_distance_squared(than.band) > 0.0)
        {
            continue;
        }
        let (lo, hi) = (b.min(), b.max());
        let (mx, my) = (0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let over =
            |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).and_then(|e| heights(t, s, e));
        let mid = Point2::new(mx, my);
        if let Some(h) = over(mx, my, mx, my).filter(|&h| than.beyond(h))
            && face.contains_uv(mid) == Some(UvSide::Inside)
        {
            let p = s.point(mid);
            if than.band.min_distance_to_point(p) <= 0.0
                && than.clear(p, rounding_at(s, mid, p), h.mag(), &mut seen, budget, stop)?
            {
                return Ok(Bound::Past(p, None));
            }
        }
        if off_face(face, b) {
            continue;
        }
        let width = |h: Option<Ivl>| h.map_or(f64::INFINITY, |h| h.hi - h.lo);
        let (wu, wv) = (
            width(over(lo.x, my, hi.x, my)),
            width(over(mx, lo.y, mx, hi.y)),
        );
        // Neither read: the longer way in uv.
        let along_u = if wu.is_finite() || wv.is_finite() {
            wu >= wv
        } else {
            hi.x - lo.x >= hi.y - lo.y
        };
        let Some(parts) = halves(b, along_u).or_else(|| halves(b, !along_u)) else {
            return Ok(Bound::Unproved);
        };
        open.extend(parts);
    }
    Ok(Bound::Holds)
}

/// [`bound`] past a net or a procedural surface, by [`Beside::heights`]: the surface may come near
/// again on another sheet (a return outside its face's trim), so each part is read from the
/// sheet at the cut. `cut` gives a place both faces are at there, by its uv on `face` and on `t`.
/// The first part read holds it; each one after touches a part already read and is proved to be
/// read from the same sheet as that one, so the point its reading comes from moves
/// without a break from the cut. A part of the face no such chain comes to is unproved.
///
/// perf: a refused dip of 0.9 of the coincidence between a flat net and a tube's takes 0.53 G
/// where the refusal unproved took 0.44 (row PF6666).
fn bound_beside(
    face: Face<'_>,
    t: &Surface,
    than: &Against<'_>,
    cut: impl FnOnce(&mut Budget) -> Result<Option<[Point2; 2]>, BooleanError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    let Some(whole) = face.uv_box() else {
        return Ok(Bound::Unproved);
    };
    let s = face.surface();
    let mut cut = Some(cut);
    // Each part read, by its box on the face's surface and the one on `t` it is read from.
    let mut read: Vec<[Extent2d; 2]> = Vec::new();
    let mut open = vec![whole];
    // Parts that touch none of those yet.
    let mut apart: Vec<Extent2d> = Vec::new();
    let mut seen = 0_usize;
    loop {
        let linked = !open.is_empty();
        let Some(b) = open.pop().or_else(|| apart.pop()) else {
            return Ok(Bound::Holds);
        };
        stop.check()?;
        budget.charge(1)?;
        seen += 1;
        if seen > BOXES {
            return Ok(Bound::Unproved);
        }
        if s.box_over(b)
            .is_some_and(|x| x.min_distance_squared(than.band) > 0.0)
        {
            continue;
        }
        if let Some(cut) = cut.take() {
            let Some(at) = cut(budget)? else {
                return Ok(Bound::Unproved);
            };
            let [Some(on), Some(of)] = at.map(Extent2d::from_point) else {
                return Ok(Bound::Unproved);
            };
            read.push([on, of]);
        }
        let near: Vec<Extent2d> = read
            .iter()
            .filter(|[r, _]| !r.are_disjoint(&b, 0.0))
            .map(|&[_, on]| on)
            .collect();
        if linked && near.is_empty() {
            apart.push(b);
            continue;
        }
        let (lo, hi, mid) = (b.min(), b.max(), b.mid());
        let p = s.point(mid);
        let inside = || {
            face.contains_uv(mid) == Some(UvSide::Inside)
                && than.band.min_distance_to_point(p) <= 0.0
        };
        // The latest part read is the likeliest to be of this one's size.
        let beside = near.last().and_then(|on| Beside::new(t, p, on.mid()));
        if let Some(x) = &beside {
            let form = s.along_form(b);
            if let Some(got) = near
                .iter()
                .rev()
                .find_map(|&on| x.heights(form.as_ref()?, Some(on)))
                .filter(|r| than.holds(r.heights))
            {
                read.push([b, got.on]);
                let (now, still) = apart.into_iter().partition(|a| !a.are_disjoint(&b, 0.0));
                apart = still;
                open.extend::<Vec<_>>(now);
                continue;
            }
            // A point past the reach, read as the parts are, the sheet nowhere near it beside
            // that line either; or past `t`'s own end by more than the reach, where no part
            // holding the point is ever proved.
            if x.height
                .is_some_and(|h| h * than.past.signum() > than.reach)
                && inside()
                && let Some(point) = Extent2d::from_point(mid).and_then(|m| s.along_form(m))
                && let Some(got) = near
                    .iter()
                    .rev()
                    .find_map(|&on| x.heights(&point, Some(on)))
                && than.beyond(got.heights)
                && than.clear(
                    p,
                    rounding_at(s, mid, p),
                    got.heights.mag(),
                    &mut seen,
                    budget,
                    stop,
                )?
            {
                return Ok(Bound::Past(p, Some(x.foot)));
            }
            if x.height.is_none() && x.aside > than.reach && inside() {
                return Ok(Bound::Unproved);
            }
        } else if inside() {
            // No chain comes to this point of the face, or `t` has no frame near it.
            return Ok(Bound::Unproved);
        }
        if off_face(face, b) {
            continue;
        }
        // Halved the way its heights vary more; where neither way is read, the longer across it.
        let width = |x0, y0, x1, y1| {
            let form = s.along_form(Extent2d::from_bounds(x0, y0, x1, y1)?)?;
            let h = beside.as_ref()?.heights(&form, None)?.heights;
            Some(h.hi - h.lo)
        };
        let along_u = match (
            width(lo.x, mid.y, hi.x, mid.y),
            width(mid.x, lo.y, mid.x, hi.y),
        ) {
            (None, None) => longer_in_u(s, b),
            (u, v) => u.unwrap_or(f64::INFINITY) >= v.unwrap_or(f64::INFINITY),
        };
        let Some(parts) = halves(b, along_u).or_else(|| halves(b, !along_u)) else {
            return Ok(Bound::Unproved);
        };
        if linked { &mut open } else { &mut apart }.extend(parts);
    }
}

/// A cut in the target it is imprinted on.
struct Line<'a> {
    cut: &'a Cut,
    edge: Edge<'a>,
    /// The part of the edge it is asked over, `None` for all of it.
    over: Option<Extent1d>,
    /// The faces on its left and right; `None` where it has not one on each side.
    sides: Option<[FaceId; 2]>,
    /// The regions beside it.
    beside: Vec<usize>,
}

/// A line [`crossing`] is asked of: its edge in the target imprinted, the part of that edge it
/// is (`None` for all), and what cuts there.
pub(crate) type Asked<'a> = (EdgeId, Option<Extent1d>, &'a Cut);

impl Line<'_> {
    /// Its curve and the part of it the line is.
    fn stretch(&self) -> Option<(&Curve, Extent1d)> {
        match self.edge.shape() {
            EdgeShape::Curve { curve, interval } => Some((curve, self.over.unwrap_or(*interval))),
            EdgeShape::Collapsed => None,
        }
    }

    /// A box holding it, and its ends.
    fn extent(&self) -> Option<(Extent3d, [Point3; 2])> {
        let Some(over) = self.over else {
            let ends = [self.edge.start().point(), self.edge.end().point()];
            return Some((self.edge.bounding_box()?, ends));
        };
        let (curve, _) = self.stretch()?;
        let step = (over.max() - over.min()) / f64::from(STRETCH_PARTS);
        let mut out: Option<Extent3d> = None;
        let mut a = over.min();
        for i in 1..=STRETCH_PARTS {
            // Each part starts where the last ended, so that none is left out by rounding.
            let b = if i == STRETCH_PARTS {
                over.max()
            } else {
                over.min() + step * f64::from(i)
            };
            let p = curve.enclose_over(a, b);
            let part = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)?;
            out = Some(out.map_or(part, |x| x.union(part)));
            a = b;
        }
        Some((out?, [curve.point(over.min()), curve.point(over.max())]))
    }
}

/// The target as its cuts part it.
struct Parted<'a> {
    sheet: Sheet<'a>,
    lines: Vec<Line<'a>>,
    /// Each face's region: faces joined over edges that are no cut.
    region: BTreeMap<FaceId, usize>,
    regions: usize,
}

impl Parted<'_> {
    /// Whether `l` lies on a face of `patch`.
    fn is_of(l: &Line<'_>, patch: &Patch) -> bool {
        patch.0.contains(&l.cut.tool_face) || l.cut.also.iter().any(|a| patch.0.contains(&a.1))
    }

    /// The regions as the cuts of `patch` alone part the target.
    fn by(&self, patch: &Patch) -> Joined {
        let mut out = Joined::new(self.regions);
        let of: BTreeSet<EdgeId> = self
            .lines
            .iter()
            .filter(|l| Self::is_of(l, patch))
            .map(|l| l.edge.id())
            .collect();
        for l in &self.lines {
            if !of.contains(&l.edge.id()) {
                for w in l.beside.windows(2) {
                    if let [a, b] = *w {
                        out.join(a, b);
                    }
                }
            }
        }
        out
    }

    fn region(&self, f: FaceId) -> Result<usize, BooleanError> {
        self.region.get(&f).copied().ok_or_else(defect)
    }
}

/// Where a walk across a sheet stands after a step.
enum At {
    /// On the sheet, at this point of this face.
    On(FaceId, Point3),
    /// Too near an edge to say.
    Edge,
    /// Past the sheet's rim.
    Off,
    /// Past a place where the way on is not told.
    Lost,
}

/// A straight walk over a sheet: from `p` on the face `start`, on its edge with `behind`,
/// along `way`, in the plane through `p` square to `run`.
#[derive(Clone, Copy)]
struct Path {
    start: FaceId,
    behind: FaceId,
    p: Point3,
    way: Vec3,
    run: Vec3,
}

/// Where a walk leaves a face.
#[derive(Clone, Copy, PartialEq)]
enum Exit {
    /// Into this face, whose normal is turned by this sign against the last's.
    Join(FaceId, f64),
    /// Over a free edge.
    Rim,
    /// Over an edge of more than two faces.
    Many,
}

/// Where a walk leaves a face within a step.
enum Leaves {
    /// Nowhere.
    No,
    /// This far along, at this point, over this.
    At(f64, Point3, Exit),
    /// Not told: an edge's crossings are unproved, or two edges are left over at one place (a
    /// corner) that lead to different faces.
    Untold,
}

/// One face's part of a walk: from `p` along `way`, having come in from `behind`.
#[derive(Clone, Copy)]
struct Leg {
    face: FaceId,
    p: Point3,
    way: Vec3,
    behind: FaceId,
    /// The sign that makes `run x normal` point the way walked.
    turn: f64,
}

/// The unit direction a walk square to `run` has on `f` at `q`; `None` where `f` has no
/// normal there, or its tangent plane is square to `run`.
fn heading(
    f: Face<'_>,
    side: Side,
    q: Point3,
    run: Vec3,
    turn: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let (uv, _, _) = surface_foot(f, side, q, budget, stop)?;
    Ok(f.surface()
        .normal(uv, [Approach::Above; 2])
        .and_then(|n| unit(run.cross(n.as_vec()) * turn)))
}

/// Where the walk `leg` first leaves its face within `left`.
///
/// The step whose foot is a point `q` of an edge is the one square to the face's own heading
/// at `q`; a point the walk would come to only after turning past square to `way` is not
/// reached.
fn leaves(
    sheet: &Sheet<'_>,
    leg: &Leg,
    run: Vec3,
    left: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leaves, BooleanError> {
    let face = sheet.face(leg.face)?;
    let mut found: Vec<(f64, Point3, Exit)> = Vec::new();
    let mut unproved = f64::INFINITY;
    for u in face.uses() {
        stop.check()?;
        let e = u.edge();
        let mut fins = e.fins();
        let exit = match (fins.next(), fins.next(), fins.next()) {
            (Some(_), None, _) => Exit::Rim,
            // Both its sides are this face: a seam or a slit, walked over.
            (Some(a), Some(b), None) if a.face == b.face => continue,
            (Some(a), Some(b), None) => {
                let to = if a.face == leg.face { b.face } else { a.face };
                Exit::Join(to, if a.sense == b.sense { -1.0 } else { 1.0 })
            }
            _ => Exit::Many,
        };
        // A foot of a step is no farther from the start than twice the step.
        let far = e
            .bounding_box()
            .map_or(0.0, |b| b.min_distance_to_point(leg.p));
        if far > 2.0 * left {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // perf: a curved edge is read by quarters, and only those the step can come to: a whole
        // circle's crossings cost more than the rest of a plain trim. Not halved evenly, where a
        // symmetric edge would meet the plane.
        let (lo, run_of) = (interval.min(), interval.max() - interval.min());
        let cuts: &[f64] = if matches!(curve, Curve::Line(_)) {
            &[0.0, 1.0]
        } else {
            &[0.0, 0.23, 0.51, 0.77, 1.0]
        };
        let mut at = Vec::new();
        for w in cuts.windows(2) {
            let &[a, b] = w else { continue };
            let end = if b < 1.0 {
                lo + b * run_of
            } else {
                interval.max()
            };
            let Some(part) = Extent1d::new(lo + a * run_of, end) else {
                continue;
            };
            if curve_box(curve, part, 0.0)
                .is_some_and(|x| x.min_distance_to_point(leg.p) > 2.0 * left)
            {
                continue;
            }
            budget.charge(1)?;
            match plane_crossings_at(curve, part, leg.p, run, |_| false) {
                Some(more) => at.extend(more),
                None => unproved = unproved.min(far),
            }
        }
        for (t, _) in at {
            let q = curve.point(t);
            // Where it came in.
            if matches!(exit, Exit::Join(f, _) if f == leg.behind) && q.distance(leg.p) <= reach {
                continue;
            }
            let Some(on) = heading(face, sheet.side, q, run, leg.turn, budget, stop)? else {
                unproved = unproved.min(far);
                continue;
            };
            let along = on.dot(leg.way);
            let step = (q - leg.p).dot(on) / along;
            if along > 0.0 && step >= 0.0 && step <= left {
                found.push((step, q, exit));
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let Some(&(step, q, exit)) = found.first() else {
        return Ok(if unproved <= 2.0 * left {
            Leaves::Untold
        } else {
            Leaves::No
        });
    };
    let told = unproved > 2.0 * step
        && found
            .iter()
            .take_while(|x| x.0 <= step + reach)
            .all(|x| x.2 == exit);
    Ok(if told {
        Leaves::At(step, q, exit)
    } else {
        Leaves::Untold
    })
}

/// The point of `sheet` the walk `path` comes to after `step`, by the faces it passes over:
/// from each face only over the edge the walk leaves it by, into the face past that edge,
/// where it goes on along that face. `over` takes the points it went over edges at.
fn come_to(
    sheet: &Sheet<'_>,
    path: &Path,
    step: f64,
    reach: f64,
    over: &mut Vec<Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<At, BooleanError> {
    over.clear();
    let Some(ahead) = heading(
        sheet.face(path.start)?,
        sheet.side,
        path.p,
        path.run,
        1.0,
        budget,
        stop,
    )?
    else {
        return Ok(At::Lost);
    };
    let mut leg = Leg {
        face: path.start,
        p: path.p,
        way: path.way,
        behind: path.behind,
        turn: ahead.dot(path.way).signum(),
    };
    let mut left = step;
    // More legs than the sheet has edges go round and round.
    for _ in 0..=sheet.body.edges().len() {
        let (gone, q, exit) = match leaves(sheet, &leg, path.run, left, reach, budget, stop)? {
            Leaves::Untold => return Ok(At::Lost),
            Leaves::No => {
                let q = leg.p + leg.way * left;
                let foot = face_foot(sheet.face(leg.face)?, sheet.side, q, budget, stop)?;
                return Ok(if foot.side == Some(UvSide::Inside) {
                    At::On(leg.face, foot.point)
                } else {
                    At::Edge
                });
            }
            Leaves::At(gone, q, exit) => (gone, q, exit),
        };
        let (face, turned) = match exit {
            Exit::Join(f, turned) => (f, turned),
            Exit::Rim => return Ok(At::Off),
            Exit::Many => return Ok(At::Lost),
        };
        let turn = leg.turn * turned;
        let next = sheet.face(face)?;
        let Some(way) = heading(next, sheet.side, q, path.run, turn, budget, stop)? else {
            return Ok(At::Lost);
        };
        over.push(q);
        left -= gone;
        leg = Leg {
            behind: leg.face,
            face,
            p: q,
            way,
            turn,
        };
    }
    Ok(At::Lost)
}

/// What one side of a cut shows.
struct Walked {
    /// The side of the tool the target leaves on, `None` where the walk ended at the rim, or
    /// past the tool's.
    side: Option<f64>,
    /// Whether no side was seen because the way on was not told.
    lost: bool,
    /// Where that was seen on the target, and the foot on the tool.
    at: Option<[Point3; 2]>,
    /// The region of the target that place is in.
    seen: Option<usize>,
    /// The shallow regions walked through, in order; empty where the side was seen in the
    /// piece beside the cut.
    shallow: Vec<usize>,
    /// The signed distance seen farthest from the tool in the piece beside the cut.
    beside: f64,
    /// How far the walk went, and by which points from where: those it went over joins at,
    /// and its end.
    step: f64,
    by: Vec<Vec3>,
    patch: Patch,
}

/// The target and the tool of a trim, and how near is one place.
struct Met<'a, 'b> {
    on: &'b Parted<'a>,
    tool: &'b Sheet<'a>,
    reach: f64,
}

impl Met<'_, '_> {
    /// A place where the target's face and the tool's are cut by each other, by its uv on each:
    /// on `l` where it is of both, else on the first cut that is; `None` without one, or where the
    /// place is not shown to be on the tool's face within the reach ([`place_on`]).
    fn meets(
        &self,
        l: &Line<'_>,
        [face, by]: [FaceId; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Point2; 2]>, BooleanError> {
        let of = |l: &&Line<'_>| {
            l.sides.is_some_and(|s| s.contains(&face))
                && Parted::is_of(l, &Patch(BTreeSet::from([by])))
        };
        let Some(l) = std::iter::once(l).chain(&self.on.lines).find(of) else {
            return Ok(None);
        };
        let Some((curve, interval)) = l.stretch() else {
            return Ok(None);
        };
        let [t, ..] = FROM;
        let t = interval.min() + t * (interval.max() - interval.min());
        let p = curve.point(t);
        // The cut bounds the target's face, whose own foot may fall outside it by the image's
        // recorded gap: the image says where on the face it is.
        let mut uses = l.edge.uses_on(|f| f.id() == face);
        let Some(UseGeom::Pcurve { curve, .. }) = uses.next().map(Use::geom) else {
            return Ok(None);
        };
        let on = curve.point(t);
        if self.on.sheet.face(face)?.surface().point(on).distance(p) > self.reach {
            return Ok(None);
        }
        let (by, side) = (self.tool.face(by)?, self.tool.side);
        Ok(place_on(by, side, p, self.reach, budget, stop)?.map(|of| [on, of]))
    }
}

/// The uv of a place of `face` within `reach` of `p`: its foot where that is shown inside, else,
/// as for a cut along a join, a place of the face's own boundary, by the edge's image on it.
/// `None` where neither is shown: a foot too near the boundary to tell is no such place.
fn place_on(
    face: Face<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, BooleanError> {
    let foot = face_foot(face, side, p, budget, stop)?;
    if foot.side == Some(UvSide::Inside) && foot.distance <= reach {
        return Ok(Some(foot.uv));
    }
    for u in face.uses() {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            continue;
        };
        if let Some(f) = edge_foot(u.edge(), side, p, reach, budget, stop)? {
            let uv = curve.point(f.t);
            if face.surface().point(uv).distance(p) <= reach {
                return Ok(Some(uv));
            }
        }
    }
    Ok(None)
}

/// The point `t` of the way along `l`, its direction there, and that to its left on `f`.
fn across(
    l: &Line<'_>,
    t: f64,
    f: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, [Vec3; 2])>, BooleanError> {
    let Some((curve, interval)) = l.stretch() else {
        return Ok(None);
    };
    let t = interval.min() + t * (interval.max() - interval.min());
    let p = curve.point(t);
    let Some(run) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(None);
    };
    let (uv, _, _) = surface_foot(f, Side::A, p, budget, stop)?;
    Ok(f.surface()
        .normal(uv, [Approach::Above; 2])
        .map(|n| (p, [run.as_vec(), n.as_vec().cross(run.as_vec())])))
}

/// The target walked along `path` from a cut by the tool's face `by`.
fn walk(
    met: &Met<'_, '_>,
    by: FaceId,
    path: &Path,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Walked, BooleanError> {
    let mut patch = Patch(BTreeSet::from([by]));
    met.tool
        .widen(&mut patch, path.p, 2.0 * met.reach, budget, stop)?;
    let sheet = &met.on.sheet;
    let home = met.on.region(path.start)?;
    let mut out = Walked {
        side: None,
        lost: false,
        at: None,
        seen: None,
        shallow: vec![home],
        beside: 0.0,
        step: met.reach,
        by: Vec::new(),
        patch: patch.clone(),
    };
    // The region a step comes to, and the signed distance there; the patch widened over the
    // tool's joins the step passed where it has no foot on it.
    let mut over: Vec<Point3> = Vec::new();
    let mut read = |patch: &mut Patch, by: &mut Vec<Vec3>, step: f64, budget: &mut Budget| {
        let at = come_to(sheet, path, step, met.reach, &mut over, budget, stop)?;
        let At::On(f, q) = at else {
            return Ok::<_, BooleanError>(Err(at));
        };
        // Straight on its first face, the walk's end is the step's; after that its foot.
        by.clear();
        by.extend(over.iter().map(|&x| x - path.p));
        by.push(if over.is_empty() {
            path.way * step
        } else {
            q - path.p
        });
        let mut h = met.tool.height(patch, q, budget, stop)?;
        while h.is_none() && met.tool.widen(patch, q, 2.0 * step, budget, stop)? {
            h = met.tool.height(patch, q, budget, stop)?;
        }
        Ok(Ok((met.on.region(f)?, q, h)))
    };
    let mut lost = false;
    let mut last = None;
    for _ in 0..STEPS {
        out.step *= 2.0;
        match read(&mut patch, &mut out.by, out.step, budget)? {
            Ok((r, q, h)) => {
                lost = false;
                let Some((h, foot)) = h else { continue };
                if h.abs() <= met.reach {
                    continue;
                }
                out.side = Some(h.signum());
                out.at = Some([q, foot]);
                out.seen = Some(r);
                last = Some(r);
                if r == home {
                    out.beside = h;
                }
                break;
            }
            // Too near an edge: a longer step tells.
            Err(At::Edge | At::On(..)) => lost = true,
            Err(At::Off) => {
                lost = false;
                break;
            }
            Err(At::Lost) => {
                lost = true;
                break;
            }
        }
    }
    let mut by = met.on.by(&patch);
    out.patch = patch.clone();
    if out.side.is_some() && out.beside != 0.0 {
        out.shallow.clear();
        return Ok(out);
    }
    // The doubled steps may have passed over cuts, and over the deepest of a dip: again, even.
    let far = out.step;
    let mut order: Vec<usize> = Vec::new();
    let mut came = Vec::new();
    for k in 1..ACROSS {
        let step = far * f64::from(k) / f64::from(ACROSS);
        let Ok((r, q, h)) = read(&mut patch, &mut came, step, budget)? else {
            continue;
        };
        let seen = r;
        let r = by.of(r);
        if order.last() != Some(&r) {
            order.push(r);
        }
        let Some((h, foot)) = h else { continue };
        if r == by.of(home) && h.abs() > out.beside.abs() {
            out.beside = h;
        }
        if h.abs() > met.reach {
            out.side = Some(h.signum());
            out.at = Some([q, foot]);
            out.seen = Some(seen);
            last = Some(seen);
            out.by = came;
            out.step = step;
            break;
        }
    }
    out.lost = lost && out.side.is_none();
    let home = by.of(home);
    // The region the side was seen in is not one walked through.
    if let Some(last) = last {
        let last = by.of(last);
        if last == home {
            out.shallow.clear();
            return Ok(out);
        }
        if order.last() == Some(&last) {
            order.pop();
        }
    }
    if order.first() != Some(&home) {
        order.insert(0, home);
    }
    out.shallow = order;
    Ok(out)
}

/// For each of `lines`, the faces of the tool `held` that pass through the target there, none
/// where it is a touch (module docs);
/// `body` is the target with them imprinted and `lines` they and the target's own joins on the
/// tool ([`Own`](crate::split_faces::Own)), each with its edge in it. A join may be asked of in
/// parts, each judged where it is.
///
/// perf: a few feet a cut on every trim and split, on the tool's own face alone; the proof's
/// boxes only beside a touch (PF6582).
///
/// # Errors
///
/// [`BooleanUnsupported::TouchDepth`]; the feet's errors, the budget's and the stop's.
pub(crate) fn crossing(
    body: &Brep,
    lines: &[Asked<'_>],
    held: &[Option<Held<'_>>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Vec<FaceId>>, BooleanError> {
    let all = |c: &Cut| -> Vec<FaceId> {
        core::iter::once(c.tool_face)
            .chain(c.also.iter().map(|a| a.1))
            .collect()
    };
    let Some(tool) = held.first().and_then(Option::as_ref) else {
        return Ok(lines.iter().map(|l| all(l.2)).collect());
    };
    let tool = Sheet::new(tool.get(), Side::B);
    let stop = cx.stop;
    let size = [body, tool.body]
        .into_iter()
        .filter_map(Brep::bounding_box)
        .map(|b| b.max_distance_to_point(Point3::ORIGIN))
        .fold(0.0_f64, f64::max);
    let cut_edges: BTreeSet<EdgeId> = lines.iter().map(|l| l.0).collect();
    let region = crate::trim::regions(body, &cut_edges);
    let made = lines;
    let mut lines = Vec::with_capacity(made.len());
    for &(e, over, cut) in made {
        let edge = body.edge(e).ok_or_else(defect)?;
        let fins: Vec<(Sense, FaceId)> = edge.fins().map(|f| (f.sense, f.face)).collect();
        // A forward use has its face on the left.
        let sides = match *fins.as_slice() {
            [(Sense::Forward, a), (Sense::Reversed, b)]
            | [(Sense::Reversed, b), (Sense::Forward, a)] => Some([a, b]),
            _ => None,
        };
        lines.push(Line {
            cut,
            edge,
            over: match edge.shape() {
                EdgeShape::Curve { interval, .. } => over.filter(|t| t != interval),
                EdgeShape::Collapsed => None,
            },
            sides,
            beside: fins
                .iter()
                .filter_map(|f| region.get(&f.1).copied())
                .collect(),
        });
    }
    let on = Parted {
        sheet: Sheet::new(body, Side::A),
        lines,
        regions: region.values().copied().max().map_or(0, |m| m + 1),
        region,
    };
    let mut keep = Vec::with_capacity(on.lines.len());
    // The shallow regions of the dips dropped, each with the patch that dipped.
    let mut gone: Vec<(BTreeSet<usize>, Patch)> = Vec::new();
    for l in &on.lines {
        let Some(sides) = l
            .sides
            .filter(|_| !l.cut.open && matches!(l.edge.shape(), EdgeShape::Curve { .. }))
        else {
            keep.push(all(l.cut));
            continue;
        };
        let mut through = Vec::new();
        // The faces already read as one patch with another's.
        let mut read: BTreeSet<FaceId> = BTreeSet::new();
        for by in all(l.cut) {
            if read.contains(&by) {
                continue;
            }
            let acc = |f: Face<'_>| f.accuracy().unwrap_or(Accuracy::ZERO);
            let (a, b) = (acc(on.sheet.face(sides[0])?), acc(tool.face(by)?));
            let met = Met {
                on: &on,
                tool: &tool,
                reach: coincidence_reach_3d(cx.doc.resolution(), a, b, size).mm(),
            };
            let noise = a.sum(b).mm() + rounding_of_copies(size).mm();
            match passes(&met, l, by, sides, noise, budget, stop)? {
                Passes::Through(patch) => {
                    through.extend(all(l.cut).into_iter().filter(|f| patch.0.contains(f)));
                    read.extend(patch.0);
                }
                Passes::Not(shallow, patch) => {
                    read.extend(patch.0.iter().copied());
                    if !shallow.is_empty() {
                        gone.push((shallow, patch));
                    }
                }
                Passes::Unproved => return Err(unproved(l)),
            }
        }
        keep.push(through);
    }
    // A dip is whole: none of its patch's cuts around it is a crossing.
    for (l, kept) in on.lines.iter().zip(&keep) {
        for (shallow, patch) in &gone {
            if !l.cut.open && kept.iter().any(|f| patch.0.contains(f)) {
                let mut by = on.by(patch);
                if l.beside.iter().any(|&r| shallow.contains(&by.of(r))) {
                    return Err(unproved(l));
                }
            }
        }
    }
    Ok(keep)
}

fn unproved(l: &Line<'_>) -> BooleanError {
    let t = l.cut.t.min() + 0.5 * (l.cut.t.max() - l.cut.t.min());
    BooleanError::Unsupported(BooleanUnsupported::TouchDepth {
        faces: [l.cut.face, l.cut.tool_face],
        at: l.cut.curve.point(t),
    })
}

/// Whether the tool passes through the target at a cut.
enum Passes {
    /// It does, by this patch.
    Through(Patch),
    /// It touches it, or dips past it over these regions and back.
    Not(BTreeSet<usize>, Patch),
    Unproved,
}

/// The module docs' three steps at the cut `l` by the tool's face `by`, `sides` the faces on
/// its left and right. `noise` is how far a distance is off by the faces' accuracies and
/// rounding.
fn passes(
    met: &Met<'_, '_>,
    l: &Line<'_>,
    by: FaceId,
    sides: [FaceId; 2],
    noise: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Passes, BooleanError> {
    let mut last = None;
    for t in FROM {
        let mut two = Vec::with_capacity(2);
        for (f, behind, way) in [(sides[0], sides[1], 1.0), (sides[1], sides[0], -1.0)] {
            let face = met.on.sheet.face(f)?;
            let Some((p, [run, left])) = across(l, t, face, budget, stop)? else {
                return Ok(Passes::Unproved);
            };
            let path = Path {
                start: f,
                behind,
                p,
                way: left * way,
                run,
            };
            two.push(walk(met, by, &path, budget, stop)?);
        }
        let [a, b] = <[Walked; 2]>::try_from(two).map_err(|_| defect())?;
        let mut patch = a.patch.clone();
        patch.0.extend(b.patch.0.iter().copied());
        match (a.side, b.side) {
            (Some(x), Some(y)) if x == y => {
                match no_deeper(met, l, x, &patch, [&a, &b], budget, stop)? {
                    Depth::Within => {
                        let shallow = a.shallow.iter().chain(&b.shallow).copied().collect();
                        return Ok(Passes::Not(shallow, patch));
                    }
                    Depth::Deeper => return Ok(Passes::Through(patch)),
                    Depth::Unproved => {}
                }
            }
            (Some(_), Some(_)) if a.shallow.is_empty() && b.shallow.is_empty() => {
                return Ok(Passes::Through(patch));
            }
            _ => {}
        }
        // A walk that lost its way tells nothing of where the target ends.
        if !a.lost && !b.lost {
            last = Some((a, b, patch));
        }
    }
    let Some((a, b, patch)) = last else {
        return Ok(Passes::Unproved);
    };
    if a.side.is_some() && a.side == b.side {
        return Ok(Passes::Unproved);
    }
    // The target changes side somewhere over the shallow pieces, or they end at the rim: here
    // where the pieces beside the cut are on opposite sides.
    if a.shallow.len() > 1 || b.shallow.len() > 1 || a.beside.abs().min(b.beside.abs()) <= noise {
        return Ok(Passes::Unproved);
    }
    if a.beside.signum() != b.beside.signum() {
        return Ok(Passes::Through(patch));
    }
    let side = a.beside.signum();
    Ok(
        match no_deeper(met, l, side, &patch, [&a, &b], budget, stop)? {
            Depth::Within => Passes::Not(BTreeSet::new(), patch),
            Depth::Deeper | Depth::Unproved => Passes::Unproved,
        },
    )
}

/// How far the tool goes past the target beside a cut both of whose sides are on one side.
enum Depth {
    Within,
    Deeper,
    Unproved,
}

/// Whether no point of `faces` of `of` within `band` is past the reach from any of the
/// surfaces of `from`'s `by`, on the side away from `side`: each face against each surface, so
/// a fold is within only where nothing is past either of its faces' surfaces.
fn within(
    (met, l): (&Met<'_, '_>, &Line<'_>),
    (of, faces): (&Sheet<'_>, &BTreeSet<FaceId>),
    (from, by): (&Sheet<'_>, &BTreeSet<FaceId>),
    side: f64,
    (reach, band): (f64, &Extent3d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bound, BooleanError> {
    for &g in by {
        let t = from.face(g)?;
        let Some(out) = outward(t) else {
            return Ok(Bound::Unproved);
        };
        let than = Against {
            from,
            by,
            past: -side * out * from.turn(g),
            reach,
            band,
        };
        for &f in faces {
            let (face, on) = (of.face(f)?, t.surface());
            let got = if matches!(on, Surface::Nurbs(_) | Surface::Procedural(_)) {
                let cut = |budget: &mut Budget| {
                    Ok(match from.side {
                        Side::A => met.meets(l, [g, f], budget, stop)?.map(|[a, b]| [b, a]),
                        Side::B => met.meets(l, [f, g], budget, stop)?,
                    })
                };
                bound_beside(face, on, &than, cut, budget, stop)?
            } else {
                bound(face, on, &than, budget, stop)?
            };
            if got != Bound::Holds {
                return Ok(got);
            }
        }
    }
    Ok(Bound::Holds)
}

/// Whether the tool is proved to go no deeper than the reach past the target beside `l`, the
/// target on `side` of it: `patch` against the surfaces of the pieces the walks crossed, or
/// the pieces against the patch's, as far around as the walks went.
fn no_deeper(
    met: &Met<'_, '_>,
    l: &Line<'_>,
    side: f64,
    patch: &Patch,
    walks: [&Walked; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Depth, BooleanError> {
    let (sheet, tool) = (&met.on.sheet, met.tool);
    let mut by = met.on.by(patch);
    let shallow: BTreeSet<usize> = walks
        .iter()
        .flat_map(|w| &w.shallow)
        .map(|&r| by.of(r))
        .collect();
    let mut pieces: BTreeSet<FaceId> = l.sides.into_iter().flatten().collect();
    let (own, [from, to]) = l.extent().ok_or_else(defect)?;
    // A straight cut's strip is to the side walked, not both: the other side's crossings are
    // not its. A walk through shallow pieces is covered by their boxes.
    // (The box of a straight edge is grown by the zone and its record on each side.)
    let chord = from.distance(to);
    let straight = own.size().length() - chord <= 8.0 * met.reach;
    let mut band = own;
    for w in walks.iter().filter(|w| w.shallow.is_empty()) {
        if straight {
            for &by in &w.by {
                let there = Extent3d::from_corners(own.min() + by, own.max() + by);
                band = band.union(there.ok_or_else(defect)?);
            }
        } else {
            band = band.union(own.expanded(w.step).ok_or_else(defect)?);
        }
    }
    for (&f, &r) in &met.on.region {
        if shallow.contains(&by.of(r)) {
            pieces.insert(f);
            band = band.union(sheet.face(f)?.bounding_box().ok_or_else(defect)?);
        }
    }
    let band = band.expanded(2.0 * met.reach).ok_or_else(defect)?;
    // The side of the target the tool is on, where the target was seen past the reach from it: on
    // the piece it was seen on, which is none of the shallow ones where cuts stand on both sides
    // of this one (PF8112: a tool's seam inside a dip, a crossing beside it).
    let ended: BTreeSet<usize> = walks.iter().filter_map(|w| w.seen).collect();
    let ends = met.on.region.iter().filter(|(_, r)| ended.contains(r));
    let on = Patch(
        pieces
            .iter()
            .copied()
            .chain(ends.map(|(&f, _)| f))
            .collect(),
    );
    let all = Patch(pieces);
    let mut seen = Vec::with_capacity(2);
    for w in walks.iter().filter(|w| w.side == Some(side)) {
        if let Some([_, foot]) = w.at
            && let Some((h, _)) = sheet.height(&on, foot, budget, stop)?
        {
            seen.push(h.signum());
        }
    }
    let tool_side = seen
        .first()
        .copied()
        .filter(|s| seen.iter().all(|x| x == s));
    let near = (met.reach, &band);
    if let Some(s) = tool_side
        && within(
            (met, l),
            (tool, &patch.0),
            (sheet, &all.0),
            s,
            near,
            budget,
            stop,
        )? == Bound::Holds
    {
        return Ok(Depth::Within);
    }
    match within(
        (met, l),
        (sheet, &all.0),
        (tool, &patch.0),
        side,
        near,
        budget,
        stop,
    )? {
        // The two depths are one where the tool is one surface; a fold's tip stands deeper in
        // the target than the target is past either face.
        Bound::Holds => {
            let mut of = patch.0.iter().filter_map(|&f| tool.body.face(f));
            let first = of.next().map(Face::surface);
            Ok(if of.all(|f| Some(f.surface()) == first) {
                Depth::Within
            } else {
                Depth::Unproved
            })
        }
        // A point of a piece beside the cut, past the patch itself on the other side.
        Bound::Past(p, foot) => {
            let past = match (foot, patch.0.first()) {
                // The tool is one face, and its sheet at the cut is read inside it: its foot
                // on the whole net may be on another sheet, past the face.
                (Some(uv), Some(&f)) if patch.0.len() == 1 => {
                    tool.face(f)?.contains_uv(uv) == Some(UvSide::Inside)
                }
                _ => tool
                    .height(patch, p, budget, stop)?
                    .is_some_and(|(h, _)| h.abs() > met.reach && h.signum() != side),
            };
            let mut beside = false;
            for &f in &all.0 {
                let r = by.of(met.on.region(f)?);
                if !past || !l.beside.iter().any(|&b| by.of(b) == r) {
                    continue;
                }
                let foot = face_foot(sheet.face(f)?, Side::A, p, budget, stop)?;
                beside |= foot.side == Some(UvSide::Inside) && foot.distance <= met.reach;
            }
            Ok(if beside {
                Depth::Deeper
            } else {
                Depth::Unproved
            })
        }
        Bound::Unproved => Ok(Depth::Unproved),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;
    use scx_num::fmath::{cos, sin};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    fn tools(f: Frame) -> [(&'static str, Surface, [f64; 2]); 5] {
        let (r, s) = (Length::from_mm(10.0), Sense::Forward);
        let small = Length::from_mm(3.0);
        // Each with the uv of a place on it.
        [
            ("plane", Surface::Plane(Plane::new(f)), [2.0, 3.0]),
            (
                "cylinder",
                Surface::Cylinder(Cylinder::new(f, r, s).unwrap()),
                [0.7, 3.0],
            ),
            (
                "sphere",
                Surface::Sphere(Sphere::new(f, r, s).unwrap()),
                [0.7, 0.4],
            ),
            (
                "cone",
                Surface::Cone(Cone::new(f, r, 0.4, s).unwrap()),
                [0.7, 3.0],
            ),
            (
                "torus",
                Surface::Torus(Torus::new(f, r, small, s).unwrap()),
                [0.7, 0.4],
            ),
        ]
    }

    /// The tangent plane of each kind of tool at a place, set `d` off it: the enclosed
    /// distances over a box about the place hold `d`, tight enough to tell a threshold a
    /// tenth to either side, and hold the closed-form distance of every point read, on an
    /// oblique axis and with the axis's origin far along it.
    #[test]
    fn heights_hold_each_kinds_distances() {
        let up = Vec3::new(0.3, -0.5, 0.8);
        let oblique = Frame::new(Point3::new(4.0, -7.0, 2.0), up, Vec3::X).unwrap();
        let far = Frame::new(
            Point3::ORIGIN + oblique.z().as_vec() * -1e5,
            oblique.z().as_vec(),
            Vec3::Y,
        )
        .unwrap();
        for (whence, f, along) in [("oblique", oblique, 0.0), ("far", far, 1e5)] {
            for (name, t, [u, mut v]) in tools(f) {
                if matches!(t, Surface::Cylinder(_)) {
                    v += along;
                } else if along > 0.0 {
                    continue;
                }
                let at = Point2::new(u, v);
                let n = t.normal(at, [Approach::Above; 2]).unwrap().as_vec();
                let p = t.point(at);
                for d in [0.0, 9e-6, 1.1e-5, -9e-6, -1.1e-5] {
                    let x = unit(n.cross(up)).unwrap();
                    let s = Surface::Plane(Plane::new(Frame::new(p + n * d, n, x).unwrap()));
                    let h = 1e-4;
                    let b = Extent2d::from_bounds(-h, -h, h, h).unwrap();
                    let got = heights(&t, &s, b).unwrap();
                    // The place itself is rounded.
                    assert!(
                        got.lo - 1e-10 <= d && d <= got.hi + 1e-10,
                        "{whence} {name} {d:e}: {got:?}"
                    );
                    assert!(got.hi - got.lo < 1e-6, "{whence} {name} {d:e}: {got:?}");
                    // A wide box: every point's own distance, read by the foot on the kind.
                    let wide = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
                    let got = heights(&t, &s, wide).unwrap();
                    for k in 0..64 {
                        let a = 0.1 * f64::from(k);
                        let q = s.point(Point2::new(cos(a), sin(3.0 * a)));
                        let foot = t
                            .invert(q, Some(at), None, &mut Budget::unlimited(), &Stop::new())
                            .unwrap()
                            .into_foot();
                        let m = t.normal(foot.at, [Approach::Above; 2]).unwrap().as_vec();
                        let own = foot.distance.copysign(m.dot(q - foot.point));
                        assert!(
                            own >= got.lo - 1e-9 && own <= got.hi + 1e-9,
                            "{whence} {name} {d:e}: {own} in {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// No answer past what a kind's formula holds for: a box about the axis, the centre, or a
    /// cone's far half.
    #[test]
    fn heights_are_none_about_an_axis_or_past_an_apex() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let flat = |z: f64| {
            Surface::Plane(Plane::new(
                Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            ))
        };
        let about = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        for (name, t, _) in tools(f) {
            assert_eq!(
                heights(&t, &flat(0.0), about).is_some(),
                name == "plane",
                "{name}"
            );
        }
        let [_, _, _, (_, cone, _), _] = tools(f);
        let beside = Extent2d::from_bounds(5.0, -0.1, 5.2, 0.1).unwrap();
        assert!(heights(&cone, &flat(0.0), beside).is_some());
        assert!(heights(&cone, &flat(-30.0), beside).is_none());
    }

    /// Two sheets of one net 1.8e-5 apart, folded over at x = 2 (row PF6666): a flat box 1.5e-5
    /// past the first is read 1.5e-5 from it, though the second is nearer. Read beside the
    /// second it is 3e-6 off, which stands alone and is refused as a neighbour of the first.
    #[test]
    fn a_net_is_read_from_the_sheet_a_box_is_linked_to() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let sheet = |xz: &[[f64; 2]]| {
            let n = xz.len();
            let last = f64::from(u32::try_from(n - 1).unwrap());
            let mut knots = vec![0.0];
            knots.extend((0..n).map(|k| f64::from(u32::try_from(k).unwrap())));
            knots.push(last);
            let points = xz
                .iter()
                .flat_map(|&[x, z]| [[x, -1.0, z], [x, 1.0, z]])
                .collect();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(
                    KnotVector::new(1, knots).unwrap(),
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    Net::new(n, 2, points).unwrap(),
                    None,
                )
                .unwrap(),
            ))
        };
        let on = sheet(&[[-2.0, 0.0], [2.0, 0.0], [2.0, -1.8e-5], [-2.0, -1.8e-5]]);
        let s = sheet(&[[-0.2, -1.5e-5], [0.2, -1.5e-5]]);
        let form = s
            .along_form(Extent2d::from_bounds(0.4, 0.4, 0.6, 0.6).unwrap())
            .unwrap();
        let p = Point3::new(0.0, 0.0, -1.5e-5);
        let at = |u: f64| Extent2d::from_point(Point2::new(u, 0.5));
        for (u, depth) in [(0.5, 1.5e-5), (2.5, 3e-6)] {
            let x = Beside::new(&on, p, Point2::new(u, 0.5)).unwrap();
            assert!((x.foot.x - u).abs() < 1e-9, "{:?}", x.foot);
            for linked in [None, at(u)] {
                let h = x.heights(&form, linked).unwrap().heights;
                assert!(
                    h.lo <= -depth && -depth <= h.hi && h.hi - h.lo < 1e-12,
                    "{u}: {h:?}"
                );
            }
            assert!(x.heights(&form, at(3.0 - u)).is_none(), "{u}");
        }
    }

    /// Two vectors a millionth of a turn apart: what is told of a step by its products with them
    /// holds the step, however far the pair dual to them reaches.
    #[test]
    fn a_step_is_held_by_its_products_with_two_nearly_parallel_vectors() {
        let e = 1.0 / f64::from(1_u32 << 20);
        let d = [Vec3::new(1.0, 2.0, 3.0), Vec3::new(1.0 + e, 2.0, 3.0)];
        let square = Square::new(d, Vec3::Z).unwrap();
        // The exact direction is (0, -3, 2) to a length; steps along x lie in the plane.
        let up = unit(Vec3::new(0.0, -3.0, 2.0)).unwrap();
        for (h, x) in [(1e-5, 0.0), (1e-5, 1e-3), (-2.0, 1e-3), (0.0, -7.0)] {
            let step = up * h + Vec3::X * x;
            let most = d.map(|d| Ivl::from((d.dot(Vec3::X) * x).abs()));
            let got = square
                .read(Ivl::from(square.along.dot(step)), most)
                .unwrap();
            let far = x.abs() - 1e-14;
            assert!(got.lo <= h - far && got.hi >= h + far, "{h} {x}: {got:?}");
            if x == 0.0 {
                assert!(got.hi - got.lo < 1e-13, "{got:?}");
            }
        }
        assert!(Square::new([d[0], d[0]], Vec3::Z).is_none());
    }

    /// A sheet of one face, the whole of a net.
    fn whole_sheet(net: &scx_nurbs_surface::NurbsSurface<3>, x: f64, y: [f64; 2]) -> Brep {
        let face = Extent2d::from_bounds(-x, y[0], x, y[1]).unwrap();
        scx_brep::iso_face::iso_sheet(
            &Surface::Nurbs(std::sync::Arc::new(net.clone())),
            net,
            scx_brep::iso_face::box_loops(&face).unwrap(),
            true,
            &mut Budget::unlimited(),
            scx_brep::Document::default(),
        )
        .unwrap()
        .0
    }

    /// Two graphs that rise by 1.05 of the reach in half of one, the second 0.75 of it before the
    /// first and 0.05 higher between their crossings at x = -10 and 10 (row PF6666, review 1234C):
    /// where the first is still low the second stands 1.1 off it along the normal, yet each
    /// point of either is within 0.752 of the other. No point is past the reach, whichever is
    /// asked of the other and from whichever crossing.
    #[test]
    fn a_height_over_a_sheet_that_rises_beside_it_is_no_depth() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let reach = 1e-5;
        let sheet = |shift: f64, bump: f64| {
            let spans = [-60.0, 0.125 - shift, 0.625 - shift, 60.0];
            let mut knots = vec![-60.0];
            knots.extend(spans.iter().flat_map(|&u| [u; 3]));
            knots.push(60.0);
            let mut points = Vec::new();
            for (i, pair) in spans.windows(2).enumerate() {
                let (a, b) = (pair[0], pair[1]);
                // x^2 in the span's Bernstein form
                let squares = [
                    a * a,
                    (a * a + 2.0 * a * b) / 3.0,
                    (b * b + 2.0 * a * b) / 3.0,
                    b * b,
                ];
                for (k, x2) in squares.into_iter().enumerate().skip(usize::from(i > 0)) {
                    let x = a + (b - a) * f64::from(u32::try_from(k).unwrap()) / 3.0;
                    let z = if i == 2 || i == 1 && k >= 2 {
                        1.05
                    } else {
                        0.0
                    };
                    let z = z + bump * (1.0 - x2 / 100.0);
                    points.extend([-1.0, 1.0].map(|y| [reach * x, y, reach * z]));
                }
            }
            NurbsSurface::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(10, 2, points).unwrap(),
                None,
            )
            .unwrap()
        };
        let (tool, target) = (sheet(0.0, 0.0), sheet(0.75, 0.05));
        let (tool, target) = (
            whole_sheet(&tool, 60.0, [0.0, 1.0]),
            whole_sheet(&target, 60.0, [0.0, 1.0]),
        );
        for (of, from, past, half) in [(&target, &tool, 1.0, 10.0), (&tool, &target, -1.0, 60.0)] {
            let (face, on) = (of.faces().next().unwrap(), from.faces().next().unwrap());
            let sheet = Sheet::new(from, Side::B);
            let by = BTreeSet::from([on.id()]);
            // The dip alone: the target comes away on the other side past the crossings.
            let band = Extent3d::from_corners(
                Point3::new(-reach * half, -2.0, -1.0),
                Point3::new(reach * half, 2.0, 1.0),
            )
            .unwrap();
            let than = Against {
                from: &sheet,
                by: &by,
                past,
                reach,
                band: &band,
            };
            // The witness it was: 1.1 off along the normal.
            let p = face.surface().point(Point2::new(0.0, 0.5));
            let x = Beside::new(on.surface(), p, Point2::new(-10.0, 0.5)).unwrap();
            let up = x.height.unwrap() * past;
            assert!(up > 1.09 * reach, "{up:e}");
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            assert!(!than.clear(p, 0.0, up, &mut 0, &mut budget, &stop).unwrap());
            for start in [-10.0, 10.0] {
                let at = Point2::new(start, 0.5);
                let cut = |_: &mut Budget| Ok(Some([at, at]));
                let got = bound_beside(face, on.surface(), &than, cut, &mut budget, &stop);
                assert!(
                    !matches!(got.unwrap(), Bound::Past(..)),
                    "past {past}, from {start}"
                );
            }
        }
    }

    /// Flat strips over y in +-1 along the polyline `xz`, joined, their normals up from +x.
    fn strips(xz: &[[f64; 2]]) -> Brep {
        strips_over(xz, [-1.0, 1.0], None)
    }

    /// [`strips`] over `ys`; with `gap`, the cross edge at that corner is a straight quadratic
    /// that starts that much later than its first vertex, which records it.
    fn strips_over(xz: &[[f64; 2]], ys: [f64; 2], gap: Option<(usize, f64)>) -> Brep {
        use scx_brep::{Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
        let doc = scx_brep::Document::default();
        let mut draft = Draft::new();
        let out = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let at: Vec<_> = xz
            .iter()
            .enumerate()
            .map(|(i, &[x, z])| {
                [0, 1].map(|k| {
                    let p = Point3::new(x, ys[k], z);
                    let mut v = VertexRecord::new(p);
                    if let Some((_, g)) = gap.filter(|&(at, _)| at == i && k == 0) {
                        v.accuracy = Some(std::sync::Arc::new(Recorded {
                            acc: Accuracy::new(Length::from_mm(g)).unwrap(),
                            basis: scx_num::cert::Basis::Stated,
                        }));
                    }
                    (p, draft.add_vertex(v).unwrap())
                })
            })
            .collect();
        let mut edge = |(p, a): (Point3, _), (q, b): (Point3, _), late: Option<f64>| {
            let curve = if let Some(g) = late {
                let p = p + Vec3::Y * g;
                let points = [p, p + (q - p) * 0.5, q].map(|p| [p.x, p.y, p.z]);
                let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
                let net = scx_nurbs::NurbsCurve::new(knots, points.to_vec(), None).unwrap();
                Curve::Nurbs(std::sync::Arc::new(net))
            } else {
                Curve::Line(scx_curve::Line::new(p, q - p).unwrap())
            };
            let shape = EdgeShape::Curve {
                curve,
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
        };
        let joins: Vec<_> = at
            .iter()
            .enumerate()
            .map(|(i, &[p, q])| edge(p, q, gap.filter(|g| g.0 == i).map(|g| g.1)))
            .collect();
        let sides: Vec<_> = at
            .windows(2)
            .map(|w| [0, 1].map(|k| edge(w[0][k], w[1][k], None)))
            .collect();
        for (i, [near, far]) in sides.into_iter().enumerate() {
            let (p, q) = (at[i][0].0, at[i + 1][0].0);
            let along = unit(q - p).unwrap();
            let f = Frame::new(p, along.cross(Vec3::Y), along).unwrap();
            let surface = Surface::Plane(Plane::new(f));
            let uses = vec![
                (near, Sense::Forward),
                (joins[i + 1], Sense::Forward),
                (far, Sense::Reversed),
                (joins[i], Sense::Reversed),
            ];
            let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
            draft
                .add_face(FaceRecord::new(surface, [out, out], loops))
                .unwrap();
        }
        draft.finish(&doc).unwrap().0
    }

    /// The faces of a sheet folded up beside a point count with the one the point stands over,
    /// where the join is near; a point over the fold from farther off is clear of all three.
    #[test]
    fn a_point_is_clear_of_the_faces_past_a_join_too() {
        // In units of the reach: flat, up to 1.05 between x = 0.2 and 0.6, and flat on.
        let body = strips(&[[-60.0, 0.0], [0.2, 0.0], [0.6, 1.05], [60.0, 1.05]]);
        let sheet = Sheet::new(&body, Side::B);
        let low = body
            .faces()
            .find(|f| f.bounding_box().unwrap().max().z < 0.5)
            .unwrap();
        let by = BTreeSet::from([low.id()]);
        let band = body.bounding_box().unwrap();
        let than = Against {
            from: &sheet,
            by: &by,
            past: 1.0,
            reach: 1.0,
            band: &band,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (x, z, clear) in [
            // 1.1 over the low face and its edge, 0.6 from the top of the rise.
            (0.0, 1.1, false),
            // sqrt(1.6^2 + 0.05^2) from it.
            (-1.0, 1.1, true),
            (-1.0, 0.9, false),
            (0.6, 2.04, false),
            (0.6, 2.06, true),
        ] {
            let p = Point3::new(x, 0.0, z);
            let got = than.clear(p, 0.0, z, &mut 0, &mut budget, &stop).unwrap();
            assert_eq!(got, clear, "{x} {z}");
        }
    }

    /// A join whose curve starts short of its vertex, by a recorded gap, is as near as its curve:
    /// the foot is beside the curve's start and the vertex farther than twice the height, yet
    /// the face over the join folds back to 0.6 from the point (row PF6666, review 1236O).
    #[test]
    fn a_join_short_of_its_vertex_is_near_by_its_curve() {
        for (join, start, gap, clear) in [
            // The foot and the start are 2.178 and 2.180 off, the vertex 2.235; the limit is 2.2.
            (1.88, -0.1, 0.4, false),
            // 2.19977, 2.19998 and 2.20001.
            (1.905, -0.03, 0.002, false),
            // Farther than the limit and the gap: another part of the sheet, not read.
            (2.7, -0.1, 0.4, true),
        ] {
            let xz = [[-60.0, 0.0], [join, 0.0], [0.6, 1.05]];
            let body = strips_over(&xz, [start - gap, 5.0], Some((1, gap)));
            let sheet = Sheet::new(&body, Side::B);
            let low = body
                .faces()
                .find(|f| f.bounding_box().unwrap().max().z < 0.5)
                .unwrap();
            let by = BTreeSet::from([low.id()]);
            let band = body.bounding_box().unwrap();
            let than = Against {
                from: &sheet,
                by: &by,
                past: 1.0,
                reach: 1.0,
                band: &band,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let p = Point3::new(0.0, 0.0, 1.1);
            let got = than.clear(p, 0.0, 1.1, &mut 0, &mut budget, &stop);
            assert_eq!(got.unwrap(), clear, "{join} {gap}");
        }
    }

    /// A box that crosses a face's boundary beside such a start, its middle outside, holds points
    /// of the face; one short of the boundary does not.
    #[test]
    fn a_box_over_a_join_short_of_its_vertex_is_on_the_face() {
        let xz = [[-60.0, 0.0], [1.88, 0.0]];
        let body = strips_over(&xz, [-0.5, 5.0], Some((1, 0.4)));
        let face = body.faces().next().unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (x, half, off) in [(0.1, 0.15, false), (0.3, 0.15, true)] {
            let near = Point3::new(1.88 + x, 0.0, 0.0);
            let (mid, ..) = surface_foot(face, Side::A, near, &mut budget, &stop).unwrap();
            let b = Extent2d::from_bounds(mid.x - half, mid.y - half, mid.x + half, mid.y + half);
            let got = off_face(face, b.unwrap());
            assert_eq!(got, off, "{x}");
        }
    }

    /// A flat face with a hole whose side at x = 0 in uv has its edge at x = 8, recorded, all
    /// in units of 1e-6 mm: material from the trim on, the other edges far away.
    fn displaced() -> Brep {
        use scx_brep::{
            Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, UseGeom,
            VertexRecord,
        };
        use scx_curve::{Curve2, Line2};
        let doc = scx_brep::Document::default();
        let mut draft = Draft::new();
        let out = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        // Each loop's corners, and the trim of its side that is not its edge's own.
        let outer = [
            [-510.0, -510.0],
            [514.0, -510.0],
            [514.0, 514.0],
            [-510.0, 514.0],
        ];
        let hole = [
            [-400.0, -300.0],
            [-400.0, 300.0],
            [8.0, 300.0],
            [8.0, -300.0],
        ];
        let loops = [
            (outer, None),
            (hole, Some((2, [[0.0, 292.0], [0.0, -292.0]]))),
        ]
        .into_iter()
        .map(|(corners, moved)| {
            let at = corners.map(|[x, y]| {
                let p = Point3::new(x * UNIT, y * UNIT, 0.0);
                (p, draft.add_vertex(VertexRecord::new(p)).unwrap())
            });
            let uses = (0..4)
                .map(|i| {
                    let ((p, a), (q, b)) = (at[i], at[(i + 1) % 4]);
                    let shape = EdgeShape::Curve {
                        curve: Curve::Line(scx_curve::Line::new(p, q - p).unwrap()),
                        interval: whole,
                    };
                    let edge = draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap();
                    let trim = moved.filter(|m| m.0 == i).map(|m| m.1);
                    let [a, b] = trim
                        .unwrap_or([corners[i], corners[(i + 1) % 4]])
                        .map(|[x, y]| Point2::new(x * UNIT, y * UNIT));
                    let geom = UseGeom::Pcurve {
                        curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                        interval: whole,
                    };
                    let mut used = EdgeUse::new(edge, Sense::Forward, geom);
                    used.bound = trim.map(|_| {
                        std::sync::Arc::new(Recorded {
                            // The ends are 8 off both ways.
                            acc: Accuracy::new(Length::from_mm(11.4 * UNIT)).unwrap(),
                            basis: scx_num::cert::Basis::Stated,
                        })
                    });
                    used
                })
                .collect();
            LoopRecord::new(uses)
        })
        .collect();
        let surface = Surface::Plane(Plane::new(Frame::WORLD));
        draft
            .add_face(FaceRecord::new(surface, [out, out], loops))
            .unwrap();
        draft.finish(&doc).unwrap().0
    }

    const UNIT: f64 = 1e-6;

    /// A box is off a face by the face's trims, not by its edges, which may stand off them: one
    /// whose middle is farther from the edge than its corners still holds what lies between
    /// (row PF6666, review 1239W).
    #[test]
    fn a_box_over_a_trim_off_its_edge_is_on_the_face() {
        let body = displaced();
        let face = body.faces().next().unwrap();
        for ([x0, y0, x1, y1], off) in [
            // The middle is 40 from the edge and 34.06 from the corners.
            ([-66.0, -2.0, 2.0, 2.0], false),
            ([-66.0, -2.0, -1.0, 2.0], true),
            // Over what joins the trim's end to the next one's start, 4 from the nearest edge.
            ([1.0, 294.0, 4.0, 298.0], false),
            ([1.0, 296.0, 3.0, 298.0], true),
        ] {
            let b = Extent2d::from_bounds(x0 * UNIT, y0 * UNIT, x1 * UNIT, y1 * UNIT);
            assert_eq!(off_face(face, b.unwrap()), off, "{x0} {y0} {x1} {y1}");
        }
    }

    /// A dip past the reach of 10 that is within 1.8 of (0.1, 6), so on the face only between the
    /// trim at 0 and 1.9, short of the edge at 8: seen past a net, and never told as none past a
    /// ball (row PF6666, review 1239W).
    #[test]
    fn a_dip_between_a_trim_and_its_edge_is_seen() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        // The dip's place and radius, and the radius both tools have there.
        let (x, y, wide, r) = (0.1, 6.0, 1.8, 50.0);
        let body = displaced();
        let face = body.faces().next().unwrap();
        let band = Extent3d::from_corners(
            Point3::new(-40.0 * UNIT, -34.0 * UNIT, -UNIT),
            Point3::new(40.0 * UNIT, 46.0 * UNIT, UNIT),
        )
        .unwrap();
        // A ball about a point over the plane.
        let ball = {
            let up: f64 = (r - 10.0) * (r - 10.0) - wide * wide;
            let at = Point3::new(x * UNIT, y * UNIT, up.sqrt() * UNIT);
            let f = Frame::new(at, Vec3::Y, Vec3::Z).unwrap();
            let r = Length::from_mm(r * UNIT);
            scx_testkit::bodies::made::sphere(&f, r, &scx_brep::Document::default())
                .unwrap()
                .body
        };
        // The bowl z = d^2 / 100 - 1.8^2 / 100 - 10 at d from the same place, over 60 each way.
        let bend = 0.5 / r;
        let bowl = {
            let square = |c: f64| {
                let (a, b) = (-60.0 - c, 60.0 - c);
                [a * a, a * b, b * b]
            };
            let (xs, ys) = (square(x), square(y));
            let mut points = Vec::new();
            for (i, u) in [-60.0, 0.0, 60.0].into_iter().enumerate() {
                for (j, v) in [-60.0, 0.0, 60.0].into_iter().enumerate() {
                    let z = bend * (xs[i] + ys[j] - wide * wide) - 10.0;
                    points.push([u * UNIT, v * UNIT, z * UNIT]);
                }
            }
            let knots = || KnotVector::new(2, vec![-60.0, -60.0, -60.0, 60.0, 60.0, 60.0]);
            let net = Net::new(3, 3, points).unwrap();
            let net = NurbsSurface::new(knots().unwrap(), knots().unwrap(), net, None).unwrap();
            whole_sheet(&net, 60.0, [-60.0, 60.0])
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (tool, past) in [(&ball, -1.0), (&bowl, 1.0)] {
            let sheet = Sheet::new(tool, Side::B);
            let on = tool.faces().next().unwrap();
            let by = BTreeSet::from([on.id()]);
            let than = Against {
                from: &sheet,
                by: &by,
                past,
                reach: 10.0 * UNIT,
                band: &band,
            };
            if past < 0.0 {
                // The whole ball is not told clear of a point in the boxes one may take, so the
                // dip may be left unproved; never told as none.
                let got = bound(face, on.surface(), &than, &mut budget, &stop);
                assert!(got.unwrap() != Bound::Holds, "the ball's dip is missed");
                continue;
            }
            // Where the bowl comes up through the plane.
            let far = x + (10.0 / bend + wide * wide).sqrt();
            let cut = |_: &mut Budget| {
                let on_face = Point2::new(far * UNIT, y * UNIT);
                Ok(Some([on_face, Point2::new(far, y)]))
            };
            let got = bound_beside(face, on.surface(), &than, cut, &mut budget, &stop);
            let Bound::Past(p, _) = got.unwrap() else {
                panic!("the bowl's dip is not seen");
            };
            let (px, py) = (p.x / UNIT, p.y / UNIT);
            let aside = (px - x) * (px - x) + (py - y) * (py - y);
            assert!(px > 0.0 && aside < wide * wide, "{p:?}");
        }
    }

    /// The rounding a point is evaluated with counts against it: clear with none, not with as
    /// much as it stands past the reach.
    #[test]
    fn a_points_own_rounding_counts_in_its_clearance() {
        let body = strips(&[[-60.0, 0.0], [60.0, 0.0]]);
        let sheet = Sheet::new(&body, Side::B);
        let by = BTreeSet::from([body.faces().next().unwrap().id()]);
        let band = body.bounding_box().unwrap();
        let than = Against {
            from: &sheet,
            by: &by,
            past: 1.0,
            reach: 1.0,
            band: &band,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let p = Point3::new(0.0, 0.0, 1.0 + 1e-9);
        for (off, clear) in [(0.0, true), (2e-9, false)] {
            let got = than.clear(p, off, p.z, &mut 0, &mut budget, &stop);
            assert_eq!(got.unwrap(), clear, "{off:e}");
        }
        let s = body.faces().next().unwrap().surface();
        let uv = Point2::new(0.1, 0.3);
        let off = rounding_at(s, uv, s.point(uv));
        assert!(off > 0.0 && off < 1e-12, "{off:e}");
    }

    /// A cut's place on a face is its foot where that is inside, and the edge's own image where it
    /// lies on the boundary, where no foot is told inside from outside; past the reach, none.
    #[test]
    fn a_place_near_a_faces_boundary_is_read_from_its_edge() {
        let body = strips(&[[0.0, 0.0], [4.0, 0.0]]);
        let face = body.faces().next().unwrap();
        let reach = 1e-5;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (x, on) in [
            (1.0, Some(1.0)),
            (0.0, Some(0.0)),
            (-5e-6, Some(0.0)),
            (-2e-5, None),
        ] {
            let p = Point3::new(x, 0.3, 0.0);
            let got = place_on(face, Side::B, p, reach, &mut budget, &stop).unwrap();
            let got = got.map(|uv| face.surface().point(uv));
            assert_eq!(got.is_some(), on.is_some(), "{x}");
            if let (Some(q), Some(on)) = (got, on) {
                assert!(q.distance(Point3::new(on, 0.3, 0.0)) < 1e-12, "{x}: {q:?}");
            }
        }
    }
}
