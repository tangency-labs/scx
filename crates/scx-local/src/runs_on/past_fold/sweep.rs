// Written for solidcorex. Apache-2.0.
//! Whether a face beside a moved one surely has no end where the moved one goes ([`Sweep::clears`]), told by its own edges.
//!
//! Each kind of surface has a *height*: how far a point stands off the surface as it is, on the side given. A flat face moved
//! along its normal, and a round one made larger or smaller, sweep the points whose height lies between two numbers. A round one that
//! is shifted sweeps no point farther off than the shift is long.
//!
//! An edge is read in pieces, by the control points of each: over a plane the height lies between theirs. Over a cylinder, a cone and a
//! sphere it is convex, so it is nowhere above the largest of them, and below its least along the chord by no more than they
//! stand off the chord. Over a torus it changes no faster than the place does. A piece that these bounds leave open is halved.
//! So a circle and its spline, and an arc drawn from another start, are read alike.
//!
//! **Sideways.** Over a flat neighbour a flat face sweeps what lies between its edge there and the line it gets to, and between the sides,
//! the edges that begin at the ends of that edge. No other edge of the neighbour crosses one of these, for its outlines cross nowhere. So
//! one that lies beside all of them, along the first edge, is not in what is swept ([`Beside`]). A straight side counts with the
//! line it is on as far as both planes, and an arc with its circle, as the new edge may end on what continues them. The circle counts
//! with all that the rounding of the arc's corners leaves open ([`Round::off`]): for a shallow arc that is far more than its bulge. What is swept is
//! bounded by the two edges and the sides, so it reaches no farther along than these do. A circle that the new plane misses bounds
//! nothing there, and then nothing is told sideways.

mod rims;

pub(super) use rims::{Ledge, Ring};

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use super::{Edge, FaceId, Flat, Goes, LocalError, Meter, Point3, Vec3};
use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeShape, VertexId};
use scx_num::units::{Accuracy, Length};
use scx_nurbs::bezier::{bezier_spans_paid, split};
use scx_surface::{RecognizeKinds, Surface};

/// The most pieces one edge is read in. An edge that takes more runs along the border of what is swept, and is not settled.
const PIECES: usize = 1 << 10;

/// The control points of a piece, weighted, with the weight.
pub(super) type Hull = Vec<[f64; 4]>;

/// A surface to stand off from.
#[derive(Debug, Clone, Copy)]
pub(super) enum Kind {
    Flat,
    /// About the axis: `cos` times the distance from it, less `sin` times the way along it.
    Turned {
        cos: f64,
        sin: f64,
    },
    Ball,
    /// The distance of the tube's middle from the axis.
    Tube(f64),
}

/// How far a point stands off a surface.
#[derive(Debug, Clone, Copy)]
pub(super) struct Height {
    kind: Kind,
    at: Point3,
    axis: Vec3,
    /// Taken off, so that the surface has the height zero.
    base: f64,
}

impl Height {
    pub(super) fn of(surface: &Surface) -> Option<Self> {
        let of = |kind, frame: &scx_num::frame::Frame, base| Self {
            kind,
            at: frame.origin(),
            axis: frame.z().as_vec(),
            base,
        };
        Some(match surface {
            Surface::Plane(p) => of(Kind::Flat, p.frame(), 0.),
            Surface::Cylinder(c) => of(
                Kind::Turned { cos: 1., sin: 0. },
                c.frame(),
                c.radius().mm(),
            ),
            Surface::Cone(c) => {
                let k = c.slope_along_z();
                let cos = 1. / (1. + k * k).sqrt();
                let kind = Kind::Turned { cos, sin: k * cos };
                of(kind, c.frame(), c.radius().mm() * cos)
            }
            Surface::Sphere(s) => of(Kind::Ball, s.frame(), s.radius().mm()),
            Surface::Torus(t) => of(Kind::Tube(t.major().mm()), t.frame(), t.minor().mm()),
            _ => return None,
        })
    }

    /// The height at which all of the surface of `other`, a round one, lies; `None` where it lies at no one height.
    fn to_level(self, other: Self, zone: f64) -> Option<f64> {
        let off = other.at - self.at;
        let slant = self.axis.cross(other.axis).length();
        match (self.kind, other.kind) {
            (Kind::Ball, Kind::Ball) => (off.length() <= zone).then_some(other.base - self.base),
            (Kind::Tube(p), Kind::Tube(q)) => {
                (off.length() <= zone && slant * (p + self.base) <= zone && (p - q).abs() <= zone)
                    .then_some(other.base - self.base)
            }
            (Kind::Turned { sin: s, .. }, Kind::Turned { sin: t, .. }) => {
                let side = self.axis.dot(other.axis).signum();
                (slant <= super::EFF_ZERO_RAD
                    && (off - self.axis * off.dot(self.axis)).length() <= zone
                    && (s - t * side).abs() <= super::EFF_ZERO_RAD)
                    // On the axis the other stands as far under its surface as its base says.
                    .then(|| self.value(other.at) + other.base)
            }
            _ => None,
        }
    }

    /// How far a point of the surface lies from that of `other` at most, one of the kind with an axis along its own; `None` for
    /// others.
    fn shift(&self, other: &Self) -> Option<f64> {
        let off = other.at - self.at;
        let sizes = (other.base - self.base).abs();
        let level = self.axis.cross(other.axis).length() <= super::EFF_ZERO_RAD;
        let same = self.axis.dot(other.axis) > 0.;
        match (self.kind, other.kind) {
            (Kind::Ball, Kind::Ball) => Some(off.length() + sizes),
            (Kind::Turned { sin: 0., .. }, Kind::Turned { sin: 0., .. }) if level => {
                Some((off - self.axis * off.dot(self.axis)).length() + sizes)
            }
            (Kind::Turned { sin: s, .. }, Kind::Turned { sin: t, .. })
                if level && same && (s - t).abs() <= super::EFF_ZERO_RAD =>
            {
                Some(off.length() + sizes)
            }
            (Kind::Tube(p), Kind::Tube(q)) if level => Some(off.length() + sizes + (p - q).abs()),
            _ => None,
        }
    }

    fn value(&self, p: Point3) -> f64 {
        let v = p - self.at;
        let h = v.dot(self.axis);
        let off = (v - self.axis * h).length();
        let d = match self.kind {
            Kind::Flat => h,
            Kind::Turned { cos, sin } => off * cos - h * sin,
            Kind::Ball => v.length(),
            Kind::Tube(major) => scx_num::fmath::hypot(off - major, h),
        };
        d - self.base
    }

    /// The least along the chord from `p` to `q`, not for a torus.
    fn least(&self, p: Point3, q: Point3) -> f64 {
        let ends = self.value(p).min(self.value(q));
        let (v, d) = (p - self.at, q - p);
        let (a, b, c, cos, along) = match self.kind {
            Kind::Turned { cos, sin } => {
                let (vh, dh) = (v.dot(self.axis), d.dot(self.axis));
                let (v, w) = (v - self.axis * vh, d - self.axis * dh);
                (w.dot(w), v.dot(w), v.dot(v), cos, -sin * dh)
            }
            Kind::Ball => (d.dot(d), v.dot(d), v.dot(v), 1., 0.),
            Kind::Flat | Kind::Tube(_) => return ends,
        };
        // cos * sqrt(a t^2 + 2 b t + c) + along * t is level where t is this.
        let steep = cos * cos * a - along * along;
        if a <= 0. || steep <= 0. {
            return ends;
        }
        let mid = b / a;
        let near = (c / a - mid * mid).max(0.).sqrt();
        let t = -mid - along * near / steep.sqrt();
        if t > 0. && t < 1. {
            ends.min(self.value(p + d * t))
        } else {
            ends
        }
    }

    /// Bounds of it over the curve with the control points `hull`; `None` where one has no place.
    pub(super) fn over(&self, hull: &Hull) -> Option<[f64; 2]> {
        let mut points = Vec::with_capacity(hull.len());
        for &[x, y, z, w] in hull {
            let p = Point3::new(x / w, y / w, z / w);
            if w <= 0. || !p.is_finite() {
                return None;
            }
            points.push(p);
        }
        let (&p, &q) = (points.first()?, points.last()?);
        if let Kind::Tube(major) = self.kind {
            let mid = p + (q - p) * 0.5;
            let far = points.iter().map(|&x| (x - mid).length());
            let (far, at) = (far.fold(0., f64::max), self.value(mid));
            let grain = ROUND * (major + self.base.abs() + (mid - self.at).length());
            return Some([at - far - grain, at + far + grain]);
        }
        let most = (points.iter()).fold(f64::NEG_INFINITY, |m, &x| m.max(self.value(x)));
        if let Kind::Flat = self.kind {
            let least = (points.iter()).fold(f64::INFINITY, |m, &x| m.min(self.value(x)));
            return Some([least, most]);
        }
        // Off a round surface a height is what is left of two lengths, each of them rounded.
        let far = (points.iter()).fold(self.base.abs(), |m, &x| m.max((x - self.at).length()));
        let grain = ROUND * far;
        let d = q - p;
        let off = |x: Point3| {
            let long = d.dot(d);
            let t = if long > 0. {
                ((x - p).dot(d) / long).clamp(0., 1.)
            } else {
                0.
            };
            (x - (p + d * t)).length()
        };
        let bulge = points.iter().fold(0_f64, |m, &x| m.max(off(x)));
        Some([self.least(p, q) - bulge - grain, most + grain])
    }
}

/// Where a piece of an edge lies.
enum Lies {
    Off,
    Swept,
    Open,
}

/// What a moved face goes over.
#[derive(Debug, Clone, Copy)]
pub(super) enum Way {
    /// The heights from one to another over the face as it is.
    Heights { height: Height, from: f64, to: f64 },
    /// What lies between its plane and the one it is turned to, by less than a right angle.
    Between([Height; 2]),
}

impl Beside {
    /// Nothing yet, along `along`.
    pub(super) fn along(along: Vec3) -> Self {
        Self {
            along,
            from: f64::INFINITY,
            to: f64::NEG_INFINITY,
        }
    }

    pub(super) fn add(&mut self, p: Point3) {
        let at = p.to_vec().dot(self.along);
        self.from = self.from.min(at);
        self.to = self.to.max(at);
    }

    /// Adds the whole circle of which `hull` is an arc, in a flat neighbour that looks along `own`. False, and nothing added, where no
    /// circle is told, or the plane at the height `at` may miss it: then it has no corner with it, and the new edge ends elsewhere.
    pub(super) fn add_arc(
        &mut self,
        hull: &Hull,
        (height, at): (Height, f64),
        own: Vec3,
        zone: f64,
    ) -> bool {
        let Some(Round {
            middle,
            radius,
            off,
        }) = circle(hull)
        else {
            return false;
        };
        // Over the neighbour a height changes by `slope` at most.
        let slope = own.cross(height.axis).length();
        if (height.value(middle) - at).abs() > (radius - off - zone) * slope {
            return false;
        }
        self.add(middle + self.along * (radius + off));
        self.add(middle - self.along * (radius + off));
        true
    }

    /// Whether the curve with the control points `hull` lies beside it by more than `off`, all on one side.
    pub(super) fn clears(&self, hull: &Hull, off: f64) -> bool {
        let at = |h: &[f64; 4]| {
            Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
                .to_vec()
                .dot(self.along)
        };
        hull.iter().all(|h| h[3] > 0.)
            && (hull.iter().all(|h| at(h) < self.from - off)
                || hull.iter().all(|h| at(h) > self.to + off))
    }
}

/// What moved pieces of one face sweep, and the faces that move along.
pub(super) struct Sweep<'a> {
    way: Way,
    zone: f64,
    /// The moved pieces and their corners.
    faces: &'a BTreeSet<FaceId>,
    ends: Rc<BTreeSet<VertexId>>,
    /// The faces beside them that are passed whole and count with them, and their corners.
    rims: BTreeSet<FaceId>,
    rim_ends: BTreeSet<VertexId>,
    /// How far each moved face goes at most; `None` for one that turns or isn't told.
    travels: &'a BTreeMap<FaceId, Option<f64>>,
}

/// `surface`, that of `face` or one with its parameters: as it is, or for a spline the plane or round surface that it is proved to
/// be within the resolution over the face's box.
fn known<'s>(
    body: &Brep,
    face: scx_brep::Face<'_>,
    surface: &'s Surface,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Cow<'s, Surface>>, LocalError> {
    if !matches!(surface, Surface::Nurbs(_)) {
        return Ok(Some(Cow::Borrowed(surface)));
    }
    let Some(within) = Accuracy::new(Length::from_mm(zone)) else {
        return Ok(None);
    };
    meter.spend(1)?;
    let over = match scx_bodyq::face_surface(body, face.id()).and_then(|s| s.box_read()) {
        Ok(over) => over,
        Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
        Err(_) => return Ok(None),
    };
    let kinds = RecognizeKinds::All;
    let read =
        scx_surface::recognize_kinds(surface, &over, within, kinds, meter.budget, meter.stop)
            .map_err(|e| BodyqError::of_surface(e, face.id()));
    match read {
        // What may be owed is of the side alone, and the side is asked of the body.
        Ok(Some(r)) => Ok(Some(Cow::Owned(r.surface))),
        Ok(None) | Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(None),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(e) => Err(crate::LocalDefect::Query(e).into()),
    }
}

/// `goes`, a spline to go onto read as [`known`].
pub(super) fn told<'g>(
    body: &Brep,
    face: scx_brep::Face<'_>,
    goes: &'g Goes,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Cow<'g, Goes>, LocalError> {
    let Goes::Onto(surface @ Surface::Nurbs(_)) = goes else {
        return Ok(Cow::Borrowed(goes));
    };
    let read = known(body, face, surface, zone, meter)?;
    Ok(read.map_or(Cow::Borrowed(goes), |s| {
        Cow::Owned(Goes::Onto(s.into_owned()))
    }))
}

/// How far what is swept of a flat neighbour reaches along the moved edge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Beside {
    along: Vec3,
    from: f64,
    to: f64,
}

/// A circle told by an arc of it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Round {
    pub(super) middle: Point3,
    pub(super) radius: f64,
    /// How far off both may be together: every circle whose arc has its corners and weight to the rounding of those
    /// given, and every conic of such an arc run on, reaches in any direction to `radius` from `middle`, give or take this.
    pub(super) off: f64,
}

/// The circle of which `hull` is an arc; `None` for another curve, and for an arc too shallow to tell its circle. The arc of a circle over twice the angle `a` is the
/// rational curve of degree 2 whose two legs are alike, at `a` to the chord, with the middle weight `cos a`. Taken for one only where both hold to
/// the rounding of its corners: a weight a hair off bends it out past the circle, by a part of its radius that no resolution knows.
pub(super) fn circle(hull: &Hull) -> Option<Round> {
    let &[[ax, ay, az, u], [bx, by, bz, v], [cx, cy, cz, w]] = hull.as_slice() else {
        return None;
    };
    // Two weights far below one have a product that holds few digits of it, or none.
    let product = u * w;
    if u <= 0. || v <= 0. || w <= 0. || ![u, v, w, product].iter().all(|x| x.is_normal()) {
        return None;
    }
    let weight = v / product.sqrt();
    let p = Point3::new(ax / u, ay / u, az / u);
    let top = Point3::new(bx / v, by / v, bz / v);
    let q = Point3::new(cx / w, cy / w, cz / w);
    let (first, second) = ((top - p).length(), (q - top).length());
    let middle = p + (q - p) * 0.5;
    let high = (middle - top).length();
    let cos = 0.5 * (q - p).length() / first;
    let far = [p, top, q]
        .iter()
        .fold(0.0_f64, |far, c| far.max((*c - Point3::ORIGIN).length()));
    let round = ROUND * far;
    // Off by `d` in the weight, no point of it lies farther from the circle than a quarter of a leg by `d / cos`.
    let arc = (first - second).abs() <= round && (weight - cos).abs() * first <= round * cos;
    // From the corner of the legs the middle of the circle is as far as a leg over the sine.
    let sin = high / first;
    if !arc || sin <= 1e-9 {
        return None;
    }
    let radius = first * cos / sin;
    // Each corner may be off by `round`, so half the chord by that and the height of the corner over the chord by twice
    // that. The conic over the half chord `c` with its corner at the height `h` and the middle weight `w` has its middle
    // `h w^2 / (1 - w^2)` under the chord, and half axes `c / sqrt(1 - w^2)` and `h w / (1 - w^2)`. Both grow with all three.
    // These are lengths of the vectors `C / sqrt(1 - w^2)` and `H w / (1 - w^2)`, `C` half the chord and `H` from its middle to the
    // corner. With legs that differ the two are not square to each other: `4 C.H` is the difference of the legs' squares. The
    // part of `H` along `C` shifts the second one by no more than `shear`. The legs differ by `round` at most, and by four more as
    // their ends may be off.
    let turn = 4. * round / first;
    let (low, top_weight) = (weight.min(cos) - turn, weight.max(cos) + turn);
    let (flat, steep) = (1. - top_weight * top_weight, 1. - low * low);
    if flat <= 0. || low <= 0. || high <= 2. * round {
        return None;
    }
    let chord = first * cos;
    let (short, tall) = (high - 2. * round, high + 2. * round);
    let under = [
        short * low * low / steep,
        tall * top_weight * top_weight / flat,
    ];
    let least = (((chord - round).max(0.)) / steep.sqrt()).min(short * low / steep);
    let most = ((chord + round) / flat.sqrt()).max(tall * top_weight / flat);
    let apart = 5. * round;
    let shear = apart * (2. * first + apart) / (4. * chord) * top_weight / flat;
    // The way from the chord to the middle turns by twice what its ends are off over its length.
    let off = round
        + (under[1] - under[0])
        + under[1] * (4. * round / high)
        + (most - least)
        + shear
        + ROUND * (far + under[1] + most);
    off.is_finite().then(|| Round {
        middle: top + (middle - top) * (first / sin / high),
        radius,
        off,
    })
}

/// The rounding of a corner of an arc, as a part of how far it lies from the origin.
const ROUND: f64 = 64. * f64::EPSILON;

/// How far `goes` takes a face at most, `flat` its plane where it is flat.
pub(super) fn travel(goes: &Goes, flat: Option<Flat>) -> Option<f64> {
    match goes {
        Goes::Out(d) => Some(d.abs()),
        Goes::By(v) => Some(v.length()),
        Goes::Onto(_) | Goes::Somewhere => {
            let (at, out) = flat?;
            let to = goes.plane((at, out))?;
            (out.cross(to.1).length() <= super::EFF_ZERO_RAD).then(|| (to.0 - at).dot(out).abs())
        }
    }
}

impl Way {
    /// Whether it goes nowhere, or by no more than the resolution.
    pub(super) fn stays(&self, zone: f64) -> bool {
        matches!(self, Self::Heights { from, to, .. } if to - from <= zone)
    }

    /// That of a flat face to `to`, level with it; `None` where it turns by a right angle or more.
    pub(super) fn flat((at, out): Flat, to: Flat) -> Option<Self> {
        let height = |(at, axis): Flat| Height {
            kind: Kind::Flat,
            at,
            axis,
            base: 0.,
        };
        if out.cross(to.1).length() <= super::EFF_ZERO_RAD {
            let d = (to.0 - at).dot(out);
            let (from, to) = (d.min(0.), d.max(0.));
            let height = height((at, out));
            return Some(Self::Heights { height, from, to });
        }
        (out.dot(to.1) > 0.).then(|| Self::Between([height((at, out)), height(to)]))
    }

    /// That of a flat face that `goes` turns. A turn past a right angle isn't told from one short of it by the planes alone, but by
    /// the sides of the surfaces.
    pub(super) fn turned(
        body: &Brep,
        face: scx_brep::Face<'_>,
        flat: Flat,
        goes: &Goes,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let was = known(body, face, face.surface(), zone, meter)?;
        if let (Some(Surface::Plane(p)), Goes::Onto(Surface::Plane(q))) = (was.as_deref(), goes)
            && p.frame().z().as_vec().dot(q.frame().z().as_vec()) > 0.
        {
            return Ok(goes.plane(flat).and_then(|to| Self::flat(flat, to)));
        }
        Ok(None)
    }

    /// That of the round `face`, a spline read as the surface it is proved to be; `None` for another surface or another move.
    pub(super) fn round(
        body: &Brep,
        face: scx_brep::Face<'_>,
        goes: &Goes,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let known = known(body, face, face.surface(), zone, meter)?;
        let height = known.as_deref().and_then(Height::of);
        let Some(height) = height.filter(|h| !matches!(h.kind, Kind::Flat)) else {
            return Ok(None);
        };
        // On which side the material is, asked where the normal is told.
        let mut out = None;
        for u in face.uses() {
            meter.spend(1)?;
            let p = u.start().point();
            // The far side of a cone past its tip has another height.
            if height.value(p).abs() > zone * 2. {
                return Ok(None);
            }
            if out.is_none()
                && let Some(n) = meter.normal(body, face.id(), p)?
            {
                let step = (height.base.abs() * 1e-3).max(zone);
                let up = height.value(p + n * step) - height.value(p - n * step);
                out = (up.abs() > step).then(|| up.signum());
            }
        }
        let Some(out) = out else { return Ok(None) };
        let (from, to) = match goes {
            Goes::Out(d) => ((out * d).min(0.), (out * d).max(0.)),
            Goes::By(v) => {
                let by = match height.kind {
                    Kind::Turned { sin: 0., .. } => *v - height.axis * v.dot(height.axis),
                    _ => *v,
                };
                (-by.length(), by.length())
            }
            Goes::Onto(surface) => {
                let Some(target) = Height::of(surface) else {
                    return Ok(None);
                };
                if let Some(d) = height.to_level(target, zone) {
                    (d.min(0.), d.max(0.))
                } else if let Some(by) = height.shift(&target) {
                    (-by, by)
                } else {
                    return Ok(None);
                }
            }
            Goes::Somewhere => return Ok(None),
        };
        Ok(Some(Self::Heights { height, from, to }))
    }

    /// Whether `other` is that of a piece of the same face that goes the same way.
    pub(super) fn one_with(&self, other: &Self, zone: f64) -> bool {
        match (self, other) {
            (
                Self::Heights { height, from, to },
                Self::Heights {
                    height: h,
                    from: f,
                    to: t,
                },
            ) => {
                height.to_level(*h, zone).is_some_and(|d| d.abs() <= zone)
                    && (from - f).abs() <= zone
                    && (to - t).abs() <= zone
            }
            (Self::Between(a), Self::Between(b)) => (a.iter().zip(b))
                .all(|(a, b)| super::one_plane((a.at, a.axis), (b.at, b.axis), zone)),
            _ => false,
        }
    }
}

impl<'a> Sweep<'a> {
    /// That of the moved pieces `faces`, which go `way`.
    pub(super) fn of(
        body: &Brep,
        way: Way,
        faces: &'a BTreeSet<FaceId>,
        travels: &'a BTreeMap<FaceId, Option<f64>>,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let mut ends = BTreeSet::new();
        for u in (faces.iter().filter_map(|&g| body.face(g))).flat_map(scx_brep::Face::uses) {
            meter.spend(1)?;
            ends.extend([u.start().id(), u.end().id()]);
        }
        Ok(Self {
            way,
            zone: body.resolution().zone().mm(),
            faces,
            ends: Rc::new(ends),
            rims: BTreeSet::new(),
            rim_ends: BTreeSet::new(),
            travels,
        })
    }

    /// Whether nothing is swept.
    pub(super) fn stays(&self) -> bool {
        self.way.stays(self.zone)
    }

    /// Whether the neighbour `f` surely has no end in what is swept: each edge of its own stays off it, or runs from the moved
    /// face out of it and stays out, or out of it and back. One that moves too may lie as far off as that goes.
    pub(super) fn clears(
        &self,
        body: &Brep,
        f: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let beside = match body.face(f) {
            Some(face) => self.beside(face, meter)?,
            None => None,
        };
        for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            meter.spend(1)?;
            let e = u.edge();
            if self.on(e) {
                continue;
            }
            let mut more = Some(0_f64);
            for x in e.fins() {
                if let Some(&by) = self.travels.get(&x.face) {
                    more = more.zip(by).map(|(a, b)| a.max(b));
                }
            }
            let Some(more) = more else { return Ok(false) };
            if !self.edge(e, beside, more, meter)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How far what is swept of the neighbour `face` reaches along the moved edge (module notes); `None` where that isn't told: for a
    /// round moved face or a neighbour that is not flat, and beside a side that moves too, runs along the moved plane, or is a curve other
    /// than an arc.
    fn beside(
        &self,
        face: scx_brep::Face<'_>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Beside>, LocalError> {
        // The planes between which it sweeps, each by its height and how high over it.
        let planes = match self.way {
            Way::Heights { height, from, to } => [(height, from), (height, to)],
            Way::Between([p, q]) => [(p, 0.), (q, 0.)],
        };
        if !planes.iter().all(|(h, _)| matches!(h.kind, Kind::Flat)) {
            return Ok(None);
        }
        let Some((_, own, _)) = meter.flat(face)? else {
            return Ok(None);
        };
        let Some(along) = own.cross(planes[0].0.axis).normalized() else {
            return Ok(None);
        };
        let mut reach = Beside::along(along.as_vec());
        for u in face.uses() {
            meter.spend(1)?;
            let e = u.edge();
            let [p, q] = [e.start(), e.end()].map(scx_brep::Vertex::point);
            if self.on(e) {
                if !super::straight(e) {
                    return Ok(None);
                }
                reach.add(p);
                reach.add(q);
                continue;
            }
            if ![e.start(), e.end()].iter().any(|v| self.ends_at(v.id())) {
                continue;
            }
            if e.fins().any(|x| self.travels.contains_key(&x.face)) {
                return Ok(None);
            }
            reach.add(p);
            reach.add(q);
            if super::straight(e) {
                for (height, at) in planes {
                    let (a, b) = (height.value(p) - at, height.value(q) - at);
                    if (b - a).abs() <= super::EFF_ZERO_RAD * (q - p).length() {
                        return Ok(None);
                    }
                    reach.add(p + (q - p) * (a / (a - b)));
                }
                continue;
            }
            let Some(hulls) = Self::hulls(e, meter)? else {
                return Ok(None);
            };
            for hull in &hulls {
                // The first plane holds the edge that is there.
                let [_, last] = planes;
                let (height, at) = match self.way {
                    Way::Heights { from, to, .. } if to <= -from => planes[0],
                    _ => last,
                };
                if !reach.add_arc(hull, (height, at), own, self.zone) {
                    return Ok(None);
                }
            }
        }
        Ok((reach.from <= reach.to).then_some(reach))
    }

    /// Whether `walls`, the faces round a hole in the moved face, close by themselves short of where that one goes, with no other face past
    /// them: a dimple in it, or a dome on it. Their surfaces run on meet there, so nothing stays. None of them moves.
    pub(super) fn holds(
        &self,
        body: &Brep,
        walls: impl IntoIterator<Item = FaceId>,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let walls: BTreeSet<FaceId> = walls.into_iter().collect();
        for &f in &walls {
            let Some(face) = body.face(f).filter(|_| !self.travels.contains_key(&f)) else {
                return Ok(false);
            };
            for u in face.uses() {
                meter.spend(1)?;
                let e = u.edge();
                if self.on(e) {
                    continue;
                }
                if !self.passes(e, -self.zone, meter)? || e.fins().any(|x| !walls.contains(&x.face))
                {
                    return Ok(false);
                }
            }
            // One that bulges may stand out past its edges.
            if meter.flat(face)?.is_none() {
                let Some(held) = face.surface_box() else {
                    return Ok(false);
                };
                let of = |p: Point3| [p.x, p.y, p.z, 1.];
                if !self.short(
                    &held.corners().iter().copied().map(of).collect(),
                    -self.zone,
                ) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether `e` is of a moved piece, or of a rim that counts with it.
    fn on(&self, e: Edge<'_>) -> bool {
        e.fins()
            .any(|x| self.faces.contains(&x.face) || self.rims.contains(&x.face))
    }

    /// Whether `v` is a corner of one.
    fn ends_at(&self, v: VertexId) -> bool {
        self.ends.contains(&v) || self.rim_ends.contains(&v)
    }

    fn lies(&self, hull: &Hull, more: f64) -> Lies {
        let off = self.zone + more;
        match self.way {
            Way::Heights { height, from, to } => match height.over(hull) {
                Some([least, _]) if least > to + off => Lies::Off,
                Some([_, most]) if most < from - off => Lies::Off,
                Some([least, most]) if least >= from - off && most <= to + off => Lies::Swept,
                _ => Lies::Open,
            },
            Way::Between([p, q]) => {
                let Some(([a, b], [c, d])) = p.over(hull).zip(q.over(hull)) else {
                    return Lies::Open;
                };
                if (a > off && c > off) || (b < -off && d < -off) {
                    Lies::Off
                } else if (a >= -off && d <= off) || (b <= off && c >= -off) {
                    Lies::Swept
                } else {
                    Lies::Open
                }
            }
        }
    }

    /// Whether all of `hull` lies over what is swept, no farther on than where the moved face goes and `over`.
    fn short(&self, hull: &Hull, over: f64) -> bool {
        let Way::Heights { height, from, to } = self.way else {
            return false;
        };
        let zone = self.zone;
        let (from, to) = if to > -from {
            (from - zone, to + over)
        } else {
            (from - over, to + zone)
        };
        (height.over(hull)).is_some_and(|[least, most]| least > from && most < to)
    }

    /// The edge `e` in pieces, from its start on; `None` where it has no such form.
    fn hulls(e: Edge<'_>, meter: &mut Meter<'_>) -> Result<Option<Vec<Hull>>, LocalError> {
        let of = |p: Point3| [p.x, p.y, p.z, 1.];
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(Some(vec![vec![of(e.start().point())]]));
        };
        if super::straight(e) {
            return Ok(Some(vec![vec![of(e.start().point()), of(e.end().point())]]));
        }
        if let scx_curve::Curve::Nurbs(n) = curve {
            meter.spend(n.points().len())?;
        }
        let Ok(form) = curve.nurbs_form(*interval) else {
            return Ok(None);
        };
        let weighted = |span: Vec<([f64; 3], f64)>| {
            span.into_iter()
                .map(|([x, y, z], w)| [x, y, z, w])
                .collect()
        };
        let spans = bezier_spans_paid(&form.curve, &mut |n| meter.spend(n))?;
        Ok(spans.map(|all| all.into_iter().map(weighted).collect()))
    }

    /// Whether all of `e` is passed ([`Sweep::short`]).
    fn passes(&self, e: Edge<'_>, over: f64, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
        let Some(mut hulls) = Self::hulls(e, meter)? else {
            return Ok(false);
        };
        for _ in 0..PIECES {
            let Some(hull) = hulls.pop() else {
                return Ok(true);
            };
            meter.spend(hull.len())?;
            if self.short(&hull, over) {
                continue;
            }
            // The bounds of a straight edge are exact.
            if hull.len() < 3 || self.ends_meet(&hull) {
                return Ok(false);
            }
            let Ok((first, second)) = split(&hull, 0.5) else {
                return Ok(false);
            };
            hulls.extend([second, first]);
        }
        Ok(false)
    }

    /// Whether the ends of a piece are no farther apart than the resolution.
    fn ends_meet(&self, hull: &Hull) -> bool {
        let at = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        let ends = hull.first().zip(hull.last());
        ends.is_some_and(|(p, q)| (at(p) - at(q)).length() <= self.zone)
    }

    /// Whether `e` has no end in what is swept ([`Sweep::clears`]).
    fn edge(
        &self,
        e: Edge<'_>,
        beside: Option<Beside>,
        more: f64,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let held = [e.start(), e.end()].map(|v| self.ends_at(v.id()));
        let Some(mut hulls) = Self::hulls(e, meter)? else {
            return Ok(false);
        };
        // From the moved face on, the next piece last.
        if held == [false, true] {
            for h in &mut hulls {
                h.reverse();
            }
        } else {
            hulls.reverse();
        }
        // Over what is swept it may be as it leaves the moved face, and as it comes back to it.
        let mut leaves = held != [false, false];
        let mut comes = held == [true, true];
        let mut within = leaves;
        for _ in 0..PIECES {
            let Some(hull) = hulls.pop() else {
                return Ok(!leaves && within == (held == [true, true]));
            };
            meter.spend(hull.len())?;
            let lies = match beside {
                // One that begins at the moved face is a side of what is swept.
                Some(b) if held == [false, false] && b.clears(&hull, self.zone + more) => Lies::Off,
                _ => self.lies(&hull, more),
            };
            let swept = match lies {
                Lies::Off => {
                    // Off again after it came back.
                    if !leaves && within {
                        return Ok(false);
                    }
                    (leaves, within) = (false, false);
                    continue;
                }
                Lies::Swept => true,
                Lies::Open => self.ends_meet(&hull),
            };
            if !swept {
                let Ok((first, second)) = split(&hull, 0.5) else {
                    return Ok(false);
                };
                hulls.extend([second, first]);
            } else if !within {
                if !comes {
                    return Ok(false);
                }
                (comes, within) = (false, true);
            }
        }
        Ok(false)
    }
}
