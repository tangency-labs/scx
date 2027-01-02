// Written for solidcorex. Apache-2.0.
//! Tilt the end of a straight extrusion. Clip each base edge against the
//! plane, project its surviving intervals onto the moving end, then link
//! the free vertices in order along the intersection of the end planes.
use super::{
    Affine, BTreeSet, Brep, Cx, Done, FaceId, LocalError, LocalRefusal, MoveUnsupported, Moved,
    Point3, Report, Surface, Vec3, out_side,
};
use scx_brep::EdgeShape;
use scx_brep::op::{Closure, Mm, Removal, Removed, UsedUp, Warning, WarningKind};
use scx_brep::{Entity, Vertex};
use scx_curve::{Circle, Curve};
use scx_num::expansion::{difference3, dot3, vec3};
use scx_num::interval::Ivl;
use scx_num::{budget::Budget, fmath};

mod boss;

struct Plan {
    /// The one foot and its prism's edges when the prism stands on a plate.
    boss: Option<boss::Boss>,
    fixed: FaceId,
    axis: Vec3,
    normal: Vec3,
    point: Point3,
    /// The corners of the fixed end taken as on the plane; `None` where every one within the
    /// resolution is.
    on: BTreeSet<VertexId>,
    /// How the plane cuts each arc of the fixed end.
    arcs: BTreeMap<EdgeId, ArcCut>,
    /// The farthest a corner taken onto the plane may stand off it.
    snapped: f64,
    /// Whether one of them is off it at all: what is left out there is recorded.
    thin: bool,
}

/// What is done where the plane passes a corner of a straight-sided section closely.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Near {
    /// Its caller has another way of cutting there.
    Left,
    /// The corner is on the plane where what is left beside it is thinner than the resolution
    /// ([`Level::corner`]). The rulings run along the axis: an end that slants already is no
    /// square section, so its way is the other end's, away from it.
    Taken(Vec3),
    /// The fixed end is the inner loop reached down the picked top's walls. An oblique cut may
    /// take one wall where the caller asks to stop at the plate.
    Boss {
        deck: FaceId,
        foot: usize,
        allow_askew: bool,
    },
}

/// The plane asked for, over the fixed end of a prism.
struct Level {
    point: Point3,
    normal: Vec3,
    /// How far down the normal one mm of a ruling goes.
    cos: Ivl,
    zone: f64,
}

/// Where a corner of the fixed end stands to a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Corner {
    /// Under it, with more than the resolution left on every side.
    Under,
    /// Past it, cut off by more than the resolution.
    Past,
    /// On it: `off` bounds how far it stands from it, and `thin` says that this is not zero, so that
    /// something is left out.
    On { off: f64, thin: bool },
    /// Neither is proved, or no edge through it would lie on the plane.
    Open,
}

/// How far `p` is past the plane through `o` square to the unit `n`: the exact sum of the exact
/// products of the stored numbers, rounded outward once. Its sign is that of the sum, and it is
/// `[0, 0]` for a zero alone; how far off `o` is along the plane is no part of it.
pub(super) fn past(o: Point3, n: Vec3, p: Point3) -> Ivl {
    dot3(&difference3(p, o), &vec3(n)).enclosure()
}

fn between(a: Point3, b: Point3) -> [Ivl; 3] {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(a, b))
}

fn length([x, y, z]: [Ivl; 3]) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

impl Level {
    /// How far past the plane `p` is.
    fn off(&self, p: Point3) -> Ivl {
        past(self.point, self.normal, p)
    }

    /// How much of the ruling at a corner `gap` off the plane is left.
    fn ruling(&self, gap: Ivl) -> Ivl {
        Ivl::new(gap.mig(), gap.mag()) / self.cos
    }

    /// Where the corner `at` between the straight sides to the corners `beside` stands.
    ///
    /// A corner under the plane is on it where its ruling, the piece of a side the plane leaves
    /// there or the width of the wall between the two is thinner than the resolution; one past
    /// it where the cut across its tip is. Each has to be proved thinner: what is exactly the
    /// resolution stays, and as the full check does not accept it yet it is [`Corner::Open`]. Only a
    /// corner exactly on the plane is on it with nothing left out.
    fn corner(&self, at: Point3, beside: [Point3; 2]) -> Corner {
        let gap = self.off(at);
        if gap.mag() == 0. {
            return Corner::On {
                off: 0.,
                thin: false,
            };
        }
        // The share of the side to the corner beside this one that lies on this one's side.
        let shares = beside.map(|far| {
            let other = self.off(far);
            let across = (gap.lo > 0. && other.hi < 0.) || (gap.hi < 0. && other.lo > 0.);
            across.then(|| (between(far, at), gap / (gap - other)))
        });
        // The measured places are rounded to their coordinates. This only widens what is open.
        let reach = [at.x, at.y, at.z]
            .into_iter()
            .fold(1., |m: f64, x| m.max(x.abs()));
        let kept = self.zone + 64. * f64::EPSILON * reach;
        let (mut thin, mut open) = (false, false);
        let mut read = |size: Ivl| {
            thin |= size.hi < self.zone;
            open |= size.hi >= self.zone && size.lo <= kept || !size.is_finite();
        };
        if gap.lo > 0. {
            if let [Some((a, s)), Some((b, t))] = shares {
                let ([ax, ay, az], [bx, by, bz]) = (a, b);
                read(length([ax * s - bx * t, ay * s - by * t, az * s - bz * t]));
            }
        } else {
            let ruling = self.ruling(gap);
            read(ruling);
            for (side, share) in shares.into_iter().flatten() {
                let along = length(side) * share;
                read(along);
                read(ruling * along / (ruling.square() + along.square()).sqrt());
            }
        }
        if thin && gap.mag() <= 0.5 * self.zone {
            Corner::On {
                off: gap.mag(),
                thin: true,
            }
        } else if thin || open {
            Corner::Open
        } else if gap.lo > 0. {
            Corner::Past
        } else if gap.hi < 0. {
            Corner::Under
        } else {
            Corner::Open
        }
    }
}

/// How the plane cuts an arc of the fixed end: read once, before anything is built, and all the
/// clip goes by.
#[derive(Debug, Clone, PartialEq)]
struct ArcCut {
    /// The parts under the plane.
    pieces: Vec<Extent1d>,
    /// The two parts meet in the one place where the arc touches the plane.
    tip: bool,
    /// That place is where a whole circle starts and ends, so that it is parted across from it.
    seam: bool,
}

/// The highest or the lowest place of an arc, over the plane.
struct Peak {
    off: Ivl,
    at: Place,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Place {
    /// Outside the arc.
    Away,
    /// Where it starts or ends, to the rounding of its own parameter.
    End,
    In(f64),
}

/// An arc against the plane, with nothing of how far along it the plane's own point lies.
struct Bow {
    high: Peak,
    low: Peak,
    /// Half of how far its whole circle rises.
    span: Ivl,
    /// The parameter of the highest place, before it is brought into the arc's own turn.
    top: f64,
}

/// How far a corner or a tip may be moved where an arc is beside it, in resolutions.
const CLOSE: f64 = 1. / 1024.;

impl Level {
    fn bow(&self, c: &Circle, iv: Extent1d) -> Bow {
        let f = c.frame();
        let along = |v: Vec3| past(Point3::ORIGIN, self.normal, Point3::ORIGIN + v);
        let x = along(f.x().as_vec());
        let y = along(f.y().as_vec()) * Ivl::from(c.sense().sign());
        let span = (x.square() + y.square()).sqrt() * Ivl::from(c.radius().mm());
        let mid = self.off(f.origin());
        let top = fmath::atan2(y.mid(), x.mid());
        let place = |p: f64| {
            let turn = core::f64::consts::TAU;
            let on = (p - iv.min()).rem_euclid(turn);
            let t = iv.min() + on;
            let near = on.min(turn - on).min((iv.max() - t).abs());
            if near <= 64. * f64::EPSILON * turn {
                Place::End
            } else if t < iv.max() {
                Place::In(t)
            } else {
                Place::Away
            }
        };
        Bow {
            high: Peak {
                off: mid + span,
                at: place(top),
            },
            low: Peak {
                off: mid - span,
                at: place(top + core::f64::consts::PI),
            },
            span,
            top,
        }
    }

    /// Whether the plane only touches the arc at its highest place, `off` over it: exactly, or
    /// with what is left out there proved thin. Under the plane that is the ruling; past it also
    /// the whole chord the plane cuts off.
    fn touches(&self, c: &Circle, span: Ivl, off: Ivl) -> bool {
        let r = Ivl::from(c.radius().mm());
        let half = (Ivl::from(2.) * r * r * Ivl::from(off.mag()) / span).sqrt();
        self.ruling(off).hi <= CLOSE * self.zone && (off.hi <= 0. || 2.5 * half.hi < self.zone)
    }

    /// How the plane cuts the arc `c` over `iv`, whose ends stand at `ends`; with how far a place
    /// taken onto the plane stands off it. `None` where a part of it is too near the plane to
    /// tell, or too thin.
    fn arc(&self, c: &Circle, iv: Extent1d, ends: [Corner; 2]) -> Option<(ArcCut, Ivl)> {
        let none = Ivl::from(0.);
        let bow = self.bow(c, iv);
        let close = |off: Ivl| off.mig() <= self.zone;
        let at = |t: f64| self.off(c.point(t));
        let whole = iv.length() == core::f64::consts::TAU;
        if matches!(bow.low.at, Place::In(_)) && close(bow.low.off) {
            return None;
        }
        let r = c.radius().mm();
        let from_ends = |t: f64| (t - iv.min()).min(iv.max() - t) * r;
        let part = |a: f64, b: f64| Extent1d::new(a, b);
        if close(bow.high.off) && (whole || matches!(bow.high.at, Place::In(_))) {
            if !self.touches(c, bow.span, bow.high.off) {
                return None;
            }
            // An enclosure that holds zero is a touch; what is outside it is recorded.
            let off = if bow.high.off.mig() == 0. {
                none
            } else {
                bow.high.off
            };
            return match bow.high.at {
                Place::In(t)
                    if from_ends(t) > self.zone
                        && ends == [Corner::Under; 2]
                        && [iv.min(), iv.max()].iter().all(|&e| at(e).hi < -self.zone) =>
                {
                    let pieces = vec![part(iv.min(), t)?, part(t, iv.max())?];
                    Some((
                        ArcCut {
                            pieces,
                            tip: true,
                            seam: false,
                        },
                        off,
                    ))
                }
                Place::End
                    if whole
                        && ends.iter().all(|e| matches!(e, Corner::On { .. }))
                        && at(iv.mid()).hi < -self.zone =>
                {
                    let pieces = vec![part(iv.min(), iv.mid())?, part(iv.mid(), iv.max())?];
                    Some((
                        ArcCut {
                            pieces,
                            tip: true,
                            seam: true,
                        },
                        off,
                    ))
                }
                _ => None,
            };
        }
        let mut knots = vec![iv.min()];
        if bow.high.off.lo > 0. && bow.low.off.hi < 0. {
            let mid = self.off(c.frame().origin()).mid();
            let half = fmath::acos((-mid / bow.span.mid()).clamp(-1., 1.));
            for p in [bow.top - half, bow.top + half] {
                let t = iv.min() + (p - iv.min()).rem_euclid(core::f64::consts::TAU);
                let on = t - iv.min();
                // A crossing at a corner on the plane is that corner's.
                let here = [
                    on.min(core::f64::consts::TAU - on) * r <= self.zone,
                    (t - iv.max()).abs() * r <= self.zone,
                ];
                if here.contains(&true) {
                    let on = here
                        .iter()
                        .zip(&ends)
                        .any(|(&h, e)| h && matches!(e, Corner::On { .. }));
                    if !on {
                        return None;
                    }
                } else if t < iv.max() {
                    knots.push(t);
                }
            }
        }
        knots.push(iv.max());
        knots.sort_by(f64::total_cmp);
        let mut pieces = Vec::new();
        let mut kept = Vec::new();
        for &[a, b] in knots.array_windows::<2>() {
            let v = part(a, b)?;
            let off = at(v.mid());
            if close(off) {
                return None;
            }
            kept.push(off.hi < 0.);
            if off.hi < 0. {
                pieces.push(v);
            }
        }
        let agree = |k: Option<&bool>, e: Corner| match e {
            Corner::Under => k == Some(&true),
            Corner::Past => k == Some(&false),
            Corner::On { .. } => true,
            Corner::Open => false,
        };
        let [first, last] = ends;
        (agree(kept.first(), first) && agree(kept.last(), last)).then_some((
            ArcCut {
                pieces,
                tip: false,
                seam: false,
            },
            none,
        ))
    }

    /// How far from the corner of `u` where it starts (`first`) or ends the plane, `gap` under
    /// that corner, comes through it at most; `None` where it does not fall away steeply.
    fn reach(&self, u: scx_brep::Use<'_>, first: bool, gap: Ivl) -> Option<f64> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        match curve {
            Curve::Line(_) => {
                let (at, far) = if first {
                    (u.start().point(), u.end().point())
                } else {
                    (u.end().point(), u.start().point())
                };
                let other = self.off(far);
                (other.hi < 0.).then(|| (length(between(far, at)) * (gap / (gap - other))).hi)
            }
            Curve::Circle(c) => {
                let bow = self.bow(c, *interval);
                let starts = (u.record().sense == Sense::Forward) == first;
                let (t, way) = if starts {
                    (interval.min(), 1.)
                } else {
                    (interval.max(), -1.)
                };
                let r = c.radius().mm();
                let slope = -way * fmath::sin(t - bow.top) * bow.span.mid() / r;
                // Within twice the straight line's reach the arc bends back by less than half of
                // what it falls.
                let far = -2.5 * gap.hi / slope;
                (slope < 0.
                    && gap.hi < 0.25 * slope * slope * r
                    && far < 0.25 * interval.length() * r)
                    .then_some(far)
            }
            _ => None,
        }
    }

    /// Where the corner `u` starts at stands, with an arc beside it.
    fn beside_arc(&self, u: scx_brep::Use<'_>) -> Corner {
        let gap = self.off(u.start().point());
        let on = Corner::On {
            off: gap.mag(),
            thin: gap.mag() > 0.,
        };
        if gap.mag() == 0. {
            return on;
        }
        if self.ruling(gap).hi <= CLOSE * self.zone {
            if gap.hi < 0. {
                return on;
            }
            // A whole circle that starts where the plane touches it.
            if let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = u.edge().shape()
                && interval.length() == core::f64::consts::TAU
            {
                let bow = self.bow(c, *interval);
                if bow.high.at == Place::End && self.touches(c, bow.span, gap) {
                    return on;
                }
            }
            if let (Some(a), Some(b)) = (self.reach(u, true, gap), self.reach(u.prev(), false, gap))
                && a + b < self.zone
            {
                return on;
            }
        }
        if gap.mig() <= self.zone {
            Corner::Open
        } else if gap.lo > 0. {
            Corner::Past
        } else {
            Corner::Under
        }
    }
}

/// Every corner of the fixed end against the plane.
struct Corners {
    each: BTreeMap<VertexId, Corner>,
    on: BTreeSet<VertexId>,
    snapped: f64,
    thin: bool,
    /// Whether one is under the plane, and whether one is not.
    under: bool,
    met: bool,
}

/// The corners of the fixed end read ([`Level::corner`], [`Level::beside_arc`]); `None` where one is open.
/// Where only what is `left` of the end is asked for, one within the resolution of the plane is
/// open too, unless it is as good as on it.
fn corners_on<'a>(
    foot: impl Iterator<Item = scx_brep::Use<'a>>,
    level: &Level,
    left: bool,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Corners>, LocalError> {
    let mut read = Corners {
        each: BTreeMap::new(),
        on: BTreeSet::new(),
        snapped: 0.,
        thin: false,
        under: false,
        met: false,
    };
    let straight = |u: scx_brep::Use<'_>| {
        let shape = u.edge().shape();
        matches!(shape, EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Line(_)))
    };
    for u in foot {
        tick()?;
        let before = u.prev();
        let at = u.start().point();
        let corner = if straight(u) && straight(before) {
            level.corner(at, [before.start().point(), u.end().point()])
        } else {
            level.beside_arc(u)
        };
        let corner = match corner {
            Corner::On { off, .. } if !left || off <= CLOSE * level.zone => corner,
            _ if left && level.off(at).mig() <= level.zone => Corner::Open,
            _ => corner,
        };
        read.each.insert(u.start().id(), corner);
        match corner {
            Corner::Under => read.under = true,
            Corner::Past => read.met = true,
            Corner::On { off, thin } => {
                read.met = true;
                read.on.insert(u.start().id());
                read.snapped = read.snapped.max(off);
                read.thin |= thin;
            }
            Corner::Open => return Ok(None),
        }
    }
    Ok(Some(read))
}

fn plan(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    zone: f64,
    near: Near,
    mut tick: impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Plan>, LocalError> {
    let Some(top) = body.face(cap) else {
        return Ok(None);
    };
    let (Surface::Plane(p), Surface::Plane(q)) = (top.surface(), plane) else {
        return Ok(None);
    };
    let Some(sign) = out_side(body, cap)? else {
        return Ok(None);
    };
    let axis = match near {
        Near::Left => p.frame().z().as_vec() * sign,
        Near::Taken(axis) => axis,
        Near::Boss {
            deck,
            foot,
            allow_askew,
        } => {
            let Some(foot) = body.face(deck).and_then(|f| f.loops().nth(foot)) else {
                return Ok(None);
            };
            return boss::plan(body, top, foot, q, sign, zone, allow_askew, &mut tick);
        }
    };
    let normal = q.frame().z().as_vec() * sign;
    let point = q.frame().origin();
    let cos = normal.dot(axis);
    let sine = normal.cross(axis).length();
    if cos <= 1e-8
        || sine <= 1e-12
        || body.shells().len() != 2
        || body.regions().filter(|r| r.is_solid()).count() != 1
    {
        return Ok(None);
    }
    let mut fixed = None;
    let mut walls = BTreeSet::new();
    for f in body.faces().filter(|f| f.id() != cap) {
        tick()?;
        match f.surface() {
            Surface::Plane(r) if r.frame().z().as_vec().dot(axis).abs() < 1e-12 => {
                walls.insert(f.id());
            }
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(axis).length() < 1e-12 => {
                walls.insert(f.id());
            }
            Surface::Plane(r) if r.frame().z().as_vec().cross(axis).length() < 1e-12 => {
                if fixed.is_some()
                    || out_side(body, f.id())?
                        .is_none_or(|s| s * r.frame().z().as_vec().dot(axis) > 0.)
                {
                    return Ok(None);
                }
                fixed = Some((f, past(r.frame().origin(), axis, p.frame().origin()).mid()));
            }
            _ => return Ok(None),
        }
    }
    let Some((base, height)) = fixed else {
        return Ok(None);
    };
    let taken = near != Near::Left;
    if !taken && height <= zone {
        return Ok(None);
    }
    let level = Level {
        point,
        normal,
        cos: past(Point3::ORIGIN, normal, Point3::new(axis.x, axis.y, axis.z)),
        zone,
    };
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut bows = Vec::new();
    let mut lids = BTreeSet::new();
    for lid in [base, top] {
        let mut adj = BTreeSet::new();
        for u in lid.uses() {
            tick()?;
            let e = u.edge();
            lids.insert(e.id());
            let Some(wall) = wall_of(body, e.id(), lid.id()) else {
                return Ok(None);
            };
            tick()?;
            if !adj.insert(wall) {
                return Ok(None);
            }
            if lid.id() != base.id() {
                continue;
            }
            let ends = [e.start(), e.end()];
            let [a, b] = ends.map(|v| level.off(v.point()).mid());
            let (mut lo, mut hi) = (a.min(b), a.max(b));
            match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {}
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                } => {
                    let bow = level.bow(c, *interval);
                    if bow.low.at != Place::Away {
                        lo = bow.low.off.mid();
                    }
                    if bow.high.at != Place::Away {
                        hi = bow.high.off.mid();
                    }
                    bows.push((e.id(), c, *interval, ends.map(Vertex::id)));
                }
                _ => return Ok(None),
            }
            low = low.min(lo);
            high = high.max(hi);
        }
        if adj != walls {
            return Ok(None);
        }
    }
    let Some(mut read) = corners_on(base.uses(), &level, !taken, &mut tick)? else {
        return Ok(None);
    };
    if taken {
        if if bows.is_empty() {
            !read.under
        } else {
            low >= 0.
        } {
            return Err(super::MoveRefusal::NoSolid { faces: vec![cap] }.into());
        }
        if bows.is_empty() && !read.met {
            return Ok(None);
        }
    }
    // An arc's top on the plane beside a part that is cut is the replacement's, and in the direct
    // edit a corner there is the general split's.
    let mut contact = !taken && !read.on.is_empty();
    let mut arcs = BTreeMap::new();
    for (id, c, iv, ends) in bows {
        tick()?;
        let [Some(&a), Some(&b)] = ends.map(|v| read.each.get(&v)) else {
            return Ok(None);
        };
        let Some((cut, off)) = level.arc(c, iv, [a, b]) else {
            return Ok(None);
        };
        contact |= cut.tip;
        read.snapped = read.snapped.max(off.mag());
        read.thin |= off.mag() > 0.;
        arcs.insert(id, cut);
    }
    if (!taken || !arcs.is_empty()) && (low >= -zone || high < -zone || (contact && high > zone)) {
        return Ok(None);
    }
    for e in body.edges().filter(|e| !lids.contains(&e.id())) {
        tick()?;
        if (e.end().point() - e.start().point()).cross(axis).length() > zone {
            return Ok(None);
        }
    }

    Ok(Some(Plan {
        boss: None,
        fixed: base.id(),
        normal,
        point,
        axis,
        on: read.on,
        arcs,
        snapped: read.snapped,
        thin: read.thin,
    }))
}

use scx_brep::{Draft, EdgeGeom, EdgeId, Origin, VertexId, VertexRecord};
use scx_curve::Line;
use scx_num::{extent1d::Extent1d, frame::Sense};
use std::{cmp::Ordering, collections::BTreeMap};
type Path = Vec<(EdgeId, Sense)>;

fn vertex(d: &Draft, v: VertexId) -> Option<Point3> {
    Some(d.vertex(v)?.record().point)
}
fn link(d: &mut Draft, a: VertexId, b: VertexId) -> Option<EdgeId> {
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::through(vertex(d, a)?, vertex(d, b)?).ok()?),
        interval: Extent1d::new(0., 1.)?,
    };
    let e = d.add_edge(EdgeGeom::new(shape, [a, b])).ok()?;
    d.derive(e, Origin::Free).ok()?;
    Some(e)
}
fn paths(d: &Draft, uses: Path) -> Option<Vec<Path>> {
    let mut start = BTreeMap::new();
    for (e, s) in uses {
        if start
            .insert(d.edge(e)?.geometry().start(s), (e, s))
            .is_some()
        {
            return None;
        }
    }
    let mut out = vec![];
    while let Some((first, mut u)) = start.pop_first() {
        let mut p = vec![];
        loop {
            p.push(u);
            let end = d.edge(u.0)?.geometry().end(u.1);
            if end == first {
                break;
            }
            u = start.remove(&end)?;
        }
        out.push(p);
    }
    Some(out)
}
fn put(
    d: &mut Draft,
    e: EdgeId,
    shape: EdgeShape,
    ends: [VertexId; 2],
    extra: bool,
) -> Option<EdgeId> {
    if extra {
        let new = d.add_edge(EdgeGeom::new(shape, ends)).ok()?;
        d.derive(new, Origin::Edge(e)).ok()?;
        Some(new)
    } else {
        let g = d.edge_mut(e)?;
        g.shape = shape;
        g.ends = ends;
        Some(e)
    }
}
fn wall_of(body: &Brep, e: EdgeId, lid: FaceId) -> Option<FaceId> {
    body.edge(e)?.fins().find(|f| f.face != lid).map(|f| f.face)
}
struct Cut<'a> {
    n: Vec3,
    o: Point3,
    zone: f64,
    on: &'a BTreeSet<VertexId>,
    arcs: &'a BTreeMap<EdgeId, ArcCut>,
}
impl Cut<'_> {
    /// How far past the plane a point is, its sign that of the exact product.
    fn off(&self, p: Point3) -> f64 {
        past(self.o, self.n, p).mid()
    }
    /// The side of the plane a corner of the fixed end is on: under it, on it or past it.
    fn side(&self, v: Vertex<'_>) -> Ordering {
        if self.on.contains(&v.id()) {
            Ordering::Equal
        } else {
            self.off(v.point()).total_cmp(&0.)
        }
    }
    /// The parts of the side `e` of the fixed end under the plane.
    fn interval(&self, e: scx_brep::Edge<'_>) -> Option<Vec<Extent1d>> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        match curve {
            Curve::Line(l) => self.straight(l, *interval, [e.start(), e.end()]),
            Curve::Circle(_) => Some(self.arcs.get(&e.id())?.pieces.clone()),
            _ => None,
        }
    }
    fn straight(&self, l: &Line, iv: Extent1d, ends: [Vertex<'_>; 2]) -> Option<Vec<Extent1d>> {
        let sides = ends.map(|v| self.side(v));
        if !sides.contains(&Ordering::Less) {
            return Some(vec![]);
        }
        if !sides.contains(&Ordering::Greater) {
            return Some(vec![iv]);
        }
        let (a, b) = (iv.min(), iv.max());
        // Read at the corners, whose sides are known: far from the origin the line's own
        // ends round to the plane's other side.
        let [x, y] = ends.map(|v| self.off(v.point()));
        let share = x / (x - y);
        // The cut stays inside the side, where a number is left there, and only where the
        // line comes to the crossing at it.
        let (first, last) = (a.next_up(), b.next_down());
        if first > last {
            return None;
        }
        let t = (a + (b - a) * share).clamp(first, last);
        let [from, to] = ends.map(Vertex::point);
        if l.point(t).distance(from + (to - from) * share) > 0.5 * self.zone {
            return None;
        }
        let part = if x < 0. { [a, t] } else { [t, b] };
        Some(vec![Extent1d::new(part[0], part[1])?])
    }
}
fn direct(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    (pl, near): (&Plan, Near),
    pinched: &mut bool,
    cx: &Cx<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<(Brep, scx_brep::Changes, BTreeSet<FaceId>)> {
    let mut tips = BTreeSet::new();
    // The corner the clip makes where an arc touches the plane.
    let mut touched = BTreeSet::new();
    let base = body.face(pl.fixed)?;
    let top = body.face(cap)?;
    let Surface::Plane(old) = top.surface() else {
        return None;
    };
    let Surface::Plane(bot) = base.surface() else {
        return None;
    };
    let axis = pl.axis;
    let n = pl.normal;
    let dot = n.dot(axis);
    let cut = Cut {
        n,
        o: pl.point,
        zone: body.resolution().zone().mm(),
        on: &pl.on,
        arcs: &pl.arcs,
    };
    let z = cut.zone;
    let project = |p: Point3| p - axis * (cut.off(p) / dot);
    let map = |v: Vec3| v - axis * (n.dot(v) / dot);
    let aff = Affine::from_axes(
        map(Vec3::X) + axis * axis.x,
        map(Vec3::Y) + axis * axis.y,
        map(Vec3::Z) + axis * axis.z,
        project(bot.frame().origin())
            - map(bot.frame().origin() - Point3::ORIGIN)
            - axis * ((bot.frame().origin() - Point3::ORIGIN).dot(axis)),
    );
    // A boss's foot winds as a hole in the plate. Its projection on the top
    // must wind as the outside, even when both surface normals agree.
    let parallel = old.frame().z().as_vec().dot(bot.frame().z().as_vec()) > 0.;
    let same_order = parallel != pl.boss.is_some();
    let mut d = body.edit();
    let mut lids = BTreeSet::new();
    let mut wallmap = BTreeMap::new();
    let mut pillars = BTreeMap::new();
    let mut used = BTreeSet::new();
    let mut held = BTreeSet::new();
    let mut unchanged = true;
    let mut outer = BTreeSet::new();
    let mut partners = BTreeMap::new();
    let foot = base
        .loops()
        .filter(|lp| pl.boss.as_ref().is_none_or(|b| lp.index() == b.foot));
    let outside: BTreeSet<_> = foot.clone().next()?.uses().map(|u| u.edge().id()).collect();
    let mut low = Path::new();
    let mut ends = BTreeMap::<VertexId, i32>::new();
    for u in top.uses() {
        tick()?;
        let e = u.edge().id();
        lids.insert(e);
        let w = wall_of(body, e, cap)?;
        if wallmap.insert(w, e).is_some() {
            return None;
        }
    }
    for u in foot.clone().flat_map(scx_brep::Loop::uses) {
        tick()?;
        lids.insert(u.edge().id());
    }
    for e in body.edges().filter(|e| !lids.contains(&e.id())) {
        tick()?;
        if pl.boss.as_ref().is_some_and(|b| !b.edges.contains(&e.id())) {
            // Neither endpoint belongs to the boss. Keep the plate intact.
            used.insert(e.id());
            held.extend(e.ends());
            continue;
        }
        let (mut a, mut b) = (e.start(), e.end());
        if (b.point() - a.point()).dot(axis) < 0. {
            std::mem::swap(&mut a, &mut b);
        }
        if (b.point() - a.point()).cross(axis).length() > z {
            return None;
        }
        match cut.side(a) {
            Ordering::Greater => continue,
            Ordering::Equal => {
                (d.merge_vertices(&[b.id()], a.id(), &mut || tick().ok_or(()))
                    .ok())??;
                pillars.insert(a.id(), (a.id(), None));
                continue;
            }
            Ordering::Less => {}
        }
        let dst = project(a.point());
        d.vertex_mut(b.id())?.point = dst;
        let [u, v] = e.ends();
        let geom = EdgeShape::Curve {
            curve: Curve::Line(Line::through(vertex(&d, u)?, vertex(&d, v)?).ok()?),
            interval: Extent1d::new(0., 1.)?,
        };
        d.edge_mut(e.id())?.shape = geom;
        pillars.insert(a.id(), (b.id(), Some(e.id())));
        used.insert(e.id());
        held.extend([a.id(), b.id()]);
    }
    for u in foot.flat_map(scx_brep::Loop::uses) {
        tick()?;
        let e = u.edge();
        let w = wall_of(body, e.id(), pl.fixed)?;
        let other = wallmap.remove(&w)?;
        let wall = body.face(w)?;
        let bs = u.record().sense;
        let ws = wall
            .uses()
            .find(|v| v.edge().id() == e.id())?
            .record()
            .sense;
        let EdgeShape::Curve {
            curve: c,
            interval: iv,
        } = e.shape()
        else {
            return None;
        };
        let ranges = cut.interval(e)?;
        let arc = pl.arcs.get(&e.id());
        let seam = arc.is_some_and(|a| a.seam);
        unchanged &= ranges.as_slice() == [*iv];
        if ranges.is_empty() {
            d.remove_face(w)?;
            continue;
        }
        let (q, shift) = c.transformed(&aff).ok()?;
        // An arc just touched ([`Level::arc`]). In the cylinder chart
        // the two rails are graphs of height over angle, joined at their
        // unique tangency. On either side of the maximum the separation
        // is proportional to 1 - cos(t - tip), strictly positive to the ruling.
        let apex = arc.is_some_and(|a| a.tip);
        if apex {
            let (Curve::Circle(r), Surface::Cylinder(cy)) = (c, wall.surface()) else {
                return None;
            };
            let f = r.frame();
            let wr = cy.frame().z().as_vec();
            let ca = f.origin() - cy.frame().origin();
            if wr.cross(axis).length() >= 1e-13
                || f.z().as_vec().cross(axis).length() >= 1e-13
                || ca.cross(wr).length() >= z
                || (cy.radius().mm() - r.radius().mm()).abs() >= z
            {
                return None;
            }
        }
        let opposite = if seam {
            let p = c.point(iv.mid());
            let a = d.add_vertex(VertexRecord::new(p)).ok()?;
            let b = d.add_vertex(VertexRecord::new(project(p))).ok()?;
            d.derive(a, Origin::Edge(e.id())).ok()?;
            d.derive(b, Origin::Edge(other)).ok()?;
            let ruling = link(&mut d, a, b)?;
            used.insert(ruling);
            Some((a, b, Some(ruling)))
        } else {
            None
        };
        let mut loops = vec![];
        let mut prev = None;
        for (j, ivl) in ranges.into_iter().enumerate() {
            tick()?;
            let mut pair = |t: f64| -> Option<(VertexId, VertexId, Option<EdgeId>)> {
                if seam && t == iv.mid() {
                    return opposite;
                }
                let from = if t == iv.min() {
                    Some(e.ends()[0])
                } else if t == iv.max() {
                    Some(e.ends()[1])
                } else {
                    None
                };
                if let Some(id) = from {
                    let &(v, edge) = pillars.get(&id)?;
                    return Some((id, v, edge));
                }
                if let Some((t0, v)) = prev
                    && t == t0
                {
                    return Some((v, v, None));
                }
                let p = c.point(t);
                // The moved side ends where the plane is over this place.
                if cut.off(p).abs() > CLOSE * z * dot {
                    return None;
                }
                let id = d.add_vertex(VertexRecord::new(p)).ok()?;
                d.derive(id, Origin::Edge(e.id())).ok()?;
                if apex {
                    touched.insert(id);
                }
                prev = Some((t, id));
                Some((id, id, None))
            };
            let a = pair(ivl.min())?;
            let b = pair(ivl.max())?;
            let be = if ivl == *iv && [a.0, b.0] == e.ends() {
                e.id()
            } else {
                put(
                    &mut d,
                    e.id(),
                    EdgeShape::Curve {
                        curve: c.clone(),
                        interval: ivl,
                    },
                    [a.0, b.0],
                    j > 0,
                )?
            };
            // A corner taken onto the plane is not where the moved side ends.
            let upper = if pl.thin && matches!(q, Curve::Line(_)) {
                EdgeShape::Curve {
                    curve: Curve::Line(Line::through(vertex(&d, a.1)?, vertex(&d, b.1)?).ok()?),
                    interval: Extent1d::new(0., 1.)?,
                }
            } else {
                EdgeShape::Curve {
                    curve: q.clone(),
                    interval: ivl.translated(shift.by())?,
                }
            };
            let te = put(&mut d, other, upper, [a.1, b.1], j > 0)?;
            if outside.contains(&e.id()) {
                outer.insert(be);
            }
            partners.insert(be, te);
            used.extend([be, te]);
            held.extend([a.0, a.1, b.0, b.1]);
            low.push((be, bs));
            *ends.entry(d.edge(be)?.geometry().start(bs)).or_default() += 1;
            *ends.entry(d.edge(be)?.geometry().end(bs)).or_default() -= 1;
            let (s, t) = if ws == Sense::Forward { (a, b) } else { (b, a) };
            let mut path = vec![(be, ws)];
            if let Some(v) = t.2 {
                path.push((
                    v,
                    if d.edge(v)?.ends()[0] == t.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ));
            }
            path.push((te, ws.reversed()));
            if let Some(v) = s.2 {
                path.push((
                    v,
                    if d.edge(v)?.ends()[0] == s.1 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ));
            }
            let lp = d.exact_loops(wall.surface(), &[path], cx.doc).ok()?.pop()?;
            if apex && ((a.0 == a.1) == (b.0 == b.1) || (a.2.is_some() == b.2.is_some())) {
                return None;
            }
            loops.push(lp);
        }
        if apex {
            tips.insert(w);
        }
        let mut lps = loops.into_iter();
        let first = lps.next()?;
        d.edit_face(w, |r| r.loops = vec![first])?;
        for lp in lps {
            tick()?;
            let rec =
                scx_brep::FaceRecord::new(wall.surface().clone(), wall.record().sides, vec![lp]);
            let new = d.add_face(rec).ok()?;
            d.derive(new, Origin::Face(w)).ok()?;
            if apex {
                tips.insert(new);
            }
        }
    }
    if !wallmap.is_empty() {
        return None;
    }
    let tangent = axis.cross(n).normalized()?.as_vec();
    // Measured from the body: the plane's own point may be far along it.
    let from = base.uses().next()?.start().point();
    let mut loose = vec![];
    let mut contact = vec![];
    for (v, k) in ends {
        tick()?;
        let at = (vertex(&d, v)? - from).dot(tangent);
        if k != 0 {
            loose.push((at, v, k));
        } else if pl.on.contains(&v) || touched.contains(&v) {
            contact.push(at);
        }
    }
    loose.sort_by(|x, y| x.0.total_cmp(&y.0));
    if loose.len() % 2 != 0 {
        return None;
    }
    // A cut touching a surviving loop at an isolated vertex would
    // pinch the solid. Refuse any such residual contact.
    contact.sort_by(f64::total_cmp);
    for &[left, right] in loose.as_chunks::<2>().0 {
        tick()?;
        let i = contact.partition_point(|&x| x < left.0 - z);
        if contact.get(i).is_some_and(|&x| x <= right.0 + z) {
            *pinched = true;
            return None;
        }
        let (_, a, sa) = left;
        let (_, b, sb) = right;
        if sa + sb != 0 || sa.abs() != 1 {
            return None;
        }
        // The tip of a sharp corner, cut off narrower than the resolution.
        if near != Near::Left && right.0 - left.0 <= z {
            return None;
        }
        let id = if sa < 0 {
            link(&mut d, a, b)?
        } else {
            link(&mut d, b, a)?
        };
        outer.insert(id);
        partners.insert(id, id);
        low.push((id, Sense::Forward));
    }
    let mut lower = paths(&d, low)?;
    let main = lower
        .iter()
        .position(|path| path.iter().any(|(e, _)| outer.contains(e)))?;
    lower.swap(0, main);
    // The projected loops are the same cycles. Each surviving
    // bottom edge has exactly one top edge, including the cut itself.
    let mut ordered = Vec::with_capacity(lower.len());
    for path in &lower {
        tick()?;
        let mut upper = Path::with_capacity(path.len());
        for &(e, s) in path {
            tick()?;
            upper.push((
                *partners.get(&e)?,
                if same_order { s } else { s.reversed() },
            ));
        }
        if !same_order {
            upper.reverse();
        }
        ordered.push(upper);
    }
    let bottoms = d.exact_loops(base.surface(), &lower, cx.doc).ok()?;
    let tops = d.exact_loops(plane, &ordered, cx.doc).ok()?;
    let mut groups = Vec::new();
    let mut inner = Vec::new();
    for (i, p) in lower.iter().enumerate() {
        tick()?;
        if p.iter().any(|(e, _)| outer.contains(e)) {
            groups.push(vec![i]);
        } else {
            inner.push(i);
        }
    }
    if groups.len() == 1 {
        groups.first_mut()?.extend(inner);
    } else if !inner.is_empty() {
        use scx_algo::box_tree::BoxTree;
        use scx_num::extent2d::Extent2d;
        use scx_planar::{Place, Region};
        d.edit_face(pl.fixed, |r| r.loops.clone_from(&bottoms))?;
        let segs = crate::loops::draft_plane_loops(d.face(pl.fixed)?)?;
        let regions = groups
            .iter()
            .map(|g| {
                Region::new(
                    segs.get(*g.first()?)?.clone(),
                    Vec::new(),
                    body.resolution(),
                )
                .ok()
            })
            .collect::<Option<Vec<_>>>()?;
        let bounds = groups
            .iter()
            .map(|g| {
                let mut pieces = segs.get(*g.first()?)?.iter();
                let first = pieces.next()?.bounds()?;
                pieces.try_fold(first, |bounds, segment| {
                    Some(bounds.union(segment.bounds()?))
                })
            })
            .collect::<Option<Vec<_>>>()?;
        let tree = BoxTree::new(&bounds);
        for i in inner {
            tick()?;
            let at = segs.get(i)?.first()?.start();
            let mut found = None;
            for j in tree.overlapping(&Extent2d::spanning(at, at)?, z) {
                tick()?;
                let region = regions.get(j)?;
                match region.classify(at).ok()? {
                    Place::Inside => {
                        if found.replace(j).is_some() {
                            return None;
                        }
                    }
                    Place::Outside => {}
                    Place::Boundary => return None,
                }
            }
            groups.get_mut(found?)?.push(i);
        }
    }
    for (id, s, all) in [(pl.fixed, base.surface(), bottoms), (cap, plane, tops)] {
        tick()?;
        if id == pl.fixed && unchanged {
            continue;
        }
        let sides = body.face(id)?.record().sides;
        let mut all: Vec<_> = all.into_iter().map(Some).collect();
        for (j, g) in groups.iter().enumerate() {
            tick()?;
            let mut loops = g
                .iter()
                .map(|&i| all.get_mut(i)?.take())
                .collect::<Option<Vec<_>>>()?;
            if id == pl.fixed
                && let Some(boss) = &pl.boss
            {
                // The rectangular foot stays one loop. Keep every other trim in its own slot.
                if groups.len() != 1 || loops.len() != 1 {
                    return None;
                }
                let foot = loops.pop()?;
                d.edit_face(id, |r| {
                    *r.loops.get_mut(boss.foot)? = foot;
                    Some(())
                })??;
                continue;
            }
            if j == 0 {
                d.edit_face(id, |r| {
                    r.surface = s.clone();
                    r.loops = loops;
                })?;
            } else {
                let new = d
                    .add_face(scx_brep::FaceRecord::new(s.clone(), sides, loops))
                    .ok()?;
                d.derive(new, Origin::Face(id)).ok()?;
            }
        }
    }
    for e in body.edges() {
        tick()?;
        if !used.contains(&e.id()) {
            d.remove_edge(e.id())?;
        }
    }
    for v in body.vertices() {
        tick()?;
        if !held.contains(&v.id()) && d.vertex(v.id()).is_some() {
            d.remove_vertex(v.id())?;
        }
    }
    if pl.thin {
        let removed = sliver(base, pl, tick)?;
        d.note_removed(removed);
    }
    if groups.len() > 1 && d.split_lumps().ok()? != groups.len() - 1 {
        return None;
    }
    let (result, changes) = d.finish_sides_carried(cx.doc, &[body]).ok()?;
    Some((result, changes, tips))
}

/// Intersect the parallel rulings between two end planes with a
/// tilted replacement of one end. The other end stays fixed. The
/// supported section has straight and circular boundaries, including
/// holes. A successful edit can leave several disconnected lumps.
///
/// Returns `None` only when the input plan excludes this construction. The caller
/// retains the remaining work allowance for further operations.
///
/// # Errors
///
/// A different document, cancellation, an exhausted budget, or a
/// failed loop check.
pub fn clip_end(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, LocalError> {
    clipped(body, cap, plane, Near::Left, cx, budget)
}

pub(super) fn clipped(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    near: Near,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let start = budget.used();
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let stop = cx.stop;
    let mut tick = || {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(1)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: cap }))
    };
    let zone = cx.doc.resolution().zone().mm();
    let Some(pl) = plan(body, cap, plane, zone, near, &mut tick)? else {
        return Ok(None);
    };
    let mut halt = Ok(());
    let mut pinched = false;
    let built = direct(body, cap, plane, (&pl, near), &mut pinched, cx, &mut || {
        halt = tick();
        halt.as_ref().ok().copied()
    });
    halt?;
    if pinched {
        return Err(super::MoveRefusal::Touches { faces: vec![cap] }.into());
    }
    let (made, changes, tips) = built.ok_or(MoveUnsupported::ClipSection { face: cap })?;
    let ids = made.faces().map(scx_brep::Face::id).collect();
    let read = tips
        .iter()
        .map(|&f| (f, crate::replace::Verdict::Holds))
        .collect();

    crate::replace::loops_hold_read(body, &made, &ids, (&read, &BTreeMap::new()), cx)?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut done = Done::new(made, changes, Report::empty(0));
    let base = body.face(pl.fixed).ok_or(LocalRefusal::NoFace(pl.fixed))?;
    let closed = used_up(base, cap, &done.changes.faces.removed, &mut tick)?;
    // The caller says each run where its faces meet on the finished body, and looks through its
    // edges for that ([`Done::say_used_up`]).
    let look = (closed.len() as u64).saturating_mul(done.body.edges().len() as u64);
    budget
        .charge(look)
        .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: cap }))?;
    done.report.closed = closed;
    done.report.work = budget.used() - start;
    if done.body.removed().len() > body.removed().len() {
        done.report.warnings.push(Warning {
            entity: Entity::Face(cap),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        });
    }
    Ok(Some(done))
}

/// The walls `gone` from between the end `cap` and the fixed end `base`, as closures: one for
/// each run of them round a loop of `base`. A turn has no travel distance in mm.
pub(super) fn used_up(
    base: scx_brep::Face<'_>,
    cap: FaceId,
    gone: &[FaceId],
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Vec<Closure>, LocalError> {
    let mut index = BTreeSet::new();
    for &face in gone {
        tick()?;
        index.insert(face);
    }
    let gone = index;
    let mut closed = Vec::new();
    for lp in base.loops() {
        let mut runs: Vec<Vec<UsedUp>> = vec![Vec::new()];
        for u in lp.uses() {
            tick()?;
            let e = u.edge();
            let wall = e.fins().map(|f| f.face).find(|f| gone.contains(f));
            // The warning reads the place on the finished body, the nearest to the wall's own foot.
            match (wall, e.middle()) {
                (Some(face), Some(foot)) => {
                    let used = UsedUp {
                        face,
                        at: [foot.x, foot.y, foot.z].map(Mm::new),
                        met: vec![cap, base.id()],
                        asked: None,
                    };
                    if let Some(run) = runs.last_mut() {
                        run.push(used);
                    }
                }
                _ => runs.push(Vec::new()),
            }
        }
        // The loop closes: the run it ends in goes on in the one it starts with.
        if runs.len() > 1
            && let Some(last) = runs.pop()
            && let Some(first) = runs.first_mut()
        {
            first.extend(last);
        }
        for mut faces in runs.into_iter().filter(|r| !r.is_empty()) {
            faces.sort_by_key(|u| u.face);
            closed.push(Closure { faces, after: None });
        }
    }
    closed.sort_by_key(|c| c.faces.first().map(|u| u.face));
    Ok(closed)
}

/// What taking corners onto the plane may have moved of the volume: over the whole end, whose
/// area is no more than a circle's of the same length round, by the farthest a corner stood off.
fn sliver(
    base: scx_brep::Face<'_>,
    pl: &Plan,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<Removed> {
    let mut round = 0.;
    let index = pl.boss.as_ref().map_or(0, |b| b.foot);
    for u in base.loops().nth(index)?.uses() {
        tick()?;
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        round += match curve {
            Curve::Circle(c) => c.radius().mm() * interval.length(),
            _ => e.start().point().distance(e.end().point()),
        };
    }
    let area = round * round / (4. * core::f64::consts::PI) / pl.normal.dot(pl.axis);
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound: area * pl.snapped,
        owed: None,
    })
}

/// The one end of a right prism turned or drafted until it reaches the other end, or past it:
/// the prism clipped by the plane asked for (#741). Said from the plane and the corners before
/// anything is built: an end under which every ruling keeps more than the resolution is the
/// replacement's; one that reaches a corner of the other end or passes it is made here, whether it
/// takes off whole walls or only a corner. `None` for a body that is no such prism, and where
/// [`corners_on`] leaves a corner open.
///
/// A corner beside which less than the resolution is left is on the plane ([`Level::corner`]),
/// with a [`WarningKind::FeatureRemoved`] warning and a record. Walls with nothing left are in the
/// report as closures, one for each run of them.
///
/// The reading and the clip are charged to `budget`, the caller's own with what it spent before,
/// and to the scratch. The report of a body made here carries all that `budget` holds. Where
/// `None` comes back the caller carries the reading on to the method it takes instead; an error's
/// work is noted as unreported.
///
/// perf: any other move or draft of one plane face pays one unit for each loop of the face, and a
/// prism's one for each of its faces and corners.
pub(crate) fn closing_end(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Done<Moved>>, LocalError> {
    let [(cap, target @ Surface::Plane(_))] = with else {
        return Ok(None);
    };
    let before = budget.used();
    let made = match prism_way(body, *cap, target, cx, budget) {
        Ok(Some(axis)) => clipped(body, *cap, target, Near::Taken(axis), cx, budget),
        Ok(None) => Ok(None),
        Err(e) => Err(e),
    };
    let spent = budget.used() - before;
    cx.scratch.note_charged(spent);
    let made = made.and_then(|made| match made {
        Some(done) if done.body.lumps().nth(1).is_some() => {
            Err(super::MoveRefusal::Separates { faces: vec![*cap] }.into())
        }
        made => Ok(made),
    });
    if made.is_err() {
        cx.scratch.note_unreported(spent);
    }
    let Some(mut done) = made? else {
        return Ok(None);
    };
    done.report.work = budget.used();
    Ok(Some(done))
}

/// The way of the rulings of the prism `body` from its other end to its end `cap`, where `target`
/// comes within the resolution of a corner of that other end, or the section has an arc, which can
/// reach past its ends. `None` for any other body or plane.
fn prism_way(
    body: &Brep,
    cap: FaceId,
    target: &Surface,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Vec3>, LocalError> {
    let mut tick = || {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(1)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: cap }))
    };
    let Some(top) = body.face(cap) else {
        return Ok(None);
    };
    let (Surface::Plane(p), Surface::Plane(q)) = (top.surface(), target) else {
        return Ok(None);
    };
    if body.shells().len() != 2 {
        return Ok(None);
    }
    let mut sides = 0;
    for lp in top.loops() {
        tick()?;
        sides += lp.uses().len();
    }
    if sides + 2 != body.faces().len() {
        return Ok(None);
    }
    let mut beside = BTreeSet::from([cap]);
    let mut own = BTreeSet::new();
    let mut round = false;
    for u in top.uses() {
        tick()?;
        let e = u.edge();
        beside.extend(e.fins().map(|x| x.face));
        own.insert(u.start().id());
        let shape = e.shape();
        round |=
            matches!(shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)));
    }
    // The one face with no edge on this end.
    let mut other = None;
    for f in body.faces() {
        tick()?;
        if !beside.contains(&f.id()) && other.replace(f).is_some() {
            return Ok(None);
        }
    }
    let Some(base) = other else {
        return Ok(None);
    };
    let Surface::Plane(end) = base.surface() else {
        return Ok(None);
    };
    let n = q.frame().z().as_vec();
    // As for parallel ends, leave a nearly square turn to replacement:
    // projecting along the rulings cannot settle the face's orientation.
    if p.frame().z().as_vec().dot(n) <= crate::replace::SQUARE
        || end.frame().z().as_vec().dot(n).abs() <= crate::replace::SQUARE
        || end.frame().z().as_vec().cross(n).length() <= 1e-12
    {
        return Ok(None);
    }
    let (Some(sign), Some(under)) = (out_side(body, cap)?, out_side(body, base.id())?) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let mut reached = round;
    for u in base.uses() {
        tick()?;
        // The two ends meet in a corner: no ruling stands there.
        if own.contains(&u.start().id()) {
            return Ok(None);
        }
        reached |= (past(q.frame().origin(), n, u.start().point()) * Ivl::from(sign)).hi >= -zone;
    }
    Ok(reached.then(|| end.frame().z().as_vec() * -under))
}

#[cfg(test)]
mod tests;
