// Written for solidcorex. Apache-2.0.
//! Two rounds that run into each other in an S, and the flat beside one of them moved (#3771).
//!
//! A step whose edge and whose inside corner are both rounded, no higher than the two radii
//! together, has no wall: the hollow round runs smoothly into the outer one. Moved, the flat beside
//! one round, the *near* one, has no edge with the other, the *far* one, to roll the near round on.
//!
//! **The law.** The far round stays on its surface. The near round, of its own radius or a new one, stays
//! tangent to the moved flat and to the far round, on the side of it where it stood: in the section, its
//! centre is on the flat's line shifted by its radius, at the sum `S` of the two radii from the far
//! centre ([`rolled`]). Where the two come closer the joint leans over. Where they part it rises until it
//! runs along the flat's normal, both centres then level. Farther apart the near round rolls no more, for
//! past there the circles would undercut the step: it stays `S` aside of the far centre and a wall
//! opens between them along the flat's normal ([`Opening`]), as high as the centres are apart. A wall one
//! resolution high is made; what is thinner is none.
//!
//! The section is that of two parallel cylinders, or half of that through the axis of two coaxial tori.
//! There the flat may be a plane square to the axis or a cylinder or cone about it, and the wall is a
//! cylinder, a flat ring or a cone.

use std::collections::BTreeMap;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, farthest};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::tol::{least_apart_along, rounding_along};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, Torus};

use crate::blend::is_rail;
use crate::error::LocalError;
use crate::runs_on::Meter;

/// The wall that opens at an edge two faces were smooth across: for each of the faces a point of the
/// edge it now has with the wall, in one section, and the way from one to the other in the wall. The wall
/// follows the old edge: a plane along a line, a surface of revolution round a circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Opening {
    /// Each face with a point of its edge with the wall.
    pub rails: [(FaceId, Point3); 2],
    /// The unit direction across the wall.
    pub up: Vec3,
}

impl Opening {
    /// The point of `f`'s edge with the wall.
    pub(crate) fn rail(&self, f: FaceId) -> Option<Point3> {
        self.rails.iter().find(|r| r.0 == f).map(|r| r.1)
    }
}

/// Why a near round does not come to rest.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoRoll {
    /// The flats have closed up on the rounds.
    UsedUp,
    /// The joint would run past an end of the far round.
    PastEnd,
    /// Something else than the near round meets the far one along the joint too.
    Shared,
    /// Both flats move and the rounds would have to shift sideways: nothing says which of them holds.
    WhichHolds,
    /// The body stands so far out that rounding hides whether a wall of the resolution opens.
    InDoubt,
    /// The section is not read as one S, or its new surface is none.
    Unread,
}

/// A near round where it comes to rest.
#[derive(Clone, Debug)]
pub struct Rolled {
    /// Its surface.
    pub surface: Surface,
    /// The wall that opens, on each edge of the joint.
    pub walls: BTreeMap<EdgeId, Opening>,
}

/// Two rounds met in an S, read in their section ([`met`]).
#[derive(Clone, Debug)]
pub struct SJoint {
    near: Section,
    far: Section,
    /// The edges they meet in.
    joint: Vec<EdgeId>,
    /// Directions from the far centre to its other rails, in the section.
    ends: Vec<[f64; 2]>,
    /// The faces across the near round's other rails.
    beside: Vec<FaceId>,
    /// How far along the rounds, from the section's origin, they reach; round an axis, how far from it.
    long: f64,
    /// The largest coordinate on each axis of the ends of the two rounds' edges.
    at: [f64; 3],
    plane: Plane2,
    zone: f64,
}

/// A round in the section.
#[derive(Clone, Debug)]
struct Section {
    face: FaceId,
    surface: Surface,
    centre: [f64; 2],
    radius: f64,
}

/// The section's plane: an origin and two unit axes; round an axis of revolution the first is the way out
/// from it.
#[derive(Clone, Copy, Debug)]
struct Plane2 {
    o: Point3,
    x: Vec3,
    y: Vec3,
    /// About an axis, `y`.
    turned: bool,
    /// The sine of the angle between the two rounds' axes.
    lean: f64,
    /// How far apart their origins are, and their radii.
    apart: f64,
}

impl Plane2 {
    fn put(&self, p: Point3) -> [f64; 2] {
        let d = p - self.o;
        let y = d.dot(self.y);
        if self.turned {
            [(d - self.y * y).length(), y]
        } else {
            [d.dot(self.x), y]
        }
    }

    fn at(&self, [x, y]: [f64; 2]) -> Point3 {
        self.o + self.x * x + self.y * y
    }

    fn way(&self, [x, y]: [f64; 2]) -> Vec3 {
        self.x * x + self.y * y
    }

    /// The place of the section in the section through `q`: along the rounds, or round their axis, from here.
    fn beside(&self, [x, y]: [f64; 2], q: Point3) -> Option<Point3> {
        let d = q - self.o;
        if self.turned {
            let out = (d - self.y * d.dot(self.y)).normalized()?;
            Some(self.o + *out * x + self.y * y)
        } else {
            let along = self.x.cross(self.y);
            Some(self.at([x, y]) + along * d.dot(along))
        }
    }
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn less(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn plus(a: [f64; 2], b: [f64; 2], by: f64) -> [f64; 2] {
    [a[0] + b[0] * by, a[1] + b[1] * by]
}

/// A flat's line in the section: its unit normal out of the material, and its height along it.
#[derive(Clone, Copy, Debug)]
struct Line2 {
    n: [f64; 2],
    h: f64,
}

/// What a look at an edge costs: a unit, and one more for each fin past the second.
#[must_use]
pub fn edge_look(edge: Edge<'_>) -> usize {
    edge.fins().len().max(2) - 1
}

/// The two rounds `near` and `far` read as an S: parallel cylinders or coaxial tori, smooth into each
/// other from outside along one ruling. `None` for any other pair, two rounds that bend the same way
/// among them. Parallel means over their whole length: the axes lean from each other by no more than the
/// zone between the ends of their rails.
///
/// # Errors
///
/// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
pub fn met(
    body: &Brep,
    near: FaceId,
    far: FaceId,
    meter: &mut Meter<'_>,
) -> Result<Option<SJoint>, LocalError> {
    let zone = body.resolution().zone().mm();
    let (Some(a), Some(b)) = (body.face(near), body.face(far)) else {
        return Ok(None);
    };
    let Some((plane, first, second)) = sections(a.surface(), b.surface(), zone) else {
        return Ok(None);
    };
    let sum = first.1 + second.1;
    let apart = less(first.0, second.0);
    if (dot(apart, apart).sqrt() - sum).abs() > zone {
        return Ok(None);
    }
    let mut joint = Vec::new();
    let mut ends = Vec::new();
    let along = plane.x.cross(plane.y);
    let mut long = first.0[0].max(second.0[0]);
    let mut at = [0.0; 3];
    let mut reach = |curve: &scx_curve::Curve, ends: [f64; 2]| {
        if !plane.turned {
            for t in ends {
                long = long.max((curve.point(t) - plane.o).dot(along).abs());
            }
        }
    };
    for u in b.uses() {
        meter.spend(edge_look(u.edge()))?;
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        at = farthest_of(at, curve, interval);
        if !is_rail(b.surface(), curve, zone) {
            continue;
        }
        reach(curve, [interval.min(), interval.max()]);
        if edge.fins().any(|f| f.face == near) {
            joint.push(edge.id());
        } else if edge.fins().any(|f| f.face != far) {
            ends.push(less(plane.put(curve.point(interval.min())), second.0));
        }
    }
    if joint.is_empty() {
        return Ok(None);
    }
    let mut beside = Vec::new();
    for u in a.uses() {
        meter.spend(edge_look(u.edge()))?;
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        at = farthest_of(at, curve, interval);
        if is_rail(a.surface(), curve, zone) {
            reach(curve, [interval.min(), interval.max()]);
            let across = edge.fins().map(|f| f.face);
            beside.extend(across.filter(|&g| g != near && g != far));
        }
    }
    // (measured from the one origin to the other already, [`sections`])
    if plane.lean * long > zone - plane.lean * plane.apart {
        return Ok(None);
    }
    let read = |face, s: &Surface, (centre, radius)| Section {
        face,
        surface: s.clone(),
        centre,
        radius,
    };
    Ok(Some(SJoint {
        near: read(near, a.surface(), first),
        far: read(far, b.surface(), second),
        joint,
        ends,
        beside,
        long,
        at,
        plane,
        zone,
    }))
}

/// Whether the flat `flat`, moved by `d` along its normal with the round `near` that rests on it, uses up the wall
/// `wall` between that round and the round `far`: what is left of it is less than the resolution, by the bar of
/// [`SJoint::walled`]. Read of the section, before anything is made; false where the two rounds are not tangent, at
/// their rails on `wall`, to one line square to the flat.
///
/// A test of the section only: it reads the two rails and not the surface of `wall`. The caller sees to it that
/// `wall` is straight between them, a plane along the rounds or a cylinder about their axis. And it picks a way, no
/// more: far out, where rounding hides the bar, it takes the resolution itself, where [`SJoint::rolled`] may still
/// find the wall in doubt.
///
/// **Cost.** A step for each use of the two rounds.
///
/// # Errors
///
/// As [`met`].
pub fn wall_used_up(
    body: &Brep,
    [near, wall, far]: [FaceId; 3],
    (flat, d): (FaceId, f64),
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let faces = [near, far, flat].map(|f| body.face(f));
    let [Some(a), Some(b), Some(flat)] = faces else {
        return Ok(false);
    };
    let Some((plane, first, second)) = sections(a.surface(), b.surface(), zone) else {
        return Ok(false);
    };
    // a point of each round's rail on the wall, and how far along the rounds they reach
    let along = plane.x.cross(plane.y);
    let mut long = first.0[0].max(second.0[0]);
    let mut at = [0.0; 3];
    let mut rails = [None; 2];
    for (face, rail) in [a, b].into_iter().zip(&mut rails) {
        for u in face.uses() {
            let edge = u.edge();
            meter.spend(edge_look(edge))?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            at = farthest_of(at, curve, interval);
            if !is_rail(face.surface(), curve, zone) {
                continue;
            }
            if !plane.turned {
                for t in [interval.min(), interval.max()] {
                    long = long.max((curve.point(t) - plane.o).dot(along).abs());
                }
            }
            if edge.fins().any(|f| f.face == wall) {
                *rail = Some(plane.put(curve.point(interval.min())));
            }
        }
    }
    let [Some(low), Some(top)] = rails else {
        return Ok(false);
    };
    if plane.lean * long > zone - plane.lean * plane.apart {
        return Ok(false);
    }
    let read = |face, s: &Surface, (centre, radius)| Section {
        face,
        surface: s.clone(),
        centre,
        radius,
    };
    let joint = SJoint {
        near: read(near, a.surface(), first),
        far: read(far, b.surface(), second),
        joint: Vec::new(),
        ends: Vec::new(),
        beside: Vec::new(),
        long,
        at,
        plane,
        zone,
    };
    let Some(Line2 { n, .. }) = joint.line(flat).filter(|_| joint.rests_on(flat).is_some()) else {
        return Ok(false);
    };
    // the wall square to the flat, each round tangent to it from its own side
    let (c1, c2) = (first.0, second.0);
    let t = [-n[1], n[0]];
    let side = dot(t, less(low, c1)).signum();
    let on = |rail, centre, radius: f64| {
        let off = less(less(rail, centre), [t[0] * radius, t[1] * radius]);
        dot(off, off).sqrt() <= zone
    };
    if !on(low, c1, side * first.1)
        || !on(top, c2, -side * second.1)
        || dot(t, less(top, low)).abs() > zone
    {
        return Ok(false);
    }
    let high = dot(n, less(top, low));
    let up = joint.plane.way(n);
    let bar = least_apart_along(body.resolution(), up, joint.at);
    let bar = bar.map_or(zone, |bar| 0.5 * (zone + bar.mm()));
    Ok(high.abs() - d * high.signum() < bar)
}

/// `at` with the ends of an edge along `curve` over `interval` counted in.
fn farthest_of(at: [f64; 3], curve: &scx_curve::Curve, interval: &Extent1d) -> [f64; 3] {
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    farthest(ends.into_iter().chain([Point3::from_array(at)]))
}

/// The section of two rounds, and the centre and radius of each in it.
#[allow(clippy::type_complexity)]
fn sections(
    a: &Surface,
    b: &Surface,
    zone: f64,
) -> Option<(Plane2, ([f64; 2], f64), ([f64; 2], f64))> {
    match (a, b) {
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let (f, g) = (p.frame(), q.frame());
            let (z, x) = (f.z().as_vec(), f.x().as_vec());
            let off = (g.origin() - f.origin()).length() + p.radius().mm() + q.radius().mm();
            let lean = z.cross(g.z().as_vec()).length();
            if lean * off > zone {
                return None;
            }
            let plane = Plane2 {
                o: f.origin(),
                x,
                y: z.cross(x),
                turned: false,
                lean,
                apart: off,
            };
            let of = |c: &Cylinder| (plane.put(c.frame().origin()), c.radius().mm());
            Some((plane, of(p), of(q)))
        }
        (Surface::Torus(p), Surface::Torus(q)) => {
            let (f, g) = (p.frame(), q.frame());
            let (z, d) = (f.z().as_vec(), g.origin() - f.origin());
            let turn = z.cross(g.z().as_vec()).length();
            let reach = p.major().mm().max(q.major().mm()) + d.length();
            if turn * reach > zone || (d - z * d.dot(z)).length() > zone {
                return None;
            }
            let plane = Plane2 {
                o: f.origin(),
                x: f.x().as_vec(),
                y: z,
                turned: true,
                lean: turn,
                apart: d.length(),
            };
            let of = |t: &Torus| {
                let up = (t.frame().origin() - f.origin()).dot(z);
                ([t.major().mm(), up], t.minor().mm())
            };
            Some((plane, of(p), of(q)))
        }
        _ => None,
    }
}

/// The unit normal of `face` out of the material, by its surface's own.
fn out_of(face: Face<'_>, n: Vec3) -> Option<Vec3> {
    let solid = |s| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    }
}

impl SJoint {
    /// The line of `flat` in the section; `None` where it has none.
    fn line(&self, flat: Face<'_>) -> Option<Line2> {
        let p = &self.plane;
        let along = p.x.cross(p.y);
        let (at, n) = match flat.surface() {
            Surface::Plane(q) => (q.frame().origin(), q.frame().z().as_vec()),
            s @ (Surface::Cylinder(_) | Surface::Cone(_)) if p.turned => {
                let f = match s {
                    Surface::Cylinder(c) => c.frame(),
                    Surface::Cone(c) => c.frame(),
                    _ => return None,
                };
                let off = f.origin() - p.o;
                let reach = self.near.centre[0] + off.length();
                if f.z().as_vec().cross(p.y).length() * reach > self.zone
                    || (off - p.y * off.dot(p.y)).length() > self.zone
                {
                    return None;
                }
                // the ruling in the section, level with the round's centre
                let (r, slope, sense) = match s {
                    Surface::Cylinder(c) => (c.radius().mm(), 0.0, c.sense()),
                    Surface::Cone(c) => (c.radius().mm(), c.slope_along_z(), c.sense()),
                    _ => return None,
                };
                let up = (p.at(self.near.centre) - f.origin()).dot(f.z().as_vec());
                let at = f.origin() + p.x * (r + up * slope) + f.z().as_vec() * up;
                let n = (p.x - f.z().as_vec() * slope) * sense.sign();
                (at, n * (1.0 / n.length()))
            }
            _ => return None,
        };
        let n = out_of(flat, n)?;
        // no part of the normal along the round, over its whole length, or round the axis
        let reach =
            self.zone / (self.near.radius + self.far.radius + self.long + (at - p.o).length());
        if n.dot(along).abs() > reach {
            return None;
        }
        let n = [n.dot(p.x), n.dot(p.y)];
        // about an axis a plane is square to it
        if p.turned && matches!(flat.surface(), Surface::Plane(_)) && n[0].abs() > reach {
            return None;
        }
        let h = dot(n, [(at - p.o).dot(p.x), (at - p.o).dot(p.y)]);
        Some(Line2 { n, h })
    }

    /// The near round where it comes to rest: of radius `to`, `flat` beside it moved by `by` along its normal
    /// out of the material. `far` is the far round's flat and how far that moves, where it does.
    ///
    /// Two flats moved alike take both rounds along. Moved apart from where the joint stands along their
    /// normal, each round goes with its flat and the old joint's plane is the wall's. Any other two moves
    /// would shift a round sideways and nothing tells which.
    ///
    /// # Errors
    ///
    /// [`NoRoll`].
    pub fn rolled(
        &self,
        body: &Brep,
        (flat, by): (FaceId, f64),
        to: Length,
        far: Option<(FaceId, f64)>,
    ) -> Result<Rolled, NoRoll> {
        let zone = self.zone;
        let line = |f: FaceId| {
            body.face(f)
                .and_then(|f| self.line(f))
                .ok_or(NoRoll::Unread)
        };
        let Line2 { n, h } = line(flat)?;
        let (c1, c2) = (self.near.centre, self.far.centre);
        // the side of the flat its centre is on: over it for a hollow round
        let over = dot(n, c1) - h;
        if (over.abs() - self.near.radius).abs() > zone {
            return Err(NoRoll::Unread);
        }
        let side = over.signum();
        let t = [-n[1], n[0]];
        let aside = dot(t, less(c1, c2));
        // how far the far centre stands beyond the near one, away from the flat
        let beyond = |c1: [f64; 2], c2: [f64; 2]| side * dot(n, less(c2, c1));
        let was = beyond(c1, c2);
        if aside.abs() <= zone || was > zone {
            return Err(NoRoll::Unread);
        }
        let sum = to.mm() + self.far.radius;
        let lift = h + by + side * to.mm() - dot(n, c1);
        let near = plus(c1, n, lift);
        let up = self.plane.way(n);
        let way = plus([0.0; 2], t, aside.signum());
        // the two rails of the wall between the near round about one centre and the far one about another
        let rails = |near, far| [plus(near, way, -to.mm()), plus(far, way, self.far.radius)];
        let local = sum + self.near.radius + by.abs() + aside.abs() + was.abs();
        let walled = |near, far, high| self.walled(body, rails(near, far), up, (high, local));
        let (centre, opens, held) = match far {
            Some((g, d)) if d != 0.0 => {
                let Line2 { n: m, .. } = line(g)?;
                if to.mm() != self.near.radius {
                    return Err(NoRoll::WhichHolds);
                }
                let moved = less(plus([0.0; 2], n, by), plus([0.0; 2], m, d));
                let shift = plus(c2, m, d);
                let same = dot(moved, moved).sqrt() <= zone * 1e-3;
                let high = beyond(near, shift);
                let level = dot(t, m).abs() * d.abs() <= zone * 1e-3 && was.abs() <= zone;
                let slack = (2.0 * rounding_along(up, self.at).mm()).max(zone * 1e-3);
                if same {
                    (near, false, shift)
                } else if level && high >= -slack {
                    (near, walled(near, shift, high)?, shift)
                } else {
                    return Err(NoRoll::WhichHolds);
                }
            }
            _ => {
                let high = beyond(near, c2);
                let level = dot(n, near);
                let put = |wide: f64| {
                    let across = dot(t, c2) + aside.signum() * wide;
                    plus(plus([0.0; 2], n, level), t, across)
                };
                if walled(put(sum), c2, high)? {
                    (put(sum), true, c2)
                } else {
                    let left = (sum - high.abs()) * (sum + high.abs());
                    if left <= zone * zone {
                        return Err(NoRoll::UsedUp);
                    }
                    (put(left.sqrt()), false, c2)
                }
            }
        };
        let surface = self.placed(centre, to)?;
        let walls = if opens {
            let [near, far] = rails(centre, held).map(|p| self.plane.at(p));
            let rails = [(self.near.face, near), (self.far.face, far)];
            self.joint
                .iter()
                .map(|&e| (e, Opening { rails, up }))
                .collect()
        } else {
            BTreeMap::new()
        };
        // the joint keeps to its side of the far round's other rails
        let now = if walls.is_empty() {
            less(centre, held)
        } else {
            way
        };
        let old = less(c1, c2);
        let turn = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
        for &end in &self.ends {
            let (before, after) = (turn(end, old), turn(end, now));
            let size = |a: [f64; 2]| (dot(end, end) * dot(a, a)).sqrt() * zone;
            // the end is where the joint is
            if before.abs() * self.far.radius <= size(old) && dot(end, old) > 0.0 {
                return Err(NoRoll::Shared);
            }
            // (less than half a turn from it, as before)
            if before * after <= 0.0 || after.abs() * self.far.radius <= size(now) {
                return Err(NoRoll::PastEnd);
            }
        }
        Ok(Rolled { surface, walls })
    }

    /// Whether a wall between the `rails`, one place of the section each, parted along `up`, is one: at each end
    /// of the joint the two stand the resolution apart (row D190). They are laid out in space first and measured
    /// there, as the edge that will run between them is.
    ///
    /// What rounding may take is counted by [`least_apart_along`], a coordinate by its share of `up`: how far
    /// out the body stands along its rounds adds nothing. That is the finish's rule for an edge too. Half of it
    /// is allowed here, and the other half is left for the rounding of the new vertices. That this is enough for
    /// them is tested, not proved.
    ///
    /// Farther out, where rounding is a sixteenth of the resolution or more, that rule tells nothing. The `high`
    /// the section gives is read from differences of coordinates, whose rounding is that of the sizes `local`
    /// and not of the place. It and the distance of the rails as they will be stored have to say the same: both at the
    /// resolution, or both under it. Where `up` is no axis of space the stored places are rounded askew, and
    /// both have to be clear of the resolution by that rounding.
    ///
    /// # Errors
    ///
    /// [`NoRoll::InDoubt`] where they don't: neither body is made.
    fn walled(
        &self,
        body: &Brep,
        rails: [[f64; 2]; 2],
        up: Vec3,
        (high, local): (f64, f64),
    ) -> Result<bool, NoRoll> {
        let (res, zone) = (body.resolution(), self.zone);
        if high <= 0.5 * zone {
            return Ok(false);
        }
        // the least and the most the rails stand apart at an end of the joint
        let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
        for &e in &self.joint {
            let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(Edge::shape) else {
                return Err(NoRoll::Unread);
            };
            for t in [interval.min(), interval.max()] {
                let q = curve.point(t);
                let [Some(a), Some(b)] = rails.map(|p| self.plane.beside(p, q)) else {
                    return Err(NoRoll::Unread);
                };
                least = least.min(a.distance(b));
                most = most.max(a.distance(b));
            }
        }
        if let Some(bar) = least_apart_along(res, up, self.at) {
            return Ok(least >= 0.5 * (zone + bar.mm()));
        }
        let axis = [up.x, up.y, up.z].iter().filter(|c| **c != 0.0).count() == 1;
        let askew = if axis {
            0.0
        } else {
            rounding_along(up, self.at).mm()
        };
        let own = 32.0 * f64::EPSILON * local;
        if least >= zone + askew && high >= zone + askew - own {
            Ok(true)
        } else if most < zone - askew && high < zone - askew - own {
            Ok(false)
        } else {
            Err(NoRoll::InDoubt)
        }
    }

    /// The near round's surface about `centre`, of radius `to`.
    fn placed(&self, centre: [f64; 2], to: Length) -> Result<Surface, NoRoll> {
        let shift = less(centre, self.near.centre);
        let made = match &self.near.surface {
            Surface::Cylinder(c) => {
                let f = c.frame();
                let o = f.origin() + self.plane.way(shift);
                Frame::new(o, f.z().as_vec(), f.x().as_vec())
                    .and_then(|f| Cylinder::new(f, to, c.sense()).ok())
                    .map(Surface::Cylinder)
            }
            Surface::Torus(t) => {
                // its section stays clear of the axis, where another would answer as well
                if centre[0] - to.mm() <= self.zone {
                    return Err(NoRoll::UsedUp);
                }
                let f = t.frame();
                let o = f.origin() + self.plane.y * shift[1];
                Frame::new(o, f.z().as_vec(), f.x().as_vec())
                    .and_then(|f| Torus::new(f, Length::from_mm(centre[0]), to, t.sense()).ok())
                    .map(Surface::Torus)
            }
            _ => None,
        };
        made.ok_or(NoRoll::Unread)
    }

    /// Whether the near round is tangent to `flat` from an inside corner, its centre out of the material, or
    /// from an outside edge; `None` where it is not tangent to it.
    #[must_use]
    pub fn rests_on(&self, flat: Face<'_>) -> Option<bool> {
        let Line2 { n, h, .. } = self.line(flat)?;
        let over = dot(n, self.near.centre) - h;
        ((over.abs() - self.near.radius).abs() <= self.zone).then_some(over > 0.0)
    }

    /// Whether the near round may roll with `flat`: every other face it runs along lies in the plane of `flat`
    /// and goes with it, as `goes` says. One that rests on the far round for a part of its length and on a
    /// wall for the rest has no one place.
    #[must_use]
    pub fn free(&self, body: &Brep, flat: FaceId, goes: impl Fn(FaceId) -> bool) -> bool {
        let line = |f| body.face(f).and_then(|f| self.line(f));
        self.beside.iter().all(|&g| {
            g == flat
                || goes(g)
                    && line(g).zip(line(flat)).is_some_and(|(p, q)| {
                        let turn = less(p.n, q.n);
                        (p.h - q.h).abs() <= self.zone
                            && dot(turn, turn).sqrt() * self.near.radius <= self.zone
                    })
        })
    }

    /// The near round's radius.
    #[must_use]
    pub const fn radius(&self) -> Length {
        Length::from_mm(self.near.radius)
    }

    /// The far round.
    #[must_use]
    pub const fn far(&self) -> FaceId {
        self.far.face
    }
}

/// The circle through `p` about the axis of the circle `c`, run as `c` runs.
pub(crate) fn circle_through(c: &scx_curve::Circle, p: Point3) -> Option<scx_curve::Circle> {
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let up = (p - o).dot(z);
    let out = (p - o) - z * up;
    let frame = Frame::new(o + z * up, z, c.frame().x().as_vec())?;
    scx_curve::Circle::new(frame, Length::from_mm(out.length()), c.sense()).ok()
}
