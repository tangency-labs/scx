// Written for solidcorex. Apache-2.0.
//! Whether a body and the sweep the file has for it differ by no more than the rounding of the
//! numbers that are written (issue 705).
//!
//! A profile in a plane turned against the part's axes is written with its points in space. Read
//! again they are rounded, so their sweep is the same body but for its last digits.
//!
//! - **The allowance is the file's.** A number is worth its last place there, the step to the next
//!   number that can be written: `10.` is known as well as `10.000000000000002` is. [`Digits::at`] adds
//!   up how far those of a point of the profile, of its plane and of the sweep can move the point of the
//!   body they are swept to. Nothing of it is a constant, and it is never more than the document's zone.
//! - **The whole of each face.** The two have the same faces, edges and vertices, on surfaces and curves
//!   of the same kinds, a spline with the same knots and weights. Each is then the same combination, no
//!   part of it negative and one in all, of a few points: the ends of a line, the corners of the
//!   squares about a circle, the poles of a spline. The allowance is asked at these points, its
//!   controls: each may be as far off as is allowed at it. A point between them is then no farther off
//!   than the greatest of these. That can be more than [`Digits::at`] is there, as in the middle of a
//!   face about the part's origin, whose own numbers are smaller.
//! - **The zone by itself.** No control is ever allowed more than the zone, so no point is off by more.
//! - **An image is no number of the file.** That of an edge in the parameters of a face is made anew from
//!   the edge, and does not move the body. The two are only one where they are nowhere farther apart
//!   than the zone, but for whole turns of a face about its surface: the same for all its edges.
//! - **Differences first.** The numbers of the two are subtracted before anything is made of them. They
//!   are so close that this is exact, and what follows is rounded in proportion.
//! - **All else differs:** another kind, a surface with no such points (a procedural one), other knots,
//!   another accuracy.

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use scx_brep::{Brep, EdgeShape, EdgeUse, FaceRecord, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::solids::{Swung, Way};

/// The square about a circle of radius 1, its corners and the middles of its sides: each quarter of
/// the circle is a combination of three of them.
const SQUARE: [[f64; 2]; 8] = [
    [1.0, 0.0],
    [1.0, 1.0],
    [0.0, 1.0],
    [-1.0, 1.0],
    [-1.0, 0.0],
    [-1.0, -1.0],
    [0.0, -1.0],
    [1.0, -1.0],
];

/// What the last place of `x` is worth: the step to the next number. All places of a zero are known.
fn worth(x: f64) -> f64 {
    let x = x.abs();
    if x == 0.0 { 0.0 } else { x.next_up() - x }
}

/// How far the last places of its three numbers can move `v`.
fn worth3(v: Vec3) -> f64 {
    v.map(worth).length()
}

fn worth_of(d: UnitVec3) -> f64 {
    worth3(d.as_vec())
}

/// What the numbers of a sweep in the file are worth, at each point of its body.
#[derive(Debug)]
pub(super) struct Digits {
    by: Swung,
    /// The document's zone (mm).
    most: f64,
}

impl Digits {
    /// Never more than `most` (mm).
    pub(super) fn new(by: Swung, most: f64) -> Self {
        Self { by, most }
    }

    /// The point of the profile that is swept to `x`.
    fn foot(&self, x: Point3) -> Point3 {
        let f = &self.by.frame;
        let from = x - f.origin();
        match self.by.way {
            Way::Along { direction, .. } => x - direction.as_vec() * self.along(x, direction),
            Way::About { side, .. } => {
                let axis = f.y().as_vec();
                let high = from.dot(axis);
                let out = (from - axis * high).length();
                f.origin() + axis * high + f.x().as_vec() * (side * out)
            }
        }
    }

    /// How far (mm) `x` is off the profile's plane, along `direction`.
    fn along(&self, x: Point3, direction: UnitVec3) -> f64 {
        let up = self.by.frame.z().as_vec();
        (x - self.by.frame.origin()).dot(up) / direction.as_vec().dot(up)
    }

    /// What the two directions of the profile's plane are worth 1 mm from its point.
    fn axes(&self) -> f64 {
        worth_of(self.by.frame.x()) + worth_of(self.by.frame.z())
    }

    /// How far (mm) the last digits of the file's numbers can move the point `x` of the body: those of
    /// the point of the profile that is swept there, of the profile's plane, of the sweep, and `cut`,
    /// those of the curves that end there ([`Self::cuts`]).
    fn at(&self, x: Point3, cut: f64) -> f64 {
        let (f, foot) = (&self.by.frame, self.foot(x));
        let origin = worth3(f.origin().to_vec());
        let off = (foot - f.origin()).length();
        let swept = match self.by.way {
            Way::Along { direction, depth } => {
                let along = self.along(x, direction);
                origin + along.abs() * worth_of(direction) + (along / depth).abs() * worth(depth)
            }
            Way::About { angle, .. } => {
                let out = (foot - f.origin()).dot(f.x().as_vec()).abs();
                // The axis's point is one of the plane, and a turn can take it twice as far.
                3.0 * origin + off * worth_of(f.y()) + out * worth(angle)
            }
        };
        (worth3(foot.to_vec()) + off * self.axes() + swept + cut).min(self.most)
    }

    /// What the numbers of the curves of the profile are worth where they end, for each vertex of
    /// `made`: the most of those that end there.
    ///
    /// A corner is a point of the file, but it is read as the end of a curve that is written by its own
    /// numbers. A corner at the part's origin has no digits to lose, and is still where a line of
    /// 20 mm comes from.
    fn cuts(&self, made: &Brep) -> BTreeMap<VertexId, f64> {
        let mut cuts = BTreeMap::new();
        for e in made.edges() {
            let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                continue;
            };
            let own = self.cut(curve, *interval);
            for v in e.ends() {
                let most = cuts.entry(v).or_insert(0.0_f64);
                *most = most.max(own);
            }
        }
        cuts
    }

    /// What the numbers of `curve` are worth at its ends. None of them are the file's where it is the way
    /// of a corner in the sweep; and a spline ends in points of its own, as [`Self::at`] has them.
    fn cut(&self, curve: &Curve, over: Extent1d) -> f64 {
        match (curve, self.by.way) {
            // Written as a point and a direction.
            (Curve::Line(l), _) => {
                let ends = [over.min(), over.max()].map(|t| self.foot(l.point(t)));
                let along = ends[1] - ends[0];
                let long = along.length();
                match along.normalized() {
                    Some(d) if long > self.most => {
                        let [a, b] = ends.map(|p| worth3(p.to_vec()));
                        a.max(b) + long * worth_of(d)
                    }
                    _ => 0.0,
                }
            }
            // About the axis.
            (Curve::Circle(c), Way::About { .. })
                if c.frame().z().as_vec().dot(self.by.frame.y().as_vec()).abs() > 0.5 =>
            {
                0.0
            }
            // Written as a centre, two directions and a radius.
            (Curve::Circle(c), _) => {
                let r = c.radius().mm();
                worth3(self.foot(c.frame().origin()).to_vec()) + worth(r) + r * self.axes()
            }
            _ => 0.0,
        }
    }

    /// Whether the control `x` of the sweep and what is `off` from it in the body can be one point of
    /// the file, of curves that are worth `cut` there. It says nothing of the points between controls
    /// but that they are off by no more than the controls are.
    fn hold(&self, (x, off): (Point3, Vec3), cut: f64) -> bool {
        // Not where one of them is `NaN`.
        off.length() <= self.at(x, cut)
    }

    /// Whether the body `is` is `made`, the sweep in the file, but for the last digits of its numbers.
    /// The work is that of `made`, however large the other is.
    pub(super) fn same(&self, made: &Brep, is: &Brep) -> bool {
        if !same_topology(made, is) {
            return false;
        }
        let cuts = self.cuts(made);
        // An edge and a face are made of the curve that all their corners are on.
        let cut = |of: &mut dyn Iterator<Item = VertexId>| {
            of.filter_map(|v| cuts.get(&v).copied())
                .reduce(f64::min)
                .unwrap_or(0.0)
        };
        let mut vertices = made.vertices().zip(is.vertices());
        let mut edges = made.edges().zip(is.edges());
        let mut faces = made.faces().zip(is.faces());
        vertices.all(|(a, b)| {
            let own = cut(&mut std::iter::once(a.id()));
            self.hold((a.point(), b.point() - a.point()), own)
        }) && edges.all(|(a, b)| {
            let own = cut(&mut a.ends().into_iter());
            self.same_edge(&a.geometry().shape, &b.geometry().shape, own)
        }) && faces.all(|(a, b)| {
            let mut corners = a.uses().flat_map(|u| u.edge().ends());
            self.same_face(a.record(), b.record(), cut(&mut corners))
        })
    }

    fn same_edge(&self, a: &EdgeShape, b: &EdgeShape, cut: f64) -> bool {
        let (a, b, over) = match (a, b) {
            (EdgeShape::Collapsed, EdgeShape::Collapsed) => return true,
            (
                EdgeShape::Curve { curve, interval },
                EdgeShape::Curve {
                    curve: other,
                    interval: over,
                },
            ) => (curve, other, [*interval, *over]),
            _ => return false,
        };
        match (a, b) {
            (Curve::Line(a), Curve::Line(b)) => ends(over).iter().all(|&[s, t]| {
                let off = b.origin() - a.origin() + (b.direction() - a.direction()) * s;
                self.hold((a.point(s), off + b.direction() * (t - s)), cut)
            }),
            (Curve::Circle(a), Curve::Circle(b)) => {
                let (f, g, r) = (a.frame(), b.frame(), [a.radius().mm(), b.radius().mm()]);
                // Where on it the edge is, its ends say. Here only that it is not somewhere else.
                let along = (slid(f, g) + later(over)) * r[0];
                a.sense() == b.sense()
                    && along <= self.most
                    && ring([*f, *g], [r[0], r[1] - r[0]], [0.0; 2]).all(|p| self.hold(p, cut))
            }
            (Curve::Nurbs(a), Curve::Nurbs(b)) => {
                over[0] == over[1]
                    && a.knot_vector() == b.knot_vector()
                    && a.weights() == b.weights()
                    && self.same_poles(a.points(), b.points(), cut)
            }
            _ => false,
        }
    }

    fn same_poles(&self, a: &[[f64; 3]], b: &[[f64; 3]], cut: f64) -> bool {
        let mut poles = a.iter().zip(b);
        a.len() == b.len()
            && poles.all(|(a, b)| {
                let a = Point3::from_array(*a);
                self.hold((a, Point3::from_array(*b) - a), cut)
            })
    }

    fn same_face(&self, a: &FaceRecord, b: &FaceRecord, cut: f64) -> bool {
        match (&a.surface, &b.surface) {
            (Surface::Plane(f), Surface::Plane(g)) => {
                uses(a, b).all(|(a, b)| self.same_in_plane([f.frame(), g.frame()], a, b, cut))
            }
            (Surface::Nurbs(f), Surface::Nurbs(g)) => {
                let along = |x| f.knot_vector(x) == g.knot_vector(x) && f.period(x) == g.period(x);
                along(ParamAxis::U)
                    && along(ParamAxis::V)
                    && f.weights() == g.weights()
                    && self.same_poles(f.points().points(), g.points().points(), cut)
                    && uses(a, b).all(|(a, b)| a.geom == b.geom)
            }
            (f, g) => Round::of(f, g).is_some_and(|round| self.same_round(&round, a, b, cut)),
        }
    }

    /// Whether the planes of the frames are one where the edge is that has the image `a` in the one and
    /// `b` in the other, and whether that is one edge.
    fn same_in_plane(&self, [f, g]: [&Frame; 2], a: &EdgeUse, b: &EdgeUse, cut: f64) -> bool {
        let [x, y, z] = [g.x(), g.y(), g.z()].map(UnitVec3::as_vec);
        let [dx, dy] = [x - f.x().as_vec(), y - f.y().as_vec()];
        let origin = g.origin() - f.origin();
        let Some((points, along)) = in_plane(&a.geom, &b.geom) else {
            return false;
        };
        points.into_iter().all(|[[u, v], [du, dv]]| {
            let off = origin + dx * u + dy * v + x * du + y * dv;
            let at = f.to_world(Point3::new(u, v, 0.0));
            self.hold((at, z * off.dot(z)), cut) && off.length() + along <= self.most
        })
    }

    fn same_round(&self, round: &Round, a: &FaceRecord, b: &FaceRecord, cut: f64) -> bool {
        // A face is as high as its edges.
        let mut high = [f64::INFINITY, f64::NEG_INFINITY];
        let (mut turned, mut along) = (0.0_f64, 0.0_f64);
        // Where the seam of the surface is where the face starts, the rounding decides whether that is
        // at the start of a turn or at the end. The whole face is so many turns on then.
        let mut turns = None;
        for (a, b) in uses(a, b) {
            let Some(Images { ends, more }) = round.images(&a.geom, &b.geom) else {
                return false;
            };
            for [[angle, on], [other, over]] in ends {
                let [round, up] = *turns.get_or_insert_with(|| {
                    let turn = |by: f64| (by / TAU).round() * TAU;
                    let up = if round.is_level() {
                        0.0
                    } else {
                        turn(over - on)
                    };
                    [turn(other - angle), up]
                });
                high = [high[0].min(on), high[1].max(on)];
                (turned, along) = (
                    turned.max((other - round - angle).abs() + more[0]),
                    along.max((over - up - on).abs() + more[1]),
                );
            }
        }
        let turned = turned + slid(&round.frames[0], &round.frames[1]);
        let apart = round.apart(high, turned, along);
        round
            .points(high)
            .all(|(x, off)| self.hold((x, off), cut) && off.length() + apart <= self.most)
    }
}

/// The uses of two faces with the same loops.
fn uses<'a>(
    a: &'a FaceRecord,
    b: &'a FaceRecord,
) -> impl Iterator<Item = (&'a EdgeUse, &'a EdgeUse)> {
    let of = |f: &'a FaceRecord| f.loops.iter().flat_map(|l| &l.uses);
    of(a).zip(of(b))
}

/// The parameters at which two edges start, and those at which they end.
fn ends([a, b]: [Extent1d; 2]) -> [[f64; 2]; 2] {
    [[a.min(), b.min()], [a.max(), b.max()]]
}

/// How much later than the other the one is at its ends, at most.
fn later(over: [Extent1d; 2]) -> f64 {
    let [from, to] = ends(over).map(|[s, t]| (t - s).abs());
    from.max(to)
}

/// How far the direction that angles are counted from is turned from the one frame to the other.
fn slid(f: &Frame, g: &Frame) -> f64 {
    (g.x().as_vec() - f.x().as_vec()).length()
}

/// How far the x and y axes of `f` are from those of a frame with the z axis of `g`, turned about it
/// so that its x axis is where that of `f` falls on its plane. A circle about the z axis of `g` is the
/// same one in either frame; how far they are turned from each other is [`slid`]'s.
fn leaned(f: &Frame, g: &Frame) -> [Vec3; 2] {
    let [x, z, w] = [f.x(), f.z(), g.z()].map(UnitVec3::as_vec);
    let leans = w - z;
    // The x axis is square to its own z, so this is its height over the other plane; `flat` is how
    // long it is there, and one less that is `high * high / (1.0 + flat)`, without cancellation.
    let high = x.dot(leans);
    let flat = (1.0 - high * high).sqrt();
    let dx = (x * (high * high / (1.0 + flat)) - w * high) / flat;
    // The y axes are the products of the others.
    [dx, leans.cross(x + dx) + z.cross(dx)]
}

/// The corners of the square about the circle of radius `r` that is `h` up the first frame, each with
/// how far it is from it to that corner about the circle of radius `r + dr` that is `h + dh` up the
/// other. The squares are taken where they lie alike ([`leaned`]).
fn ring(
    [f, g]: [Frame; 2],
    [r, dr]: [f64; 2],
    [h, dh]: [f64; 2],
) -> impl Iterator<Item = (Point3, Vec3)> {
    let [x, y, z] = [f.x(), f.y(), f.z()].map(UnitVec3::as_vec);
    let (origin, off, up) = (f.origin(), g.origin() - f.origin(), g.z().as_vec() - z);
    let [dx, dy] = leaned(&f, &g);
    SQUARE.into_iter().map(move |[c, d]| {
        let out = x * c + y * d;
        let off = off + out * dr + (dx * c + dy * d) * (r + dr) + z * dh + up * (h + dh);
        (origin + out * r + z * h, off)
    })
}

/// The points in the plane that two images of an edge are the same combination of, of the one, and how
/// far each is to that of the other; and how far the one runs ahead of the other on a circle.
fn in_plane(a: &UseGeom, b: &UseGeom) -> Option<(Vec<[[f64; 2]; 2]>, f64)> {
    let (a, b, over) = match (a, b) {
        (UseGeom::Point(a), UseGeom::Point(b)) => {
            return Some((vec![[[a.x, a.y], [b.x - a.x, b.y - a.y]]], 0.0));
        }
        (
            UseGeom::Pcurve { curve, interval },
            UseGeom::Pcurve {
                curve: other,
                interval: over,
            },
        ) => (curve, other, [*interval, *over]),
        _ => return None,
    };
    match (a, b) {
        (Curve2::Line(a), Curve2::Line(b)) => {
            let end = |[s, t]: [f64; 2]| {
                let (at, d) = (a.point(s), b.direction());
                let off = b.origin() - a.origin() + (d - a.direction()) * s + d * (t - s);
                [[at.x, at.y], [off.x, off.y]]
            };
            Some((ends(over).map(end).to_vec(), 0.0))
        }
        (Curve2::Circle(a), Curve2::Circle(b)) => {
            let (r, s, f, g) = (a.radius().mm(), b.radius().mm(), a.frame(), b.frame());
            let [x, y, p, q] = [f.x(), f.y(), g.x(), g.y()].map(UnitVec2::as_vec);
            let corner = |[c, d]: [f64; 2]| {
                let out = x * c + y * d;
                let at = f.origin() + out * r;
                let turned = (p - x) * c + (q - y) * d;
                let off = g.origin() - f.origin() + out * (s - r) + turned * s;
                [[at.x, at.y], [off.x, off.y]]
            };
            (a.sense() == b.sense()).then(|| (SQUARE.map(corner).to_vec(), later(over) * r))
        }
        (Curve2::Nurbs(a), Curve2::Nurbs(b)) => {
            let same = over[0] == over[1]
                && a.knot_vector() == b.knot_vector()
                && a.weights() == b.weights();
            let poles = a.points().iter().zip(b.points());
            let each = |(a, b): (&[f64; 2], &[f64; 2])| [*a, [b[0] - a[0], b[1] - a[1]]];
            same.then(|| (poles.map(each).collect(), 0.0))
        }
        _ => None,
    }
}

/// Two surfaces of revolution of one kind, each about the z axis of its frame.
struct Round {
    frames: [Frame; 2],
    /// The parameters round the axis.
    arcs: [Arcs; 2],
    profile: Profile,
}

/// The two images of an edge on a surface about an axis.
struct Images {
    /// At its two ends, that of the one body and of the other, each as the angle about the axis and how
    /// far along the profile, a height or an angle.
    ends: [[[f64; 2]; 2]; 2],
    /// How much farther apart than at the ends they can be between them, in both.
    more: [f64; 2],
}

/// What is turned: the sizes of the one and of the other.
enum Profile {
    /// A line, for a cylinder or a cone: the radius at the origin, and how much more it is 1 mm up.
    Line { radius: [f64; 2], slope: [f64; 2] },
    /// A circle, for a sphere or a torus: how far out its middle is, its radius and the parameters
    /// round it.
    Circle {
        major: [f64; 2],
        minor: [f64; 2],
        arcs: Arcs,
    },
}

impl Round {
    fn of(a: &Surface, b: &Surface) -> Option<Self> {
        let turn = [Arcs::turn(1.0); 2];
        let (frames, senses, arcs, profile) = match (a, b) {
            (Surface::Cylinder(a), Surface::Cylinder(b)) => (
                [a.frame(), b.frame()],
                [a.sense(), b.sense()],
                [a.arcs(), b.arcs()],
                Profile::Line {
                    radius: [a.radius().mm(), b.radius().mm()],
                    slope: [0.0; 2],
                },
            ),
            (Surface::Cone(a), Surface::Cone(b)) => (
                [a.frame(), b.frame()],
                [a.sense(), b.sense()],
                turn,
                Profile::Line {
                    radius: [a.radius().mm(), b.radius().mm()],
                    slope: [a.slope(), b.slope()],
                },
            ),
            (Surface::Sphere(a), Surface::Sphere(b)) => (
                [a.frame(), b.frame()],
                [a.sense(), b.sense()],
                turn,
                Profile::Circle {
                    major: [0.0; 2],
                    minor: [a.radius().mm(), b.radius().mm()],
                    arcs: Arcs::half(),
                },
            ),
            (Surface::Torus(a), Surface::Torus(b)) => (
                [a.frame(), b.frame()],
                [a.sense(), b.sense()],
                turn,
                Profile::Circle {
                    major: [a.major().mm(), b.major().mm()],
                    minor: [a.minor().mm(), b.minor().mm()],
                    arcs: Arcs::turn(1.0),
                },
            ),
            _ => return None,
        };
        let frames = frames.map(|f| *f);
        (senses[0] == senses[1]).then_some(Self {
            frames,
            arcs,
            profile,
        })
    }

    /// The points that both surfaces are the same combination of where they are as high as `high`: of
    /// the one, and how far it is to that of the other.
    fn points(&self, high: [f64; 2]) -> impl Iterator<Item = (Point3, Vec3)> {
        // The size and how much more it is of the other, the two differences taken before they are added.
        let more =
            |[a, b]: [f64; 2], [c, d]: [f64; 2], by: f64| [a + c * by, (b - a) + (d - c) * by];
        // Each end of the line, or each corner about the circle: how far out and how far up, and how
        // much more that is of the other.
        let ends = match self.profile {
            Profile::Line { radius, slope, .. } => {
                high.map(|h| (more(radius, slope, h), [h, 0.0])).to_vec()
            }
            Profile::Circle { major, minor, .. } => SQUARE
                .map(|[c, d]| (more(major, minor, c), more([0.0; 2], minor, d)))
                .to_vec(),
        };
        let frames = self.frames;
        ends.into_iter().flat_map(move |(r, h)| ring(frames, r, h))
    }

    /// The images `a` and `b` of an edge.
    fn images(&self, a: &UseGeom, b: &UseGeom) -> Option<Images> {
        let [f, g] = self.arcs;
        let (ends, bent) = match (a, b) {
            (UseGeom::Point(a), UseGeom::Point(b)) => {
                let on = |p: &Point2, arcs: Arcs| [arcs.angle(p.x), self.on_profile(p.y)];
                ([[on(a, f), on(b, g)]; 2], [false; 2])
            }
            (
                UseGeom::Pcurve { curve, interval },
                UseGeom::Pcurve {
                    curve: other,
                    interval: over,
                },
            ) => {
                let [from, to] = ends([*interval, *over]);
                let both = |[s, t]: [f64; 2]| {
                    Some([self.on_curve(curve, s, f)?, self.on_curve(other, t, g)?])
                };
                // What is not linear in the angle is the same all along where the parameters are. That is
                // a pole, which an edge runs round once.
                let round = |l: &Line2| [l.origin().x, l.direction().x];
                let circle = !self.is_level();
                let bent = match (curve, other) {
                    (Curve2::Line(a), Curve2::Line(b)) => {
                        let same = round(a) == round(b) && f == g && interval == over;
                        [!same, circle]
                    }
                    (Curve2::AngleLine(a), Curve2::AngleLine(b)) if a.axis() == b.axis() => {
                        [a.axis() == AngleAxis::V, circle && a.axis() == AngleAxis::U]
                    }
                    _ => return None,
                };
                ([both(from)?, both(to)?], bent)
            }
            _ => return None,
        };
        let known = ends.as_flattened().as_flattened();
        if !known.iter().all(|x| x.is_finite()) {
            return None;
        }
        // Between its ends an angle stays between those there.
        let [[a, b], [c, d]] = ends;
        let turns = (c[0] - a[0]).abs() + (d[0] - b[0]).abs();
        let runs = (c[1] - a[1]).abs() + (d[1] - b[1]).abs();
        let more = [
            if bent[0] { turns } else { 0.0 },
            if bent[1] { runs } else { 0.0 },
        ];
        Some(Images { ends, more })
    }

    /// Whether the parameter along the profile is a height.
    fn is_level(&self) -> bool {
        matches!(self.profile, Profile::Line { .. })
    }

    /// How far along the profile the parameter `v` is, a height or an angle.
    fn on_profile(&self, v: f64) -> f64 {
        match self.profile {
            Profile::Line { .. } => v,
            Profile::Circle { arcs, .. } => arcs.angle(v),
        }
    }

    /// Where `curve` is at `t` on the surface with the parameters `round` about the axis, as
    /// [`Self::images`] has it.
    fn on_curve(&self, curve: &Curve2, t: f64, round: Arcs) -> Option<[f64; 2]> {
        match curve {
            Curve2::AngleLine(l) if l.offset() == 0.0 => {
                let other = l.other() + l.rate() * t;
                match (l.axis(), &self.profile) {
                    (AngleAxis::U, _) if l.arcs() == round => {
                        Some([l.angle(t), self.on_profile(other)])
                    }
                    (AngleAxis::V, Profile::Circle { arcs, .. }) if l.arcs() == *arcs => {
                        Some([round.angle(other), l.angle(t)])
                    }
                    _ => None,
                }
            }
            Curve2::Line(l) => {
                let at = l.point(t);
                Some([round.angle(at.x), self.on_profile(at.y)])
            }
            _ => None,
        }
    }

    /// How far (mm) two places are apart, at most, of which the one is `turned` about the axis from the
    /// other and `along` the profile, where both are as high as `high`.
    fn apart(&self, high: [f64; 2], turned: f64, along: f64) -> f64 {
        let (out, on) = match self.profile {
            Profile::Line { radius, slope } => {
                let [a, b] = high.map(|h| (radius[1] + slope[1] * h).abs());
                (a.max(b), fmath::hypot(1.0, slope[1]))
            }
            Profile::Circle { major, minor, .. } => (major[1] + minor[1], minor[1]),
        };
        turned * out + along * on
    }
}

/// Whether two bodies have the same regions, shells, faces, edges and vertices, by the same ids and in
/// the same order, each as accurate in the one as in the other.
fn same_topology(a: &Brep, b: &Brep) -> bool {
    let same = [
        a.regions().len() == b.regions().len(),
        a.shells().len() == b.shells().len(),
        a.faces().len() == b.faces().len(),
        a.edges().len() == b.edges().len(),
        a.vertices().len() == b.vertices().len(),
    ];
    let same_use =
        |a: &EdgeUse, b: &EdgeUse| a.edge == b.edge && a.sense == b.sense && a.bound == b.bound;
    same == [true; 5]
        && a.resolution() == b.resolution()
        && a.regions()
            .zip(b.regions())
            .all(|(a, b)| a.id() == b.id() && a.record() == b.record())
        && a.shells()
            .zip(b.shells())
            .all(|(a, b)| a.id() == b.id() && a.record() == b.record())
        && a.faces().zip(b.faces()).all(|(a, b)| {
            let (f, g) = (a.record(), b.record());
            a.id() == b.id()
                && f.sides == g.sides
                && f.loops.len() == g.loops.len()
                && f.loops
                    .iter()
                    .zip(&g.loops)
                    .all(|(l, m)| l.uses.len() == m.uses.len())
                && uses(f, g).all(|(a, b)| same_use(a, b))
        })
        && a.edges().zip(b.edges()).all(|(a, b)| {
            a.id() == b.id()
                && a.ends() == b.ends()
                && a.accuracy() == b.accuracy()
                && a.fins().eq(b.fins())
        })
        && a.vertices().zip(b.vertices()).all(|(a, b)| {
            a.id() == b.id()
                && a.accuracy() == b.accuracy()
                && a.crossing_runs() == b.crossing_runs()
        })
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Budget;
    use scx_num::math::Affine;
    use scx_p21::Exchange;

    use super::*;
    use crate::solids;

    const ZONE: f64 = 1e-5;
    /// The last place of a number from 1 to 2.
    const LAST: f64 = f64::EPSILON;

    fn along(origin: Point3, depth: f64) -> Digits {
        let frame = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
        let direction = Vec3::Z.normalized().unwrap();
        let way = Way::Along { direction, depth };
        Digits::new(Swung { frame, way }, ZONE)
    }

    #[test]
    fn a_number_is_worth_its_last_place() {
        for (x, places) in [
            (1.0, 1.0),
            (-1.5, 1.0),
            (2.0, 2.0),
            (10.0, 8.0),
            (30.0, 16.0),
            (0.25, 0.25),
        ] {
            assert_eq!(worth(x), places * LAST, "{x}");
        }
        assert_eq!(worth(0.0), 0.0);
        assert_eq!(worth(-0.0), 0.0);
    }

    /// By hand: `(3, 4, 0)` on the plane is worth 2 and 4 places, which are the root of 20. The plane's
    /// two directions are worth one place each at 5 mm from its point, and that is worth nothing. At the
    /// top 30 mm of a direction and the depth, 16 places, come on top.
    #[test]
    fn what_is_allowed_is_the_sum_of_the_numbers_a_point_is_made_of() {
        let digits = along(Point3::ORIGIN, 30.0);
        let foot = 20.0_f64.sqrt() + 2.0 * 5.0;
        for (up, more) in [(0.0, 0.0), (15.0, 15.0 + 8.0), (30.0, 30.0 + 16.0)] {
            let got = digits.at(Point3::new(3.0, 4.0, up), 0.0) / LAST;
            assert!((got - (foot + more)).abs() < 1e-12, "{up}: {got}");
        }
        // Where the body is far out so are its numbers.
        let far = along(Point3::new(1024.0, 0.0, 0.0), 30.0);
        let got = far.at(Point3::new(1027.0, 4.0, 0.0), 0.0) / LAST;
        let want = fmath::hypot(1024.0, 4.0) + 1024.0 + 10.0;
        assert!((got - want).abs() < 1e-9, "{got}");
    }

    /// By hand: a quarter turn about y takes `(3, 4, 0)` to `(0, 4, -3)`. It is worth what the point is,
    /// the plane's two directions and the axis at 5 mm, and the angle, 1 place, at 3 mm.
    #[test]
    fn a_turn_takes_the_numbers_with_it() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        for side in [1.0, -1.0] {
            let angle = std::f64::consts::FRAC_PI_2;
            let way = Way::About { side, angle };
            let digits = Digits::new(Swung { frame, way }, ZONE);
            let want = 20.0_f64.sqrt() + 3.0 * 5.0 + 3.0;
            for at in [[3.0, 4.0, 0.0], [0.0, 4.0, -3.0]] {
                let got = digits.at(Point3::from_array(at), 0.0) / LAST;
                assert!((got - want).abs() < 1e-12, "{at:?}: {got}");
            }
        }
        // The side the profile is on counts: 100 mm out of the axis at x = 100 is 200 or nothing.
        let frame = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let at = |side: f64| {
            let way = Way::About { side, angle: 1.0 };
            Digits::new(Swung { frame, way }, ZONE).at(Point3::new(100.0, 0.0, -100.0), 0.0) / LAST
        };
        assert!((at(1.0) - at(-1.0) - 128.0).abs() < 1e-9);
    }

    /// At 1e12 mm a number can be written to a tenth of a micrometre, and no more is allowed than the
    /// zone. At 1e9 it is still the last digit that counts.
    #[test]
    fn no_more_is_allowed_than_the_zone() {
        let far = |x: f64| along(Point3::new(x, 0.0, 0.0), 30.0).at(Point3::new(x, 0.0, 0.0), 0.0);
        assert!(worth(1e12) > ZONE);
        assert_eq!(far(1e12), ZONE);
        assert_eq!(far(1e9), 2.0 * worth(1e9));
        assert!(far(1e9) < ZONE);
    }

    /// `#8` sweeps a rectangle of 10 x 20 mm in a plane turned against all the axes: 30 mm up, or a
    /// quarter turn about an axis 5 mm beside it.
    fn swept(sweep: &str) -> (Brep, Digits) {
        let third = |v: [f64; 3]| v.map(|x| x / 3.0);
        let (n, x, y) = (
            third([1.0, 2.0, 2.0]),
            third([2.0, 1.0, -2.0]),
            third([-2.0, 2.0, -1.0]),
        );
        let at = |u: f64, v: f64| {
            let o = [7.0, -13.0, 11.0];
            [0, 1, 2].map(|i| o[i] + x[i] * u + y[i] * v)
        };
        let list = |v: [f64; 3]| format!("({:?},{:?},{:?})", v[0], v[1], v[2]);
        let corners = [[5.0, 0.0], [15.0, 0.0], [15.0, 20.0], [5.0, 20.0]];
        let points = (100..)
            .zip(corners)
            .map(|(id, [u, v])| format!("#{id}=CARTESIAN_POINT('',{});\n", list(at(u, v))));
        let points = points.collect::<Vec<_>>().concat();
        let edges = (0..4).map(|i| {
            let (from, to) = (100 + i, 100 + (i + 1) % 4);
            let [of, corner, edge, line] = [200, 210, 220, 230].map(|n| n + i);
            let end = 210 + (i + 1) % 4;
            format!(
                "#{of}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n#{corner}=VERTEX_POINT('',#{from});
#{edge}=EDGE_CURVE('',#{corner},#{end},#{line},.T.);\n#{line}=POLYLINE('',(#{from},#{to}));\n"
            )
        });
        let edges = edges.collect::<Vec<_>>().concat();
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',{});\n#2=DIRECTION('',{});\n#3=DIRECTION('',{});
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=PLANE('',#4);\n#6=FACE_SURFACE('',(#7),#5,.T.);
#7=FACE_BOUND('',#20,.T.);\n#8={sweep};\n#9=AXIS1_PLACEMENT('',#1,#10);\n#10=DIRECTION('',{});
#20=EDGE_LOOP('',(#200,#201,#202,#203));\n{points}{edges}ENDSEC;\nEND-ISO-10303-21;\n",
            list(at(0.0, 0.0)),
            list(n),
            list(x),
            list(y),
        );
        let ex: Exchange = scx_p21::parse(&text).unwrap().exchange;
        let (doc, mut own) = (Document::default(), PlainCx::new());
        let mut work = Budget::new(u64::MAX);
        let made = solids::rebuild_sweep(&ex, 8, 1e-5, &mut own.cx(&doc), &mut work);
        let (body, by) = made.unwrap();
        (body, Digits::new(by, ZONE))
    }

    const UP: &str = "EXTRUDED_FACE_SOLID('',#6,#2,30.)";
    const ROUND: &str = "REVOLVED_FACE_SOLID('',#6,#9,1.5707963267948966)";

    fn moved(body: &Brep, by: Vec3) -> Brep {
        let doc = Document::default();
        let mut edit = body.edit();
        edit.transform(&Affine::translation(by), &doc).unwrap();
        edit.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// Each corner about the other circle is where that circle's square has one: on its plane, and one or
    /// the root of two radii out. Leaned by 0.01, a bound of the first order alone is off by 5e-5 of the
    /// radius. How the other frame is turned about its own axis does not matter.
    #[test]
    fn the_square_about_a_leaned_circle_is_its_own() {
        let f = Frame::new(
            Point3::new(3.0, -4.0, 5.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::X,
        )
        .unwrap();
        let [x, y, z] = [f.x(), f.y(), f.z()].map(UnitVec3::as_vec);
        let origin = Point3::new(3.1, -4.2, 5.3);
        for lean in [x * 0.01, y * 0.01, x * -0.006 + y * 0.008, Vec3::ZERO] {
            for from in [x, y, x * 0.6131 - y] {
                let g = Frame::new(origin, z + lean, from).unwrap();
                let (r, s, h, k) = (7.0, 7.5, 20.0, 19.0);
                for ((at, off), [c, d]) in ring([f, g], [r, s - r], [h, k - h]).zip(SQUARE) {
                    let out = (at + off) - (origin + g.z().as_vec() * k);
                    assert!(out.dot(g.z().as_vec()).abs() < 1e-13, "{lean:?} {from:?}");
                    let want = s * fmath::hypot(c, d);
                    assert!((out.length() - want).abs() < 1e-13, "{lean:?} {from:?}");
                }
            }
        }
    }

    /// The bodies are moved by whole steps of 2^-48 mm, which is exact as no number of theirs is 32 or
    /// more. They are the same as far as the corner goes that may move least, and one step on they are not.
    #[test]
    fn just_inside_the_last_digits_is_the_body_and_just_outside_is_not() {
        for (what, sweep) in [("up", UP), ("round", ROUND)] {
            let (body, digits) = swept(sweep);
            assert!(digits.same(&body, &body), "{what}");
            let step = fmath::powi(0.5, 48);
            let cuts = digits.cuts(&body);
            let corners = body.vertices().map(|v| digits.at(v.point(), cuts[&v.id()]));
            let least = corners.fold(f64::INFINITY, f64::min);
            let last = (least / step).floor();
            assert!(last >= 1.0, "{what}: {least:e}");
            for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
                let by = |steps: f64| moved(&body, axis * (steps * step));
                for (v, w) in by(last).vertices().zip(body.vertices()) {
                    assert_eq!(v.point() - w.point(), axis * (last * step), "{what}");
                }
                assert!(!by(last).same_content(&body), "{what}");
                assert!(digits.same(&body, &by(last)), "{what} {axis:?}: {last}");
                assert!(
                    !digits.same(&body, &by(last + 1.0)),
                    "{what} {axis:?}: {last}"
                );
            }
        }
    }

    /// All that is more than a digit is another body, well within the zone too.
    #[test]
    fn a_body_that_is_moved_is_another() {
        for sweep in [UP, ROUND] {
            let (body, digits) = swept(sweep);
            for by in [1e-12, 1e-9, 9e-6, 1e-3, 1.0] {
                assert!(!digits.same(&body, &moved(&body, Vec3::X * by)), "{by:e}");
            }
        }
        // Another topology, and the same with other surfaces.
        let ((up, digits), (round, _)) = (swept(UP), swept(ROUND));
        assert_eq!(up.faces().len(), round.faces().len());
        assert!(!digits.same(&up, &round));
    }
}
