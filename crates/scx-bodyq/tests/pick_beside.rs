// Written for solidcorex. Apache-2.0.
//! `pick` (ray) and `pick_first` from a start beside a trimmed face, on every kind of analytic
//! surface and wherever its seam runs (issue #1378): a hit exactly where the ray meets the face as
//! trimmed, or comes within the aperture of it, at the right depth and distance.
//!
//! Each face is a window of a surface about z, `phi` by the place along its meridian, the window
//! the same whatever way the surface's seam points. What is right is read from the window alone:
//! the signed distance to the surface and to the window's four sides, each in closed form, sampled
//! along the ray and refined.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_base::hash::Rng;
use scx_bodyq::{RayPicked, pick, pick_first};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EntityKind, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, hypot, sin_cos, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

/// The cone's half-angle: it widens upward.
const WIDENS: f64 = 0.35;
/// The window's `phi`.
const ROUND: [f64; 2] = [-0.7, 0.9];
/// How far from an aperture, a side of the window or a touch a judged ray keeps.
const CLEAR: f64 = 1e-3;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Plane,
    Cylinder,
    Cone,
    Sphere,
    Torus,
}

const KINDS: [Kind; 5] = [
    Kind::Plane,
    Kind::Cylinder,
    Kind::Cone,
    Kind::Sphere,
    Kind::Torus,
];

/// The direction at `phi` about z.
fn out(phi: f64) -> Vec3 {
    let (s, c) = sin_cos(phi);
    Vec3::new(c, s, 0.0)
}

impl Kind {
    /// The window along the meridian: the plane's distance from the axis, the height on the
    /// cylinder and the cone, the angle up from the equator on the sphere and the torus' tube.
    const fn along(self) -> [f64; 2] {
        match self {
            Self::Plane => [3.0, 6.0],
            Self::Cylinder | Self::Cone => [1.0, 4.0],
            Self::Sphere => [-0.4, 0.6],
            Self::Torus => [-0.9, 1.2],
        }
    }

    /// The length one unit of the meridian's place runs.
    fn scale(self) -> f64 {
        match self {
            Self::Plane | Self::Cylinder => 1.0,
            Self::Cone => 1.0 / sin_cos(WIDENS).1,
            Self::Sphere => 5.0,
            Self::Torus => 2.0,
        }
    }

    /// The surface with its seam at `seam` about z.
    fn surface(self, seam: f64) -> Surface {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, out(seam)).unwrap();
        let mm = Length::from_mm;
        let on = Sense::Forward;
        match self {
            Self::Plane => Surface::Plane(Plane::new(f)),
            Self::Cylinder => Surface::Cylinder(Cylinder::new(f, mm(4.0), on).unwrap()),
            Self::Cone => Surface::Cone(Cone::new(f, mm(4.0), WIDENS, on).unwrap()),
            Self::Sphere => Surface::Sphere(Sphere::new(f, mm(5.0), on).unwrap()),
            Self::Torus => Surface::Torus(Torus::new(f, mm(6.0), mm(2.0), on).unwrap()),
        }
    }

    /// The distance from the axis and the height of the meridian's place `v`.
    fn meridian(self, v: f64) -> [f64; 2] {
        let (s, c) = sin_cos(v);
        match self {
            Self::Plane => [v, 0.0],
            Self::Cylinder => [4.0, v],
            Self::Cone => [4.0 + tan(WIDENS) * v, v],
            Self::Sphere => [5.0 * c, 5.0 * s],
            Self::Torus => [6.0 + 2.0 * c, 2.0 * s],
        }
    }

    fn point(self, phi: f64, v: f64) -> Point3 {
        let [r, z] = self.meridian(v);
        Point3::new(0.0, 0.0, z) + out(phi) * r
    }

    /// The normal out at `(phi, v)`; the plane's is z.
    fn normal(self, phi: f64, v: f64) -> Vec3 {
        let (s, c) = match self {
            Self::Plane => return Vec3::Z,
            Self::Cylinder => (0.0, 1.0),
            Self::Cone => sin_cos(-WIDENS),
            Self::Sphere | Self::Torus => sin_cos(v),
        };
        out(phi) * c + Vec3::Z * s
    }

    /// The signed distance from the surface, and the foot's `phi` and `v`.
    fn foot(self, p: Point3) -> (f64, [f64; 2]) {
        let (r, z) = (hypot(p.x, p.y), p.z);
        let (gap, v) = match self {
            Self::Plane => (z, r),
            Self::Cylinder => (r - 4.0, z),
            Self::Cone => {
                let (s, c) = sin_cos(WIDENS);
                let gap = (r - 4.0) * c - z * s;
                (gap, z + gap * s)
            }
            Self::Sphere => (hypot(r, z) - 5.0, atan2(z, r)),
            Self::Torus => (hypot(r - 6.0, z) - 2.0, atan2(z, r - 6.0)),
        };
        (gap, [atan2(p.y, p.x), v])
    }

    /// How far inside the window the foot `[phi, v]` lies, along the surface; negative outside.
    fn inside(self, [phi, v]: [f64; 2]) -> f64 {
        let [a, b] = self.along();
        let round = self.meridian(v)[0] * (phi - ROUND[0]).min(ROUND[1] - phi);
        round.min(self.scale() * (v - a).min(b - v))
    }

    /// The window's sides: about z at each end of its meridian, and its meridian at each `phi`.
    fn sides(self) -> [Side; 4] {
        let [a, b] = self.along();
        let hoop = |v: f64| {
            let [r, z] = self.meridian(v);
            Side::Arc(Point3::new(0.0, 0.0, z), [Vec3::X, Vec3::Y], r, ROUND)
        };
        let up = |phi: f64| match self {
            Self::Sphere => Side::Arc(Point3::ORIGIN, [out(phi), Vec3::Z], 5.0, [a, b]),
            Self::Torus => {
                let c = Point3::ORIGIN + out(phi) * 6.0;
                Side::Arc(c, [out(phi), Vec3::Z], 2.0, [a, b])
            }
            _ => Side::Line(self.point(phi, a), self.point(phi, b)),
        };
        [hoop(a), up(ROUND[1]), hoop(b), up(ROUND[0])]
    }

    /// The distance from `p` to the window.
    fn distance(self, p: Point3) -> f64 {
        let (gap, foot) = self.foot(p);
        if self.inside(foot) >= 0.0 {
            return gap.abs();
        }
        let sides = self.sides().map(|s| s.distance(p));
        sides.into_iter().fold(f64::INFINITY, f64::min)
    }

    /// The window as a sheet of one face, both its sides the outside.
    fn sheet(self, seam: f64) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let ([a, b], [l, r]) = (self.along(), ROUND);
        let at = [(l, a), (r, a), (r, b), (l, b)]
            .map(|(phi, v)| d.add_vertex(VertexRecord::new(self.point(phi, v))).unwrap());
        // each side runs up its own parameter
        let ends: [[VertexId; 2]; 4] = [[0, 1], [1, 2], [3, 2], [0, 3]].map(|e| e.map(|k| at[k]));
        let edges: Vec<_> = self
            .sides()
            .into_iter()
            .zip(ends)
            .map(|(s, ends)| d.add_edge(EdgeGeom::new(s.shape(), ends)).unwrap())
            .collect();
        let [on, back] = [Sense::Forward, Sense::Reversed];
        // counter-clockwise from outside; the plane's `phi` by distance runs the other way round
        let mut ring = vec![
            (edges[0], on),
            (edges[1], on),
            (edges[2], back),
            (edges[3], back),
        ];
        if self == Self::Plane {
            ring = vec![
                (edges[3], on),
                (edges[2], on),
                (edges[1], back),
                (edges[0], back),
            ];
        }
        let surface = self.surface(seam);
        let loops = d.exact_loops(&surface, &[ring], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

/// A side of a window.
#[derive(Clone, Copy)]
enum Side {
    /// About a centre, from the first direction towards the second, of a radius, between angles.
    Arc(Point3, [Vec3; 2], f64, [f64; 2]),
    Line(Point3, Point3),
}

impl Side {
    fn shape(self) -> EdgeShape {
        let (curve, [a, b]) = match self {
            Self::Arc(c, [x, y], r, over) => {
                let f = Frame::new(c, x.cross(y), x).unwrap();
                let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
                (Curve::Circle(c), over)
            }
            Self::Line(p, q) => (Curve::Line(Line::new(p, q - p).unwrap()), [0.0, 1.0]),
        };
        let interval = Extent1d::new(a, b).unwrap();
        EdgeShape::Curve { curve, interval }
    }

    fn distance(self, p: Point3) -> f64 {
        match self {
            Self::Arc(c, [x, y], r, [a, b]) => {
                let w = p - c;
                let (u, v) = (w.dot(x), w.dot(y));
                let at = |t: f64| {
                    let (s, k) = sin_cos(t);
                    p.distance(c + x * (r * k) + y * (r * s))
                };
                let t = atan2(v, u);
                if t >= a && t <= b {
                    at(t)
                } else {
                    at(a).min(at(b))
                }
            }
            Self::Line(a, b) => {
                let t = (p - a).dot(b - a) / (b - a).dot(b - a);
                p.distance(a + (b - a) * t.clamp(0.0, 1.0))
            }
        }
    }
}

/// What a ray meets of the window.
enum Meets {
    /// The depths where it crosses the window.
    Crosses(Vec<f64>),
    /// It crosses nothing, and comes this near.
    Nears(f64),
    /// It touches the surface, or crosses it on a side of the window, or nearly.
    Unjudged,
}

/// What the ray from `o` along the unit `d` meets of the window.
fn meets(kind: Kind, o: Point3, d: Vec3) -> Meets {
    const STEP: f64 = 0.01;
    let at = |t: f64| o + d * t;
    let gap = |t: f64| kind.foot(at(t)).0;
    let ts: Vec<f64> = (0..3000).map(|k| f64::from(k) * STEP).collect();
    let gaps: Vec<f64> = ts.iter().map(|&t| gap(t)).collect();
    let mut crosses = Vec::new();
    for (k, w) in gaps.windows(2).enumerate() {
        if w[0] * w[1] < 0.0 {
            let (mut lo, mut hi) = (ts[k], ts[k + 1]);
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if gap(m) * w[0] > 0.0 { lo = m } else { hi = m }
            }
            let inside = kind.inside(kind.foot(at(lo)).1);
            if inside.abs() < CLEAR {
                return Meets::Unjudged;
            }
            if inside > 0.0 {
                crosses.push(lo);
            }
        }
    }
    // a touch between two samples of one side
    let touch = gaps.windows(3).any(|w| {
        let same = w[0] * w[1] > 0.0 && w[1] * w[2] > 0.0;
        same && w[1].abs() < CLEAR && w[1].abs() <= w[0].abs().min(w[2].abs())
    });
    if touch {
        return Meets::Unjudged;
    }
    if !crosses.is_empty() {
        return Meets::Crosses(crosses);
    }
    let near = |t: f64| kind.distance(at(t.max(0.0)));
    let least = |best: f64, &t: &f64| if near(t) < near(best) { t } else { best };
    let best = ts.iter().fold(0.0, least);
    let (mut lo, mut hi) = (best - STEP, best + STEP);
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if near(a) < near(b) { hi = b } else { lo = a }
    }
    Meets::Nears(near(0.5 * (lo + hi)).min(near(best)))
}

fn faces(b: &Brep, o: Point3, d: Vec3, aperture: f64) -> Vec<RayPicked> {
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    let a = Length::from_mm(aperture);
    let all = pick(b, o, d, EntityKind::Face, a, &mut w, &stop).unwrap();
    let first = pick_first(b, o, d, a, &mut w, &stop).unwrap();
    assert_eq!(first, all.first().copied(), "from {o:?} along {d:?}");
    all
}

/// Where the seam runs: on the far side of the axis, through the window, a hundredth of a radian
/// inside and outside one of its sides, and along that side.
const SEAMS: [f64; 5] = [PI, 0.2, ROUND[1] - 0.01, ROUND[1] + 0.01, ROUND[1]];

/// A ray from beside the face straight at it meets it, and straight away from it is as far from it
/// as its start: on either side of the face, at places over all of the window.
#[test]
fn a_ray_from_beside_a_face_meets_it_or_leaves_it_from_its_start() {
    for kind in KINDS {
        for seam in SEAMS {
            let body = kind.sheet(seam);
            let [a, b] = kind.along();
            for (i, j) in (1..8).flat_map(|i| (1..8).map(move |j| (i, j))) {
                let part = |[a, b]: [f64; 2], k: i32| a + (b - a) * f64::from(k) / 8.0;
                let (phi, v) = (part(ROUND, i), part([a, b], j));
                let (p, n) = (kind.point(phi, v), kind.normal(phi, v));
                for (h, side) in [(0.01, 1.0), (0.01, -1.0), (0.25, 1.0), (0.25, -1.0)] {
                    let what = format!("{kind:?}, seam {seam}, ({phi}, {v}), {h} by {side}");
                    let (o, away) = (p + n * (h * side), n * side);
                    for aperture in [0.0, 0.5 * h, 2.0 * h] {
                        let hits = faces(&body, o, -away, aperture);
                        assert_eq!(hits.len(), 1, "{what} at it: {hits:?}");
                        assert_eq!(hits[0].distance, 0.0, "{what}");
                        assert!((hits[0].depth - h).abs() < 1e-9, "{what}: {hits:?}");
                        assert!(hits[0].at.distance(p) < 1e-9, "{what}: {hits:?}");
                        // away from it, out of the hollow of a round one across to nothing
                        let hits = faces(&body, o, away, aperture);
                        let near = usize::from(aperture > h);
                        assert_eq!(hits.len(), near, "{what} away: {hits:?}");
                        for hit in hits {
                            assert_eq!(hit.depth, 0.0, "{what}");
                            assert!((hit.distance - h).abs() < 1e-9, "{what}: {hit:?}");
                            assert!(hit.at.distance(p) < 1e-9, "{what}: {hit:?}");
                        }
                    }
                }
            }
        }
    }
}

/// Rays every way from beside the window and from beside the surface past its sides: at the
/// window, at the surface past it, and any way at all.
#[test]
fn a_ray_from_beside_a_face_picks_it_where_it_meets_the_face_as_trimmed() {
    for kind in KINDS {
        let mut rng = Rng::new(1378);
        let mut part = |[a, b]: [f64; 2], past: f64| {
            let wide = past * (b - a);
            a - wide + (b - a + 2.0 * wide) * rng.next_f64()
        };
        let bodies = SEAMS.map(|seam| (seam, kind.sheet(seam)));
        let [mut met, mut passed, mut neared, mut unjudged, mut shallower] = [0; 5];
        for k in 0..600 {
            let (phi, v) = (part(ROUND, 0.1), part(kind.along(), 0.1));
            let h = part([0.01, 0.3], 0.0) * if k % 2 == 0 { 1.0 } else { -1.0 };
            let o = kind.point(phi, v) + kind.normal(phi, v) * h;
            let any = |part: &mut dyn FnMut([f64; 2], f64) -> f64| {
                Vec3::new(
                    part([-1.0, 1.0], 0.0),
                    part([-1.0, 1.0], 0.0),
                    part([-1.0, 1.0], 0.0),
                )
            };
            let d = if k % 3 == 0 {
                any(&mut part)
            } else {
                kind.point(part(ROUND, 0.3), part(kind.along(), 0.3)) - o
            };
            let d = d.normalized().unwrap().as_vec();
            let meets = meets(kind, o, d);
            for (seam, body) in &bodies {
                let what = format!("{kind:?}, seam {seam}, from {o:?} along {d:?}");
                for aperture in [0.0, 0.1, 0.4] {
                    let hits = faces(body, o, d, aperture);
                    match &meets {
                        Meets::Unjudged => unjudged += 1,
                        Meets::Crosses(at) => {
                            assert_eq!(hits.len(), at.len(), "{what}: {hits:?}, {at:?}");
                            for (hit, t) in hits.iter().zip(at) {
                                assert_eq!(hit.distance, 0.0, "{what}");
                                assert!((hit.depth - t).abs() < 1e-6, "{what}: {hit:?}, {t}");
                            }
                            met += 1;
                        }
                        Meets::Nears(by) if (by - aperture).abs() < CLEAR => unjudged += 1,
                        Meets::Nears(by) => {
                            let near = usize::from(*by < aperture);
                            assert_eq!(hits.len(), near, "{what}, {by} off: {hits:?}");
                            for hit in hits {
                                let more = hit.distance - by;
                                assert!(more > -1e-6 && hit.distance < aperture, "{what}: {hit:?}");
                                shallower += i32::from(more > 1e-6);
                            }
                            if near == 1 { neared += 1 } else { passed += 1 }
                        }
                    }
                }
            }
        }
        let counts = format!("{kind:?}: {met} {passed} {neared} {unjudged} {shallower}");
        println!("{counts}");
        assert!(met > 1000 && passed > 1000 && neared > 500, "{counts}");
        assert!(unjudged < 900, "{counts}");
        assert_eq!(shallower, 0, "{counts}");
    }
}
