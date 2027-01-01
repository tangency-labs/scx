// Written for solidcorex. Apache-2.0.
//! The free sides between two walls that share no edge with another section than the ball's arc
//! (issue 610): a chord, a conic, and the smooth ones that take the walls' curvature.
//!
//! The numbers are the plane geometry's own. The ball of radius `r` that touches both walls has
//! its contacts `2 r sin(t / 2)` apart, `t` the angle between them at its centre. Beside the
//! filling its arc closes, a chord fills the arc's segment too, `r^2 (t - sin t) / 2`. A conic of
//! factor `rho` between the same contacts is the quadratic of weight `w = rho / (1 - rho)` whose
//! apex is where the two tangents meet, so it cuts from that segment's side a fixed share of the
//! triangle they close. That share, and what a slanting end takes, are added up here with no part
//! of the kernel. A smooth section leaves each wall as slowly as its order says, which is read
//! off the section itself.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::missing_panics_doc
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BetweenAsk, BetweenError, BlendedBetween, Chamfer, EdgeLaw, MadeBetween, MadeBlend, Size,
    blend_between,
};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, FaceId, RegionId, ShellRecord, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::{
    Fullness, LawRound, LeadIn, Measure, Rho, Section, SectionMemo, SmoothOrder, StationCache,
};

use crate::between_faces::{ask, moved, refused, run, walls};
use crate::between_lids::{ball, beyond, common, nodes, post, stood};
use crate::between_tapered::gauss;
use crate::plan::as_nurbs;
use crate::sc::b3::{block, close, cut, cylinder, full_clean, mm, p3, shells, union, vol, with_cx};

/// Two walls: a round one of this radius about the origin, and one of the other radius about
/// `(d, 0)`, or the flat one at `x = d`.
#[derive(Clone, Copy, Debug)]
struct Walls {
    first: f64,
    second: Option<f64>,
    d: f64,
}

const TWO: Walls = bosses(15.0, 15.0, 40.0);
const UNLIKE: Walls = bosses(15.0, 10.0, 35.0);
const FLAT: Walls = Walls {
    first: 15.0,
    second: None,
    d: 25.0,
};

const fn bosses(a: f64, b: f64, d: f64) -> Walls {
    Walls {
        first: a,
        second: Some(b),
        d,
    }
}

/// A ball in front of the gap: its centre, its two contacts, the angle between them there, and
/// the area between the middle line, the walls and its arc.
#[derive(Clone, Copy, Debug)]
struct Rolled {
    r: f64,
    centre: [f64; 2],
    feet: [[f64; 2]; 2],
    turn: f64,
    arc: f64,
}

impl Walls {
    fn gap(self) -> f64 {
        self.d - self.first - self.second.unwrap_or(0.0)
    }

    fn rolled(self, r: f64) -> Rolled {
        let Self { first: a, d, .. } = self;
        let share = a / (a + r);
        if let Some(b) = self.second {
            let x = (fmath::powi(a + r, 2) - fmath::powi(b + r, 2) + d * d) / (2.0 * d);
            let y = (fmath::powi(a + r, 2) - x * x).sqrt();
            let (at_a, at_b) = (fmath::atan2(y, x), fmath::atan2(y, d - x));
            let turn = PI - at_a - at_b;
            let other = b / (b + r);
            return Rolled {
                r,
                centre: [x, y],
                feet: [[x * share, y * share], [d + (x - d) * other, y * other]],
                turn,
                arc: d * y / 2.0 - (a * a * at_a + b * b * at_b + r * r * turn) / 2.0,
            };
        }
        let x = d - r;
        let y = (fmath::powi(a + r, 2) - x * x).sqrt();
        let at_a = fmath::atan2(y, x);
        Rolled {
            r,
            centre: [x, y],
            feet: [[x * share, y * share], [d, y]],
            turn: PI - at_a,
            arc: (d + r) * y / 2.0 - (a * a * at_a + r * r * (PI - at_a)) / 2.0,
        }
    }

    /// The two bosses, or the boss beside the block, over the heights `z`.
    fn posts(self, z: [f64; 2]) -> [Brep; 2] {
        let second = self.second.map_or_else(
            || block([self.d, -40.0, z[0]], [self.d + 12.0, 40.0, z[1]]),
            |b| post(self.d, b, z, 0.0),
        );
        [post(0.0, self.first, z, PI), second]
    }

    /// They on a plate, 30 high.
    fn body(self) -> Brep {
        stood(&self.posts([0.0, 30.0]))
    }

    fn sides(self, b: &Brep) -> [Vec<FaceId>; 2] {
        let second = self
            .second
            .map_or_else(|| flats(b, self.d), |r| walls(b, [self.d, 0.0], r));
        [walls(b, [0.0, 0.0], self.first), second]
    }

    /// The asks for the round in front and the one behind.
    fn asks(self, b: &Brep, wanted: &[(Size, Section); 2]) -> Vec<BetweenAsk> {
        let at = |y: f64| p3(self.first + self.gap() / 2.0, y, 3.0);
        [(0, 5.0), (1, -5.0)]
            .map(|(i, y)| BetweenAsk {
                sides: self.sides(b),
                size: wanted[i].0.clone(),
                section: wanted[i].1,
                near: Some(at(y)),
            })
            .to_vec()
    }
}

/// The flat faces at `x = d` that look back at the boss.
fn flats(b: &Brep, d: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let f = p.frame();
            (f.origin().x - d).abs() < 1e-9 && Vec3::from(f.z()).x.abs() > 0.999_999
        })
        .map(scx_brep::Face::id)
        .collect()
}

impl Rolled {
    fn chord(&self) -> f64 {
        let [[ax, ay], [bx, by]] = self.feet;
        fmath::hypot(bx - ax, by - ay)
    }

    /// The area on this side of the middle line where the free side is `section`.
    fn area(&self, section: Section) -> f64 {
        let segment = self.r * self.r * (self.turn - fmath::sin(self.turn)) / 2.0;
        match section {
            Section::Circle => self.arc,
            Section::Chord => self.arc + segment,
            Section::Conic(rho) => {
                let half = self.chord() / 2.0;
                let triangle = half * half * fmath::tan(self.turn / 2.0);
                self.arc + segment - triangle * share(rho.get())
            }
            _ => panic!("{section}: no closed form"),
        }
    }

    /// `f` added up over the segment between the arc and the chord, the ball in front (1) or
    /// behind (-1).
    fn over_segment(&self, side: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
        let [cx, cy] = self.centre;
        let [a, b] = self.feet.map(|[x, y]| [x - cx, y - cy]);
        let from = fmath::atan2(a[1], a[0]);
        let cross = a[0] * b[1] - a[1] * b[0];
        let mut sum = 0.0;
        for &[u, wu] in &nodes() {
            for &[v, wv] in &nodes() {
                let (rho, t) = (u * self.r, from + v * self.turn);
                let at = f(cx + rho * fmath::cos(t), side * (cy + rho * fmath::sin(t)));
                sum += wu * wv * at * rho * self.r * self.turn;
                // less the triangle of the centre and the two contacts
                let p = [0, 1].map(|i| u * (a[i] + v * (b[i] - a[i])));
                sum -= wu * wv * f(cx + p[0], side * (cy + p[1])) * u * cross;
            }
        }
        sum
    }
}

/// The share of the triangle of its contacts and its apex that lies between a conic of factor
/// `rho` and its chord.
fn share(rho: f64) -> f64 {
    let w = rho / (1.0 - rho);
    let mut sum = 0.0;
    for &[t, step] in &gauss(96) {
        let (s, over) = (1.0 - t, 1.0 + 2.0 * (w - 1.0) * t * (1.0 - t));
        let slope = 2.0 * (w - 1.0) * (1.0 - 2.0 * t);
        let up = 2.0 * w * t * s / over;
        sum += step * up * (2.0 * t * over - t * t * slope) / (over * over);
    }
    2.0 * sum
}

const fn smooth(order: SmoothOrder) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::EqualArea,
    }
}

fn conic(rho: f64) -> Section {
    Section::Conic(Rho::new(rho).unwrap())
}

fn radius(r: f64) -> Size {
    Size::Radius(mm(r))
}

/// The edges along the axes that a round shares with the walls.
fn uprights(b: &Brep, face: FaceId) -> Vec<scx_brep::EdgeId> {
    let edges = b.face(face).unwrap().uses().map(scx_brep::Use::edge);
    edges
        .filter(|e| {
            let d = e.end().point() - e.start().point();
            fmath::hypot(d.x, d.y) < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The round `m` is the `section` of the ball `rolled`: one face with an edge along each wall on
/// the ball's contacts, tangent to both walls but for a chord.
fn checked(b: &Brep, m: &MadeBetween, rolled: &Rolled, section: Section, what: &str) {
    let MadeBlend::Rolled(blend) = m.blend() else {
        panic!("{what}: {:?}", m.blend());
    };
    assert_eq!(blend.section(), section, "{what}");
    let surface = b.face(m.face()).unwrap().surface();
    match (section, surface) {
        (Section::Circle, Surface::Cylinder(c)) => assert_eq!(c.radius(), mm(rolled.r), "{what}"),
        (Section::Chord, Surface::Plane(_))
        | (Section::Conic(_) | Section::Smooth { .. }, Surface::Nurbs(_)) => {}
        _ => panic!("{what}: {surface:?}"),
    }
    let edges = uprights(b, m.face());
    assert_eq!(edges.len(), 2, "{what}: one edge on each wall");
    for foot in rolled.feet {
        let on = edges.iter().filter(|e| {
            let p = b.edge(**e).unwrap().start().point();
            fmath::hypot(p.x - foot[0], p.y.abs() - foot[1]) < 1e-9
        });
        assert_eq!(on.count(), 1, "{what}: {foot:?}");
    }
    for e in edges {
        let t = tangent_all_along(b, e, 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(
            matches!(t, Tangency::Tangent { .. }),
            section != Section::Chord,
            "{what}: {t:?}"
        );
    }
}

/// Builds the gap's two sections on `b` and checks the body, both faces, and the volume added
/// where a closed form has it.
fn built(b: &Brep, w: Walls, wanted: [(f64, Section); 2], what: &str) -> BlendedBetween {
    let asks = w.asks(b, &wanted.map(|(r, s)| (radius(r), s)));
    let out = run(b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    assert_eq!(shells(out.body()), 1, "{what}");
    assert_eq!(out.made.len(), 2, "{what}");
    for m in &out.made {
        let (r, section) = wanted[m.ask()];
        checked(out.body(), m, &w.rolled(r), section, what);
        for (f, side) in m.between().iter().zip(&asks[m.ask()].sides) {
            assert!(side.contains(f), "{what}: {f:?}");
        }
    }
    if !wanted
        .iter()
        .any(|(_, s)| matches!(s, Section::Smooth { .. }))
    {
        let area: f64 = wanted.iter().map(|&(r, s)| w.rolled(r).area(s)).sum();
        close(vol(out.body()) - vol(b), 30.0 * area, 1e-9, what);
    }
    out
}

/// The closed forms agree with each other: the conic that is the ball's own arc, and one that
/// fills the whole triangle.
#[test]
fn the_sections_add_up() {
    for w in [TWO, UNLIKE, FLAT] {
        for r in [8.0, 10.0, 25.0] {
            let ball = w.rolled(r);
            let flat = fmath::cos(ball.turn / 2.0);
            let arc = conic(flat / (1.0 + flat));
            close(ball.area(arc), ball.arc, 1e-12, "the arc as a conic");
            close(
                ball.chord(),
                2.0 * r * fmath::sin(ball.turn / 2.0),
                1e-12,
                "chord",
            );
            let segment = ball.area(Section::Chord) - ball.arc;
            close(
                ball.over_segment(1.0, |_, _| 1.0),
                segment,
                1e-10,
                "segment",
            );
        }
    }
    // a parabola leaves two thirds of its triangle
    close(share(0.5), 2.0 / 3.0, 1e-14, "parabola");
    assert!(share(0.95) > 0.9 && share(0.05) < 0.1);
}

/// A chord is a chamfer between walls that share no edge: a flat face from contact to contact.
#[test]
fn chords() {
    for w in [TWO, UNLIKE, FLAT] {
        let b = w.body();
        // (the flat wall ends where it touches a ball of 25)
        let large = if w.second.is_some() { 40.0 } else { 20.0 };
        for balls in [[10.0, 10.0], [10.0, 8.0], [12.0, large]] {
            let what = format!("{w:?}, {balls:?}");
            built(&b, w, balls.map(|r| (r, Section::Chord)), &what);
        }
    }
}

/// A conic from flat to nearly the corner, tangent to both walls. The one that is the ball's own
/// arc fills what the round does.
#[test]
fn conics() {
    for w in [TWO, UNLIKE, FLAT] {
        let b = w.body();
        for rho in [0.1, 0.3, 0.5, 0.7] {
            let what = format!("{w:?}, {rho}");
            built(&b, w, [(10.0, conic(rho)), (12.0, conic(rho))], &what);
        }
        let flat = fmath::cos(w.rolled(10.0).turn / 2.0);
        let arc = conic(flat / (1.0 + flat));
        let what = format!("{w:?}, the arc");
        let one = built(&b, w, [(10.0, arc); 2], &what);
        let other = built(&b, w, [(10.0, Section::Circle); 2], &what);
        close(vol(one.body()), vol(other.body()), 1e-11, &what);
    }
}

/// The section of the round `m` in the plane halfway up its walls, as its definition gives it.
fn halfway(m: &MadeBetween) -> ([Point3; 2], NurbsCurve<3>) {
    let MadeBlend::Rolled(blend) = m.blend() else {
        panic!("{:?}", m.blend());
    };
    // its spine runs up the 30 of the walls
    let station = blend.station_in(15.0, &mut StationCache::new()).unwrap();
    let section = blend.section_at(&station, &mut SectionMemo::new()).unwrap();
    (station.feet(), section.curve().clone())
}

/// How the section of the round `m` leaves each wall: with what power of the way from its contact its
/// distance to the wall grows, from `way` to twice as far.
fn leaves_with(m: &MadeBetween, w: Walls, way: f64) -> [f64; 2] {
    let (_, curve) = halfway(m);
    let over = curve.domain();
    let at = |t: f64| {
        let p = curve.point(over.min() + t * over.length(), Approach::Below);
        Point3::from_array(p.unwrap())
    };
    let first = |p: Point3| (fmath::hypot(p.x, p.y) - w.first).abs();
    let second = |p: Point3| match w.second {
        Some(b) => (fmath::hypot(p.x - w.d, p.y) - b).abs(),
        None => (p.x - w.d).abs(),
    };
    let ahead = first(at(0.0)) < 1e-9;
    let grown = |start: bool, off: &dyn Fn(Point3) -> f64| {
        let from = |t: f64| at(if start { t } else { 1.0 - t });
        let gone = |t: f64| (from(t) - from(0.0)).length();
        let [near, far] = [way, 2.0 * way].map(|way| {
            let (mut lo, mut hi) = (0.0, 0.5);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if gone(mid) < way {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            off(from(lo))
        });
        assert!(near > 1e-11, "{near}: too near to tell");
        fmath::ln(far / near) / fmath::ln(2.0)
    };
    [grown(ahead, &first), grown(!ahead, &second)]
}

/// A smooth section's order, the volume of two and the powers they leave the walls with.
type Told = (SmoothOrder, f64, [f64; 2]);

/// The smooth sections of balls of 10, worked out apart from the kernel to 40 digits from the
/// definition of the section and the walls' own circles: the volume both fill at height 30, and
/// how they leave the first and the second wall 0.05 from the contact ([`leaves_with`]). Towards
/// the contact those powers go to 3, 4 and 5 or above, as `n` orders of contact are a distance
/// that grows with the power `n + 1`.
const SMOOTH: [(Walls, [Told; 3]); 3] = [
    (
        TWO,
        [
            (SmoothOrder::G2, 4_624.603_320_951, [3.063, 3.063]),
            (SmoothOrder::G3, 4_171.302_513_089, [4.361, 4.361]),
            (SmoothOrder::G4, 4_035.314_659_173, [4.611, 4.611]),
        ],
    ),
    (
        UNLIKE,
        [
            (SmoothOrder::G2, 3_925.218_349_754, [3.055, 3.081]),
            (SmoothOrder::G3, 3_517.596_082_257, [4.174, 4.622]),
            (SmoothOrder::G4, 3_387.853_275_718, [3.692, 4.617]),
        ],
    ),
    (
        FLAT,
        [
            (SmoothOrder::G2, 8_782.644_501_610, [3.985, 3.018]),
            (SmoothOrder::G3, 8_236.998_660_232, [3.829, 4.025]),
            (SmoothOrder::G4, 8_108.804_883_034, [4.860, 5.016]),
        ],
    ),
];

/// Each smooth section leaves both walls as slowly as its definition says and fills the volume it
/// closes; see [`SMOOTH`].
#[test]
fn smooth_sections() {
    for (w, orders) in SMOOTH {
        let b = w.body();
        for (order, want, powers) in orders {
            let what = format!("{w:?}, {order:?}");
            let out = built(&b, w, [(10.0, smooth(order)); 2], &what);
            close(vol(out.body()) - vol(&b), want, 1e-9, &what);
            for m in &out.made {
                let grown = leaves_with(m, w, 0.05);
                let as_told = grown.iter().zip(powers).all(|(g, p)| (g - p).abs() < 1e-3);
                assert!(as_told, "{what}: leaves with the powers {grown:?}");
            }
        }
        // a circle and a conic leave with the square, and the unimodal section with the cube
        let unimodal = Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        };
        for (section, power) in [(Section::Circle, 2.0), (conic(0.4), 2.0), (unimodal, 3.0)] {
            let what = format!("{w:?}, {section:?}");
            let out = built(&b, w, [(10.0, section); 2], &what);
            for m in &out.made {
                let grown = leaves_with(m, w, 0.02);
                let as_told = grown.iter().all(|g| *g > power - 0.1);
                assert!(as_told, "{what}: leaves with the powers {grown:?}");
            }
            if section == unimodal {
                let area: f64 = out.made.iter().map(|m| by_definition(m, w)).sum();
                close(vol(out.body()) - vol(&b), 30.0 * area, 1e-7, &what);
            }
        }
    }
}

/// The area on the round's side of the middle line, its free side the section its definition
/// gives halfway up, by a polygon of many points and what that leaves out.
fn by_definition(m: &MadeBetween, w: Walls) -> f64 {
    let (feet, curve) = halfway(m);
    let over = curve.domain();
    let ends = feet.map(|f| [f.x, f.y.abs()]);
    let ball = w.rolled(10.0);
    let sound = ends.iter().all(|e| {
        ball.feet
            .iter()
            .any(|f| fmath::hypot(e[0] - f[0], e[1] - f[1]) < 1e-9)
    });
    assert!(sound, "{ends:?}");
    let between = |n: u32| -> f64 {
        let at = |i: u32| {
            let t = over.min() + over.length() * f64::from(i) / f64::from(n);
            let p = curve.point(t, Approach::Below).unwrap();
            [p[0], p[1].abs()]
        };
        let twice = (0..n).map(|i| {
            let (p, q) = (at(i), at(i + 1));
            p[0] * q[1] - p[1] * q[0]
        });
        let (p, q) = (at(n), at(0));
        (twice.sum::<f64>() + p[0] * q[1] - p[1] * q[0]).abs() / 2.0
    };
    // a polygon's error falls with the square of its steps
    let (coarse, fine) = (between(1000), between(2000));
    ball.area(Section::Chord) - (4.0 * fine - coarse) / 3.0
}

/// A chord asked by its width: the ball that makes it is found, and the flat face is that wide.
#[test]
fn chords_by_their_width() {
    for w in [TWO, UNLIKE, FLAT] {
        let b = w.body();
        let gap = w.gap();
        // the contacts part as the ball grows, from the gap up to the outer tangent line, or to
        // where the flat wall ends
        let across = w.second.map_or(gap + 20.0, |r| {
            (w.d * w.d - fmath::powi(w.first - r, 2)).sqrt()
        });
        for wide in [gap + 0.5, gap + 4.0, across.min(gap + 28.0) - 2.0] {
            let what = format!("{w:?}, {wide} wide");
            let asks = w.asks(
                &b,
                &[(); 2].map(|()| (Size::ChordWidth(mm(wide)), Section::Chord)),
            );
            let out = run(&b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            // the ball with this chord, by halving
            let (mut low, mut high) = (gap / 2.0, 1e6);
            for _ in 0..200 {
                let mid = f64::midpoint(low, high);
                if w.rolled(mid).chord() < wide {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            let ball = w.rolled(high);
            let added = vol(out.body()) - vol(&b);
            close(added, 60.0 * ball.area(Section::Chord), 1e-7, &what);
            for m in &out.made {
                let at = |e| out.body().edge(e).unwrap().start().point();
                let [p, q] = <[_; 2]>::try_from(uprights(out.body(), m.face())).unwrap();
                let d = at(q) - at(p);
                close(fmath::hypot(d.x, d.y), wide, 1e-9, &what);
            }
            // the same by a ball's radius, and the other sections of a chord this wide
            let same = w.asks(&b, &[(); 2].map(|()| (radius(high), Section::Chord)));
            close(
                vol(run(&b, &same).unwrap().body()) - vol(&b),
                added,
                1e-7,
                &what,
            );
        }
        let of = |wide: f64| {
            let one = (Size::ChordWidth(mm(wide)), Section::Chord);
            refused(&b, &w.asks(&b, &[one, (radius(10.0), Section::Chord)]))
        };
        // no chord is as short as the gap
        for wide in [gap, gap / 2.0] {
            let BetweenError::TooSmall {
                ask: 0,
                fits: Some(fits),
                ..
            } = of(wide)
            else {
                panic!("{w:?}: {:?}", of(wide));
            };
            let fits = [
                (Size::Radius(fits), Section::Chord),
                (radius(10.0), Section::Chord),
            ];
            assert!(run(&b, &w.asks(&b, &fits)).is_ok(), "{w:?}");
        }
        if w.second.is_some() {
            for wide in [across, across + 1.0, 1e9] {
                assert_eq!(of(wide), BetweenError::TooLarge { ask: 0 }, "{w:?}, {wide}");
            }
        }
    }
    // a round asked by the width of its chord
    let b = TWO.body();
    let wide = Size::ChordWidth(mm(TWO.rolled(10.0).chord()));
    let out = run(
        &b,
        &TWO.asks(&b, &[(); 2].map(|()| (wide.clone(), Section::Circle))),
    )
    .unwrap();
    let added = vol(out.body()) - vol(&b);
    close(
        added,
        60.0 * TWO.rolled(10.0).arc,
        1e-9,
        "a circle by its chord",
    );
}

/// The rounds in front and behind take their sections one by one, whichever wall an ask names
/// first, and an ask without a point is for both.
#[test]
fn each_round_has_its_own() {
    let kinds = [
        Section::Circle,
        Section::Chord,
        conic(0.6),
        smooth(SmoothOrder::G3),
    ];
    for w in [UNLIKE, FLAT] {
        let b = w.body();
        for front in kinds {
            for behind in kinds {
                let what = format!("{w:?}, {front:?} and {behind:?}");
                built(&b, w, [(10.0, front), (12.0, behind)], &what);
            }
        }
        for section in kinds {
            let what = format!("{w:?}, {section:?}");
            let pair = built(&b, w, [(10.0, section); 2], &what);
            let [one, two] = w.sides(&b);
            for sides in [[one.clone(), two.clone()], [two, one]] {
                let every = BetweenAsk {
                    section,
                    ..ask(sides, 10.0)
                };
                let out = run(&b, &[every]).unwrap();
                full_clean(out.body(), &what);
                close(vol(out.body()), vol(pair.body()), 1e-12, &what);
                assert_eq!(out.made.len(), 2, "{what}");
            }
        }
    }
}

/// The material between the rounds is judged on the sections: two chords stand clear where the
/// balls' arcs cross, and what is named as fitting is the least of its own section.
#[test]
fn the_sections_must_leave_material() {
    let b = TWO.body();
    // equal balls cross up to (20^2 - 15^2) / 30
    let both = |r: f64, section: Section| BetweenAsk {
        section,
        ..ask(TWO.sides(&b), r)
    };
    let e = refused(&b, &[both(5.5, Section::Circle)]);
    let BetweenError::RollsThrough { fits: Some(r), .. } = e else {
        panic!("{e:?}");
    };
    assert_eq!(r, mm(5.84));
    built(&b, TWO, [(5.5, Section::Chord); 2], "chords");
    built(
        &b,
        TWO,
        [(5.05, Section::Chord); 2],
        "chords of small balls",
    );
    // one arc beside a chord: the arc needs less than beside another arc
    built(
        &b,
        TWO,
        [(5.7, Section::Circle), (5.7, Section::Chord)],
        "one arc",
    );
    // a conic near the corner needs a larger ball than the arc does
    let full = conic(0.8);
    let e = refused(&b, &[both(6.0, full)]);
    let BetweenError::RollsThrough { fits: Some(r), .. } = e else {
        panic!("{e:?}");
    };
    assert!(r > mm(6.0), "{r:?}");
    built(&b, TWO, [(r.mm(), full); 2], "the least conic");
    // that is the least but for its rounding to three digits: the conics' middles meet there
    let height = |r: f64| {
        let ball = TWO.rolled(r);
        let half = ball.chord() / 2.0;
        ball.feet[0][1] - half * fmath::tan(ball.turn / 2.0) * 0.8
    };
    assert!(height(r.mm()) > 0.0 && height(r.mm() - 0.02) < 0.0, "{r:?}");
}

/// How high the walls stand at a place square to their axes.
type Height<'a> = &'a dyn Fn(f64, f64) -> f64;

/// Ends that are not square: a chord is cut by a slanting or a domed top, a curve is refused with
/// the end's name.
#[test]
fn ends_beside_a_chord() {
    for (w, balls) in [
        (TWO, [10.0, 8.0]),
        (UNLIKE, [12.0, 9.0]),
        (FLAT, [10.0, 7.0]),
    ] {
        let (at, slope) = (30.0, [0.2, 0.1]);
        let high = w.posts([0.0, 60.0]);
        let slanted = high
            .each_ref()
            .map(|p| common(p, &beyond(at, slope, false)));
        // a dome about a point under the gap, wide enough for both walls
        let (cx, low, big) = (w.first + w.gap() / 2.0, -170.0, 200.0);
        let dome = ball([cx, 0.0, low], big, [0.0, 0.0, 1.0]);
        let domed = high.each_ref().map(|p| common(p, &dome));
        let plane = |x: f64, y: f64| at + slope[0] * x + slope[1] * y;
        let round = |x: f64, y: f64| low + (big * big - (x - cx) * (x - cx) - y * y).sqrt();
        let tops: [(&str, &[Brep; 2], Height<'_>); 2] =
            [("slanted", &slanted, &plane), ("domed", &domed, &round)];
        for (name, posts, top) in tops {
            let what = format!("{w:?}, {name}");
            let b = stood(posts);
            let chords = balls.map(|r| (radius(r), Section::Chord));
            let out = run(&b, &w.asks(&b, &chords)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            // the filling the arcs close, and the two segments the chords add
            let arcs = balls.map(|r| (radius(r), Section::Circle));
            let round = run(&b, &w.asks(&b, &arcs)).unwrap();
            let segments: f64 = [(balls[0], 1.0), (balls[1], -1.0)]
                .iter()
                .map(|&(r, side)| w.rolled(r).over_segment(side, top))
                .sum();
            let added = vol(out.body()) - vol(round.body());
            close(added, segments, 1e-7, &what);
            for section in [conic(0.5), smooth(SmoothOrder::G2)] {
                let asks = balls.map(|r| (radius(r), section));
                let e = refused(&b, &w.asks(&b, &asks));
                assert!(
                    matches!(e, BetweenError::EndNotSquare { .. }),
                    "{what}: {e:?}"
                );
            }
        }
    }
}

/// A pin beyond the arc and before the chord is in the chord's way alone.
#[test]
fn what_is_in_the_way_of_a_chord() {
    let b = TWO.body();
    let ball = TWO.rolled(10.0);
    let chord = ball.feet[0][1];
    let arc = ball.centre[1] - 10.0;
    let y = f64::midpoint(chord, arc);
    let pin = cylinder([20.0, y, 0.0], [0.0, 0.0, 1.0], (chord - arc) / 5.0, 20.0);
    let b = union(&b, &pin);
    built(&b, TWO, [(10.0, Section::Circle); 2], "beside the arc");
    let e = refused(
        &b,
        &TWO.asks(&b, &[(); 2].map(|()| (radius(10.0), Section::Chord))),
    );
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");
}

/// Wherever a wall's seam lies and however the body is turned, the filling is the same.
#[test]
fn seams_and_places() {
    let turned = Affine::rotation(p3(3.0, 1.0, 2.0), Vec3::new(1.0, 2.0, -1.0), 0.7).unwrap();
    for section in [Section::Chord, conic(0.6), smooth(SmoothOrder::G2)] {
        let whole = |b: &Brep, what: &str| {
            let out = built(b, UNLIKE, [(10.0, section); 2], what);
            vol(out.body()) - vol(b)
        };
        let want = whole(&UNLIKE.body(), "far seams");
        let feet = UNLIKE.rolled(10.0).feet.map(|[x, y]| fmath::atan2(y, x));
        for seam in [0.0, feet[0], -feet[0], feet[0] / 2.0, 1.0] {
            let other = PI - seam;
            let posts = [
                post(0.0, 15.0, [0.0, 30.0], seam),
                post(35.0, 10.0, [0.0, 30.0], other),
            ];
            let what = format!("{section:?}, seams at {seam} and {other}");
            close(whole(&stood(&posts), &what), want, 1e-10, &what);
        }
        let b = UNLIKE.body();
        let asks = UNLIKE.asks(&b, &[(); 2].map(|()| (radius(10.0), section)));
        let there = moved(&b, &turned);
        let asks: Vec<_> = asks
            .into_iter()
            .map(|a| BetweenAsk {
                near: a.near.map(|p| turned.apply(p)),
                ..a
            })
            .collect();
        let out = run(&there, &asks).unwrap();
        full_clean(out.body(), "turned");
        close(vol(out.body()) - vol(&there), want, 1e-9, "turned");
    }
}

/// What a section or a size cannot be is named: a chamfer's setbacks run from an edge these walls
/// do not have, a conic too flat to tell from its chord, a middle radius no weight has, two
/// sections for one round; and tapered walls, spline walls and a varying ball take the ball's arc.
#[test]
fn what_is_not_a_section_here_is_named() {
    let b = TWO.body();
    let sides = TWO.sides(&b);
    let round = |size: Size, section: Section| BetweenAsk {
        size,
        section,
        ..ask(sides.clone(), 1.0)
    };
    let set = Size::Chamfer(Chamfer::Equal(mm(3.0)));
    let e = refused(&b, &[round(set, Section::Chord)]);
    assert_eq!(e, BetweenError::SizeKind { ask: 0 });
    let middle = |r: f64| Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(r)),
    };
    let lead_in = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::USUAL),
    };
    for section in [conic(1e-9), middle(1e-6), middle(1e9), lead_in] {
        let e = refused(&b, &[round(radius(10.0), section)]);
        assert_eq!(e, BetweenError::Section { ask: 0 }, "{section:?}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
    }
    let e = refused(&b, &[round(Size::Touches(mm(10.0)), lead_in)]);
    assert_eq!(e, BetweenError::SizeKind { ask: 0 });
    for bad in [-1.0, 0.0, f64::NAN, f64::INFINITY] {
        let wide = Size::ChordWidth(scx_num::units::Length::from_mm(bad));
        let e = refused(&b, &[round(wide, Section::Chord)]);
        assert!(matches!(e, BetweenError::Size { .. }), "{bad}: {e:?}");
    }
    // one round asked twice
    let twice = |one: BetweenAsk, other: BetweenAsk| refused(&b, &[one, other]);
    let at_two = BetweenError::AskedTwice { asks: [0, 1] };
    let arc = round(radius(10.0), Section::Circle);
    let chord = round(radius(10.0), Section::Chord);
    let wide = |w: f64| round(Size::ChordWidth(mm(w)), Section::Chord);
    assert_eq!(twice(arc, chord.clone()), at_two);
    assert_eq!(twice(wide(12.0), wide(13.0)), at_two);
    assert_eq!(twice(chord, wide(10.0)), at_two);
    assert!(run(&b, &[wide(12.0), wide(12.0)]).is_ok());

    // a varying ball
    let from = b
        .vertices()
        .find(|v| v.point().z.abs() < 1e-9)
        .unwrap()
        .id();
    let values = [10.0, 11.0].map(mm);
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, from).unwrap();
    let varying = round(Size::Law(Arc::new(law)), Section::Chord);
    assert_eq!(refused(&b, &[varying]), BetweenError::Section { ask: 0 });
    // tapered bosses
    let gap = crate::between_tapered::Pair::alike(15.0, 0.1, 40.0);
    let cones = gap.body([30.0, 30.0], true);
    let sides = gap.sides(&cones);
    // spline walls
    let (nets, [one, two]) = crate::between_spline::profiles();
    // a flat wall that leans to a straight boss
    let leans = crate::between_flat_tapered::Beside {
        radius: 15.0,
        fall: 0.0,
        apart: 27.0,
        lean: 0.2,
    };
    let leaning = leans.body([10.0; 2], 0.0);
    let by_it = leans.sides(&leaning);
    let (grooved, walls) = crate::between_flat_walls::groove();
    let (slotted, chains) = crate::between_chains::slots();
    for (b, sides, name) in [
        (cones, sides, "tapered"),
        (nets, [vec![one], vec![two]], "spline"),
        (leaning, by_it, "leaning"),
        (grooved, walls, "two flat walls"),
        (slotted, chains, "several faces"),
    ] {
        // the ball's own round is made there
        assert!(run(&b, &[ask(sides.clone(), 10.0)]).is_ok(), "{name}");
        for section in [Section::Chord, conic(0.5), smooth(SmoothOrder::G2)] {
            let one = BetweenAsk {
                section,
                ..ask(sides.clone(), 10.0)
            };
            let e = refused(&b, &[one]);
            assert_eq!(e, BetweenError::Section { ask: 0 }, "{name}");
        }
        let wide = BetweenAsk {
            size: Size::ChordWidth(mm(12.0)),
            ..ask(sides, 10.0)
        };
        let e = refused(&b, &[wide]);
        assert_eq!(e, BetweenError::SizeKind { ask: 0 }, "{name}");
    }
}

/// Walls, balls and sections at random: each gap is filled with the volume of its closed form, or
/// refused as a ball that is too small, too large or rolls through.
#[test]
fn sections_at_random() {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = |low: f64, high: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let share = f64::from(u32::try_from(state >> 32).unwrap()) / 4_294_967_296.0;
        low + share * (high - low)
    };
    let mut filled = 0;
    for i in 0..60 {
        let (a, second) = (next(3.0, 20.0), next(3.0, 20.0));
        let gap = next(0.5, 15.0);
        let w = if i % 3 == 0 {
            Walls {
                first: a,
                second: None,
                d: a + gap,
            }
        } else {
            bosses(a, second, a + second + gap)
        };
        let least = gap / 2.0;
        let balls = [next(least, least + 15.0), next(least, least + 15.0)];
        let mut section = || match next(0.0, 4.0) {
            s if s < 1.0 => Section::Circle,
            s if s < 2.0 => Section::Chord,
            _ => conic(next(0.05, 0.9)),
        };
        let wanted = [(balls[0], section()), (balls[1], section())];
        let what = format!("{i}: {w:?}, {wanted:?}");
        let b = w.body();
        let asks = w.asks(&b, &wanted.map(|(r, s)| (radius(r), s)));
        match run(&b, &asks) {
            Ok(out) => {
                full_clean(out.body(), &what);
                let area: f64 = wanted.iter().map(|&(r, s)| w.rolled(r).area(s)).sum();
                close(vol(out.body()) - vol(&b), 30.0 * area, 1e-8, &what);
                filled += 1;
            }
            Err(e) => assert!(
                matches!(
                    e,
                    BetweenError::RollsThrough { .. }
                        | BetweenError::TooSmall { .. }
                        | BetweenError::TooLarge { .. }
                ),
                "{what}: {e:?}"
            ),
        }
    }
    assert_eq!(filled, 59);
}

/// A stop ends it as what it is with every section.
#[test]
fn a_stop_ends_it() {
    let b = TWO.body();
    for section in [Section::Chord, conic(0.5), smooth(SmoothOrder::G4)] {
        let asks = TWO.asks(&b, &[(); 2].map(|()| (radius(10.0), section)));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        stop.set();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = blend_between(&b, &asks, &mut cx).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{section:?}");
    }
}

/// `b` with a circle of `radius` drawn on the plate's top about `(20, y)`, and the face in it.
fn drawn(b: &Brep, y: f64, radius: f64) -> (Brep, FaceId) {
    let holds = |f: &scx_brep::Face<'_>| {
        let level = f.uses().all(|u| u.edge().start().point().z.abs() < 1e-9);
        level && matches!(f.surface(), Surface::Plane(_))
    };
    let top = b.faces().find(holds).unwrap().id();
    let frame = Frame::new(p3(20.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(radius), Sense::Forward).unwrap());
    let cuts = [Cut::whole(circle)];
    let made = with_cx(|cx| imprint_curves(b, top, &cuts, cx)).unwrap();
    let body = made.done.body;
    let inside = |f: &scx_brep::Face<'_>| {
        f.uses().count() <= 2 && matches!(f.surface(), Surface::Plane(_)) && {
            let p = f.uses().next().unwrap().edge().start().point();
            (fmath::hypot(p.x - 20.0, p.y - y) - radius).abs() < 1e-9
        }
    };
    let face = body.faces().find(inside).unwrap().id();
    (body, face)
}

/// A face drawn on the plate between a section and its chord is not the filling's to cover: it
/// stays with its edge and is told as kept. One the chord or the section parts, or past both, is
/// in no one's way.
#[test]
fn a_face_between_a_section_and_its_chord_stays() {
    let plain = TWO.body();
    let (chord, sections) = (
        TWO.rolled(10.0).feet[0][1],
        [
            conic(0.6),
            smooth(SmoothOrder::G2),
            smooth(SmoothOrder::G3),
            smooth(SmoothOrder::G4),
        ],
    );
    for section in sections {
        let wanted = [(10.0, section); 2];
        let without = built(&plain, TWO, wanted, "nothing drawn");
        let want = vol(without.body()) - vol(&plain);
        for (y, radius, stays) in [
            (chord - 1.2, 0.4, true),
            (chord, 0.4, true),
            (chord + 1.0, 0.4, true),
            (0.0, 0.4, false),
        ] {
            let what = format!("{section:?}, a circle at {y}");
            let (b, face) = drawn(&plain, y, radius);
            let out = built(&b, TWO, wanted, &what);
            close(vol(out.body()) - vol(&b), want, 1e-9, &what);
            let kept: Vec<FaceId> = out.done.changes.faces.kept(face).into_iter().collect();
            assert_eq!(kept.len(), usize::from(stays), "{what}: {kept:?}");
            for f in kept {
                let uses = out.body().face(f).unwrap().uses();
                let circles = uses.filter(|u| {
                    matches!(u.edge().shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                        if (c.radius().mm() - radius).abs() < 1e-9)
                });
                assert!(circles.count() > 0, "{what}");
            }
        }
    }
}

/// A pin, a blind hole and a loose piece between a section and its chord are left as they are.
#[test]
fn what_stands_between_a_section_and_its_chord_stays() {
    let plain = TWO.body();
    let y = TWO.rolled(10.0).feet[0][1] - 1.2;
    let up = [0.0, 0.0, 1.0];
    let bodies = [
        (
            union(&plain, &cylinder([20.0, y, 0.0], up, 0.4, 20.0)),
            "a pin",
            1,
        ),
        (
            cut(&plain, &cylinder([20.0, y, -1.0], up, 0.4, 2.0)),
            "a hole",
            1,
        ),
        (
            union(&plain, &cylinder([20.0, y, 5.0], up, 0.4, 9.0)),
            "a loose piece",
            2,
        ),
    ];
    for section in [conic(0.6), smooth(SmoothOrder::G2)] {
        let asks = |b: &Brep| TWO.asks(b, &[(); 2].map(|()| (radius(10.0), section)));
        let without = run(&plain, &asks(&plain)).unwrap();
        let want = vol(without.body()) - vol(&plain);
        for (b, name, pieces) in &bodies {
            let what = format!("{section:?}, {name}");
            let out = run(b, &asks(b)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            assert_eq!(shells(out.body()), *pieces, "{what}");
            close(vol(out.body()) - vol(b), want, 1e-9, &what);
        }
    }
}

/// `b` with a lone vertex at `from`, or with a straight wire from there on to `to`.
fn loose(b: &Brep, from: Point3, to: Option<Point3>) -> Brep {
    let mut draft = b.edit();
    let start = draft.add_vertex(VertexRecord::new(from)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    if let Some(to) = to {
        let end = draft.add_vertex(VertexRecord::new(to)).unwrap();
        let long = (to - from).length();
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(from, (to - from) * (1.0 / long)).unwrap()),
            interval: Extent1d::new(0.0, long).unwrap(),
        };
        let wire = draft.add_edge(EdgeGeom::new(shape, [start, end])).unwrap();
        shell.wires.push(wire);
    } else {
        shell.lone_vertices.push(start);
    }
    draft.add_shell(shell).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A lone vertex or a wire between a section and its chord is not in the filling: it stays, told as
/// kept. One in the filling goes, and of a wire through both, what is outside the section stays.
#[test]
fn loose_vertices_and_wires_go_only_from_the_filling() {
    let plain = TWO.body();
    let [foot_x, chord] = TWO.rolled(10.0).feet[0];
    // the tangents at the contacts meet over the middle, and a conic of 0.6 goes that share of the
    // way to there from its chord
    let apex = chord - (20.0 - foot_x) * foot_x / chord;
    let on_conic = chord + 0.6 * (apex - chord);
    let at = |y: f64, z: f64| p3(20.0, y, z);
    for section in [conic(0.6), smooth(SmoothOrder::G2)] {
        let asks = |b: &Brep| TWO.asks(b, &[(); 2].map(|()| (radius(10.0), section)));
        let without = run(&plain, &asks(&plain)).unwrap();
        for (y, stays) in [
            (7.8, true),
            (-7.8, true),
            (chord, true),
            (12.0, true),
            (0.0, false),
        ] {
            let what = format!("{section:?}, a vertex at {y}");
            let b = loose(&plain, at(y, 10.0), None);
            let lone = |b: &Brep| -> Vec<_> {
                let all = b.shells().flat_map(scx_brep::Shell::lone_vertices);
                all.map(|v| (v.id(), v.point())).collect()
            };
            let [(id, _)] = lone(&b)[..] else {
                panic!("{what}")
            };
            let out = run(&b, &asks(&b)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            close(vol(out.body()), vol(without.body()), 1e-9, &what);
            let kept: Vec<_> = out.done.changes.vertices.kept(id).into_iter().collect();
            let found = lone(out.body());
            assert_eq!(
                found.iter().map(|v| v.0).collect::<Vec<_>>(),
                kept,
                "{what}"
            );
            assert_eq!(found.len(), usize::from(stays), "{what}");
            assert!(
                found.iter().all(|v| v.1 == at(y, 10.0)),
                "{what}: {found:?}"
            );
        }
        // each with the stretch of it that stays, by its ends' places along y and z
        let through = matches!(section, Section::Conic { .. }).then_some([on_conic, 12.0]);
        for (from, to, stays) in [
            (at(7.8, 8.0), at(7.8, 12.0), Some([[7.8, 8.0], [7.8, 12.0]])),
            (
                at(-7.8, 8.0),
                at(-7.8, 12.0),
                Some([[-7.8, 8.0], [-7.8, 12.0]]),
            ),
            (
                at(12.0, 8.0),
                at(12.0, 12.0),
                Some([[12.0, 8.0], [12.0, 12.0]]),
            ),
            (at(0.0, 8.0), at(0.0, 12.0), None),
            (
                at(0.0, 10.0),
                at(12.0, 10.0),
                through.map(|[a, b]| [[a, 10.0], [b, 10.0]]),
            ),
            (
                at(12.0, 10.0),
                at(0.0, 10.0),
                through.map(|[a, b]| [[a, 10.0], [b, 10.0]]),
            ),
        ] {
            let what = format!("{section:?}, a wire from {from:?} to {to:?}");
            let b = loose(&plain, from, Some(to));
            let wires = |b: &Brep| -> Vec<_> {
                let all = b.shells().flat_map(scx_brep::Shell::wires);
                all.map(|e| (e.id(), [e.start().point(), e.end().point()]))
                    .collect()
            };
            let [(id, _)] = wires(&b)[..] else {
                panic!("{what}")
            };
            let out = run(&b, &asks(&b)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            close(vol(out.body()), vol(without.body()), 1e-9, &what);
            let kept: Vec<_> = out.done.changes.edges.kept(id).into_iter().collect();
            let found = wires(out.body());
            assert_eq!(
                found.iter().map(|w| w.0).collect::<Vec<_>>(),
                kept,
                "{what}"
            );
            let crosses = from.y != to.y;
            assert_eq!(
                found.len(),
                usize::from(stays.is_some() || crosses),
                "{what}"
            );
            for (_, mut ends) in found {
                ends.sort_by(|p, q| p.y.total_cmp(&q.y).then(p.z.total_cmp(&q.z)));
                let [p, q] = ends;
                if let Some([a, b]) = stays {
                    for (p, [y, z]) in [(p, a), (q, b)] {
                        assert!((p - at(y, z)).length() < 1e-5, "{what}: {p:?}");
                    }
                } else {
                    // a smooth section bows less than to where the tangents meet
                    assert!(p.y > apex && p.y < chord && q.y == 12.0, "{what}: {ends:?}");
                }
            }
        }
    }
}

/// A wall stored as a spline copy takes every section and a chord's width as the wall itself does,
/// one of them or both.
#[test]
fn copies_of_walls_take_every_section() {
    for walls in [TWO, FLAT] {
        let b = walls.body();
        let sides = walls.sides(&b);
        for (size, section) in [
            (radius(10.0), Section::Chord),
            (radius(10.0), conic(0.6)),
            (radius(10.0), smooth(SmoothOrder::G2)),
            (Size::ChordWidth(mm(16.5)), Section::Chord),
        ] {
            let wanted = [(); 2].map(|()| (size.clone(), section));
            let plain = run(&b, &walls.asks(&b, &wanted)).unwrap();
            let want = vol(plain.body()) - vol(&b);
            for nets in [vec![0], vec![1], vec![0, 1]] {
                let what = format!("{walls:?}, {size:?} {section:?}, nets {nets:?}");
                let faces = nets.iter().flat_map(|&i: &usize| sides[i].clone());
                let body = faces.fold(b.clone(), |b, f| as_nurbs(&b, f));
                // the sides told on the plain body: the copies keep the faces' ids
                let out = run(&body, &walls.asks(&b, &wanted))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                full_clean(out.body(), &what);
                close(vol(out.body()) - vol(&b), want, 1e-9, &what);
                assert_eq!(
                    out.body().faces().count(),
                    plain.body().faces().count(),
                    "{what}"
                );
            }
        }
    }
}

/// The least grant that builds and every smaller one tried: a budget that ends comes out as that,
/// also where a face lies between the curve and its chord; and so does a stop set on the way.
#[test]
fn a_budget_and_a_stop_on_the_way_come_out_as_themselves() {
    let within = |b: &Brep, asks: &[BetweenAsk], limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_between(b, asks, &mut cx).map(|out| out.done.report.work)
    };
    let plain = TWO.body();
    let y = TWO.rolled(10.0).feet[0][1] - 1.2;
    let wire = loose(&plain, p3(20.0, y, 8.0), Some(p3(20.0, y, 12.0)));
    for (b, name) in [
        (drawn(&plain, y, 0.4).0, "drawn"),
        (wire, "a wire"),
        (plain, "plain"),
    ] {
        let asks = TWO.asks(&b, &[(); 2].map(|()| (radius(10.0), conic(0.6))));
        let clear = Stop::new();
        let short = |limit: u64| match within(&b, &asks, limit, &clear) {
            Ok(_) => false,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}, {limit}: {e:?}");
                true
            }
        };
        let (mut lo, mut hi) = (0, 1_u64 << 28);
        assert!(short(lo) && !short(hi), "{name}");
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if short(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        for i in 0..40 {
            assert!(short(lo * i / 40), "{name}: {i} of 40 parts of {lo}");
        }
        for i in 0..40 {
            let stop = Stop::new();
            let got = std::thread::scope(|on| {
                on.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_micros(200 * i));
                    stop.set();
                });
                within(&b, &asks, u64::MAX, &stop)
            });
            if let Err(e) = got {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{name}: {e:?}");
            }
        }
    }
}
