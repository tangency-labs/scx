// Written for solidcorex. Apache-2.0.
//! Row PF12664 (issue #3375): the flat end of a turned barrel moved outward. The wall is an arc
//! turned about an axis past its centre, held as a revolution (no torus is that surface), and it
//! goes on round its own circle to the end's new height. It went on straight along its end tangent,
//! and the moved rim stood off the wall: the move was refused.
//!
//! **Volume.** By hand: the wall's radius at height `z` is `c + s sqrt(R^2 - (z - m)^2)`, `(c, m)`
//! and `R` the centre and radius of the circle through the profile's three points and `s` the side
//! it bulges to, and the body holds `pi` times the integral of its square between the two ends,
//! less a bore's. No kernel gives any part of it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Proofs, Report, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, FaceId};
use scx_check::Scope;
use scx_local::LocalError;
use scx_local::read_nets::{self, Pick, Read};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// How far a volume may be from the one by hand: the resolution's approximation (5e-6) over a rim
/// of radius 12 and a wall 13 high would be 5e-3; the wall and the ends are exact, and what is
/// left is the integration's.
const OFF: f64 = 1e-6;

/// The seam of a full turn 0.6131 from x.
const SEAM: f64 = 0.6131;

fn cx_run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A turned wall: its radius at the top (z = 0), half way down and at the bottom.
#[derive(Clone, Copy)]
struct Wall {
    radii: [f64; 3],
    high: f64,
}

/// The barrel of the issue.
const BARREL: Wall = Wall {
    radii: [10.0, 11.0, 11.5],
    high: 9.0,
};

impl Wall {
    /// The circle of the profile, its centre and radius.
    fn circle(&self) -> ([f64; 2], f64) {
        let [a, m, b] = self.radii;
        let h = self.high;
        // from the top end: the middle and the far end
        let (p, q) = ([m - a, -0.5 * h], [b - a, -h]);
        let d = 2.0 * (p[0] * q[1] - p[1] * q[0]);
        let (pp, qq) = (p[0] * p[0] + p[1] * p[1], q[0] * q[0] + q[1] * q[1]);
        let to = [(q[1] * pp - p[1] * qq) / d, (p[0] * qq - q[0] * pp) / d];
        ([a + to[0], to[1]], fmath::hypot(to[0], to[1]))
    }

    /// The radius at `z`, read from the top end so a nearly straight wall loses nothing.
    fn at(&self, z: f64) -> f64 {
        let ([c, m], r) = self.circle();
        let root = |t: f64| (r * r - t * t).sqrt();
        let side = if c < self.radii[1] { 1.0 } else { -1.0 };
        self.radii[0] - side * z * (z - 2.0 * m) / (root(z - m) + root(m))
    }

    /// The wall moved out by `d`, for one that bulges: the arc `d` farther from the same centre.
    fn moved_out(&self, d: f64) -> Self {
        let ([c, m], r) = self.circle();
        let far = r + d;
        let at = |z: f64| c + (far * far - (z - m) * (z - m)).sqrt();
        Self {
            radii: [0.0, -0.5 * self.high, -self.high].map(at),
            high: self.high,
        }
    }

    /// What the wall holds from `lo` to `hi`: Simpson's rule on 4000 strips.
    fn holds(&self, lo: f64, hi: f64) -> f64 {
        let n = 4000_u32;
        let d = (hi - lo) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let k = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                k * fmath::powi(self.at(lo + d * f64::from(i)), 2)
            })
            .sum();
        PI * sum * d / 3.0
    }

    /// The body, its seam at `seam` from x, round the hole `hole` (its sides from the bottom
    /// up; none for a full one).
    fn body(&self, seam: f64, hole: &[Segment]) -> Brep {
        let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), x.cross(Vec3::Z), x).unwrap();
        self.turned(&frame, Turn::Full, hole)
    }

    /// [`Wall::body`] turned by `turn` from the plane of `frame`, its axis along that one's `y`
    /// and the middle of the upper end at its origin.
    fn turned(&self, frame: &Frame, turn: Turn, hole: &[Segment]) -> Brep {
        let ([c, m], _) = self.circle();
        let (p, h) = (Point2::new, self.high);
        let [top, _, low] = self.radii;
        let sense = if c < self.radii[1] {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let (from, to) = match (hole.first(), hole.last()) {
            (Some(a), Some(b)) => (a.start(), b.end()),
            _ => (p(0.0, -h), p(0.0, 0.0)),
        };
        let mut profile = vec![
            Segment::line(to, p(top, 0.0)),
            Segment::arc(p(c, m), p(top, 0.0), p(low, -h), sense),
            Segment::line(p(low, -h), from),
        ];
        if hole.is_empty() {
            profile.push(Segment::line(from, to));
        } else {
            profile.extend(hole.iter().copied());
        }
        cx_run(Proofs::Prove, |cx| {
            let region = Region::new(profile, vec![], cx.doc.resolution()).unwrap();
            scx_make::revolve(&region, frame, turn, cx).unwrap().body
        })
    }
}

/// The profile `sides`, its axis along `y`, turned a full turn about z.
fn solid(sides: Vec<Segment>) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    cx_run(Proofs::Prove, |cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &frame, Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// The arc `(-4 + 10 cos t, 7.2 sin t)` of an ellipse from (6, 0) to (2, -5.76), turned.
fn ellipse() -> Brep {
    let p = Point2::new;
    solid(vec![
        Segment::line(p(0.0, 0.0), p(6.0, 0.0)),
        Segment::Ellipse {
            centre: p(-4.0, 0.0),
            major: Vec2::new(10.0, 0.0),
            ratio: 0.72,
            start: p(6.0, 0.0),
            end: p(2.0, -5.76),
            sense: Sense::Reversed,
        },
        Segment::line(p(2.0, -5.76), p(0.0, -5.76)),
        Segment::line(p(0.0, -5.76), p(0.0, 0.0)),
    ])
}

/// The flat ends of `b` that are `moved` (the lower, the upper).
fn ends(b: &Brep, moved: [bool; 2]) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => moved[usize::from(p.frame().origin().z > -1e-9)],
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn moved(b: &Brep, ends: &[FaceId], by: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = ends.iter().map(|&f| (f, Length::from_mm(by))).collect();
    cx_run(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` holds `want`, has `faces` faces, and the full check finds nothing.
fn right(b: &Brep, faces: usize, want: f64, what: &str) {
    assert_eq!(b.faces().count(), faces, "{what}");
    let got = vol(b);
    assert!((got - want).abs() <= OFF, "{what}: {got} is not {want}");
    let found = cx_run(Proofs::Sample, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// The issue's barrel, either end and both at once, by 0.001 to 2 and by 0.6 inward.
#[test]
fn the_end_of_a_bulging_barrel_moves_along_its_arc() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (seam, by) in [
            (0.0, 0.001),
            (SEAM, 0.01),
            (0.0, 0.6),
            (SEAM, 2.0),
            (0.0, -0.6),
        ] {
            for which in [[false, true], [true, false], [true, true]] {
                let b = BARREL.body(seam, &[]);
                let made = moved(&b, &ends(&b, which), by, proofs).unwrap();
                let [low, up] = which.map(|on| if on { by } else { 0.0 });
                let want = BARREL.holds(-9.0 - low, up);
                right(&made, 3, want, &format!("{which:?} by {by} {proofs:?}"));
            }
        }
    }
}

/// A third of the barrel, leaning, away from the origin.
#[test]
fn the_end_of_a_part_turn_of_a_barrel_moves_along_its_arc() {
    let at = Point3::new(40.0, -25.0, 60.0);
    let frame = Frame::new(at, Vec3::new(1.0, 2.0, -0.5), Vec3::new(2.0, 0.3, 1.0)).unwrap();
    let up = Vec3::from(frame.y());
    let turn = Turn::Partial {
        from: SEAM,
        to: SEAM + 2.0 * PI / 3.0,
    };
    let b = BARREL.turned(&frame, turn, &[]);
    let top: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                Vec3::from(p.frame().z()).dot(up).abs() > 0.5
                    && (p.frame().origin() - at).dot(up).abs() < 1e-6
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1);
    for by in [0.6, 2.0, -0.6] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = moved(&b, &top, by, proofs).unwrap();
            let want = BARREL.holds(-9.0, by) / 3.0;
            right(&made, 5, want, &format!("a third by {by} {proofs:?}"));
        }
    }
}

/// A move after a move: the wall's net has a joint where the first one carried it on.
#[test]
fn a_barrels_end_moves_again() {
    let mut b = BARREL.body(SEAM, &[]);
    let mut up = 0.0;
    for by in [0.6, 0.7, 0.7] {
        let top: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z > -1.0))
            .map(scx_brep::Face::id)
            .collect();
        b = moved(&b, &top, by, Proofs::Sample).unwrap();
        up += by;
        right(&b, 3, BARREL.holds(-9.0, up), &format!("up {up}"));
    }
}

/// A wall almost straight, its middle 0.000002 to 0.001 off a line to either side.
#[test]
fn the_end_of_a_wall_almost_straight_moves_along_its_arc() {
    for off in [2e-6, 1e-5, 1e-4, 1e-3] {
        for middle in [10.75 + off, 10.75 - off] {
            let wall = Wall {
                radii: [10.0, middle, 11.5],
                high: 9.0,
            };
            for by in [0.001, 2.0] {
                let b = wall.body(0.0, &[]);
                let made = moved(&b, &ends(&b, [false, true]), by, Proofs::Sample).unwrap();
                let want = wall.holds(-9.0, by);
                right(&made, 3, want, &format!("middle {middle} by {by}"));
            }
        }
    }
}

/// The arc of radius 8 about (-2, -6) meets the axis at z = 1.745966692. The end moves to any
/// height short of there, and no farther.
#[test]
fn a_barrels_end_does_not_move_past_where_its_arc_meets_the_axis() {
    let end = 28.0_f64.sqrt() - 2.0;
    let wall = Wall {
        radii: [end, 6.0, end],
        high: 12.0,
    };
    let b = wall.body(0.0, &[]);
    let top = ends(&b, [false, true]);
    for by in [0.5, 1.5, 1.7] {
        let made = moved(&b, &top, by, Proofs::Sample).unwrap();
        right(&made, 3, wall.holds(-12.0, by), &format!("by {by}"));
    }
    for by in [1.8, 2.5, 6.0] {
        let e = moved(&b, &top, by, Proofs::Sample).unwrap_err();
        assert_eq!(
            e.name(),
            "offset_unsupported_topology_change",
            "by {by}: {e:?}"
        );
    }
}

/// A bore, a tapered hole and a hole of a free curve through the barrel: the end's other edge runs
/// on its own wall, a cylinder, a cone, and the free curve straight along its end tangent.
#[test]
fn a_barrels_end_moves_beside_the_walls_of_a_hole() {
    let p = Point2::new;
    let by = 0.6;
    let outer = BARREL.holds(-9.0, by);
    let bore = [Segment::line(p(4.0, -9.0), p(4.0, 0.0))];
    let cone = [Segment::line(p(3.0, -9.0), p(4.5, 0.0))];
    // ends at slope 1/3 out: a radius of 4 at the top, 4.2 at 0.6 above it
    let free = [Segment::Cubic {
        start: p(4.0, -9.0),
        c1: p(5.0, -6.0),
        c2: p(3.0, -3.0),
        end: p(4.0, 0.0),
    }];
    // the cubic's radius over its height: z runs evenly along it
    let radius = |z: f64| {
        let t = (z + 9.0) / 9.0;
        let s = 1.0 - t;
        4.0 * fmath::powi(s, 3) + 15.0 * s * s * t + 9.0 * s * t * t + 4.0 * fmath::powi(t, 3)
    };
    let n = 4000_u32;
    let d = 9.0 / f64::from(n);
    let inside: f64 = (0..n)
        .map(|i| {
            let z = -9.0 + d * f64::from(i);
            let f = |z: f64| fmath::powi(radius(z), 2);
            PI * d / 6.0 * (f(z) + 4.0 * f(z + 0.5 * d) + f(z + d))
        })
        .sum();
    let frustum = |a: f64, b: f64, h: f64| PI * h / 3.0 * (a * a + a * b + b * b);
    for (hole, holds, what) in [
        (&bore, PI * 16.0 * 9.6, "bore"),
        (&cone, frustum(3.0, 4.6, 9.6), "cone"),
        (&free, inside + frustum(4.0, 4.2, by), "free curve"),
    ] {
        let b = BARREL.body(0.0, hole);
        let made = moved(&b, &ends(&b, [false, true]), by, Proofs::Sample).unwrap();
        right(&made, 4, outer - holds, what);
    }
}

/// The wall of `b` moved by `wall` and its flat ends by `[lower, upper]`, in one call, the asks in the
/// order given or turned round.
fn both(b: &Brep, wall: f64, [low, up]: [f64; 2], turned: bool, proofs: Proofs) -> Brep {
    let mut asks: Vec<_> = b
        .faces()
        .map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().origin().z > -1e-9 => (f.id(), up),
            Surface::Plane(_) => (f.id(), low),
            _ => (f.id(), wall),
        })
        .filter(|a| a.1 != 0.0)
        .map(|(f, d)| (f, Length::from_mm(d)))
        .collect();
    if turned {
        asks.reverse();
    }
    cx_run(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap()
        .body
}

/// As [`right`], for a wall whose own offset is a fit: a few 1e-6 mm^3 over 600 mm^2 of it.
fn fitted_right(b: &Brep, want: f64, what: &str) {
    let got = vol(b);
    assert!((got - want).abs() < 2e-5, "{what}: {got} is not {want}");
    right(b, 3, got, what);
}

/// Row PF12894: the barrel's wall and its ends moved in one call. The wall is the arc `d` farther from
/// the same centre up to the moved ends, as it is where an end moves alone; it went on straight from
/// the end of its own offset (3674.4509 for 3674.4035 at 0.17 and 0.6).
#[test]
fn a_barrels_wall_moved_with_its_ends_follows_its_arc() {
    let b = BARREL.body(SEAM, &[]);
    for d in [0.17, 1.5, -0.17, -1.5] {
        let out = BARREL.moved_out(d);
        for ends in [
            [0.0, 0.0],
            [0.0, 0.6],
            [0.6, 0.0],
            [0.6, 0.6],
            [2.0, 2.0],
            [0.0, -0.6],
            [-0.6, 0.6],
        ] {
            for turned in [false, true] {
                let made = both(&b, d, ends, turned, Proofs::Sample);
                let want = out.holds(-9.0 - ends[0], ends[1]);
                fitted_right(&made, want, &format!("{d} {ends:?} {turned}"));
            }
        }
    }
    let made = both(&b, 0.17, [0.0, 0.6], false, Proofs::Prove);
    let want = BARREL.moved_out(0.17).holds(-9.0, 0.6);
    assert!((want - 3_674.403_542_265).abs() < 1e-8, "{want}");
    fitted_right(&made, want, "proved");
}

/// The walls that went on as themselves there still do: a cylinder, a cone, a ball's zone and the
/// outer side of a torus.
#[test]
fn a_plain_walls_offset_goes_on_as_itself_beside_a_moved_end() {
    let p = Point2::new;
    let (d, up) = (0.17, 0.6);
    for (top, low) in [(5.0, 5.0), (10.0, 11.5)] {
        let b = solid(vec![
            Segment::line(p(0.0, 0.0), p(top, 0.0)),
            Segment::line(p(top, 0.0), p(low, -9.0)),
            Segment::line(p(low, -9.0), p(0.0, -9.0)),
            Segment::line(p(0.0, -9.0), p(0.0, 0.0)),
        ]);
        let slope = (top - low) / 9.0;
        let at = |z: f64| top + d * fmath::hypot(1.0, slope) + slope * z;
        let (r0, r1) = (at(-9.0), at(up));
        let want = PI * (9.0 + up) / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let made = both(&b, d, [0.0, up], false, Proofs::Sample);
        right(&made, 3, want, &format!("{top} {low}"));
    }
    let ball = fmath::hypot(8.0, 4.5);
    for wall in [
        Wall {
            radii: [8.0, ball, 8.0],
            high: 9.0,
        },
        // a tube of radius 6 about a circle of 5
        Wall {
            radii: [5.0 + 15.75_f64.sqrt(), 11.0, 5.0 + 15.75_f64.sqrt()],
            high: 9.0,
        },
    ] {
        let made = both(&wall.body(0.0, &[]), d, [0.0, up], false, Proofs::Sample);
        let want = wall.moved_out(d).holds(-9.0, up);
        right(&made, 3, want, &format!("{:?}", wall.radii));
    }
}

/// A wall turned from no circle keeps row PF9013's rule: straight on from the end of its own offset.
/// The ellipse is upright there, so a cylinder of radius 6.17 above it.
#[test]
fn an_ellipses_wall_moved_with_its_end_goes_straight_on() {
    let (d, up) = (0.17, 0.6);
    // the wall's offset at `t`: its radius and height
    let at = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let n = fmath::hypot(7.2 * c, 10.0 * s);
        (
            -4.0 + 10.0 * c + d * 7.2 * c / n,
            7.2 * s + d * 10.0 * s / n,
        )
    };
    // where it comes to the lower end
    let (mut lo, mut hi) = (-0.95, -0.85);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if at(mid).1 < -5.76 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // disc by disc between heights, their mean radius squared by the trapezoid's exact frustum
    let n = 400_000_u32;
    let mut want = PI * 6.17 * 6.17 * up;
    let mut was = at(lo);
    for i in 1..=n {
        let now = at(lo * (1.0 - f64::from(i) / f64::from(n)));
        let ((a, y), (b, z)) = (was, now);
        want += PI * (z - y) / 3.0 * (a * a + a * b + b * b);
        was = now;
    }
    let made = both(&ellipse(), d, [0.0, up], false, Proofs::Sample);
    fitted_right(&made, want, "ellipse");
}

/// A wall that is an ellipse's arc turned, `(-4 + 10 cos t, 7.2 sin t)` from (6, 0) to
/// (2, -5.76): no circle to go on round, so it goes straight on along its end tangent, which is
/// upright there: a cylinder of radius 6 above the old end.
#[test]
fn the_end_of_a_wall_turned_from_an_ellipse_moves_along_its_end_tangent() {
    let b = ellipse();
    // the integral of `(10 sqrt(1 - (z / 7.2)^2) - 4)^2` from the bottom to `hi`
    let holds = |hi: f64| {
        let whole = |z: f64| {
            let s = z / 7.2;
            let root = (1.0 - s * s).sqrt();
            let circle = 0.5 * 7.2 * (s * root + fmath::asin(s));
            100.0 * (z - z * z * z / (3.0 * 7.2 * 7.2)) - 80.0 * circle + 16.0 * z
        };
        PI * (whole(hi) - whole(-5.76))
    };
    for by in [0.5, 2.0, -0.27] {
        let made = moved(&b, &ends(&b, [false, true]), by, Proofs::Sample).unwrap();
        let want = holds(f64::min(by, 0.0)) + PI * 36.0 * f64::max(by, 0.0);
        right(&made, 3, want, &format!("by {by}"));
    }
}

/// Which own surfaces come back after an edit on the nets is read only for the faces that may get
/// one back, and that reading stops.
#[test]
fn the_faces_put_back_are_read_only_where_they_may_be_and_stop() {
    let b = BARREL.body(0.0, &[]);
    let wall = |f: FaceId| {
        let at = b.face(f).unwrap();
        !matches!(at.surface(), Surface::Plane(_))
    };
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let picks = || {
        b.faces().map(|f| Pick {
            face: f.id(),
            estimated: false,
        })
    };
    let [one, other] = [(); 2].map(|()| read_nets::read(&b, picks(), &cx).unwrap().unwrap());
    stop.set();
    let done = |read: &Read| {
        Done::new(
            read.body.clone(),
            Changes::default(),
            Report::<()>::empty(0),
        )
    };
    let edited = done(&one);
    let kept = one.back(wall, edited, &mut cx).unwrap();
    assert_eq!(kept.report.work, 0);
    let edited = done(&other);
    let e = other.back(|_| false, edited, &mut cx).unwrap_err();
    assert!(matches!(e, LocalError::Stopped), "{e:?}");
}
