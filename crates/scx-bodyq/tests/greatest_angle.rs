// Written for solidcorex. Apache-2.0.
//! [`greatest_angle`] (PF12526): how far round an axis a body reaches, against closed forms, the
//! same bodies turned, moved, scaled and as splines, and against dense samples.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_bodyq::{AngleReached, BodyqError, BodyqRefusal, TurnFrom, greatest_angle};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, UvSide,
    VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Procedural, Revolution, Sphere, Surface};
use scx_testkit::bodies::made;

use crate::common::{Builder, flat_sheet, nurbs_twin};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// A place for a case: turned about a slanted axis, scaled and moved.
#[derive(Clone, Copy, Debug)]
struct At {
    by: f64,
    scale: f64,
    shift: [f64; 3],
}

const HERE: At = At {
    by: 0.0,
    scale: 1.0,
    shift: [0.0; 3],
};

impl At {
    fn v(self, [x, y, z]: [f64; 3]) -> Vec3 {
        // Rodrigues about (1, 2, 3).
        let k = Vec3::new(1.0, 2.0, 3.0) / 14.0_f64.sqrt();
        let v = Vec3::new(x, y, z);
        let (s, c) = fmath::sin_cos(self.by);
        if self.by == 0.0 {
            v
        } else {
            v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
        }
    }

    fn p(self, p: [f64; 3]) -> Point3 {
        let [a, b, c] = self.shift;
        Point3::new(a, b, c) + self.v(p) * self.scale
    }

    fn mm(self, x: f64) -> Length {
        Length::from_mm(x * self.scale)
    }

    fn frame(self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(self.p(o), self.v(z), self.v(x)).unwrap()
    }

    /// About z through 0, from x.
    fn turn(self) -> TurnFrom {
        TurnFrom {
            origin: self.p([0.0; 3]),
            axis: self.v([0.0, 0.0, 2.5]),
            towards: self.p([7.0, 0.0, -3.0]),
        }
    }

    fn ball(self, c: [f64; 3], r: f64) -> Brep {
        made::sphere(&self.frame(c, Z, X), self.mm(r), &Document::default())
            .unwrap()
            .body
    }

    /// The box between two corners.
    fn block(self, a: [f64; 3], b: [f64; 3]) -> Brep {
        let size = [0, 1, 2].map(|k| self.mm(b[k] - a[k]));
        made::block(&self.frame(a, Z, X), size, &Document::default())
            .unwrap()
            .body
    }

    /// The round rod of radius `r` from `o`, `h` long along `z`, its seam towards `x`.
    fn rod(self, o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64) -> Brep {
        let f = self.frame(o, z, x);
        made::cylinder(&f, self.mm(r), self.mm(h), &Document::default())
            .unwrap()
            .body
    }

    fn ring(self, o: [f64; 3], z: [f64; 3], big: f64, small: f64) -> Brep {
        let f = self.frame(o, z, if z == X { Y } else { X });
        made::torus(&f, self.mm(big), self.mm(small), &Document::default())
            .unwrap()
            .body
    }

    /// The half of a ball on the side `keep` of its middle.
    fn half_ball(self, c: [f64; 3], r: f64, keep: [f64; 3]) -> Brep {
        let f = self.frame(c, Z, keep);
        let (o, side, up) = (f.origin(), f.y().as_vec(), f.z().as_vec());
        let r = self.mm(r);
        let mut b = Builder::new();
        let [south, north] = [-1.0, 1.0].map(|s| {
            let p = o + up * (s * r.mm());
            b.vertex([p.x, p.y, p.z])
        });
        // From the south pole through `d` to the north one.
        let mut half = |d: Vec3| {
            let plane = Frame::new(o, (-up).cross(d), -up).unwrap();
            b.arc(plane, r.mm(), 0.0, PI, [south, north])
        };
        let (m0, m1) = (half(-side), half(side));
        let mut pole = |v| {
            b.draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .unwrap()
        };
        let (sp, np) = (pole(south), pole(north));
        b.face(
            Surface::Sphere(Sphere::new(f, r, Sense::Forward).unwrap()),
            &[vec![
                (m0, Sense::Reversed),
                (sp, Sense::Forward),
                (m1, Sense::Forward),
                (np, Sense::Forward),
            ]],
        );
        let flat = Frame::new(o, -f.x().as_vec(), side).unwrap();
        b.face(
            Surface::Plane(Plane::new(flat)),
            &[vec![(m0, Sense::Forward), (m1, Sense::Reversed)]],
        );
        b.finish()
    }

    /// The part of a ball beyond `off` from its middle along `keep`.
    fn cap(self, c: [f64; 3], r: f64, keep: [f64; 3], off: f64) -> Brep {
        let f = Frame::new(self.p(c), self.v(Z), self.v(keep).cross(self.v(Z))).unwrap();
        made::sphere_cap(&f, self.mm(r), self.mm(off), &Document::default())
            .unwrap()
            .body
    }
}

fn read(body: &Brep, turn: &TurnFrom) -> (AngleReached, u64) {
    let mut budget = Budget::new(1 << 20);
    let a = greatest_angle(body, turn, &mut budget, &Stop::new()).unwrap();
    (a, budget.used())
}

/// Every case by hand, at `at`: its name, its body and its angle in degrees.
fn cases(at: At) -> Vec<(&'static str, Brep, f64)> {
    let deg = |a: f64| a.to_degrees();
    let on = |a: f64, r: f64| {
        let (s, c) = fmath::sin_cos(a.to_radians());
        [r * c, r * s, 0.0]
    };
    let [cx, cy, _] = on(350.0, 10.0);
    vec![
        ("ball", at.ball([0.0, 10.0, 0.0], 5.0), 120.0),
        (
            "half ball, x > 0",
            at.half_ball([0.0, 10.0, 0.0], 5.0, X),
            90.0,
        ),
        (
            "half ball, x < 0",
            at.half_ball([0.0, 10.0, 0.0], 5.0, [-1.0, 0.0, 0.0]),
            120.0,
        ),
        (
            "block",
            at.block([-5.0, 10.0, 0.0], [5.0, 20.0, 3.0]),
            90.0 + deg(fmath::atan(0.5)),
        ),
        (
            "block across the start",
            at.block([5.0, -5.0, 0.0], [10.0, 5.0, 3.0]),
            360.0 - deg(fmath::atan(0.5)),
        ),
        (
            "block that stands on the start",
            at.block([5.0, 0.0, 0.0], [10.0, 5.0, 3.0]),
            45.0,
        ),
        (
            "block that ends on the start",
            at.block([5.0, -5.0, 0.0], [10.0, 0.0, 3.0]),
            360.0,
        ),
        (
            "block about the axis",
            at.block([-5.0, -4.0, 0.0], [10.0, 5.0, 3.0]),
            360.0 - deg(fmath::atan(0.4)),
        ),
        (
            "rod across the start",
            at.rod(on(350.0, 10.0), Z, X, 5.0, 12.0),
            360.0,
        ),
        (
            "ball across the start",
            at.ball(on(350.0, 10.0), 5.0),
            360.0,
        ),
        (
            "ball across the start, y > 0",
            at.cap([cx, cy, 0.0], 5.0, Y, -cy),
            20.0,
        ),
        (
            "half ball that stands on the start",
            at.half_ball([10.0, 0.0, 0.0], 5.0, Y),
            30.0,
        ),
        (
            "half ball that ends on the start",
            at.half_ball([10.0, 0.0, 0.0], 5.0, [0.0, -1.0, 0.0]),
            360.0,
        ),
        (
            "ball that touches the start from in front",
            at.ball([10.0, 5.0, 0.0], 5.0),
            2.0 * deg(fmath::atan(0.5)),
        ),
        (
            "ball that touches the start from behind",
            at.ball([10.0, -5.0, 0.0], 5.0),
            360.0,
        ),
        (
            "ball that passes the start by a hair",
            at.ball([10.0, -5.0 + 3e-5 / at.scale, 0.0], 5.0),
            360.0,
        ),
        (
            "ball that ends at 340",
            at.ball(on(310.0, 10.0), 5.0),
            340.0,
        ),
        (
            "rod along y across the start, no rim on it",
            at.rod([10.0, -5.0, 0.0], Y, Z, 2.0, 11.0),
            360.0,
        ),
        (
            "rod beside the axis",
            at.rod(on(200.0, 10.0), Z, X, 5.0, 12.0),
            230.0,
        ),
        (
            "rod that touches the axis",
            at.rod([0.0, 5.0, 0.0], Z, X, 5.0, 12.0),
            180.0,
        ),
        (
            "ball that touches the axis",
            at.ball([0.0, 5.0, 0.0], 5.0),
            180.0,
        ),
        ("ball about the axis", at.ball([1.0, 0.5, 0.0], 5.0), 360.0),
        (
            "ring beside the axis",
            at.ring([0.0, 20.0, 0.0], Z, 5.0, 2.0),
            90.0 + deg(fmath::asin(7.0 / 20.0)),
        ),
        (
            "ring about the axis",
            at.ring([0.0, 0.0, 4.0], Z, 5.0, 2.0),
            360.0,
        ),
        (
            "ring on edge",
            at.ring([0.0, 20.0, 0.0], Y, 5.0, 2.0),
            // The farthest circle of the tube: a circle of 2 in the plane of the axis, 5 to the side.
            90.0 + ring_on_edge(),
        ),
    ]
}

/// The tangent from the axis, 20 away, to the circle of radius 2 whose centre is 5 to the side.
fn ring_on_edge() -> f64 {
    let d = fmath::hypot(20.0, 5.0);
    (fmath::atan2(5.0, 20.0) + fmath::asin(2.0 / d)).to_degrees()
}

fn check(at: At, spline: bool) -> Vec<String> {
    let slack: f64 = 1.1e-6;
    let mut wrong = Vec::new();
    for (name, body, want) in cases(at) {
        let body = if spline { nurbs_twin(&body) } else { body };
        let (a, used) = read(&body, &at.turn());
        let got = a.at_most.to_degrees();
        println!(
            "{name}: {got:.9} for {want:.9}, at least {:.9}, {used}",
            a.at_least.to_degrees()
        );
        let (got, want) = (a.at_most, want.to_radians());
        // Not below, but for rounding, and close above. A body that touches the axis is read from the
        // resolution on, 1e-5 out, where a radius of 5 has turned by a tenth of that a millimetre.
        let beside = name.contains("touches the axis");
        let short = if beside { 2.1e-6 / at.scale } else { 0.0 };
        let slack = if beside { 2e-4 } else { slack };
        if got < want - 1e-10 - short || got > want + slack || a.at_least > want + 1e-10 {
            wrong.push(format!("{at:?} {spline} {name}: {a:?} for {want}"));
        }
        if used > 80_000 {
            wrong.push(format!("{at:?} {spline} {name}: {used} units"));
        }
    }
    wrong
}

/// The cases by hand, about z through 0 and from x.
#[test]
fn the_greatest_angle_is_the_one_by_hand() {
    assert_eq!(check(HERE, false), Vec::<String>::new());
}

/// The same with every face a spline.
#[test]
fn a_spline_copy_reaches_the_same_angle() {
    assert_eq!(check(HERE, true), Vec::<String>::new());
}

/// The same turned, 1e5 out, a hundredth and a thousand times the size.
#[test]
fn a_turned_moved_or_scaled_body_reaches_the_same_angle() {
    let turned = At { by: 0.7, ..HERE };
    let far = At {
        shift: [1e5, -7e4, 3e4],
        ..turned
    };
    let mut wrong = check(turned, false);
    wrong.extend(check(far, false));
    wrong.extend(check(
        At {
            scale: 0.01,
            ..turned
        },
        false,
    ));
    wrong.extend(check(
        At {
            scale: 1000.0,
            ..turned
        },
        false,
    ));
    wrong.extend(check(turned, true));
    assert_eq!(wrong, Vec::<String>::new());
}

/// A flat body reaches furthest beside the axis where the points on the axis are left out: a corner within
/// coincidence, 1e-5, is no end of the kept part, which ends at the circle of 1e-5 about the axis. So
/// does a side that passes the axis there with both ends far off, and one that comes to rest within
/// coincidence of the start's plane right beside the axis ends 1e-5 behind it.
#[test]
fn a_flat_body_reaches_its_cut_beside_the_axis() {
    // Where the ray from (0, 8e-6) along (1, rise) meets the circle.
    let cut = |rise: f64| {
        let (r, h) = (1e-5, 8e-6);
        let a = 1.0 + rise * rise;
        let t = (h * rise * h * rise + a * (r * r - h * h)).sqrt() - h * rise;
        fmath::atan2(h * a + rise * t, t)
    };
    let to = |towards: [f64; 2]| TurnFrom {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        towards: Point3::new(towards[0], towards[1], 0.0),
    };
    let h = 8e-6;
    for (name, ring, towards, want) in [
        (
            "corner on the axis",
            vec![[0.0, h], [3.0, h], [1.0, 0.2 + h]],
            [0.0, -1.0],
            FRAC_PI_2 + cut(0.2),
        ),
        (
            "side past the axis",
            vec![[-2.0, h], [3.0, h], [1.0, 0.5]],
            [-2.0, 1.0],
            TAU + cut(0.0) - fmath::atan2(1.0, -2.0),
        ),
        (
            "corner beside the axis, just behind the start",
            vec![[9e-6, -9e-6], [-5.0, -3.0], [9e-6, -3.0]],
            [1.0, 0.0],
            TAU - fmath::atan2(1e-5, 9e-6),
        ),
    ] {
        let (a, used) = read(&flat_sheet(&ring).0, &to(towards));
        assert!(
            a.at_most > want - 1e-9 && a.at_most < want + 1e-6,
            "{name}: {a:?} for {want}"
        );
        assert!(
            a.at_least < want + 1e-9 && a.at_least > want - 1e-5,
            "{name}: {a:?} for {want}"
        );
        assert!(used < 400, "{name}: {used}");
    }
}

/// The sheet with these corners, in the plane through the first square to `normal`, with the records of its
/// edges and of their uses in the face, by their place in the ring.
fn sheet_with_records(
    corners: &[[f64; 3]; 3],
    normal: [f64; 3],
    on_edges: [Option<f64>; 3],
    on_uses: [Option<f64>; 3],
) -> Brep {
    let mut draft = Draft::new();
    let doc = Document::default();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let at: Vec<_> = corners
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let v: Vec<_> = at
        .iter()
        .map(|&p| draft.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let n = at.len();
    let ring: Vec<_> = (0..n)
        .map(|i| {
            let k = (i + 1) % n;
            let mut geom = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(Line::new(at[i], at[k] - at[i]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
                [v[i], v[k]],
            );
            geom.accuracy = on_edges[i].map(record);
            (draft.add_edge(geom).unwrap(), Sense::Forward)
        })
        .collect();
    let [x, y, z] = normal;
    let plane = Plane::new(Frame::new(at[0], Vec3::new(x, y, z), at[1] - at[0]).unwrap());
    let surface = Surface::Plane(plane);
    let mut loops = draft.exact_loops(&surface, &[ring], &doc).unwrap();
    for (u, bound) in loops[0].uses.iter_mut().zip(on_uses) {
        u.bound = bound.map(record);
    }
    draft
        .add_face(FaceRecord::new(surface, [outside, outside], loops))
        .unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn record(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Stated,
    })
}

/// From -y about z.
fn from_below() -> TurnFrom {
    TurnFrom {
        towards: Point3::new(0.0, -1.0, 0.0),
        ..HERE.turn()
    }
}

/// An edge of a poor record leaves out more beside the axis and behind the start than its face does, and one
/// of a good record less than a face of a poor one. What either keeps counts: the sheet reaches as far
/// as with no record.
#[test]
fn no_record_hides_what_another_keeps() {
    let h = 9e-6;
    let on_a_side = |x: f64, y: f64| FRAC_PI_2 + fmath::atan2(y, x);
    // Beside the axis, on slanted planes: a point inside the one, and one on the last side of the other.
    let slanted = [[0.0, h, 0.0], [2.0, h, 400.0], [1.0, h + 0.2, 0.0]];
    let steep = [[0.0, h, 0.0], [2.0, h, 400.0], [1.0, h + 0.2, 100.0]];
    let (n_slanted, n_steep) = ([-200.0, 1000.0, 1.0], [-200.0, 500.0, 1.0]);
    let (no, fine, poor) = (None, Some(1e-6), Some(1e-3));
    for (corners, normal, on_edge, on_next, reached, want) in [
        (
            slanted,
            n_slanted,
            Some(1e-4),
            no,
            on_a_side(4e-6, h + 0.3e-6),
            2.849_397_139_5,
        ),
        (
            steep,
            n_steep,
            fine,
            poor,
            on_a_side(3e-6, 9.6e-6),
            2.849_397_139_5,
        ),
        (
            steep,
            n_steep,
            fine,
            no,
            on_a_side(3e-6, 9.6e-6),
            2.849_397_139_5,
        ),
        (
            steep,
            n_steep,
            no,
            poor,
            on_a_side(3e-6, 9.6e-6),
            2.849_397_139_5,
        ),
    ] {
        let body = sheet_with_records(&corners, normal, [no, no, on_edge], [no, on_next, no]);
        let (a, _) = read(&body, &from_below());
        assert!(a.at_most > reached, "{a:?} for {reached}");
        assert!((a.at_most - want).abs() < 1e-6, "{a:?} for {want}");
    }
}

/// The greatest angle of the points of a sheet of straight sides that count, read close together near its first
/// corner: each side's by the side's own record, and the face's by the face's.
fn sampled_by_records(body: &Brep, corners: &[[f64; 3]; 3], turn: &TurnFrom) -> f64 {
    const ZONE: f64 = 1e-5;
    let kept = |p: Point3, from: f64| {
        let (x, y) = across(turn, p);
        if fmath::hypot(x, y) <= from * (1.0 + 1e-9) {
            None
        } else if x > 0.0 && y < 0.0 && -y <= from * (1.0 + 1e-9) {
            Some(0.0)
        } else {
            Some(fmath::atan2(y, x).rem_euclid(TAU))
        }
    };
    let own = |a: Option<&Recorded>| a.map_or(ZONE, |r| r.acc.length().mm().max(ZONE));
    let steps: Vec<f64> = (0..=4800)
        .map(|i| fmath::powf(10.0, -7.0 + f64::from(i) * 7.0 / 4800.0))
        .chain([0.0])
        .collect();
    let mut best = 0.0_f64;
    for e in body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        for t in steps.iter().flat_map(|t| [*t, 1.0 - t]) {
            best = best.max(kept(curve.point(t), own(e.accuracy())).unwrap_or(0.0));
        }
    }
    let [a, b, c] = corners.map(|[x, y, z]| Point3::new(x, y, z));
    let from = body
        .faces()
        .map(|f| f.accuracy().map_or(ZONE, |a| a.length().mm().max(ZONE)));
    let from = from.fold(0.0, f64::max);
    for s in steps.iter().step_by(40) {
        for t in steps.iter().step_by(40).filter(|t| s + *t <= 1.0) {
            best = best.max(kept(a + (b - a) * *s + (c - a) * *t, from).unwrap_or(0.0));
        }
    }
    best
}

/// Every way to record an edge, its use and its neighbour's: no point that the edges or the face keep is past the
/// bound, beside the axis and just behind the start, and what is shown to be reached is not past the bound.
#[test]
fn no_kept_point_is_past_the_bound_for_any_records() {
    let h = 9e-6;
    let edge = [None, Some(1e-6), Some(1e-4)];
    let on_use = [None, Some(1e-6), Some(1e-3)];
    let mut wrong = Vec::new();
    let mut whole = 0;
    for (corners, normal, turn) in [
        (
            [[0.0, h, 0.0], [2.0, h, 400.0], [1.0, h + 0.2, 100.0]],
            [-200.0, 500.0, 1.0],
            from_below(),
        ),
        (
            [[h, -h, 0.0], [-5.0, -3.0, 0.0], [h, -3.0, 0.0]],
            [0.0, 0.0, 1.0],
            HERE.turn(),
        ),
    ] {
        for acc in edge {
            for own in on_use {
                for next in on_use {
                    // The last side is the one asked about; its neighbour comes to the same corner or not.
                    for uses in [[next, None, own], [None, next, own]] {
                        let body = sheet_with_records(&corners, normal, [None, None, acc], uses);
                        let (a, used) = read(&body, &turn);
                        let sampled = sampled_by_records(&body, &corners, &turn);
                        whole += u32::from(a.is_whole_turn());
                        // With no record the samples must come up to the bound, or they test nothing.
                        let short =
                            (acc, own, next) == (None, None, None) && sampled < a.at_most - 5e-3;
                        if a.at_most < sampled - 1e-12
                            || a.at_least > a.at_most
                            || used > 1000
                            || short
                        {
                            wrong.push(format!("{acc:?} {uses:?}: {a:?} for {sampled}, {used}"));
                        }
                    }
                }
            }
        }
    }
    assert_eq!(wrong, Vec::<String>::new());
    // Only where a use at the corner is known to no more than 1e-3.
    println!("{whole} whole turns");
    assert!(whole <= 48, "{whole}");
}

/// The same for an arc on no face, which passes the axis at 9e-6 and is there nearer than a record of its own
/// lets it count: it is furthest round where it leaves what is left out.
#[test]
fn an_arc_beside_the_axis_counts_from_its_own_coincidence() {
    let h = 9e-6;
    let frame = HERE.frame([0.0, 5.0 + h, 0.0], Z, [0.0, -1.0, 0.0]);
    let circle = Curve::Circle(Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let wire = made::wire(&circle, over, &Document::default()).unwrap();
    for acc in [None, Some(1e-6), Some(1e-4)] {
        let mut draft = wire.edit();
        for e in wire.edges() {
            draft.edge_mut(e.id()).unwrap().accuracy = acc.map(record);
        }
        let (body, _) = draft
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap();
        let from = acc.map_or(1e-5, |a: f64| a.max(1e-5));
        let sampled = (0..=20_000)
            .map(|i| circle.point(1e-7 * fmath::powf(10.0, f64::from(i) * 7.0 / 20_000.0)))
            .filter(|p| fmath::hypot(p.x, p.y) > from * (1.0 + 1e-9))
            .map(|p| FRAC_PI_2 + fmath::atan2(p.y, p.x))
            .fold(0.0, f64::max);
        let (a, used) = read(&body, &from_below());
        println!(
            "arc of {acc:?}: {:.7} at most, {sampled:.7} sampled",
            a.at_most
        );
        assert!(a.at_most >= sampled - 1e-12, "{acc:?}: {a:?} for {sampled}");
        assert!(used < 2000, "{used}");
    }
}

/// The same beside a curved face: a ball cut 1e-4 behind the start, its rim known to 1e-4. The rim counts as
/// on the start, but the ball comes up from behind.
#[test]
fn a_poorly_known_rim_hides_no_point_of_a_curved_face() {
    let cap = HERE.half_ball([10.0, -1e-4, 0.0], 5.0, Y);
    let mut draft = cap.edit();
    for e in cap.edges() {
        draft.edge_mut(e.id()).unwrap().accuracy = Some(record(1e-4));
    }
    let (loose, _) = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    for body in [&cap, &loose] {
        let (a, _) = read(body, &HERE.turn());
        assert!(a.is_whole_turn(), "{a:?}");
    }
}

/// The start is a half plane: a point of it far along the axis, and near to it, gives the same angle.
#[test]
fn a_start_given_far_along_the_axis_is_the_same() {
    let body = HERE.block([4.0, 8.0, 1.0], [5.0, 9.0, 2.0]);
    let n = Vec3::new(1.0, 2.0, 3.0);
    // From the part of y across the axis, by the corner furthest round.
    let want = [4.0, 5.0]
        .into_iter()
        .flat_map(|x| [8.0, 9.0].map(|y| (x, y)))
        .flat_map(|(x, y)| [1.0, 2.0].map(|z| Vec3::new(x, y, z)))
        .map(|p| {
            let on = 14.0_f64.sqrt() * (p.z - 3.0 * p.x);
            fmath::atan2(on, 14.0 * p.y - 2.0 * p.dot(n)).rem_euclid(TAU)
        })
        .fold(0.0, f64::max);
    for shift in [0.0, 32.0, 8_388_608.0] {
        let turn = TurnFrom {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: n,
            towards: Point3::new(shift, 2.0 * shift + 1.0 / 32768.0, 3.0 * shift),
        };
        let (a, _) = read(&body, &turn);
        assert!(
            a.at_most >= want - 4e-15 && a.at_most < want + 1e-11,
            "{shift}: {a:?} for {want}"
        );
        assert!(
            a.at_least <= want + 4e-15 && a.at_least > want - 1e-11,
            "{shift}: {a:?} for {want}"
        );
    }
}

/// `towards` is off the axis by the numbers given, not by a rounded distance; and slots a body has freed are
/// paid for.
#[test]
fn the_axis_is_told_exactly_and_freed_slots_are_paid_for() {
    let block = HERE.block([5.0, 1.0, 0.0], [6.0, 2.0, 1.0]);
    let from = |x, y| TurnFrom {
        towards: Point3::new(x, y, 0.0),
        ..HERE.turn()
    };
    let ask = |t: TurnFrom| greatest_angle(&block, &t, &mut Budget::unlimited(), &Stop::new());
    let on_axis = Err(BodyqError::Refused(BodyqRefusal::OnAxis));
    assert_eq!(ask(from(1e-5, 0.0)), on_axis);
    let off = ask(from(1e-5, 1e-14)).unwrap();
    assert!(
        (off.at_most - fmath::atan2(2.0, 5.0)).abs() < 1e-8,
        "{off:?}"
    );

    let mut draft = block.edit();
    let free: Vec<_> = (0..16_000)
        .map(|_| {
            let p = Point3::new(1.0, 1.0, 1.0);
            draft.add_vertex(VertexRecord::new(p)).unwrap()
        })
        .collect();
    for v in free {
        draft.remove_vertex(v).unwrap();
    }
    let (sparse, _) = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    let ((a, used), (b, more)) = (read(&block, &HERE.turn()), read(&sparse, &HERE.turn()));
    assert_eq!(a, b);
    assert!(sparse.vertex_slots() >= 16_000);
    assert!(more >= used + 1000, "{used} {more}");
}

/// A wire: an arc about the axis reaches its later end, and the whole turn where it crosses the start or
/// comes up to it from behind. Most of the arc from 260 degrees on lies behind the axis from the start.
#[test]
fn an_arc_about_the_axis_reaches_its_end() {
    let turned = At { by: 0.7, ..HERE };
    let circle = Circle::new(
        turned.frame([0.0, 0.0, 2.0], Z, X),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    for (from, to, want) in [
        (260.0_f64, 400.0_f64, 360.0_f64),
        (260.0, 360.0, 360.0),
        (10.0, 200.0, 200.0),
        (0.0, 100.0, 100.0),
        (100.0, 350.0, 350.0),
        // Its end is half of coincidence behind the start.
        (260.0, 360.0 - 5e-7_f64.to_degrees(), 360.0),
    ] {
        let over = Extent1d::new(from.to_radians(), to.to_radians()).unwrap();
        let body = made::wire(&Curve::Circle(circle), over, &Document::default()).unwrap();
        let (a, used) = read(&body, &turned.turn());
        let want = want.to_radians();
        assert!(
            a.at_most > want - 1e-10 && a.at_most < want + 1.1e-6,
            "{from} to {to}: {a:?}"
        );
        assert!(used < 200, "{used}");
    }
}

/// How far `p` is from the axis towards the start, and square to that.
fn across(turn: &TurnFrom, p: Point3) -> (f64, f64) {
    let z = turn.axis / turn.axis.length();
    let arm = turn.towards - turn.origin;
    let x = arm - z * arm.dot(z);
    let x = x / x.length();
    let v = p - turn.origin;
    (v.dot(x), v.dot(z.cross(x)))
}

/// The angle of `p`, `None` for one near the axis or near the start.
fn angle(turn: &TurnFrom, p: Point3) -> Option<f64> {
    let (a, b) = across(turn, p);
    if fmath::hypot(a, b) < 2e-5 || (a > 0.0 && b.abs() < 2e-5) {
        return None;
    }
    let t = fmath::atan2(b, a);
    Some(if t < 0.0 { t + TAU } else { t })
}

/// The greatest angle of points on every edge and in every face, `n` a side; of a flat body the
/// greatest of its corners.
fn sampled(body: &Brep, turn: &TurnFrom, n: u32) -> f64 {
    let mut best = 0.0_f64;
    let mut take = |p| best = best.max(angle(turn, p).unwrap_or(0.0));
    if body.faces().len() == 6 {
        body.vertices().for_each(|v| take(v.point()));
        return best;
    }
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=n * 4 {
                let f = f64::from(i) / f64::from(n * 4);
                take(curve.point(interval.min() + interval.length() * f));
            }
        }
    }
    for f in body.faces() {
        let uv = f.uv_box().unwrap();
        for i in 0..=n {
            for j in 0..=n {
                let (a, b) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                let q = Point2::new(
                    uv.min().x + (uv.max().x - uv.min().x) * a,
                    uv.min().y + (uv.max().y - uv.min().y) * b,
                );
                if f.contains_uv(q) == Some(UvSide::Inside) {
                    take(f.surface().point(q));
                }
            }
        }
    }
    best
}

/// Rods, balls, rings, cones and caps in every direction from many axes: the bound is never under a
/// sample, and not far over the greatest.
#[test]
fn no_sample_is_past_the_bound() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let f = |k: f64| {
        let z = Vec3::new(
            fmath::sin(k * 1.3),
            fmath::cos(k * 0.7),
            0.4 * fmath::sin(k),
        );
        let x = Vec3::new(fmath::cos(k * 2.1), 0.3, fmath::sin(k * 1.7));
        Frame::new(
            Point3::new(3.0 * fmath::sin(k), 2.0 * fmath::cos(k * 1.9), k),
            z,
            x,
        )
        .unwrap()
    };
    let bodies = [
        made::cylinder(&f(1.0), mm(3.0), mm(8.0), &doc)
            .unwrap()
            .body,
        made::cone(&f(2.0), [mm(4.0), mm(1.0)], mm(9.0), &doc)
            .unwrap()
            .body,
        made::cone(&f(3.0), [mm(4.0), mm(0.0)], mm(6.0), &doc)
            .unwrap()
            .body,
        made::torus(&f(4.0), mm(5.0), mm(1.5), &doc).unwrap().body,
        made::sphere_cap(&f(5.0), mm(6.0), mm(2.0), &doc)
            .unwrap()
            .body,
        made::cut_sphere(&f(6.0), mm(5.0), mm(1.0), &doc)
            .unwrap()
            .body,
        HERE.half_ball([1.0, 2.0, 3.0], 4.0, X),
        made::block(&f(7.0), [mm(4.0), mm(5.0), mm(6.0)], &doc)
            .unwrap()
            .body,
    ];
    let mut wrong = Vec::new();
    let (mut whole, mut most) = (0, 0);
    for (b, body) in bodies.iter().enumerate() {
        let twin = nurbs_twin(body);
        for k in 0..24 {
            let t = f64::from(k);
            let turn = TurnFrom {
                origin: Point3::new(
                    (3.0 + 0.4 * t) * fmath::cos(t * 2.4),
                    (3.0 + 0.4 * t) * fmath::sin(t * 2.4),
                    0.5 * t,
                ),
                axis: Vec3::new(
                    fmath::sin(t * 0.9),
                    fmath::cos(t * 1.7),
                    fmath::sin(t * 0.3 + 1.0),
                ),
                towards: Point3::new(20.0 * fmath::sin(t * 3.1), 20.0 * fmath::cos(t * 1.1), 9.0),
            };
            let coarse = sampled(body, &turn, 40);
            for (kind, body) in [("exact", body), ("spline", &twin)] {
                let (a, used) = read(body, &turn);
                // A narrow reach is missed by the first look.
                let seen = if a.at_most > coarse + 0.03 {
                    sampled(body, &turn, 500)
                } else {
                    coarse
                };
                most = most.max(used);
                whole += u32::from(a.is_whole_turn());
                if a.at_most < seen - 1e-9 || a.at_least > a.at_most || a.at_most > seen + 0.03 {
                    wrong.push(format!("body {b} {kind}, axis {k}: {a:?}, sampled {seen}"));
                }
                if !a.is_whole_turn() && a.at_most - a.at_least > 1.2e-4 {
                    wrong.push(format!("body {b} {kind}, axis {k}: {a:?} is loose"));
                }
            }
        }
    }
    println!("{whole} whole turns, at most {most} pieces");
    assert_eq!(wrong, Vec::<String>::new());
}

/// A plate with a thousand holes, seen from an axis beside it: 1,006 faces. Only those that may
/// reach furthest are looked into.
#[test]
fn a_body_of_a_thousand_faces_fits_an_ordinary_budget() {
    let holes: Vec<made::Hole> = (0..40)
        .flat_map(|i| {
            (0..25).map(move |j| made::Hole {
                centre: [5.0 + 10.0 * f64::from(i), 5.0 + 10.0 * f64::from(j)],
                radius: 3.0,
            })
        })
        .collect();
    let body = made::plate(
        &Frame::new(
            Point3::new(10.0, 20.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [400.0, 250.0],
        Length::from_mm(8.0),
        &holes,
        &Document::default(),
    )
    .unwrap()
    .body;
    assert_eq!(body.faces().len(), 1006);
    for (body, name) in [(&body, "exact"), (&nurbs_twin(&body), "spline")] {
        let (a, used) = read(body, &HERE.turn());
        println!("{name}: {used} units, at most {}", a.at_most);
        let want = fmath::atan2(270.0, 10.0);
        assert!((a.at_most - want).abs() < 1.1e-6, "{a:?} for {want}");
        assert!(used < 250_000, "{used}");
    }
}

/// What cannot be asked is refused, and a budget that runs out and a stop are errors of their own.
#[test]
fn a_bad_question_a_spent_budget_and_a_stop_are_errors() {
    let ball = HERE.ball([0.0, 10.0, 0.0], 5.0);
    let ask = |turn: TurnFrom, budget: u64, stop: &Stop| {
        greatest_angle(&ball, &turn, &mut Budget::new(budget), stop)
    };
    let (turn, go) = (HERE.turn(), Stop::new());
    let refused = |r| Err(BodyqError::Refused(r));
    let no_axis = TurnFrom {
        axis: Vec3::new(0.0, 0.0, 0.0),
        ..turn
    };
    assert_eq!(ask(no_axis, 9999, &go), refused(BodyqRefusal::NoDirection));
    let on_axis = TurnFrom {
        towards: Point3::new(0.0, 0.0, 4.0),
        ..turn
    };
    assert_eq!(ask(on_axis, 9999, &go), refused(BodyqRefusal::OnAxis));
    let nowhere = TurnFrom {
        origin: Point3::new(f64::NAN, 0.0, 0.0),
        ..turn
    };
    assert_eq!(ask(nowhere, 9999, &go), refused(BodyqRefusal::NotFinite));
    assert_eq!(ask(turn, 9, &go), Err(BodyqError::Exhausted { limit: 9 }));
    // The work is paid for before it is done: just enough gives the same answer, one less none.
    let (whole, used) = read(&ball, &turn);
    assert_eq!(ask(turn, used, &go), Ok(whole));
    assert_eq!(
        ask(turn, used - 1, &go),
        Err(BodyqError::Exhausted { limit: used - 1 })
    );
    let stopped = Stop::new();
    stopped.set();
    assert_eq!(ask(turn, 9999, &stopped), Err(BodyqError::Cancelled));
    assert!((ask(turn, 9999, &go).unwrap().at_most - (FRAC_PI_2 + PI / 6.0)).abs() < 1.1e-6);
}

/// One face on `s` over `[0, 1] x [0, 1]` or the part of it given: a sheet.
fn sheet(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let over = Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    iso_sheet(
        s,
        &s.to_nurbs(&over).unwrap(),
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

fn bezier() -> KnotVector {
    KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap()
}

/// A vase, a spline turned about its own axis beside the turn's: the angle of the tangent to its
/// widest circle, inside the face. Half of it, cut so that the widest place is trimmed away, ends at
/// its edge.
#[test]
fn a_turned_spline_reaches_the_tangent_to_its_widest_circle() {
    let radius = |t: f64| {
        let s = 1.0 - t;
        3.0 * s * s * s + 3.0 * 6.0 * s * s * t + 3.0 * 2.0 * s * t * t + 3.0 * t * t * t
    };
    let widest = (0..=100_000)
        .map(|i| radius(f64::from(i) * 1e-5))
        .fold(0.0, f64::max);
    // The middle is 20 from the axis at 90 degrees; the seam towards the axis' x.
    let profile = NurbsCurve::<3>::new(
        bezier(),
        [3.0, 6.0, 2.0, 3.0]
            .iter()
            .zip([0.0, 3.0, 7.0, 10.0])
            .map(|(r, z)| [*r, 20.0, z])
            .collect(),
        None,
    )
    .unwrap();
    let profile = Curve::Nurbs(Arc::new(profile));
    let r = Revolution::new(
        &profile,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let whole = FRAC_PI_2 + fmath::asin(widest / 20.0);
    // A quarter turn from x to y: its last point is the tangent's side only at the turn's end, where
    // x is 0.
    for (u, want) in [([0.0, 1.0], whole), ([0.0, 0.25], FRAC_PI_2)] {
        let body = sheet(&s, u, [0.0, 1.0]);
        for (kind, body) in [("exact", &body), ("spline", &nurbs_twin(&body))] {
            let (a, used) = read(body, &HERE.turn());
            println!("{kind} {u:?}: {a:?} for {want}, {used}");
            assert!(
                a.at_most > want - 1e-9 && a.at_most < want + 1.1e-6,
                "{kind} {u:?}: {a:?} for {want}"
            );
            assert!(used < 20_000, "{used}");
        }
    }
}

/// A wavy spline sheet seen from many axes, some through it, against samples.
#[test]
fn a_wavy_sheet_is_bounded_from_every_axis() {
    let heights = [
        [0.0, 4.0, -3.0, 1.0],
        [2.0, -5.0, 6.0, 0.0],
        [-1.0, 5.0, -6.0, 3.0],
        [1.0, -2.0, 4.0, 0.0],
    ];
    let points: Vec<[f64; 3]> = heights
        .iter()
        .zip([0.0, 4.0, 8.0, 12.0])
        .flat_map(|(row, x)| {
            row.iter()
                .zip([0.0, 3.0, 6.0, 9.0])
                .map(move |(z, y)| [x, y, *z])
        })
        .collect();
    let net = Net::new(4, 4, points).unwrap();
    let s = NurbsSurface::<3>::new(bezier(), bezier(), net, None).unwrap();
    let body = sheet(&Surface::Nurbs(Arc::new(s)), [0.0, 1.0], [0.0, 1.0]);
    let (mut wrong, mut whole, mut most) = (Vec::new(), 0, 0);
    for k in 0..40 {
        let t = f64::from(k);
        let turn = TurnFrom {
            origin: Point3::new(
                6.0 + 0.5 * t * fmath::cos(t * 2.4),
                4.5 + 0.5 * t * fmath::sin(t * 2.4),
                fmath::sin(t),
            ),
            axis: Vec3::new(
                fmath::sin(t * 0.9),
                fmath::cos(t * 1.7),
                fmath::sin(t * 0.3),
            ),
            towards: Point3::new(60.0 * fmath::sin(t * 3.1), 60.0 * fmath::cos(t * 1.1), 9.0),
        };
        let (a, used) = read(&body, &turn);
        most = most.max(used);
        whole += u32::from(a.is_whole_turn());
        let seen = sampled(&body, &turn, 250);
        if a.at_most < seen - 1e-9 || a.at_most > seen + 0.03 {
            wrong.push(format!("axis {k}: {a:?}, sampled {seen}, {used}"));
        }
    }
    println!("{whole} whole turns, at most {most} pieces");
    assert_eq!(wrong, Vec::<String>::new());
}
