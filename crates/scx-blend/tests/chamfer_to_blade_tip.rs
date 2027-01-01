// Written for solidcorex. Apache-2.0.
//! Chamfers of a blade's foot on a round hub, the blade's outline a spline that closes on itself
//! at an angle (issue 3695): the two bands round the foot meet at that one sharp edge.
//!
//! What is known without the kernel: a chamfer of a small size `c` cuts from the wedge between
//! hub and blade a triangle with two sides `c`, of area `c^2 sin(w) / 2` at the angle `w` between
//! the two faces. So the volume it adds over `c^2` tends to half the integral of `sin(w)` along
//! the foot, which [`Foot::first_order`] takes from the outline and the hub alone. The next term
//! is of the order `c` (how the foot bends, and what the two bands share at the tip), so of the
//! sizes `c / 2` and `c` twice the first quotient less the second is that integral to `c^2`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, cylinder, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A blade along x on a hub of radius `hub` about z. Its outline, in the plane of y and z, is the
/// spline with free ends through `points` places of an oval, spaced evenly in angle, from the
/// place `from` round to itself.
struct Foot {
    hub: f64,
    half: [f64; 2],
    points: u32,
    from: u32,
}

impl Foot {
    /// The outline's cubics.
    fn outline(&self) -> Vec<[Point2; 4]> {
        let place = |i: u32| {
            let i = (i + self.from) % self.points;
            let t = core::f64::consts::TAU * f64::from(i) / f64::from(self.points);
            Point2::new(self.half[0] * fmath::cos(t), self.half[1] * fmath::sin(t))
        };
        let round: Vec<Point2> = (0..=self.points).map(place).collect();
        fit_beziers(&round, Closure::Open).unwrap()
    }

    /// The hub with the blade on it, the blade's wall in two faces that part smoothly across from
    /// its sharp edge. The hub's seam is at the back.
    fn body(&self) -> Brep {
        self.drawn(core::f64::consts::PI, false)
    }

    /// [`Foot::body`] with the hub's seam at the angle `seam` from the blade's middle, and the
    /// blade given half a turn about its length where `turned`, its tip then on the other side.
    fn drawn(&self, seam: f64, turned: bool) -> Brep {
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let outline = self.outline();
        let joins = (0..self.points)
            .map(|i| i != 0 && i != self.points / 2)
            .collect();
        let cubics = outline
            .into_iter()
            .map(|[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end });
        let region = Region::new(cubics.collect(), Vec::new(), doc.resolution()).unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let y = if turned { -1.0 } else { 1.0 };
        let across = Frame::new(origin, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, y, 0.0));
        let long = Span::new(mm(0.0), mm(2.0 * self.hub));
        let blade = extrude_joined(&region, &[joins], &across.unwrap(), long, &mut cx.cx(&doc));
        let low = Point3::new(0.0, 0.0, -2.0 * self.hub);
        let up = Frame::new(low, Vec3::new(0.0, 0.0, 1.0), {
            Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0)
        });
        let hub = cylinder(
            &up.unwrap(),
            mm(self.hub),
            mm(4.0 * self.hub),
            &mut cx.cx(&doc),
        );
        let (hub, blade) = (hub.unwrap().body, blade.unwrap().body);
        let made = boolean(&hub, &blade, BooleanOp::Union, &mut cx.cx(&doc));
        made.unwrap().body
    }

    /// The edges where the blade meets the hub.
    fn edges(&self, body: &Brep) -> Vec<EdgeId> {
        let reach = 2.0 * self.half[1];
        let on = |e: &Edge| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.3, 0.7, 1.0].iter().all(|s| {
                let p = curve.point(interval.min() + interval.length() * s);
                let off = fmath::hypot(p.x, p.y) - self.hub;
                off.abs() < 1e-3 && p.x > 0.0 && p.z.abs() < reach
            })
        };
        body.edges().filter(|e| on(e)).map(Edge::id).collect()
    }

    /// Half the integral of the sine of the angle between hub and blade along the foot. The foot
    /// over the outline's `(y, z)` is at `x = (hub^2 - y^2)^(1/2)`; there the hub's normal is
    /// `(x, y, 0) / hub` and the blade's `(0, z', -y') / |(y', z')|`, and the sine is the length
    /// of their cross product. Simpson's rule, 200 parts a cubic.
    fn first_order(&self) -> f64 {
        const PARTS: u32 = 200;
        let cut = |c: &[Point2; 4], t: f64| {
            let s = 1.0 - t;
            let y = s * s * s * c[0].x
                + 3.0 * s * s * t * c[1].x
                + 3.0 * s * t * t * c[2].x
                + t * t * t * c[3].x;
            let rate = |k: fn(&Point2) -> f64| {
                3.0 * (s * s * (k(&c[1]) - k(&c[0]))
                    + 2.0 * s * t * (k(&c[2]) - k(&c[1]))
                    + t * t * (k(&c[3]) - k(&c[2])))
            };
            let (dy, dz) = (rate(|p| p.x), rate(|p| p.y));
            let x = (self.hub * self.hub - y * y).sqrt();
            let along = Vec3::new(-y * dy / x, dy, dz);
            let hub = Vec3::new(x, y, 0.0) / self.hub;
            let blade = Vec3::new(0.0, dz, -dy) / fmath::hypot(dy, dz);
            0.5 * hub.cross(blade).length() * along.length()
        };
        let cubic = |c: &[Point2; 4]| {
            let at = |i: u32| cut(c, f64::from(i) / f64::from(PARTS));
            let weight = |i: u32| match i {
                0 | PARTS => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            (0..=PARTS).map(|i| weight(i) * at(i)).sum::<f64>() / (3.0 * f64::from(PARTS))
        };
        self.outline().iter().map(cubic).sum()
    }
}

fn measure(body: &Brep) -> f64 {
    let doc = Document::default();
    let class = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let read = volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    read.unwrap().value
}

/// The volume a chamfer of `c` adds at the foot, over `c^2`.
fn added(foot: &Foot, c: f64) -> f64 {
    let doc = Document::default();
    let body = foot.body();
    let edges = foot.edges(&body);
    assert_eq!(edges.len(), 2);
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(c))),
        section: Section::Chord,
    }];
    let made = blend(&body, &asks, &mut PlainCx::new().cx(&doc)).unwrap();
    (measure(&made.done.body) - measure(&body)) / (c * c)
}

/// The trace of one band stands 0.15 short of the edge's end, where the step asked for goes far
/// past it and finds no section. A chamfer of 1 was refused there, the band too short for the
/// corner; one of 0.5 was not.
///
/// By hand 9.4680, and the two sizes give 9.4813: 0.0014 of it apart, what is left of the order
/// `c^2`.
#[test]
fn a_band_is_traced_to_the_tip_of_a_small_blade() {
    let foot = Foot {
        hub: 10.812,
        half: [2.759, 3.335],
        points: 8,
        from: 0,
    };
    let want = foot.first_order();
    assert!((want - 9.4680).abs() < 1e-4, "{want}");
    let got = 2.0 * added(&foot, 0.5) - added(&foot, 1.0);
    assert!((got / want - 1.0).abs() < 2e-3, "{got} against {want}");
}

/// The same on the part of the issue, its outline begun at the next point, so that the two sides
/// of the tip are not alike. Here it was the chamfer of 0.5 that was refused: the bands had no
/// crossing at the tip, and the search ended where they run on into each other across from it. The
/// chamfer of 1 stays as it is, its trace past the end where it was.
///
/// By hand 28.2622, and the two sizes give 28.2785.
#[test]
fn a_band_is_traced_to_a_tip_with_two_unlike_sides() {
    let foot = Foot {
        hub: 20.0,
        half: [12.0, 5.0],
        points: 12,
        from: 1,
    };
    let want = foot.first_order();
    assert!((want - 28.2622).abs() < 1e-4, "{want}");
    let got = 2.0 * added(&foot, 0.5) - added(&foot, 1.0);
    assert!((got / want - 1.0).abs() < 1e-3, "{got} against {want}");
}

/// A foot whose bands both came short of the tip.
const SHORT: Foot = Foot {
    hub: 17.131,
    half: [3.573, 3.427],
    points: 12,
    from: 0,
};

/// The chamfer is the same wherever the hub's seam is (at the back, beside the blade, under its
/// middle and just beside that), with the blade given half a turn, in either order of the
/// picks, and on spline copies of all faces.
///
/// The volume for a chamfer of 1, 11.875666, is an integral over the foot and past the tip along
/// the wall's tangent there, from the outline's spline and the hub alone: at each place the
/// chamfer's two feet are 1 along either face, square to the foot.
#[test]
fn a_band_to_the_tip_is_the_same_however_the_part_is_drawn() {
    let chamfered = |body: &Brep, back: bool| {
        let doc = Document::default();
        let mut edges = SHORT.edges(body);
        if back {
            edges.reverse();
        }
        let asks = [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        }];
        let made = blend(body, &asks, &mut PlainCx::new().cx(&doc)).unwrap();
        measure(&made.done.body) - measure(body)
    };
    let pi = core::f64::consts::PI;
    for (seam, turned, back) in [
        (pi, false, false),
        (pi, true, true),
        (0.6131, false, true),
        (0.02, true, false),
        (0.0, false, false),
    ] {
        let got = chamfered(&SHORT.drawn(seam, turned), back);
        assert!((got - 11.875_666).abs() < 1e-5, "{seam} {turned}: {got}");
    }
    let copy = scx_bodyq::nurbs_twin(&SHORT.body(), &[]).unwrap().body;
    let got = chamfered(&copy, false);
    assert!((got - 11.875_666).abs() < 1e-5, "spline copy: {got}");
}

/// The shorter steps are paid: with the work it took the chamfer builds, with less it says that
/// the budget is spent, never that the band cannot come to the tip. So does a stop.
#[test]
fn a_band_to_the_tip_is_traced_on_the_blend_s_budget() {
    let body = SHORT.body();
    let asks = [BlendAsk {
        edges: SHORT.edges(&body),
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    }];
    let run = |limit: u64, stopped: bool| {
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&body, &asks, &mut cx).map(|b| b.done.report.work)
    };
    let work = run(u64::MAX, false).unwrap();
    assert_eq!(run(work, false).unwrap(), work);
    for part in 0..24 {
        let e = run(work * part / 24, false).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{part}/24 of {work}: {e}");
    }
    assert_eq!(
        run(u64::MAX, true).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}
