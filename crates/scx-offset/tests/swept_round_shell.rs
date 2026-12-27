// Written for solidcorex. Apache-2.0.
//! A rectangle carried parallel along an arc, one upright edge rounded, shelled. Two of its walls
//! are cylinders and two are planes, all held as path sweeps. The offset reads them on their
//! nets, and the round is recorded on the sweep it rolled on, run on past the wall's own range.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Orientation, Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

/// The arc's radius: the walls across it are cylinders of this radius.
const BEND: f64 = 60.0;
/// The arc's angle.
const TURN: f64 = 0.4;
/// Half the rectangle's sides.
const HALF: [f64; 2] = [8.0, 6.0];

/// The rectangle about the origin carried parallel along the arc from there about
/// `(0, -BEND, 0)`, leaving along z.
fn bar() -> Brep {
    let doc = Document::default();
    let [x, y] = HALF;
    let at = [[-x, -y], [x, -y], [x, y], [-x, y]].map(Point2::from);
    let outline = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let arc = Piece::Arc {
        centre: Point3::new(0.0, -BEND, 0.0),
        axis: Vec3::X.normalized().unwrap(),
        start: Point3::ORIGIN,
        angle: TURN,
    };
    let path = Path::new(&[arc], doc.resolution()).unwrap();
    let carried = Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.1,
        },
        ..Shape::PLAIN
    };
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(carried),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge the corner `(8, 6)` sweeps.
fn upright(b: &Brep) -> EdgeId {
    let on = Point3::new(
        HALF[0],
        HALF[1] - BEND * (1.0 - fmath::cos(0.5 * TURN)),
        BEND * fmath::sin(0.5 * TURN),
    );
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(on) < 1e-9,
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The end cap, `BEND sin(TURN)` up.
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - BEND * fmath::sin(TURN)).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The volume of the bar with its walls moved in by `t`, from `z0` up to its top, its upright
/// edge rounded by `r`. A section at `z` is `2 (8 - t)` by the gap between the cylinder of radius
/// `BEND - t` about `(6 - BEND, 0)` in y and z and that of `BEND + t` about `(-6 - BEND, 0)`. The
/// round is a tube of radius `r` turned about the first one's axis: at depth `d` from that wall it
/// takes off `r - sqrt(r^2 - (r - d)^2)` across, all round the arc between the two heights. That
/// integral is Simpson's rule in the tube's angle.
fn bar_volume(t: f64, r: f64, z0: f64) -> f64 {
    let z1 = BEND * fmath::sin(TURN);
    let under = |rho: f64| {
        let f = |z: f64| 0.5 * (z * (rho * rho - z * z).sqrt() + rho * rho * fmath::asin(z / rho));
        f(z1) - f(z0)
    };
    let (outer, inner) = (BEND - t, BEND + t);
    let area = under(outer) - under(inner) + 2.0 * HALF[1] * (z1 - z0);
    let corner = |a: f64| {
        let rho = outer - r * (1.0 - fmath::sin(a));
        let arc = rho * (fmath::asin(z1 / rho) - fmath::asin(z0 / rho));
        r * (1.0 - fmath::cos(a)) * arc * r * fmath::cos(a)
    };
    let n = 200_u32;
    let h = FRAC_PI_2 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * corner(f64::from(i) * h)
        })
        .sum();
    2.0 * (HALF[0] - t) * area - h / 3.0 * sum
}

/// A round between two swept walls follows them into the cavity at its radius less the wall.
#[test]
fn a_round_between_swept_walls_shells_with_them() {
    let (r, t) = (3.0, 1.0);
    let sharp = bar();
    let ask = BlendAsk {
        edges: vec![upright(&sharp)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let part = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    assert!(part.faces().any(|f| {
        matches!(f.surface(), Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)))
    }));
    // the nets are fits: a volume is within the approximation tolerance times the walls' area
    let within = |area: f64| Document::default().resolution().approx().mm() * area;
    let solid = bar_volume(0.0, r, 0.0);
    assert!(
        (vol(&part) - solid).abs() <= within(1500.0),
        "{}",
        vol(&part)
    );
    let made = with_cx(|cx| shell(&part, &[top(&part)], Length::from_mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("shell: {e:?}"))
        .body;
    let want = solid - bar_volume(t, r - t, t);
    let got = vol(&made);
    assert!((got - want).abs() <= within(3000.0), "{got} want {want}");
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The bar rounded by `r` on two edges across from each other, its walls moved out by `t` and
/// its foot down by as much: [`bar_volume`] at `-t` and `r + t`, less the second round. That one
/// lies on the lower wall, a cylinder of radius `BEND - t` about `(-6 - BEND, 0)` once moved, so
/// its tube turns outside it.
fn two_rounds_out(t: f64, r: f64) -> f64 {
    let (r, inner) = (r + t, BEND - t);
    let (z0, z1) = (-t, BEND * fmath::sin(TURN));
    let n = 200_u32;
    let h = FRAC_PI_2 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 | 200 => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let a = f64::from(i) * h;
            let rho = inner + r * (1.0 - fmath::sin(a));
            let arc = rho * (fmath::asin(z1 / rho) - fmath::asin(z0 / rho));
            w * r * (1.0 - fmath::cos(a)) * arc * r * fmath::cos(a)
        })
        .sum();
    bar_volume(-t, r, z0) - h / 3.0 * sum
}

/// Two rounds, one on each of the bent walls, follow them outward at their radius and the wall.
#[test]
fn two_rounds_between_swept_walls_shell_outward_with_them() {
    let (r, t) = (2.0, 1.0);
    let sharp = bar();
    let across = Point3::new(
        -HALF[0],
        -HALF[1] - BEND * (1.0 - fmath::cos(0.5 * TURN)),
        BEND * fmath::sin(0.5 * TURN),
    );
    let other = sharp
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.mid()).distance(across) < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![upright(&sharp), other],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let part = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    let made = with_cx(|cx| shell(&part, &[top(&part)], Length::from_mm(t), Join::Extend, cx))
        .unwrap()
        .body;
    // the nets are fits: a volume is within the approximation tolerance times the walls' area
    let within = Document::default().resolution().approx().mm() * 3000.0;
    let (got, want) = (vol(&made), two_rounds_out(t, r) - two_rounds_out(0.0, r));
    assert!((got - want).abs() <= within, "{got} want {want}");
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}
