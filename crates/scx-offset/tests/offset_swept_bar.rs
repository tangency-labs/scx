// Written for solidcorex. Apache-2.0.
//! PF1050: offsets beside procedural faces. A rectangle 8 x 5 swept 30 along z, scaled to 1.5
//! at its end. The cavity is the frustum of the walls moved in by the thickness along their
//! normals.
//!
//! - Drawn with lines, its four walls are planes and the shell is exact.
//! - Drawn with cubics that bend by 1e-7 mm, they are procedural sweeps along the path, whose
//!   nets are fits. The shell reads each on its net (`read_nets`, the pin's
//!   `replace_implicit_offsets` taking every B-spline base, solidcore#1476) and owes
//!   `Owed::FitNetRead`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The rectangle 8 x 5 about the z axis, its x at `seam` from the world's, swept 30 along z
/// with `shape`. Each side is a line, or a cubic that bends out by about `bow`.
fn bar(seam: f64, bow: f64, shape: Shape) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let pieces = [Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(0.0, 0.0, 30.0),
    }];
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    // The corners turned with the seam, so the walls stay square to the world's axes.
    let (c, s) = (fmath::cos(seam), fmath::sin(seam));
    let q = |x: f64, y: f64| Point2::new(c * x + s * y, -s * x + c * y);
    let pts = [q(-4.0, -2.5), q(4.0, -2.5), q(4.0, 2.5), q(-4.0, 2.5)];
    let outer = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            if bow == 0.0 {
                return Segment::line(a, b);
            }
            let (way, long) = (b - a, a.distance(b));
            let along = way * (1.0 / 3.0);
            let out = Vec2::new(way.y, -way.x) * (bow * 4.0 / 3.0 / long);
            Segment::cubic(a, a + along + out, b - along + out, b)
        })
        .collect();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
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

/// The start cap, at z = 0.
fn start_cap(b: &Brep) -> scx_brep::FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12 && s.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The tapered bar's cavity at thickness `t` from `z0` to `30 - t`: each wall `x = 4 + z / 15`,
/// `y = 2.5 + z / 24` moved in by `t` along its normal, the section `4 X Y`, a quadratic in
/// `z` (Simpson's rule is exact).
fn cavity(t: f64, z0: f64) -> f64 {
    let x = |z: f64| 4.0 + z / 15.0 - t * (1.0 + 1.0 / 225.0_f64).sqrt();
    let y = |z: f64| 2.5 + z / 24.0 - t * (1.0 + 1.0 / 576.0_f64).sqrt();
    let a = |z: f64| 4.0 * x(z) * y(z);
    let z1 = 30.0 - t;
    (z1 - z0) / 6.0 * (a(z0) + 4.0 * a(0.5 * (z0 + z1)) + a(z1))
}

/// The bar with its sides bent by `bow`, hollowed to 0.5 with its start open and closed, its seam
/// square to the world's axes and turned.
fn shelled(bow: f64, look: impl Fn(&Brep, &Brep, f64, f64)) {
    for seam in [0.0, 0.6131] {
        let shape = Shape {
            end_scale: 1.5,
            ..Shape::PLAIN
        };
        let b = bar(seam, bow, shape);
        let doc = Document::default();
        for (open, z0) in [(vec![start_cap(&b)], 0.0), (vec![], 0.5)] {
            let done = shell(
                &b,
                &open,
                mm(-0.5),
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            look(&b, &done.body, 1900.0, 1900.0 - cavity(0.5, z0));
        }
    }
}

fn procedural(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count()
}

fn owes_a_net(b: &Brep) -> bool {
    b.edges()
        .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::FitNetRead))
}

#[test]
fn a_tapered_swept_bar_shells_on_its_flat_walls() {
    shelled(0.0, |bar, hollow, solid, want| {
        assert_eq!((procedural(bar), procedural(hollow)), (0, 0));
        assert!((vol(bar) - solid).abs() < 1e-9 * solid, "{}", vol(bar));
        assert!(
            (vol(hollow) - want).abs() <= 1e-9 * want,
            "{} vs {want}",
            vol(hollow)
        );
        assert!(!owes_a_net(hollow));
    });
}

#[test]
fn a_tapered_swept_bar_shells_on_its_walls_nets() {
    shelled(1e-7, |bar, hollow, solid, want| {
        assert_eq!(procedural(bar), 4);
        // The bend adds at most its depth over the walls' 975.
        let bent = 1e-7 * 1000.0;
        assert!((vol(bar) - solid).abs() < 1e-9 * solid + bent);
        // The walls' nets are fits within the approximation tolerance of the walls: the volume
        // is within that times the walls' area (under 2000, the outer walls' 975 and the
        // cavity's), plus 1e-9 relative.
        let approx = Document::default().resolution().approx().mm();
        let bound = 1e-9 * want + approx * 2000.0 + 2.0 * bent;
        let got = vol(hollow);
        assert!((got - want).abs() <= bound, "{got} vs {want}");
        // The walls stay on their fitted nets: their edges owe the proof.
        assert!(owes_a_net(hollow), "no edge owes FitNetRead");
    });
}
