// Written for solidcorex. Apache-2.0.
//! A cut whose seam vertex stands a hair off a bar's edge (PF2244; pin test
//! `a_cut_whose_seam_edge_ends_within_tolerance_across_the_seam_is_valid`): an L-section bar
//! less an r 4.717 cylinder whose axis runs along the bar's slanted (0, 1, 1) direction, its
//! centre `d` off the bar's inner edge. The cylinder's seam vertex is `d` from its drop on the
//! edge and `d` from where its seam crosses the step face beside the edge, but the two
//! contacts' midpoints are 1.12 `d` apart: for `d` just past the reach they are one point only
//! by the vertex's own ball, which the pin's proto vertex holds (docs/booleans.md, "One point
//! or two"). scx joined them only by midpoint and made two points at the vertex
//! (`Defect(Seeds)` at 1e-5); the merge now joins contacts read as one vertex (step 1's
//! reading, `points::components`).
//!
//! Each offset gives one valid solid whose volume moves from the centred cut's by no more
//! than the wall's swept area allows (`2 pi r 60 d`), as in the pin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

const RADIUS: f64 = 4.716_990_566_008_734;
const LENGTH: f64 = 60.0;

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bar less the cylinder `d` off the edge, its contract checked.
fn cut(d: f64) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (y0, z1, yc, z2) = (
        16.423_877_938_511_588,
        13.068_592_058_153_35,
        12.527_075_811_882_755,
        19.566_787_029_154_483,
    );
    let p = [
        [0.0, 0.0],
        [y0, 0.0],
        [y0, z1],
        [yc, z1],
        [yc, z2],
        [0.0, z2],
    ];
    let segs = (0..6)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 6]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // The sketch's (u, v) is the world's (y, z), extruded 100 along x.
    let along_x = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let bar = extrude(
        &region,
        &along_x,
        Span::new(Length::from_mm(0.0), Length::from_mm(100.0)),
        &doc,
    )
    .unwrap()
    .body;
    // The circle's centre `d` off the edge in its plane (normal (0, 1, 1) / sqrt 2), its seam
    // along +x, the cylinder running 60 along (0, -1, -1) / sqrt 2.
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let axis = Frame::new(
        Point3::new(20.421_614_627_724_6, yc + d * s, z2 - d * s),
        Vec3::new(0.0, -s, -s),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = cylinder(
        &axis,
        Length::from_mm(RADIUS),
        Length::from_mm(LENGTH),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&bar, &tool, BooleanOp::Subtract, &mut cx)?.body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("d {d}: contract {e:?}"));
    Ok(body)
}

/// The pin's offsets past its 1e-6 gap (#14840) and up to 1.3e-5, where the seam's crossing of
/// the step face is one point with the seam vertex only by the vertex's ball.
#[test]
fn a_cut_whose_seam_vertex_is_a_hair_off_the_bars_edge_is_one_solid() {
    let exact = volume(&cut(0.0).unwrap());
    let failures: Vec<String> = [
        1e-9,
        1e-7,
        3e-7,
        2e-6,
        7.868_858_162e-6,
        1e-5,
        1.1e-5,
        1.3e-5,
    ]
    .into_iter()
    .filter_map(|d| {
        let r = match cut(d) {
            Ok(r) => r,
            Err(e) => return Some(format!("d {d}: {e:?}")),
        };
        let solids = r.regions().filter(|g| g.is_solid()).count();
        let v = volume(&r);
        let bound = core::f64::consts::TAU * RADIUS * LENGTH * d + 1e-7 * exact;
        (solids != 1 || (v - exact).abs() > bound)
            .then(|| format!("d {d}: {solids} solids, volume {v} vs {exact}"))
    })
    .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}
