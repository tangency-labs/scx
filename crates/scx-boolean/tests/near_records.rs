// Written for solidcorex. Apache-2.0.
//! Row `PF800`, writer by writer: a body whose operands put an edge or a section 1e-6 to 9e-6
//! off a face, inside the resolution, answers with a record that covers that distance, and its
//! volume is the same after the body is moved 10 mm (a record that is missing leaks flux
//! through the open strip, and the leak moves with the body). Closed forms by construction.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The largest bound recorded on any use, edge or vertex of `b`, even inside its resolution.
fn largest_record(b: &Brep) -> f64 {
    b.faces()
        .filter_map(scx_brep::Face::accuracy)
        .map(|a| a.length().mm())
        .fold(0.0, f64::max)
}

/// `b` checked clean, its volume and the stated error of that.
fn measured(b: &Brep, what: &str) -> (f64, f64) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    scx_check::contract(b, &mut cx, Contacts::Radial).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let v = volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// `b` is valid, its volume is `want` within `within`, and the same moved by 10 mm along each
/// axis; the largest record it holds is `off` or more.
fn recorded_and_placed_alike(b: &Brep, want: f64, within: f64, off: f64, what: &str) {
    let (v, err) = measured(b, what);
    assert!(
        (v - want).abs() <= within + err,
        "{what}: volume {v} against {want}"
    );
    let record = largest_record(b);
    assert!(
        record >= off * (1.0 - 1e-9),
        "{what}: the largest record {record} does not cover {off}"
    );
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(&Affine::translation(Vec3::new(10.0, 10.0, 10.0)), &doc)
        .unwrap();
    let there = d.finish(&doc).unwrap().0;
    let (vt, et) = measured(&there, what);
    assert!(
        (vt - v).abs() <= within + err + et,
        "{what}: moved volume {vt} against {v}"
    );
}

/// A cylinder of radius 5, z 0..10, joined with a block x `2..5 + off`, y 0..3, z 2..8: the
/// block's upright edge `x = 5 + off, y = 0` stands `off` outside the cylinder, off the
/// section its face y = 0 makes with it. The union is the cylinder and the block less their
/// common part, the quarter of the block inside the circle (closed form).
#[test]
fn a_block_edge_a_hair_outside_a_cylinder_joins_with_a_record_that_covers_it() {
    let doc = Document::default();
    for off in [1e-6, 5e-6, 9e-6] {
        let cyl = cylinder(&frame([0.0; 3]), mm(5.0), mm(10.0), &doc)
            .unwrap()
            .body;
        let blk = block(&frame([2.0, 0.0, 2.0]), [3.0 + off, 3.0, 6.0].map(mm), &doc)
            .unwrap()
            .body;
        // the part of the block inside the circle: x 2..4 whole, x 4..5 under the arc
        let inside = 6.0 + 6.25 * PI - 12.5 * fmath::asin(0.8) - 6.0;
        let want = 250.0 * PI + 6.0 * ((3.0 + off) * 3.0 - inside);
        for (x, y) in [(&cyl, &blk), (&blk, &cyl)] {
            let got = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{off}: {e:?}"))
                .body;
            recorded_and_placed_alike(&got, want, 5e-7, off, &format!("off {off}"));
        }
    }
}

/// The same block, its edge `off` inside the cylinder instead: the edge `x = 5 - off, y = 0`
/// lies on the cylinder's side within the resolution, and the part of the block outside the
/// circle is the sliver `off` wide.
#[test]
fn a_block_edge_a_hair_inside_a_cylinder_joins_with_a_record_that_covers_it() {
    let doc = Document::default();
    for off in [1e-6, 5e-6, 9e-6] {
        let cyl = cylinder(&frame([0.0; 3]), mm(5.0), mm(10.0), &doc)
            .unwrap()
            .body;
        let blk = block(&frame([2.0, 0.0, 2.0]), [3.0 - off, 3.0, 6.0].map(mm), &doc)
            .unwrap()
            .body;
        // the block's part inside the circle: x 2..4 whole, x 4..5 - off under the arc
        let arc = |x: f64| 0.5 * x * (25.0 - x * x).sqrt() + 12.5 * fmath::asin(x / 5.0);
        let inside = 6.0 + arc(5.0 - off) - arc(4.0);
        let block_area = (3.0 - off) * 3.0;
        let want = 250.0 * PI + 6.0 * (block_area - inside);
        for (x, y) in [(&cyl, &blk), (&blk, &cyl)] {
            let got = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{off}: {e:?}"))
                .body;
            recorded_and_placed_alike(&got, want, 5e-7, off, &format!("inside by {off}"));
        }
    }
}

/// The farthest an edge's curve ends from its vertex, each end within what the vertex states:
/// its record, or the resolution where it states none.
fn farthest_end_covered(b: &Brep, what: &str) -> f64 {
    let zone = b.resolution().zone().mm();
    let mut far = 0.0_f64;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for (v, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            let off = curve.point(t).distance(v.point());
            let stated = v
                .accuracy()
                .and_then(Recorded::stated)
                .map_or(zone, |a| a.length().mm());
            // The rounding of coordinates up to 20 mm and of a curve point there.
            assert!(
                off <= stated + 1e-12,
                "{what}: {:?} ends {off:e} from {:?}, which states {stated:e}",
                e.id(),
                v.id()
            );
            far = far.max(off);
        }
    }
    far
}

/// `PF7510`, `PF7514`: two 20 mm cubes on NURBS faces, the second turned about their common
/// centre so that ten pairs of edges cross; `off` degrees away, four of the crossings miss by
/// `0.0802 off` mm, under the resolution, and each closes into one vertex that the faces'
/// sections reach only nearly. The vertex states how far: it stated about half of it, and
/// finish and the body check allow the resolution twice, so neither said so.
///
/// The cubes' common part is `16000 + 8000 sqrt 2 - 64000 / 3` at `off` 0 (clipped exactly),
/// and the turn is symmetric about it, so the union's volume moves by `off^2` alone.
#[test]
fn a_vertex_two_edges_nearly_cross_at_states_how_far_each_edge_ends_from_it() {
    let doc = Document::default();
    let r = 0.5_f64.sqrt();
    let axis = Vec3::new(-0.5, 0.5 + r, 0.5 + r);
    let axis = axis * (1.0 / axis.length());
    let want = 64000.0 / 3.0 - 8000.0 * 2.0_f64.sqrt();
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    // The farthest end: under the resolution at the first, past it at the second.
    for (off, least, most) in [(-6e-5_f64, 7e-6, 1e-5), (-1e-4, 1.2e-5, 2e-5)] {
        let (s, c) = (fmath::sin(off.to_radians()), fmath::cos(off.to_radians()));
        let turn = |v: Vec3| v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c));
        let corner = turn(Vec3::new(-10.0 * (1.0 - r), -10.0 * (1.0 + r), 0.0));
        let at = Frame::new(
            Point3::new(10.0 + corner.x, 10.0 + corner.y, 10.0 + corner.z),
            turn(Vec3::new(0.5, 0.5, r)),
            turn(Vec3::new(0.5, 0.5, -r)),
        )
        .unwrap();
        let fixed = twin(&block(&frame([0.0; 3]), [mm(20.0); 3], &doc).unwrap().body);
        let turned = twin(&block(&at, [mm(20.0); 3], &doc).unwrap().body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("off {off} under {proofs:?}");
            let mut settings = Settings::new();
            settings.proofs = proofs;
            settings.disable_geometry_promotion = true;
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&fixed, &turned, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let counts = [
                got.faces().count(),
                got.edges().count(),
                got.vertices().count(),
            ];
            assert_eq!(counts, [40, 64, 26], "{what}");
            let far = farthest_end_covered(&got, &what);
            assert!(least < far && far < most, "{what}: farthest end {far:e}");
            let (v, err) = measured(&got, &what);
            assert!(
                (v - want).abs() <= 1e-5 + err,
                "{what}: volume {v} against {want}"
            );
        }
    }
}
