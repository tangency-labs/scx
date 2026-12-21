// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered where the rim crosses a round's tangent line (row `PF6113`, Brett's
//! case-lab report on `hole_rim_over_round`): a block `[0, 50] x [0, 50] x [0, 10]`, its top
//! edge at `x = 0` rounded r 10 (the round's axis `x = 10, z = 0` along y, its tangent line on
//! the top `x = 10`), a through hole r 5 about the vertical axis at `(hx, 25)` with
//! `10 < hx < 15`, so the hole's rim runs part on the top plane and part on the round, then an
//! equal chamfer d on the rim. Where the rim on the top is near the tangent line, the
//! chamfer's foot on the top runs d along the face chain's section (D59) over the seam onto
//! the round: the ball rolls on.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blend(body: &Brep, ask: BlendAsk) -> Result<Brep, scx_blend::InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &[ask], &BlendOptions::default(), &mut cx).map(|done| done.done.body)
}

/// The block with its round r 10 and the hole r 5 about `(hx, 25)`, and the hole's top rim.
fn holed(hx: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let rounded = blend(
        &b,
        BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        },
    )
    .unwrap();
    let hole = cylinder(
        &up(Point3::new(hx, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    (holed, rim)
}

/// The rim of the hole about `(hx, 25)` chamfered d, the rim's edges asked in the reverse order
/// where `reversed`.
fn rim_chamfer_from(hx: f64, d: f64, reversed: bool) -> Result<Brep, scx_blend::InsertError> {
    let (b, mut rim) = holed(hx);
    if reversed {
        rim.reverse();
    }
    blend(
        &b,
        BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        },
    )
}

/// The chamfer of `d` on the rim of the hole about `(hx, 25)`, built Full clean at `truth` (D59),
/// within 1e-3.
///
/// Truth: the block less the round and the hole (the hole's volume by `x = hx - 5 cos psi`, Gauss),
/// less the chamfer's wedge by sections in the rim's normal planes, each section the region
/// between the wall's section, the face chain's section (over the top and on over the round past
/// the tangent line `x = 10`, the chord length along it d) and the chord between the feet, swept
/// along the rim with the factor `1 - q . K` (`K` the rim's curvature vector, `q` from the rim's
/// point): Gauss in the rim's angle split where the rim crosses `x = 10` and where the top's foot
/// reaches it, 16 nodes on 8 pieces, the sections traced by 4e-4 steps (4 pieces, 1e-3 steps
/// within 1e-9). The same integrator gives the toilet's 21698.958 at hx 10, d 8 (within 3e-4 of
/// research 88's) and the 45 degree cone's closed form `pi (5 + d/3) d^2` exactly at hx 30.
fn built_at(hx: f64, d: f64, truth: f64) -> Brep {
    built_from(hx, d, truth, false)
}

/// [`built_at`], the rim's edges asked in the reverse order where `reversed`.
fn built_from(hx: f64, d: f64, truth: f64, reversed: bool) -> Brep {
    let made = rim_chamfer_from(hx, d, reversed).unwrap_or_else(|e| panic!("hx {hx} d {d}: {e:?}"));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "hx {hx} d {d}: {report:?}");
    assert!(report.is_clean(), "hx {hx} d {d}: {report:?}");
    let v = vol(&made);
    assert!(
        (v - truth).abs() < 1e-3,
        "hx {hx} d {d}: {v} against {truth}"
    );
    made
}

/// The rib at each joint of the round's link (row PF6113, t2 1221zzNF): the rim crosses
/// `x = 10` at `y = 25 +- sqrt(25 - (10 - hx)^2)`, where the wall's foot is `d` straight down
/// the hole's wall; there an edge leaves the wall's rail, the section's, so the body has a
/// vertex at each.
fn ribbed_at_both_joints(body: &Brep, hx: f64, d: f64) {
    let h = (25.0 - (10.0 - hx) * (10.0 - hx)).sqrt();
    for y in [25.0 - h, 25.0 + h] {
        let at = Point3::new(10.0, y, 10.0 - d);
        let near = body
            .vertices()
            .filter(|v| (v.point() - at).length() < 1e-6)
            .count();
        assert_eq!(near, 1, "hx {hx} d {d}: the joint's rib at {at:?}");
    }
}

/// The largest turn of the normal across each joint's rib, between the two faces either side
/// of the edge from the wall's foot `d` below the rim's point on `x = 10` out to the chamfer's
/// other foot, read at seven points along it (degrees).
fn crease_at_ribs(body: &Brep, hx: f64, d: f64) -> f64 {
    let h = (25.0 - (10.0 - hx) * (10.0 - hx)).sqrt();
    let off_wall = |q: Point3| ((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() > 5.5;
    let mut most = 0.0_f64;
    let mut ribs = 0;
    for y in [25.0 - h, 25.0 + h] {
        let foot = Point3::new(10.0, y, 10.0 - d);
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            let ends = ((a - foot).length() < 1e-6 && off_wall(b))
                || ((b - foot).length() < 1e-6 && off_wall(a));
            if !ends {
                continue;
            }
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            assert_eq!(fs.len(), 2, "hx {hx} d {d}");
            for i in 1..8 {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let n: Vec<Vec3> = fs
                    .iter()
                    .map(|f| {
                        scx_bodyq::face_normal_at(
                            body,
                            *f,
                            p,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap()
                        .unwrap()
                    })
                    .collect();
                most = most.max(n[0].angle_between(n[1]).unwrap().to_degrees());
            }
            ribs += 1;
        }
    }
    assert_eq!(ribs, 2, "hx {hx} d {d}");
    most
}

/// Row `PF6113` (Brett's lab report): the rim crosses `x = 10` at `cos theta = (10 - hx) / 5`
/// about the hole's axis; short of there the top's foot, d along the radial section from the
/// rim, runs over the tangent line onto the round (at hx 12, d 4 from `cos theta = -0.222`). The
/// seam between the top and the round is cut in two by the hole, so the foot's length is read
/// over the half the crossing is on, and the round's link, run on past both its joints along the
/// top's arc, is led over the top past each by the half through that joint. Truths 22827.407640
/// (hx 12, d 4), 23127.081833 (hx 12, d 1) and 21547.561275 (hx 14, d 8.1); the pin builds
/// 22845.753882 and 23127.329666 at hx 12 and 21711.269290 at hx 14 to its setback law (docs/12
/// `chamfer-held-at-feet-short-on-a-round`). The faces either side of each joint's rib turn
/// by the surface's own turn there (t2 1221zzNF, sampled on the truth's sections: 0.589,
/// 0.032 and 1.028 degrees), within 0.05 degrees.
#[test]
fn a_rim_chamfer_past_the_rounds_tangent_line_rolls_on_at_its_truth() {
    for (hx, d, truth, turn) in [
        (12.0, 4.0, 22_827.407_640, 0.589),
        (12.0, 1.0, 23_127.081_833, 0.032),
        (14.0, 8.1, 21_547.561_275, 1.028),
    ] {
        let made = built_at(hx, d, truth);
        ribbed_at_both_joints(&made, hx, d);
        let crease = crease_at_ribs(&made, hx, d);
        assert!(
            (crease - turn).abs() < 0.05,
            "hx {hx} d {d}: {crease} deg against {turn}"
        );
    }
}

/// Row PF6113 (t2 1221zzNF): at hx 13, d 8.1 the round link's face turns its normal by up to
/// 2.55 degrees across each joint's section (the D59 surface's own, measured on the truth's
/// sections), where Sample used to build a face creased inside: split there by a rib, each
/// piece on its own net, the body Full clean at its truth (at hx 12, d 1, in the test above,
/// the turn is 0.03 degrees and the face is split just the same: the split is topology's, no
/// threshold). So at hx 11, 11.5 and 12 with d 8.1 and at hx 12 with d 6, truths by the same
/// integrator. Asked in either order the rim gives one body. The faces either side of each rib
/// turn by the surface's own turn there, as t2 sampled it on the truth's sections (2.553
/// degrees at hx 13, d 8.1), within 0.05 degrees.
#[test]
fn a_rim_chamfer_past_the_rounds_tangent_line_is_split_at_its_joints() {
    for (hx, d, truth, turn) in [
        (13.0, 8.1, 21_565.863_141, Some(2.553)),
        (12.0, 8.1, 21_589.527_179, None),
        (11.5, 8.1, 21_603.620_702, None),
        (11.0, 8.1, 21_619.443_628, None),
        (12.0, 6.0, 22_361.088_418, None),
    ] {
        let made = built_at(hx, d, truth);
        ribbed_at_both_joints(&made, hx, d);
        if let Some(turn) = turn {
            let crease = crease_at_ribs(&made, hx, d);
            assert!(
                (crease - turn).abs() < 0.05,
                "hx {hx} d {d}: {crease} deg against {turn}"
            );
        }
        let back = built_from(hx, d, truth, true);
        ribbed_at_both_joints(&back, hx, d);
        assert_eq!(made.faces().count(), back.faces().count(), "hx {hx} d {d}");
        assert!((vol(&made) - vol(&back)).abs() < 1e-6, "hx {hx} d {d}");
    }
}
