// Written for solidcorex. Apache-2.0.
//! Which crossings of a seam with a cap the rim's own point stands for (`rim_touch::fold`, PF7776):
//! those of a whole rod's cap and a whole wall's seam, and none on an open sheet, whose free edges say
//! nothing of where the section leaves the cap.

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::ThinLens;
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

use super::{pt, run};
use crate::boolean::Interference;
use crate::cells::Rule;
use crate::geom::Operands;
use crate::mouth::Pinch;
use crate::rim_touch::fold;
use crate::{BooleanOp, boolean};

const R: f64 = 5.0;
/// Where the slanted plane meets the line the walls touch along.
const LEVEL: f64 = 20.0;

fn rod(x: f64, foot: f64, tall: f64, turn: f64) -> Brep {
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let frame = Frame::new(pt([x, 0.0, foot]), Vec3::Z, seam).unwrap();
    let [r, h] = [R, tall].map(Length::from_mm);
    cylinder(&frame, r, h, &Document::default()).unwrap().body
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn upright(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(pt(corner), Vec3::Z, Vec3::X).unwrap();
    block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// All above the plane through `(R, 0, LEVEL)` that falls away from the axis at 73 degrees.
fn above() -> Brep {
    let slope = fmath::tan(73.0_f64.to_radians());
    let l = fmath::hypot(slope, 1.0);
    let up = Vec3::new(slope / l, 0.0, 1.0 / l);
    let along = Vec3::new(1.0 / l, 0.0, -slope / l);
    let half = 400.0;
    let corner = Point3::new(R, 0.0, LEVEL) - along * half - up.cross(along) * half;
    let frame = Frame::new(corner, up, along).unwrap();
    block(
        &frame,
        [Length::from_mm(2.0 * half); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The faces of `b` that `keep` picks, as an open sheet.
fn sheet(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Brep {
    let gone: Vec<FaceId> = (b.faces())
        .filter(|f| !keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    b.without_faces(&gone, &Document::default()).unwrap()
}

/// How many merged points `a` and `b` have, before the fold and after it.
fn points(a: &Brep, b: &Brep) -> [usize; 2] {
    let ops = Operands { a, b };
    let mut met = run(a, b).unwrap();
    let before = met.points.len();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    fold(ops, &mut met, ThinLens::Touch, &mut budget, &stop).unwrap();
    [before, met.points.len()]
}

fn area(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::area(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// A rod capped by the plane, falling away from the rod beside it as in the row.
fn capped() -> Brep {
    cut(&rod(0.0, -20.0, 90.0, 1.0), &above(), BooleanOp::Subtract)
}

#[test]
fn a_whole_rods_cap_takes_the_seams_crossing_in() {
    let [before, after] = points(&capped(), &rod(2.0 * R - 5e-6, 0.0, 40.0, PI));
    assert_eq!(before, after + 1);
}

/// A block under the slanted plane with a groove, the post's place, down its side: the local geometry of a post and
/// its flange, with the material on the other side of both.
fn grooved() -> Brep {
    let under = cut(
        &upright([0.0, -40.0, -400.0], [60.0, 80.0, 500.0]),
        &above(),
        BooleanOp::Subtract,
    );
    cut(&under, &rod(0.0, -500.0, 700.0, 2.0), BooleanOp::Subtract)
}

/// A rod 5e-6 off the groove stands in the block's material: no crevice, but a wall of 5e-6 between two voids'
/// places. The union keeps the seam's crossing of the slanted top, and adds the rod above it alone.
#[test]
fn a_seams_crossing_of_a_grooved_top_stays_in_a_union() {
    let block = grooved();
    let (d, top) = (5e-6, 40.0);
    let slope = fmath::tan(73.0_f64.to_radians());
    let added = PI * R * R * (top - LEVEL + (R + d) * slope);
    let whole = volume(&block) + added;
    for seam in [PI, 1.0] {
        let b = rod(2.0 * R + d, -60.0, top + 60.0, seam);
        for (x, y) in [(&block, &b), (&b, &block)] {
            let mut met = run(x, y).unwrap();
            let crossings = |m: &Interference| -> Vec<Point3> {
                (m.points.iter().filter(|p| !p.tangent))
                    .map(|p| p.at)
                    .collect()
            };
            let before = crossings(&met);
            assert!(!before.is_empty());
            met.pinch = Pinch::of(&Rule::of(BooleanOp::Union));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            fold(
                Operands { a: x, b: y },
                &mut met,
                ThinLens::Cross,
                &mut budget,
                &stop,
            )
            .unwrap();
            assert_eq!(before, crossings(&met), "seam {seam}");
            let one = cut(x, y, BooleanOp::Union);
            let off = volume(&one) - whole;
            assert!(off.abs() < 1e-11 * whole, "seam {seam}: {off}");
        }
    }
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-13).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// A slanted patch outside a post, open but for one arc on the post's own open wall. The near
/// seam of a rod 5e-6 off the post crosses it 1.6e-5 under the arc, and the rod cuts it all the way
/// round, clear of its free edges.
#[test]
fn an_open_aprons_crossing_stays() {
    let grooved = grooved();
    let apron = sheet(&grooved, |s| match s {
        Surface::Cylinder(_) => true,
        Surface::Plane(p) => p.frame().z().x.abs() > 0.1 && p.frame().z().z.abs() > 0.1,
        _ => false,
    });
    assert_eq!(apron.faces().count(), 2);
    let flat = (apron.faces())
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap();
    assert_eq!(flat.loops().count(), 1);
    assert!(flat.uses().any(|u| u.edge().fins().count() == 1));
    let b = rod(2.0 * R + 5e-6, -60.0, 100.0, PI);
    // the seam's touch on the arc goes (PF8128), its crossing of the patch does not
    for (x, y) in [(&apron, &b), (&b, &apron)] {
        let ops = Operands { a: x, b: y };
        let mut met = run(x, y).unwrap();
        let crossings = |m: &Interference| -> Vec<Point3> {
            (m.points.iter().filter(|p| !p.tangent))
                .map(|p| p.at)
                .collect()
        };
        let before = crossings(&met);
        assert!(!before.is_empty());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        fold(ops, &mut met, ThinLens::Touch, &mut budget, &stop).unwrap();
        assert_eq!(before, crossings(&met));
    }
    // the rod takes a whole ellipse out of the patch, and nothing of the wall
    let left = cut(&apron, &b, BooleanOp::Subtract);
    let gone = area(&apron) - area(&left);
    let ellipse = PI * R * R / fmath::cos(73.0_f64.to_radians());
    assert!((gone - ellipse).abs() < 1e-6, "{gone} for {ellipse}");
}

/// Half a rod's wall, open along the line it touches the capped rod: that edge is no seam, and its
/// crossing of the cap is where the half wall ends.
#[test]
fn an_open_walls_edge_is_no_seam() {
    let whole = rod(2.0 * R - 5e-6, 0.0, 40.0, PI);
    let half = cut(
        &whole,
        &upright([0.0, 0.0, -10.0], [30.0, 10.0, 60.0]),
        BooleanOp::Intersect,
    );
    let wall = sheet(&half, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(wall.faces().count(), 1);
    assert!(wall.edges().all(|e| e.fins().count() == 1));
    let [before, after] = points(&capped(), &wall);
    assert_eq!(before, after);
}
