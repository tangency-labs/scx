// Written for solidcorex. Apache-2.0.
//! A round and its level plate in one body (#4718): a ring of tube with a plate over part of its turn,
//! a rod with a plate over part of its length, each plate's top level with the round's. The plane of
//! a box's side through that top touches the round along one curve, which is the plate's own edge in
//! one stretch and lies inside the round in the rest. Where the middle of the curve comes to lie
//! doesn't count: the seam anywhere, the faces split, the same body. Every volume is by hand.

#![allow(clippy::panic, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder, torus};

/// The tube's seams: round angles, and one that is none.
const SEAMS: [f64; 7] = [0.0, 35.128_042, 45.0, 90.0, 135.0, 180.0, 270.0];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The way at `deg` from +x toward +y.
fn way(deg: f64) -> Vec3 {
    let a = deg.to_radians();
    Vec3::new(fmath::cos(a), fmath::sin(a), 0.0)
}

fn cuboid([x0, y0, z0]: [f64; 3], [x1, y1, z1]: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(x0, y0, z0), Vec3::Z, Vec3::X).unwrap();
    let size = [x1 - x0, y1 - y0, z1 - z0].map(mm);
    block(&at, size, &Document::default()).unwrap().body
}

fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    made(a, b, BooleanOp::Union, Proofs::Prove).unwrap()
}

/// `a op b` in both proof modes: it builds, the full check is clean, and it has the volume `by_hand`.
fn right(a: &Brep, b: &Brep, op: BooleanOp, by_hand: f64, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{what}, {op:?}, {proofs:?}");
        let body = made(a, b, op, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let found = check(
            &body,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        let got = volume(
            &body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - by_hand).abs() < 1e-6,
            "{what}: {got}, by hand {by_hand}"
        );
    }
}

/// A tube of radius 2 about the circle of radius 10 round z, its seam at `seam`, joined to a plate
/// from z = 0 to 2 between the radii 4 and 10 (`inner`) or 10 and 16, over the half turn from `from`:
/// and its volume. The plate's share is its own less the quarter of the tube it covers, by Pappus.
fn ring(seam: f64, from: f64, inner: bool) -> (Brep, f64) {
    let doc = Document::default();
    let at = |deg: f64| Frame::new(Point3::ORIGIN, Vec3::Z, way(deg)).unwrap();
    let tube = torus(&at(seam), mm(10.0), mm(2.0), &doc).unwrap().body;
    let (lo, hi) = if inner { (4.0, 10.0) } else { (10.0, 16.0) };
    let disc = |r: f64| cylinder(&at(from), mm(r), mm(2.0), &doc).unwrap().body;
    let band = made(&disc(hi), &disc(lo), BooleanOp::Subtract, Proofs::Prove).unwrap();
    // the half plane on the left of the way `from`
    let corner = Point3::ORIGIN + way(from) * -40.0;
    let half = Frame::new(corner, Vec3::Z, way(from)).unwrap();
    let half = block(&half, [mm(80.0), mm(40.0), mm(2.0)], &doc)
        .unwrap()
        .body;
    let plate = made(&band, &half, BooleanOp::Intersect, Proofs::Prove).unwrap();
    let arm = 8.0 / (3.0 * PI);
    let quarter = PI * if inner { 10.0 - arm } else { 10.0 + arm };
    let share = PI * ((hi * hi - lo * lo) - quarter);
    (join(&tube, &plate), 2.0 * PI * PI * 10.0 * 4.0 + share)
}

/// The issue's own table and the plate outside: a box whose top is level with the part's, less the
/// part, with the tube's seam anywhere. On main the seams from 30 to 195 degrees were refused or left undecided.
#[test]
fn a_box_less_a_tube_with_a_level_plate_at_every_seam() {
    let around = cuboid([-20.0, -20.0, -5.0], [20.0, 20.0, 2.0]);
    for inner in [true, false] {
        for seam in SEAMS {
            let (part, v) = ring(seam, 20.0, inner);
            let what = format!("inner {inner}, seam {seam}");
            right(&around, &part, BooleanOp::Subtract, 11_200.0 - v, &what);
        }
    }
    let (part, v) = ring(90.0, 20.0, true);
    assert!((v - 963.143_671).abs() < 1e-6, "{v}");
    for [a, b] in [[&part, &around], [&around, &part]] {
        right(a, b, BooleanOp::Union, 11_200.0, "both orders");
        right(a, b, BooleanOp::Intersect, v, "both orders");
    }
}

/// A rod of radius 2 along x from 0 to 20 with a plate from z = 0 to 2 and y = 0 to 6 over `over` of
/// its length, and its volume.
fn rod(over: [f64; 2]) -> (Brep, f64) {
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let doc = Document::default();
    let rod = cylinder(&at, mm(2.0), mm(20.0), &doc).unwrap().body;
    let plate = cuboid([over[0], 0.0, 0.0], [over[1], 6.0, 2.0]);
    let share = (over[1] - over[0]) * (12.0 - PI);
    (join(&rod, &plate), 80.0 * PI + share)
}

/// The same along a line: the plate at the rod's middle, off it, and at either end. The box round it,
/// its top level, less the part; and a box standing on the part. Off the middle both were refused.
#[test]
fn a_rod_with_a_level_plate_over_part_of_it() {
    let around = cuboid([-3.0, -8.0, -5.0], [23.0, 8.0, 2.0]);
    let above = cuboid([-3.0, -8.0, 2.0], [23.0, 8.0, 6.0]);
    for over in [
        [5.0, 15.0],
        [0.0, 8.0],
        [5.0, 8.0],
        [12.0, 17.0],
        [12.0, 20.0],
    ] {
        let (part, v) = rod(over);
        let what = format!("plate over {over:?}");
        right(&around, &part, BooleanOp::Subtract, 2912.0 - v, &what);
        right(&part, &above, BooleanOp::Union, 1664.0 + v, &what);
        right(&above, &part, BooleanOp::Union, 1664.0 + v, &what);
    }
}

/// `body` with its faces split at x = 9.
fn split(body: &Brep) -> Brep {
    let beyond = cuboid([9.0, -50.0, -50.0], [60.0, 50.0, 50.0]);
    let doc = Document::default();
    let mut cx = PlainCx::new();
    imprint(body, &beyond, Imprint::Edges, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// `body` with every face written as a spline.
fn splines(body: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(body, &[]).unwrap().body
}

/// The rod's and the box's faces split across the touch at x = 9: one stretch of the touch then has no
/// plate of its own, and still runs on into one that has. The cut is the same with every face a spline.
#[test]
fn a_split_across_the_touch_changes_nothing() {
    let around = cuboid([-3.0, -8.0, -5.0], [23.0, 8.0, 2.0]);
    let above = cuboid([-3.0, -8.0, 2.0], [23.0, 8.0, 6.0]);
    for over in [[0.0, 8.0], [5.0, 8.0], [12.0, 17.0], [12.0, 20.0]] {
        let (part, v) = rod(over);
        let halves = split(&part);
        for (part, cut, what) in [
            (&halves, false, "rod"),
            (&part, true, "box"),
            (&halves, true, "both"),
        ] {
            let what = format!("plate over {over:?}, split: {what}");
            let boxed = |b: &Brep| if cut { split(b) } else { b.clone() };
            let (around, above) = (boxed(&around), boxed(&above));
            right(&around, part, BooleanOp::Subtract, 2912.0 - v, &what);
            let written = [splines(&around), splines(part)];
            let [around, part_too] = &written;
            right(around, part_too, BooleanOp::Subtract, 2912.0 - v, &what);
            right(part, &above, BooleanOp::Union, 1664.0 + v, &what);
        }
    }
}

/// The same surfaces written as splines, the plate's top alone, the rod's wall alone, or every face of the
/// part: the box less it is the same body.
#[test]
fn faces_written_as_splines_change_nothing() {
    let around = cuboid([-3.0, -8.0, -5.0], [23.0, 8.0, 2.0]);
    for over in [[0.0, 8.0], [5.0, 8.0], [12.0, 17.0]] {
        let (part, v) = rod(over);
        let of = |wanted: &dyn Fn(&Surface) -> bool| -> Vec<FaceId> {
            let its = part.faces().filter(|f| wanted(f.surface()));
            its.map(scx_brep::Face::id).collect()
        };
        let top = of(&|s| {
            matches!(s, Surface::Plane(p)
                if p.frame().z().as_vec().z.abs() > 0.5 && p.frame().origin().z > 1.0)
        });
        let wall = of(&|s| matches!(s, Surface::Cylinder(_)));
        for (faces, what) in [(top, "top"), (wall, "wall"), (of(&|_| true), "all")] {
            assert!(!faces.is_empty(), "{what}");
            let part = scx_bodyq::nurbs_twin_of(&part, &faces).unwrap().body;
            let what = format!("plate over {over:?}, splines: {what}");
            right(&around, &part, BooleanOp::Subtract, 2912.0 - v, &what);
        }
    }
}

/// A box leaned by 3e-7 and standing 8e-6 off the part doesn't touch it exactly, and its plane runs out of
/// the resolution on the way. It is refused, as before, or a body the full check finds nothing wrong with:
/// slit in the new order, the touch ran a second time beside the plate's edge.
#[test]
fn a_leaned_box_gives_no_faulty_body() {
    let doc = Document::default();
    let (part, _) = ring(0.0, 20.0, true);
    let over = cuboid([-20.0, -20.0, 2.0], [20.0, 20.0, 6.0]);
    let lean = Affine::rotation(Point3::new(0.0, 0.0, 2.0), Vec3::Y, 3e-7).unwrap();
    let up = |z: f64| Affine::reflection(Point3::new(0.0, 0.0, z), Vec3::Z).unwrap();
    let mut over = over.edit();
    for map in [lean, up(0.0), up(4e-6)] {
        over.transform(&map, &doc).unwrap();
    }
    let over = over.finish(&doc).unwrap().0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for [a, b] in [
            [&part, &over],
            [&over, &part],
            [&splines(&part), &splines(&over)],
        ] {
            let Ok(body) = made(a, b, BooleanOp::Union, proofs) else {
                continue;
            };
            let mut cx = PlainCx::new();
            let found = check(&body, &mut cx.cx(&doc), Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{proofs:?}: {found:?}");
        }
    }
}

/// The work is paid for: the cut's own report is enough, one unit less is not, and a stop ends it.
/// The rod is split, so every step about the touch has its part in it.
#[test]
fn the_cut_needs_the_work_it_reports() {
    let around = cuboid([-3.0, -8.0, -5.0], [23.0, 8.0, 2.0]);
    let part = split(&rod([12.0, 17.0]).0);
    let doc = Document::default();
    let run = |mut cx: PlainCx| {
        boolean(&around, &part, BooleanOp::Subtract, &mut cx.cx(&doc)).map(|d| d.report.work)
    };
    let work = run(PlainCx::new()).unwrap();
    assert_eq!(run(PlainCx::with_budget(work)).unwrap(), work);
    let short = run(PlainCx::with_budget(work - 1));
    assert!(
        matches!(short, Err(BooleanError::Exhausted { .. })),
        "{short:?}"
    );
    let stop = Stop::new();
    stop.set();
    let mut cx = PlainCx::new();
    let stopped = boolean(
        &around,
        &part,
        BooleanOp::Subtract,
        &mut cx.cx_stopping(&doc, &stop),
    );
    assert!(
        matches!(stopped, Err(BooleanError::Cancelled)),
        "{stopped:?}"
    );
}
