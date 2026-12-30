// Written for solidcorex. Apache-2.0.
//! Which walls beside a plate's rim let the rim stand for a run of the other body's edge
//! ([`walls_part`], PF11935): only those that stay out of the plate with the whole of their face,
//! and on the other side of the plate's own wall. Each answer by hand: the plate is under `z = 0`
//! with its side `y = 0`, that side goes down, a foot's walls go up, a pocket's go down.

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{made::cylinder, net_lid};

use super::*;
use crate::faceface::walls_part;

const LONG: f64 = 4.0;
const WIDE: f64 = 12.0;
const DEEP: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The box from `lo`, `size` along the axes.
fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    block(&f, size.map(mm), &Document::default()).unwrap().body
}

/// The edge of `b` that runs through `p` with its middle.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let through = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(p) < 1e-9,
        EdgeShape::Collapsed => false,
    };
    b.edges().find(through).unwrap().id()
}

/// A pocket's tool under `z = 0` along `x`, 4 long, 12 wide and 2 deep, and its long wall's upper
/// edge, on the line `y = 0`: five planes and the wall, ruled between its two ends, where it goes back
/// by `leans` for each millimetre down.
fn leaning(leans: [f64; 2]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    // round each end from the wall's upper corner: its lower one, and the two at the back
    let mut at = Vec::new();
    for t in [0.0, 1.0] {
        let (y, lean) = (0.0, leans[0] + t * (leans[1] - leans[0]));
        for (y, z) in [
            (y, 0.0),
            (y - lean * DEEP, -DEEP),
            (-WIDE, -DEEP),
            (-WIDE, 0.0),
        ] {
            at.push(Point3::new(LONG * t, y, z));
        }
    }
    let v: Vec<_> = at
        .iter()
        .map(|p| d.add_vertex(VertexRecord::new(*p)).unwrap())
        .collect();
    let mut edge = |a: usize, b: usize| -> EdgeId {
        let run = at[b] - at[a];
        let curve = Curve::Line(Line::new(at[a], run).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        d.add_edge(EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            [v[a], v[b]],
        ))
        .unwrap()
    };
    let ends = [0, 4].map(|k| [0, 1, 2, 3].map(|i| edge(k + i, k + (i + 1) % 4)));
    let along = [0, 1, 2, 3].map(|i| edge(i, i + 4));
    let (on, back) = (Sense::Forward, Sense::Reversed);
    // the two ends, then the floor, the back and the top, each with its normal out of the tool
    let side = |i: usize| {
        let j = (i + 1) % 4;
        vec![
            (ends[0][i], back),
            (along[i], on),
            (ends[1][i], on),
            (along[j], back),
        ]
    };
    let faces = [
        (at[0], -Vec3::X, Vec3::Y, ends[0].map(|e| (e, on)).to_vec()),
        (
            at[4],
            Vec3::X,
            Vec3::Y,
            ends[1].iter().rev().map(|e| (*e, back)).collect(),
        ),
        (at[1], -Vec3::Z, Vec3::X, side(1)),
        (at[2], -Vec3::Y, Vec3::X, side(2)),
        (at[3], Vec3::Z, Vec3::X, side(3)),
    ];
    for (origin, z, x, ring) in faces {
        let plane = Surface::Plane(Plane::new(Frame::new(origin, z, x).unwrap()));
        let loops = d.exact_loops(&plane, &[ring], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    // the wall: u along, v down
    let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [0, 1, 4, 5].map(|i| [at[i].x, at[i].y, at[i].z]).to_vec();
    let net = NurbsSurface::new(flat(), flat(), Net::new(2, 2, rows).unwrap(), None).unwrap();
    let uses = [
        (ends[0][0], back, [0.0, 0.0], [0.0, 1.0]),
        (along[0], on, [0.0, 0.0], [1.0, 0.0]),
        (ends[1][0], on, [1.0, 0.0], [0.0, 1.0]),
        (along[1], back, [0.0, 1.0], [1.0, 0.0]),
    ]
    .map(|(e, sense, from, way)| {
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let line = Line2::new(Point2::new(from[0], from[1]), Vec2::new(way[0], way[1]));
        let curve = Curve2::Line(line.unwrap());
        EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval })
    });
    let wall = Surface::Nurbs(Arc::new(net));
    let lp = LoopRecord::new(uses.to_vec());
    d.add_face(FaceRecord::new(wall, [outside, inside], vec![lp]))
        .unwrap();
    let made = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let edge = edge_at(&made, Point3::new(0.5 * LONG, 0.0, 0.0));
    (made, edge)
}

/// Whether the plate's rim `rim` may stand for a run of the edge `ed` of `other` on its top.
fn stands(plate: &Brep, rim: EdgeId, other: &Brep, ed: EdgeId) -> bool {
    let ops = Operands { a: plate, b: other };
    let rim = plate.edge(rim).unwrap();
    let up = |f: &FaceId| match plate.face(*f).unwrap().surface() {
        Surface::Plane(p) => {
            p.frame().origin().z.abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
        }
        _ => false,
    };
    let top = rim.fins().map(|f| f.face).find(up).unwrap();
    let edge = (Side::B, other.edge(ed).unwrap());
    walls_part(ops, edge, rim, top, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The plate, and its rim along `y = 0`.
fn plate() -> (Brep, EdgeId) {
    let plate = boxed([0.0, -20.0, -3.0], [LONG, 20.0, 3.0]);
    let rim = edge_at(&plate, Point3::new(0.5 * LONG, 0.0, 0.0));
    (plate, rim)
}

#[test]
fn walls_up_from_the_rim_are_a_touch() {
    let (plate, rim) = plate();
    let foot = boxed([0.0, -5.0, 0.0], [LONG, 5.0, 2.0]);
    let at = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
    assert!(stands(&plate, rim, &foot, at));
    // a round one, its foot rim a circle: the wall goes up and the floor lies level all round
    let f = Frame::new(Point3::new(2.0, -5.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let round = cylinder(&f, mm(5.0), mm(2.0), &Document::default())
        .unwrap()
        .body;
    let level = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
            .iter()
            .all(|t| curve.point(*t).z.abs() < 1e-9),
        EdgeShape::Collapsed => false,
    };
    let at = round.edges().find(level).unwrap().id();
    assert!(stands(&plate, rim, &round, at));
}

#[test]
fn a_pocket_with_a_wall_down_along_the_side_is_not() {
    let (plate, rim) = plate();
    let pocket = boxed([0.0, -WIDE, -DEEP], [LONG, WIDE, DEEP]);
    let at = edge_at(&pocket, Point3::new(0.5 * LONG, 0.0, 0.0));
    assert!(!stands(&plate, rim, &pocket, at));
}

/// In the middle of its edge the wall goes back faster than down, away from the plate's side. At one
/// end it goes out past that side: what the middle says does not hold for the run.
#[test]
fn a_wall_that_leans_another_way_at_each_end_is_not() {
    let (plate, rim) = plate();
    for leans in [[-0.3, 3.0], [3.0, -0.3], [-1.2, 3.6], [3.6, -1.2]] {
        let (tool, at) = leaning(leans);
        assert!(!stands(&plate, rim, &tool, at), "{leans:?}");
        // nor where that wall is the plate's own
        let foot = boxed([0.0, -5.0, 0.0], [LONG, 5.0, 2.0]);
        let under = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
        assert!(!stands(&tool, at, &foot, under), "{leans:?} below");
    }
}

/// The foot turned about the rim: its underside leaves the plate or goes into it by its width times
/// the turn, where the edges agree all along. Turned back by a rounding it is still a touch.
#[test]
fn a_foot_turned_into_the_plate_is_not() {
    let (plate, rim) = plate();
    for (turn, touch) in [
        (0.0_f64, true),
        (-0.004, true),
        (0.004, false),
        (0.009, false),
        (1e-7, false),
        (1e-12, true),
    ] {
        let up = Vec3::new(0.0, -turn, 1.0);
        let inward = Vec3::new(0.0, 1.0, turn) * (1.0 / (1.0 + turn * turn).sqrt());
        let f = Frame::new(Point3::ORIGIN - inward * 5.0, up, Vec3::X).unwrap();
        let foot = block(&f, [mm(LONG), mm(5.0), mm(2.0)], &Document::default());
        let foot = foot.unwrap().body;
        let at = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
        assert_eq!(stands(&plate, rim, &foot, at), touch, "{turn}");
    }
}

/// A round hollow under the foot leaves the rim level, and bends down into the plate from there: at
/// the edge its way is square to the plate's side, 2 further back it is 2 deep.
#[test]
fn a_hollow_that_leaves_the_rim_level_is_not() {
    let (plate, rim) = plate();
    let stock = boxed([0.0, -2.0, -2.0], [LONG, 2.0, 4.0]);
    let f = Frame::new(Point3::new(-1.0, 0.0, -2.0), Vec3::X, Vec3::Y).unwrap();
    let round = cylinder(&f, mm(2.0), mm(LONG + 2.0), &Document::default());
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let foot = boolean(&stock, &round.unwrap().body, BooleanOp::Subtract, &mut cx);
    let foot = foot.unwrap().body;
    let at = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
    assert!(!stands(&plate, rim, &foot, at));
}

/// The boxes joined.
fn joined(a: &Brep, b: &Brep) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

/// A foot 3 long with a leg beside it that goes 1 down, or up. Its wall leaves the edge upwards all
/// along, and with the leg down the same plane face comes back past the edge's end, 1 into the plate.
/// So too where the leg is the plate's own, and its side comes up over the plate there.
#[test]
fn a_wall_that_comes_back_past_the_end_of_the_edge_is_not() {
    let (whole, rim) = plate();
    let foot = boxed([0.0, -5.0, 0.0], [LONG, 5.0, 2.0]);
    let middle = Point3::new(1.5, 0.0, 0.0);
    let leg = joined(&foot, &boxed([3.0, -5.0, -1.0], [1.0, 5.0, 2.0]));
    assert!(!stands(&whole, rim, &leg, edge_at(&leg, middle)));

    let short = boxed([0.0, -5.0, 0.0], [3.0, 5.0, 2.0]);
    let up = joined(&short, &boxed([3.0, -5.0, 1.0], [1.0, 5.0, 2.0]));
    assert!(stands(&whole, rim, &up, edge_at(&up, middle)));

    let raised = joined(&whole, &boxed([3.0, -20.0, -1.0], [1.0, 20.0, 2.0]));
    let own = edge_at(&raised, middle);
    assert!(!stands(&raised, own, &short, edge_at(&short, middle)));
}

/// A wall that bends away upwards from a straight edge is out of the plate, whatever way it leaves by.
#[test]
fn a_round_wall_up_from_the_rim_is_a_touch() {
    let (plate, rim) = plate();
    let stock = boxed([0.0, -2.0, 0.0], [LONG, 2.0, 2.0]);
    // about y = -2, z = 0: straight up at the rim, and in over the plate from there
    let f = Frame::new(Point3::new(-1.0, -2.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let round = cylinder(&f, mm(2.0), mm(LONG + 2.0), &Document::default());
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let foot = boolean(&stock, &round.unwrap().body, BooleanOp::Intersect, &mut cx);
    let foot = foot.unwrap().body;
    let at = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
    assert!(stands(&plate, rim, &foot, at));
}

/// Nothing is read before it is paid for, nor once a stop is asked, also where the answer is no.
#[test]
fn the_walls_are_paid_for_first() {
    let (plate, rim) = plate();
    let foot = boxed([0.0, -5.0, 0.0], [LONG, 5.0, 2.0]);
    let at = edge_at(&foot, Point3::new(0.5 * LONG, 0.0, 0.0));
    let ops = Operands {
        a: &plate,
        b: &foot,
    };
    let (rim, edge) = (plate.edge(rim).unwrap(), (Side::B, foot.edge(at).unwrap()));
    let elsewhere = FaceId::from_raw(u32::MAX);
    let (mut none, stop) = (Budget::new(0), Stop::new());
    assert!(walls_part(ops, edge, rim, elsewhere, &mut none, &stop).is_err());
    stop.set();
    let mut all = Budget::unlimited();
    let stopped = walls_part(ops, edge, rim, elsewhere, &mut all, &stop);
    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    assert_eq!(all.used(), 0);
}

/// A sheet's rim has one face: there is no wall on the other side of it to be told.
#[test]
fn a_rim_of_one_face_is_not() {
    let (plate, rim) = plate();
    let flat = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = vec![
        [0.0, -5.0, 0.0],
        [0.0, 0.0, 0.0],
        [LONG, -5.0, 0.0],
        [LONG, 0.0, 0.0],
    ];
    let net = NurbsSurface::new(flat(), flat(), Net::new(2, 2, rows).unwrap(), None).unwrap();
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let doc = Document::default();
    let (draft, _) = net_lid(&net, &corners, None, &doc).unwrap();
    let sheet = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let at = edge_at(&sheet, Point3::new(0.5 * LONG, 0.0, 0.0));
    assert!(!stands(&plate, rim, &sheet, at));
}
