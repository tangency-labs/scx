// Written for solidcorex. Apache-2.0.
//! What [`held`] and [`read`] tell of ends and blends made for the test, and what they pay.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_curve::Curve;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::super::tests::{paid, prism};
use super::*;
use crate::past_opening::edge_middle;
use crate::past_opening::tests::in_cx;
use crate::{BlendOptions, Size, blend_with};

/// The block `x` by `y` by `z`.
fn block([x, y, z]: [[f64; 2]; 3]) -> Brep {
    let up = Frame::new(
        Point3::new(0.0, 0.0, z[0]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let outline = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
    in_cx(|cx| prism(&outline, up.unwrap(), z[1] - z[0], cx))
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    in_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

const DEEP: [f64; 2] = [0.0, 20.0];

/// An upper block 40 by 20 from height 6 to 15 over one that starts at `x`.
pub(super) fn stepped(x: f64) -> Brep {
    let under = block([[x, 40.0], DEEP, [0.0, 6.0]]);
    joined(
        &under,
        &block([[0.0, 40.0], DEEP, [6.0, 15.0]]),
        BooleanOp::Union,
    )
}

pub(super) fn edge_near(body: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let near = |e: &EdgeId| edge_middle(body, *e).is_some_and(|m| m.distance(p) < 1e-9);
    body.edges().map(scx_brep::Edge::id).find(near).unwrap()
}

fn face_with(body: &Brep, p: [f64; 3]) -> FaceId {
    let p = Point3::new(p[0], p[1], p[2]);
    let has = |f: &FaceId| {
        let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
        scx_bodyq::face_contains(body, *f, p, &mut budget, &stop).is_ok_and(|on| on)
    };
    body.faces().map(Face::id).find(has).unwrap()
}

fn round(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

/// A round of radius 6 down the whole corner of a block 15 high, and its edge.
fn overlong() -> (Blended, EdgeId) {
    let whole = block([[0.0, 40.0], DEEP, [0.0, 15.0]]);
    let edge = edge_near(&whole, [0.0, 0.0, 7.5]);
    let ask = round(vec![edge], 6.0);
    let made = in_cx(|cx| blend_with(&whole, &ask, &BlendOptions::default(), cx).unwrap());
    (made, edge)
}

/// The end of the corner of `body`'s upper block at height 6, for a blend made for `edge`.
pub(super) fn end_of(body: &Brep, edge: EdgeId) -> Open {
    let faces = [[20.0, 0.0, 10.0], [0.0, 10.0, 10.0]].map(|p| face_with(body, p));
    let at = Point3::new(0.0, 0.0, 6.0);
    let corner = body.vertices().find(|v| v.point().distance(at) < 1e-9);
    Open {
        edge,
        v: corner.unwrap().id(),
        faces,
        forms: faces.map(|f| Quadric::of(body, f)),
        at,
        out: Vec3::new(0.0, 0.0, -1.0),
    }
}

/// Whether `made` is refused at that end of `body`; what the check takes is paid before.
fn refused(body: &Brep, made: &Blended, edge: EdgeId) -> bool {
    let open = [end_of(body, edge)];
    let (under, _) = paid(|budget, cx| runs_under(body, made, &open, budget, cx));
    let answer = in_cx(|cx| held(body, made.clone(), &open, 0, cx));
    match answer {
        Ok(_) => assert_eq!(under, None),
        Err(InsertError::Corner { vertex, .. }) => assert_eq!(under, Some(vertex)),
        Err(e) => panic!("{e:?}"),
    }
    under.is_some()
}

/// A round run on down a lower block whose side is cut back in the middle of the stretch: the rail is off
/// the side there, or on its boundary, and still cuts it above and below. One whose lower block starts past
/// the rail is left alone.
#[test]
fn a_rail_is_held_over_its_whole_stretch_past_the_plane() {
    let (made, edge) = overlong();
    let cut_back = |to: f64, z: [f64; 2]| {
        let notch = block([[2.0, to], [-1.0, 21.0], z]);
        joined(&stepped(3.0), &notch, BooleanOp::Subtract)
    };
    for x in [5.9, 6.0, 6.1] {
        assert!(refused(&cut_back(x, [2.0, 4.0]), &made, edge), "{x}");
    }
    // all but the top tenth of it
    assert!(refused(&cut_back(7.0, [-1.0, 5.4]), &made, edge));
    assert!(refused(&stepped(3.0), &made, edge));
    // on the side's own end edge, and clear of it
    for x in [6.0, 6.1, 9.0] {
        assert!(!refused(&stepped(x), &made, edge), "{x}");
    }
}

/// An edge of a blend's face that dips past the plane between two ends before it.
#[test]
fn a_bowed_edge_with_both_ends_before_the_plane_is_held() {
    let (mut made, edge) = overlong();
    let body = stepped(3.0);
    let front = |low: f64| {
        let [a, b, c, d] = [[4.0, 8.0], [6.0, low], [10.0, low], [12.0, 8.0]];
        // down the drawing's y
        let at = |p: [f64; 2]| Point2::new(p[0], -p[1]);
        let outline = vec![
            Segment::cubic(at(a), at(b), at(c), at(d)),
            Segment::line(at(d), at([12.0, 14.0])),
            Segment::line(at([12.0, 14.0]), at([4.0, 14.0])),
            Segment::line(at([4.0, 14.0]), at(a)),
        ];
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        in_cx(|cx| {
            let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            let made = scx_make::extrude(&region, &frame.unwrap(), span, cx);
            made.unwrap().body
        })
    };
    // a cubic goes three quarters of the way to its middle poles
    for (low, under) in [(4.0, true), (5.3, true), (5.4, false), (7.0, false)] {
        made.done.body = front(low);
        made.made.truncate(1);
        made.made[0].face = face_with(&made.done.body, [8.0, 0.0, 12.0]);
        assert_eq!(refused(&body, &made, edge), under, "{low}");
    }
}

/// The front of a blend's face as [`overlong`]'s, its foot a tip `deep` past the plane, inside the lower
/// block's side: straight down to the tip and up again.
fn tipped(made: &Blended, deep: f64) -> Blended {
    let down = |x: f64, z: f64| [x, -z];
    let outline = [
        down(7.6, 8.0),
        down(8.0, 6.0 - deep),
        down(8.4, 8.0),
        down(12.0, 14.0),
        down(4.0, 14.0),
    ];
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let mut made = made.clone();
    made.done.body = in_cx(|cx| prism(&outline, frame.unwrap(), 5.0, cx));
    made.made.truncate(1);
    made.made[0].face = face_with(&made.done.body, [8.0, 0.0, 12.0]);
    made
}

/// A tip exactly the resolution deep stays, and is told as any deeper one; one thinner is left, and one
/// that ends on the plane.
#[test]
fn a_tip_as_deep_as_the_resolution_is_held() {
    let (made, edge) = overlong();
    let body = stepped(3.0);
    for (deep, under) in [
        (-1.0, false),
        (0.0, false),
        (5e-6, false),
        (9e-6, false),
        (1e-5, true),
        (1.1e-5, true),
        (1.4e-5, true),
        (1.7e-5, true),
        (1.9e-5, true),
        (1e-2, true),
    ] {
        assert_eq!(refused(&body, &tipped(&made, deep), edge), under, "{deep}");
    }
}

/// A rail beside the lower block's end, inside it by less than the resolution, by it, and by more.
#[test]
fn a_rail_inside_a_side_by_the_resolution_is_held() {
    let (made, edge) = overlong();
    for (inside, under) in [(0.0, false), (9e-6, false), (1e-5, true), (1.5e-5, true)] {
        let body = stepped(6.0 - inside);
        assert_eq!(refused(&body, &made, edge), under, "{inside}");
    }
}

/// An edge that the face shares with the blend of another pick, far off, is held as well: it is nothing to
/// this side.
#[test]
fn an_edge_shared_with_another_blend_is_held() {
    let (made, edge) = overlong();
    let body = stepped(3.0);
    let far = edge_near(&body, [0.0, 20.0, 10.5]);
    assert_ne!(far, edge);
    let mut made = tipped(&made, 0.5);
    let front = made.made[0].face;
    let tip = Point3::new(8.0, 0.0, 5.5);
    let beside: Vec<FaceId> = made
        .done
        .body
        .faces()
        .filter(|f| f.id() != front)
        .filter(|f| {
            let mut uses = f.loops().flat_map(scx_brep::Loop::uses);
            uses.any(|u| {
                u.edge().fins().any(|x| x.face == front)
                    && u.edge().ends().iter().any(|v| {
                        let at = made.done.body.vertex(*v).map(scx_brep::Vertex::point);
                        at.is_some_and(|p| p.distance(tip) < 1e-9)
                    })
            })
        })
        .map(Face::id)
        .collect();
    assert_eq!(beside.len(), 2);
    for face in beside {
        let mut other = made.made[0].clone();
        (other.face, other.edge) = (face, far);
        made.made.push(other);
    }
    assert!(refused(&body, &made, edge));
}

type Found = (Vec<LoneEnd>, Vec<Open>);

fn ends_read(body: &Brep, asks: &[BlendAsk]) -> (Found, u64) {
    paid(|budget, cx| read(body, asks, (&[], &[]), &mut Forms::default(), budget, cx))
}

/// The foot that goes on under the end face stands on the rim of a hole there: no end is read of that, and
/// the blend is held after. Without the hole the end is the plane's.
#[test]
fn a_foot_on_the_rim_of_a_hole_is_no_end() {
    let body = stepped(3.0);
    let hole = block([[6.0, 9.0], [-1.0, 4.0], [4.0, 8.0]]);
    let holed = joined(&body, &hole, BooleanOp::Subtract);
    for (body, count) in [(&body, (1, 0)), (&holed, (0, 1))] {
        let asks = round(vec![edge_near(body, [0.0, 0.0, 10.5])], 6.0);
        let ((ends, open), _) = ends_read(body, &asks);
        assert_eq!((ends.len(), open.len()), count);
    }
}

/// `edge` of `body` on a curve of straight pieces by the same parameter, `n` poles, the last but one `off`
/// its line along `way`.
fn redrawn(body: &Brep, edge: EdgeId, n: u32, way: Vec3) -> Brep {
    let e = body.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("no curve")
    };
    let (a, b) = (interval.min(), interval.max());
    let at = |i: u32| a + (b - a) * f64::from(i) / f64::from(n - 1);
    let mut knots = vec![a];
    knots.extend((0..n).map(at));
    knots.push(b);
    let poles = (0..n)
        .map(|i| curve.point(at(i)) + way * if i + 2 == n { 1.0 } else { 0.0 })
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
    let curve = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
    let mut draft = body.edit();
    draft.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(curve)),
        interval: *interval,
    };
    let done = draft.finish(&scx_brep::Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// The picked edge, and the end face's edge beside a side, on a curve of many poles: a line, or one but for
/// its last inner pole. Every pole is paid for before it is read.
#[test]
fn a_long_spline_is_paid_for_to_its_last_pole() {
    let body = stepped(3.0);
    let picked = [0.0, 0.0, 10.5];
    let asks = round(vec![edge_near(&body, picked)], 6.0);
    let (_, plain) = ends_read(&body, &asks);
    let y = Vec3::new(0.0, 1.0, 0.0);
    for at in [picked, [0.0, 10.0, 6.0]] {
        for off in [0.0, 5e-4] {
            let way = if at == picked {
                y
            } else {
                Vec3::new(1.0, 0.0, 0.0)
            };
            let long = redrawn(&body, edge_near(&body, at), 6400, way * off);
            let ((ends, _), work) = ends_read(&long, &asks);
            assert!(work >= plain + 6400 / SHORT - 1, "{at:?} {off}: {work}");
            assert!(off > 0.0 || ends.len() == 1, "{at:?}");
        }
    }
}

/// A pick of a closed chain has no end: finding that is paid for too, and the table it is found in.
#[test]
fn a_closed_chain_is_paid_for() {
    let read = |sides: u32| {
        let on = |i: u32| {
            let t = core::f64::consts::TAU * f64::from(i) / f64::from(sides);
            [40.0 * scx_num::fmath::cos(t), 40.0 * scx_num::fmath::sin(t)]
        };
        let outline: Vec<[f64; 2]> = (0..sides).map(on).collect();
        let body = in_cx(|cx| prism(&outline, Frame::WORLD, 5.0, cx));
        let top = |e: &scx_brep::Edge<'_>| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point().z);
            ends == [5.0, 5.0]
        };
        let edges = body.edges().filter(top).map(scx_brep::Edge::id).collect();
        let ((ends, open), work) = ends_read(&body, &round(edges, 1.0));
        assert!(ends.is_empty() && open.is_empty());
        work
    };
    // three edges and two vertices a side in the table, and each pick read twice
    assert_eq!(read(64), 7);
    assert_eq!(read(640), 70);
}
