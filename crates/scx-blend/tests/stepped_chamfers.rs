// Written for solidcorex. Apache-2.0.
//! Row `PF528`: two chamfers that share no support turn over one cylinder, on the part of the
//! pin's #23831 (`23831-chamfer-chain-folds-onto-a-step-over-a-cove`), made here.
//!
//! The part is a block 28 wide with a block 20 wide on it, one cove of radius 5 running up the
//! front of both, and a slope at 45 degrees, 4 high, filling the corner of the step. The step's slope meets
//! the cove at a vertex of four edges, so a chamfer of the front's edge down the wide block
//! and one up the slope share no support there: each is between one side of the cove and a
//! plane of its own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, PlanError, RollWhy, Size, TraceError,
    TurnChoice, blend, blend_with,
};
use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId, Touch, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{MassSpec, RelAccuracy, edge_length, face_area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, mirrored, moved, turned};

use super::small_turn::{Joint, named};

/// Where the slope of the step meets the cove.
const TURN: Point3 = Point3::new(-4.993_595_976_083_25, 29.0, 14.0);

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn extruded(segs: Vec<Segment>, half: f64) -> Brep {
    extruded_on(&Frame::WORLD, segs, half)
}

fn extruded_on(frame: &Frame, segs: Vec<Segment>, half: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-half), Length::from_mm(half));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let off = |e: &Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap()
        .id()
}

fn chamfered(body: &Brep, at: &[[f64; 3]], d: f64) -> Blended {
    let asks = [BlendAsk {
        edges: at.iter().map(|p| edge_at(body, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(body, &asks, cx)).unwrap()
}

/// The centre of the cove's circle, in its section.
const CENTRE: Point2 = Point2::new(-9.9, 29.962_912_017_836_1);

/// The wide block under the step and the narrow one on it, with the slope. The front of the
/// wide one goes down from the step by `front`, which ends at `low`.
fn blocks(low: Point2, front: impl FnOnce(Point2, Point2) -> Segment) -> Brep {
    let p = Point2::new;
    blocks_sloped(low, front, Segment::line(p(14.0, 29.0), p(10.0, 33.0)))
}

/// [`blocks`] with the step's slope, from `(14, 29)` to `(10, 33)` in the upper block's
/// section across (its height `y` against `z`), as `slope`.
fn blocks_sloped(
    low: Point2,
    front: impl FnOnce(Point2, Point2) -> Segment,
    slope: Segment,
) -> Brep {
    blocks_coved(low, front, slope, |mid, high| {
        Segment::arc(CENTRE, mid, high, Sense::Forward)
    })
}

/// [`blocks_sloped`] with the upper block's front from the step up to `(-4.9, 29.96)` as
/// `up`, the cove's arc there in [`blocks_sloped`].
fn blocks_coved(
    low: Point2,
    front: impl FnOnce(Point2, Point2) -> Segment,
    slope: Segment,
    up: impl FnOnce(Point2, Point2) -> Segment,
) -> Brep {
    let p = Point2::new;
    let (mid, high) = (p(TURN.x, TURN.y), p(-4.9, 29.962_912_017_836_1));
    let round = |ps: &[Point2]| -> Vec<Segment> {
        ps.windows(2).map(|w| Segment::line(w[0], w[1])).collect()
    };
    let mut wide = round(&[mid, p(20.9, 29.0), p(12.9, 9.0), p(-12.9, 9.0), low]);
    wide.push(front(low, mid));
    let mut narrow = round(&[high, p(-4.9, 65.0), p(20.9, 65.0), p(20.9, 29.0), mid]);
    narrow.push(up(mid, high));
    let (low, high) = (extruded(wide, 14.0), extruded(narrow, 14.0));
    // the upper block's faces across, its step at 45 degrees up from the lower one's side
    let mut across = vec![slope];
    across.extend(round(&[
        p(10.0, 33.0),
        p(10.0, 65.0),
        p(-10.0, 65.0),
        p(-10.0, 29.0),
        p(14.0, 29.0),
    ]));
    let side = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let across = extruded_on(&side, across, 30.0);
    let cut = |a: &Brep, b: &Brep, op| {
        with_cx(|cx| {
            boolean_with(a, b, op, scx_brep::op::MergeFaces::AcrossOperandEdges, cx)
                .unwrap()
                .body
        })
    };
    let high = cut(&high, &across, BooleanOp::Intersect);
    cut(&low, &high, BooleanOp::Union)
}

/// The model with the cove one face, as the union leaves it.
fn merged() -> Brep {
    let low = Point2::new(-5.257_616_545_573_7, 28.105_958_636_065_74);
    let part = blocks(low, |low, mid| {
        Segment::arc(CENTRE, low, mid, Sense::Forward)
    });
    assert!(
        (vol(&part) - 33_231.903_546_8).abs() <= 1e-6,
        "{}",
        vol(&part)
    );
    part
}

/// The model, which keeps the two blocks' coves apart at the step.
fn part() -> Brep {
    let part = merged();
    let cove = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let step = Surface::Plane(Plane::new(
        Frame::new(TURN, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    with_cx(|cx| {
        split_faces(&part, &[cove], &[Tool::Surface(&step)], cx)
            .unwrap()
            .body
    })
}

fn sound(body: &Brep) {
    let class = with_cx(|cx| scx_check::check(body, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(body, cx, Contacts::Refused)).unwrap();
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

/// The volume of `out`, measured about `about`, and the most it may stand from the true
/// solid's by what the kernel claims of the faces and edges the blend made (those not in
/// `body`). Each such face is within its recorded accuracy (at least the resolution's zone) of
/// its true surface, which moves the volume by at most that times its area. Each such edge is
/// within its recorded accuracy (at least the zone) of both its faces, so the boundary may be
/// open along it by up to that; the integrator closes that gap about its reference point, which
/// moves the volume by at most that times the edge's length times its farthest distance from
/// that point. A traced rib records its certificate's bound (row `PF1568`), and its faces
/// with it. Measured
/// about a point of the body, near the blend, so that every placement measures the same thing
/// and the second term stays small.
fn vol_within_claim(out: &Brep, body: &Brep, about: Point3) -> (f64, f64) {
    let one = || (Scratch::new(), Budget::unlimited(), Stop::new());
    let zone = out.resolution().zone().mm();
    let made = |f: FaceId| body.face(f).is_none();
    let mut off = 0.0;
    for f in out.faces().filter(|f| made(f.id())) {
        let claim = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let (mut s, mut b, stop) = one();
        off += claim
            * face_area(f, RelAccuracy::new(1e-11).unwrap(), &mut s, &mut b, &stop)
                .unwrap()
                .value;
    }
    for e in out
        .edges()
        .filter(|e| e.uses().any(|u| made(u.face().id())))
    {
        let claim = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
        let (_, mut b, stop) = one();
        let length = edge_length(e, RelAccuracy::new(1e-9).unwrap(), &mut b, &stop)
            .unwrap()
            .value;
        off += claim * length * e.bounding_box().unwrap().max_distance_to_point(about);
    }
    let (mut s, mut b, stop) = one();
    let mut spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    spec.about = Some(about);
    (mass(out, &spec, &mut s, &mut b, &stop).unwrap().volume, off)
}

/// The edge of `body` between `a` and `b`, both within 2e-6.
fn between(body: &Brep, a: Point3, b: Point3) -> Edge<'_> {
    let mut found: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let near = |p: Point3, q: Point3| (p - q).length() <= 2e-6;
            (near(p, a) && near(q, b)) || (near(p, b) && near(q, a))
        })
        .collect();
    assert_eq!(found.len(), 1, "{a:?} to {b:?}");
    found.remove(0)
}

const DOWN: [f64; 3] = [-9.078_8, 18.553, 14.0];
const COVE: [f64; 3] = [-5.125_6, 28.553, 14.0];
const SLOPE: [f64; 3] = [-4.946_8, 29.481_5, 13.518_5];
const UP: [f64; 3] = [-4.9, 31.481_5, 11.518_5];

/// The four edges up the front, chamfered 1. At the step the two chamfers end on three edges,
/// the pin's: the piece of the slope's rail run on to the other chamfer, the seam the two
/// share, and that other chamfer's cut by the slope. The volume is the held
/// distances', computed apart from both kernels (the pin's fixed offsets leave 33218.773340).
#[test]
fn two_chamfers_that_share_no_support_meet_on_a_seam_and_a_cut_each() {
    let out = chamfered(&part(), &[DOWN, COVE, SLOPE, UP], 1.0).done.body;
    sound(&out);
    let (v, truth) = (vol(&out), 33_218.643_167_31);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
    let p = Point3::new;
    let on_rail = p(-4.993_595_976, 29.0, 12.591_723_65);
    let low = p(-5.089_004_88, 28.601_175_66, 13.0);
    let high = p(-3.983_685_82, 29.006_951_13, 13.993_048_87);
    let own = p(-3.977_770_652, 29.0, 14.0);
    between(&out, on_rail, low);
    between(&out, high, own);
    let seam = between(&out, low, high);
    let owed = seam.accuracy().and_then(|r| r.basis.owed());
    assert_eq!(owed, Some(Owed::RibTrace));
}

/// The part with its cove flat: the front a plane up each block, so the two chamfers that share
/// no support at the step are both between planes (the pin's `calc_rail_limited_fillet_pair`
/// and `split_end_rail` for two analytic faces at a bevel). The pin refuses it, chamfered 0.5
/// or 1 (`Vertex Computation Failure`, status 1001; pin-probed at 303f928276 on the same part,
/// 33232.638534029, 14 faces), and so does scx, by the corner's turn.
#[test]
fn two_flat_chamfers_that_share_no_support_are_refused_as_the_pin() {
    let p = Point2::new;
    let low = p(-5.257_616_545_573_7, 28.105_958_636_065_74);
    let part = blocks_coved(
        low,
        Segment::line,
        Segment::line(p(14.0, 29.0), p(10.0, 33.0)),
        Segment::line,
    );
    assert_eq!(part.faces().len(), 14);
    assert!((vol(&part) - 33_232.638_534_029).abs() <= 1e-8);
    for d in [0.5, 1.0] {
        let asks = [BlendAsk {
            edges: [DOWN, COVE, SLOPE, UP]
                .iter()
                .map(|q| edge_at(&part, *q))
                .collect(),
            size: chamfer(d),
            section: Section::Chord,
        }];
        let err = with_cx(|cx| blend(&part, &asks, cx)).unwrap_err();
        assert!(
            matches!(
                err,
                InsertError::Corner {
                    kind: scx_blend::CornerKind::Turn,
                    ..
                }
            ),
            "{d}: {err:?}"
        );
    }
}

/// The ask for the slope's edge and the one above it alone, `size` a chamfer or a round.
fn end_ask(part: &Brep, size: Size) -> [BlendAsk; 1] {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    [BlendAsk {
        edges: vec![edge_at(part, SLOPE), edge_at(part, UP)],
        size,
        section,
    }]
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
}

fn round(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

/// The edge between the cove's two faces, at the step.
fn cove_split(body: &Brep) -> Edge<'_> {
    let round = |f: FaceId| matches!(body.face(f).unwrap().surface(), Surface::Cylinder(_));
    let mut found: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().all(|f| round(f.face) && on_cove(body, f.face)))
        .collect();
    assert_eq!(found.len(), 1);
    found.remove(0)
}

/// Whether `f` lies on a cylinder of the cove's radius.
fn on_cove(body: &Brep, f: FaceId) -> bool {
    match body.face(f).unwrap().surface() {
        Surface::Cylinder(c) => (c.radius().mm() - 5.0).abs() <= 1e-9,
        _ => false,
    }
}

/// How the held chamfer `d` of the slope's edge moves where that edge runs on from the
/// cove's arc to the narrow block's flat front, at `CENTRE.y`. Apart from the kernel: in the plane square to
/// the edge a little before the joint and a little after it, each foot `d` along its face
/// (across the slope, flat or the arc of [`curved_part`]; down the front and round the cove),
/// each foot's speed from either side, and the chamfer's normal the chord against the speeds
/// between.
fn joint_at_the_cove(curved: bool, d: f64) -> Joint {
    let (cx, cy) = (CENTRE.x, CENTRE.y);
    let h = 28.0_f64.sqrt() * std::f64::consts::FRAC_1_SQRT_2;
    let (yc, zc) = (31.0 + h, 12.0 + h);
    let arc = |y: f64| (36.0 - (y - yc) * (y - yc)).sqrt();
    let edge = |y: f64| {
        let (z, dz) = if curved {
            (zc - arc(y), (y - yc) / arc(y))
        } else {
            (43.0 - y, -1.0)
        };
        let (x, dx) = if y >= cy {
            (cx + 5.0, 0.0)
        } else {
            let w = (25.0 - (y - cy) * (y - cy)).sqrt();
            (cx + w, (cy - y) / w)
        };
        let t = Vec3::new(dx, 1.0, dz);
        (Point3::new(x, y, z), t * (1.0 / t.length()))
    };
    let slope = |q: Point3| {
        if curved {
            Vec3::new(0.0, q.y - yc, q.z - zc)
        } else {
            Vec3::new(0.0, 1.0, 1.0)
        }
    };
    let cove = |q: Point3| Vec3::new(q.x - cx, q.y - cy, 0.0);
    // along the face of normal `n` in the plane square to `t`, toward `to`
    let along = |t: Vec3, n: Vec3, to: Vec3| {
        let w = t.cross(n);
        w * (w.dot(to).signum() / w.length())
    };
    let walk = |mut p: Point3, l: f64, w: &dyn Fn(Point3) -> Vec3| {
        let h = l / 400.0;
        for _ in 0..400 {
            let a = w(p);
            let b = w(p + a * (0.5 * h));
            let c = w(p + b * (0.5 * h));
            let e = w(p + c * h);
            p += (a + b * 2.0 + c * 2.0 + e) * (h / 6.0);
        }
        p
    };
    let feet = |y: f64| {
        let (p, t) = edge(y);
        let (across, down) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, -1.0));
        let first = walk(p, d, &|q| along(t, slope(q), across));
        // straight down the flat front to the cove, then round it
        let w = along(t, Vec3::new(1.0, 0.0, 0.0), down);
        let flat = if y > cy { (y - cy) / -w.y } else { 0.0 };
        let second = walk(p + w * flat, d - flat, &|q| along(t, cove(q), down));
        [first, second]
    };
    let at = feet(cy);
    let speeds = |h: f64| {
        let (a, b) = (feet(cy + h), feet(cy + 2.0 * h));
        [0, 1].map(|k| ((a[k] - at[k]) * 4.0 - (b[k] - at[k])) * (0.5 / h))
    };
    let bend = |h: f64| {
        let ((p, t), (q, u)) = (edge(cy), edge(cy + h));
        (p - q).length() / t.cross(u).length()
    };
    Joint {
        across: at[1] - at[0],
        below: speeds(-1e-4),
        above: speeds(1e-4),
        own: bend(-1e-5).min(bend(1e-5)),
    }
}

/// `whole`, the faces, edges and vertices of a body whose chamfer `d` of the slope's edge is
/// one face, as they are under rows `PF6113` and `PF7141`: where the chamfer opens at the
/// cove's end by more than the tolerance it is built to, and does not bend there, it is two faces
/// with an edge between them, so one face, three edges (that one, and each rail cut at it) and
/// two vertices more. On the flat slope and on the curved one it bends while the turn is small
/// ([`Joint::stays`]).
fn cut_at_the_cove(whole: [usize; 3], curved: bool, d: f64) -> [usize; 3] {
    let most = Document::default().resolution().approx().mm();
    let more = usize::from(joint_at_the_cove(curved, d).stays(most));
    [whole[0] + more, whole[1] + 3 * more, whole[2] + 2 * more]
}

/// How far the chamfer opens at the cove's end grows with the cube of its size: under the
/// tolerance (5e-6 mm) at 0.1, over it from 0.15 on, on the flat slope and on the curved one
/// (the figures are the same calculation's in another program). The bend the tolerance leaves
/// room for shrinks as fast: to 0.25 it is wider than the edge's own, of radius 10 on the
/// flat slope, so the chamfer is one face there (row `PF7141`), with the pin's 16 faces, 38
/// edges and 24 vertices; from 0.3 on it is tighter, and the edge stays.
#[test]
fn the_slopes_chamfer_turns_at_the_coves_end() {
    let most = Document::default().resolution().approx().mm();
    for (curved, d, want) in [
        (false, 0.1, 2.512e-6),
        (false, 0.25, 3.957e-5),
        (false, 0.5, 3.209e-4),
        (true, 0.25, 2.813e-5),
        (true, 0.5, 2.300e-4),
    ] {
        let got = joint_at_the_cove(curved, d).opens();
        assert!((got - want).abs() <= 2e-3 * want, "{curved} {d}: {got:e}");
    }
    for (d, stays) in [
        (0.1, false),
        (0.15, false),
        (0.25, false),
        (0.3, true),
        (0.5, true),
    ] {
        let joint = joint_at_the_cove(false, d);
        assert!((joint.own - 10.0).abs() <= 1e-2, "{}", joint.own);
        assert_eq!(joint.stays(most), stays, "{d}: {:e}", joint.bend(most));
    }
    assert_eq!(cut_at_the_cove([16, 38, 24], false, 0.25), [16, 38, 24]);
    assert_eq!(cut_at_the_cove([16, 38, 24], false, 0.3), [17, 41, 26]);
    assert_eq!(cut_at_the_cove([18, 43, 27], true, 0.25), [18, 43, 27]);
    assert_eq!(cut_at_the_cove([18, 43, 27], true, 0.5), [19, 46, 29]);
}

/// No face the chamfer made on `body` has a crease inside it: across each joint of its spine
/// within its span, its normal from below and from above agree all along the ruling, so an
/// offset by 100 mm opens less than 1e-7 mm there (row `PF7141`: the chamfer of 0.25 turns
/// 1.1e-4 rad at the cove's end, which the offset would open 0.011 mm). Nor does it fold a
/// near offset: beside the joint it bends to a radius of 5 at least, half the edge's own, as its
/// bend adds no more than the edge has. At least one face runs on over a joint.
fn uncreased(out: &Brep, body: &Brep, what: &str) {
    use scx_nurbs::Approach;
    use scx_surface::Definition;
    let mut met = 0;
    for f in out.faces().filter(|f| body.face(f.id()).is_none()) {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let (net, over) = (b.base(), f.uv_box().unwrap());
        for u in net.blend().spine().joints() {
            if !(over.min().x < u && u < over.max().x) {
                continue;
            }
            met += 1;
            for k in 0..=16 {
                let v = f64::from(k) / 16.0;
                let normal = |side| {
                    let j = f
                        .surface()
                        .jet::<2>(Point2::new(u, v), [side, Approach::Above]);
                    let along = j.get(1, 0).unwrap();
                    let n = along.cross(j.get(0, 1).unwrap());
                    let n = n * (1.0 / n.length());
                    let bend = along.dot(along) / j.get(2, 0).unwrap().dot(n).abs();
                    assert!(bend >= 5.0, "{what}: at {u}, {v}: radius {bend}");
                    n
                };
                let open = (normal(Approach::Above) - normal(Approach::Below)).length() * 100.0;
                assert!(open < 1e-7, "{what}: at {u}, {v}: {open:e}");
            }
        }
    }
    assert!(met > 0, "{what}: no chamfer runs over a joint");
}

/// Row `PF7141`: at 0.15 and 0.25 the slope's chamfer bends over the cove's end and is one face,
/// sound and of the held volume (the tests below derive it), in both modes, the two edges given one
/// way and the other; at 0.3 it keeps its edge there in each. A pick saved on that edge holds the
/// names of its two faces, both the chamfer of the slope's edge: where the edge is gone both names
/// lead to the one face, which names that edge and nothing else.
#[test]
fn a_chamfer_that_bends_over_the_coves_end_is_one_face_of_its_edge() {
    let part = part();
    for (proofs, swap) in [(Proofs::Prove, false), (Proofs::Sample, true)] {
        for (d, volume, stays) in [
            (0.15, None, false),
            (0.25, Some(33_231.727_027_50), false),
            (0.3, None, true),
        ] {
            let shown = format!("{proofs:?} {swap} {d}");
            let mut ask = end_ask(&part, chamfer(d));
            if swap {
                ask[0].edges.reverse();
            }
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend(&part, &ask, cx).unwrap();
            let body = &made.done.body;
            sound(body);
            assert_eq!(body.faces().count(), 16 + usize::from(stays), "{shown}");
            if !stays {
                uncreased(body, &part, &shown);
            }
            if let Some(volume) = volume {
                let (v, off) = vol_within_claim(body, &part, TURN);
                assert!((v - volume).abs() <= off, "{shown}: {v}, {off:e}");
            }
            let [slope, up] = [0, 1].map(|k| ask[0].edges[usize::from(swap) ^ k]);
            let mut of = named(&made, &shown);
            let mut want = vec![vec![slope]; 1 + usize::from(stays)];
            want.push(vec![up]);
            of.sort_unstable();
            want.sort_unstable();
            assert_eq!(of, want, "{shown}");
        }
    }
}

/// Row `PF937`: the slope's edge and the one above it alone end at the step, where the cove is
/// split in two. The blend's rail on the cove runs on over the split to the free end, and the
/// split is trimmed back to the rail. Volumes: for a round the
/// pin's and an integral of the region under the ball's envelope; for a chamfer the held
/// distances' (rulings D59, D70 = B), apart from both kernels: each foot the distance along the
/// body's faces at every station, the section swept by the plane square to the edge
/// (`|P'| A - M . N'` a unit of the station, `A`, `M` its area and first moment about the edge's
/// point), run on past both ends and clipped by `z = 14` and `z = 10`. The pin's fixed offsets
/// leave 33231.876268, 33231.734626, 33231.239523, 33230.622140 and 33230.243680. Faces, edges and vertices: the pin's 16, 38 and 24, the links meeting at
/// the other join at the crossing's section as the pin's (88, "PF1017 as built"); the two
/// faces of the cove hold one surface, so the round runs on over the split whole, its rail
/// split at the crossing, as the pin's (row `PF2402`).
#[test]
fn a_blend_that_ends_where_its_cylinder_is_split_runs_on_over_the_split() {
    // the size, then the chamfer's held volume (twice) and the round's: the pin's and the
    // integral
    let rows = [
        (
            0.1,
            [33_231.875_277_05; 2],
            [33_231.891_880_234_6, 33_231.891_880_254_4],
        ),
        (
            0.25,
            [33_231.727_027_50; 2],
            [33_231.831_186_041_9, 33_231.831_186_061_3],
        ),
        (
            0.5,
            [33_231.198_897_75; 2],
            [33_231.618_128_714_4, 33_231.618_128_734_9],
        ),
        (
            0.7,
            [33_230.525_268_02; 2],
            [33_231.350_944_687_1, 33_231.350_944_699_8],
        ),
        (
            0.8,
            [33_230.105_468_56; 2],
            [33_231.186_430_903_7, 33_231.186_430_921_8],
        ),
    ];
    let part = part();
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        for (d, chamfered, rounded) in rows {
            for (size, truths, is_round) in
                [(chamfer(d), chamfered, false), (round(d), rounded, true)]
            {
                let asks = end_ask(&part, size);
                let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
                // the full check is the slow part: every size upright, the ends of the range moved
                if map == Map::IDENTITY || d == 0.1 || d == 0.8 {
                    sound(&out);
                }
                let shown = format!("{} {:?}", map.name, asks[0].size);
                let counts = [
                    out.faces().count(),
                    out.edges().count(),
                    out.vertices().count(),
                ];
                let whole = [16, 38, 24];
                let want = if is_round {
                    whole
                } else {
                    cut_at_the_cove(whole, false, d)
                };
                assert_eq!(counts, want, "{shown}");
                // the round within what its faces claim (the resolution times the area the
                // blend made, as in the test below); the chamfer within what the kernel
                // claims of its faces and edges
                let (v, off) = if is_round {
                    let zone = out.resolution().zone().mm();
                    (vol(&out), zone * super::roll_on::new_area(&body, &out))
                } else {
                    vol_within_claim(&out, &body, map.affine.apply(TURN))
                };
                for truth in truths {
                    assert!(
                        (v - truth).abs() <= off,
                        "{shown}: {v} against {truth}, {off:e}"
                    );
                }
            }
        }
    }
}

/// Rows `PF937`, `PF953` (B): the split is trimmed back to where the rail crosses it, as any
/// edge at a blend's end is: the same edge on its own curve, with its far end, and its two
/// faces keep their ids, each only changed at its boundary. Nothing is merged, split or put
/// back. The step's other edges keep their curves and faces.
#[test]
fn the_split_is_trimmed_back_to_the_rail_and_keeps_its_id() {
    let part = part();
    let old = cove_split(&part);
    let EdgeShape::Curve { curve, interval } = old.shape() else {
        panic!("{old:?}");
    };
    let faces = |e: &Edge<'_>| -> Vec<FaceId> {
        let mut fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.sort();
        fs
    };
    let turn = part
        .vertices()
        .find(|v| (v.point() - TURN).length() <= 1e-9)
        .unwrap();
    let far = old.ends().into_iter().find(|v| *v != turn.id()).unwrap();
    for size in [chamfer(0.5), round(0.5)] {
        let asks = end_ask(&part, size);
        let Done { body, changes, .. } = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done;
        let new = cove_split(&body);
        assert_eq!(new.id(), old.id());
        assert_eq!(faces(&new), faces(&old));
        assert!(new.ends().contains(&far));
        let EdgeShape::Curve {
            curve: c,
            interval: t,
        } = new.shape()
        else {
            panic!("{new:?}");
        };
        assert_eq!(c, curve);
        assert!(t.min() >= interval.min() && t.max() <= interval.max());
        let cut = interval.length() - t.length();
        assert!((0.1..1.0).contains(&cut), "{cut}");

        assert!(!changes.edges.removed.contains(&old.id()));
        assert!(changes.edges.created.iter().all(|(e, _)| *e != old.id()));
        for f in faces(&old) {
            assert!(
                changes.faces.replaced.contains(&(f, Touch::Boundary)),
                "{f:?}"
            );
            assert!(!changes.faces.removed.contains(&f));
        }
        assert!(changes.faces.merged.is_empty() && changes.faces.split.is_empty());

        let asked = &asks[0].edges;
        for e in turn
            .edges()
            .filter(|e| e.id() != old.id() && !asked.contains(&e.id()))
        {
            let (EdgeShape::Curve { curve: a, .. }, EdgeShape::Curve { curve: b, .. }) =
                (e.shape(), body.edge(e.id()).unwrap().shape())
            else {
                panic!("{e:?}");
            };
            assert_eq!(a, b);
            assert_eq!(faces(&e), faces(&body.edge(e.id()).unwrap()));
        }
    }
}

/// Row `PF953` (B): from about 0.85 on the rail that rolled on over the split leaves the
/// cove's lower face too, over its smooth edge with the slanted front. The round is planned
/// on over the split to the free end, and the end is cut by the chain round the vertex less
/// the cove: the top and the front. Faces, edges and vertices: the round's those of the
/// smaller sizes above, the pin's (row `PF2402`: the round runs on over the split of one
/// surface whole); the held chamfer's one face split at its spine's joint more (row PF6113).
/// Each size is its own test (t2 1221zzQZ), so a failure at one does not hide the others.
///
/// This is the test of the up-front run-on at a Cuts end with a face beyond (`geom.rs`
/// `Ready::ahead`, row `PF953`): the branch fires in these blends, and with it switched off
/// each blend is refused `EndFaces` (`Crossing` of the split's edge and the front's), which
/// the `unwrap` below would fail on (checked by switching it off, 12-07). The chamfer of 1's
/// net is run on while both feet stay in their supports' grown domains and kept to its
/// planned end past the end faces' cut (row PF1992): half the traced span stopped it 0.0056
/// short of where the front's top edge crosses it (row PF5697).
fn runs_past_its_whole_cylinder(d: f64, rounded: bool, truths: &[f64], at: &[[f64; 3]]) {
    let part = part();
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        let size = if rounded { round(d) } else { chamfer(d) };
        let asks = end_ask(&part, size);
        let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
        if map == Map::IDENTITY || d == 1.2 {
            sound(&out);
        }
        let shown = format!("{} {:?}", map.name, asks[0].size);
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        // a chamfer is held (D59): its link round the cove's arc runs on past the spine's
        // joint with the straight up the slope, and its face is split there by one rib edge
        // shared by both pieces (row PF6113, t2 1221zzNF design A), each rail split at the
        // joint's section: one face, three edges (the rib, a piece of each rail) and two
        // vertices (the rib's ends) more than the round's (its link not held, one face)
        let whole = [16, 38, 24];
        let want = if rounded {
            whole
        } else {
            cut_at_the_cove(whole, false, d)
        };
        assert_eq!(counts, want, "{shown}");
        // the placement: each given point (the identity's) is a vertex of the blend, within
        // the resolution's zone
        let zone = out.resolution().zone().mm();
        for p in at {
            let p = map.affine.apply(Point3::new(p[0], p[1], p[2]));
            let off = out
                .vertices()
                .map(|v| (v.point() - p).length())
                .fold(f64::INFINITY, f64::min);
            assert!(off <= zone, "{shown}: no vertex at {p:?} ({off:e})");
        }
        // the round within what its faces claim (the resolution times the area the blend
        // made: row PF968's marched curves moved the round of 1 by 4.5e-7 from the pin's,
        // row PF1009); the chamfer within what the kernel claims of its faces and edges
        let (v, off) = if rounded {
            (vol(&out), zone * super::roll_on::new_area(&body, &out))
        } else {
            vol_within_claim(&out, &body, map.affine.apply(TURN))
        };
        for truth in truths {
            assert!(
                (v - truth).abs() <= off,
                "{shown}: {v} against {truth}, {off:e}"
            );
        }
    }
}

/// The chamfer of 1, its feet held along each support's section (D59, D70=B): the volume
/// t2 integrated apart from both kernels (1221zzQZ: the uncut 33231.90354678006 less the
/// curved link 0.825009751, the transition 0.495617275 and the straight remainder
/// 1.480878841). Its placement, t2's too: the cuts meet on the front's top edge at
/// (-5.429644278, 27.675889305, 14), the slope's rail leaves at (-3.984916389, 29, 14) and
/// the cove's at (-5.257616546, 28.105958636, 13.513905771). Historical, under the pin's
/// constant offsets: the pin's 33229.355110949524 and the integral 33229.3551110915.
#[test]
fn a_chamfer_of_1_that_runs_past_its_whole_cylinder_is_cut_by_the_top_and_the_front() {
    let at = [
        [-5.429_644_278, 27.675_889_305, 14.0],
        [-3.984_916_389, 29.0, 14.0],
        [-5.257_616_546, 28.105_958_636, 13.513_905_771],
    ];
    runs_past_its_whole_cylinder(1.0, false, &[33_229.102_041], &at);
}

/// The chamfer of 1.2 starts off the cove's upper face at the held distance and is refused by
/// name. Its volume, once built: 33227.884017 (t2's held integral, 1221zzQZ: 1.224246663,
/// 0.854818052 and 1.940465530 removed). The pin's constant offsets leave 33228.30222194662,
/// 0.418 more.
#[test]
fn a_chamfer_of_1_2_that_starts_off_the_coves_upper_face_is_refused_by_name() {
    let part = part();
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        let asks = end_ask(&part, chamfer(1.2));
        let e = with_cx(|cx| blend(&body, &asks, cx)).expect_err("built");
        assert!(
            matches!(
                &e,
                InsertError::EndFaces { cause, .. }
                    if matches!(&**cause, InsertError::Unrolled { why: RollWhy::Chain, .. })
            ),
            "{}: {e:?}",
            map.name
        );
    }
}

/// The round of 1: the pin's volume.
#[test]
fn a_round_of_1_that_runs_past_its_whole_cylinder_is_cut_by_the_top_and_the_front() {
    runs_past_its_whole_cylinder(1.0, true, &[33_230.798_149_784_99], &[]);
}

/// The round of 1.2: the pin's volume.
#[test]
fn a_round_of_1_2_that_runs_past_its_whole_cylinder_is_cut_by_the_top_and_the_front() {
    runs_past_its_whole_cylinder(1.2, true, &[33_230.334_535_455_66], &[]);
}

/// Only an edge that splits one surface is taken out. With a front under the step on a
/// cylinder of another radius, smooth at the step, the same blends are not taken out at the
/// step's edge: they end on the step and the lower front, cut where the round, run on past
/// its rails' ends (they end apart, the step's edge lying past both), crosses the two faces'
/// shared edge (row PF6231, the pin's trace past the end): sound solids, the round taking
/// less than the chamfer of its size; the chamfer's up edge takes two faces, its held lower
/// foot on the cove past the joint, then on the front. With a plane
/// front, which makes a crease there, they end on the crease's two faces, the slope's net
/// rail stopping at the one it meets first (row `PF823`, PF820's end on a net): a sound solid,
/// a round taking less than the chamfer of its size. The pin's answer on this body was not
/// had (its extrude refused the profile as written).
#[test]
fn an_edge_between_two_surfaces_is_not_taken_for_a_split() {
    // the same tangent at the step, radius 6
    let d = Point2::new(TURN.x, TURN.y) - CENTRE;
    let wider = Point2::new(TURN.x - 1.2 * d.x, TURN.y - 1.2 * d.y);
    let a = -0.39_f64;
    let low = Point2::new(wider.x + 6.0 * fmath::cos(a), wider.y + 6.0 * fmath::sin(a));
    let smooth = blocks(low, |low, mid| {
        Segment::arc(wider, low, mid, Sense::Forward)
    });
    let smooth_before = vol(&smooth);
    let [cut, rounded] = [(chamfer(0.5), 3), (round(0.5), 2)].map(|(size, more)| {
        let held = matches!(size, Size::Chamfer(_));
        let out = with_cx(|cx| blend(&smooth, &end_ask(&smooth, size), cx))
            .unwrap()
            .done
            .body;
        sound(&out);
        // one face for each of the two edges; the chamfer's held feet (D59, D70=B) make the
        // up edge's a second face where its lower foot still lies on the cove: past the
        // joint at y = 29.963 its sections (square to the edge, along (0, 1, -1)) reach the
        // front's own plane only from y = 29.963 + d / sqrt 2, a rib from the front's foot
        // on the cove's line out to the slope's foot d along x
        assert_eq!(
            counts(&out)[0],
            smooth.faces().count() + more,
            "held {held}"
        );
        if held {
            let h = 0.5 / 2f64.sqrt();
            let (y, z) = (29.962_912_017_836_1 + h, 43.0 - 29.962_912_017_836_1 - h);
            between(
                &out,
                Point3::new(-4.9, y - h, z - h),
                Point3::new(-4.4, y, z),
            );
        }
        smooth_before - vol(&out)
    });
    assert!(0.0 < rounded && rounded < cut, "{rounded} {cut}");
    let crease = blocks(Point2::new(-6.0, 28.0), Segment::line);
    let before = vol(&crease);
    for d in [0.5, 1.0] {
        let taken = [chamfer(d), round(d)].map(|size| {
            let shown = format!("{d} {size:?}");
            let out = with_cx(|cx| blend(&crease, &end_ask(&crease, size), cx))
                .map_err(|e| format!("{shown}: {e:?}"))
                .unwrap()
                .done
                .body;
            sound(&out);
            before - vol(&out)
        });
        assert!(0.0 < taken[1] && taken[1] < taken[0], "{d}: {taken:?}");
    }
}

/// Row `PF962`: the model with the cove one face, as the union leaves it, the stand-in for
/// the pin's body of the same volume cut from one extrusion (88, "PF962 as built"). The four
/// edges up the front, chamfered: at the step the cove's chamfer, a cone, and the slope's, a
/// net, share the cove, and their side rails reach the sharp edge apart. The two rails cross
/// on the cove once; both end there, the net on the seam alone, and the cone runs on, cut by
/// the slope. Volumes: the pin's, and an integral of the removed sections computed apart from
/// both. Faces, edges and vertices: the pin's 17, 41 and 26; at the other join the links meet
/// at the crossing's section as the pin's (88, "PF1017 as built").
#[test]
fn chamfers_on_one_cove_whose_rails_reach_the_step_apart_meet_on_a_seam_and_a_cut() {
    // the size and its held volume (the four edges' two sweeps, the slope's less what the
    // front's takes; derived at `a_blend_that_ends_where_its_cylinder_is_split_runs_on_over_the_split`;
    // the pin's fixed offsets leave 33228.574677 and 33218.773340)
    let rows = [(0.5, [33_228.547_771_10; 2]), (1.0, [33_218.643_167_31; 2])];
    let part = merged();
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        for (d, truths) in rows {
            let asks = [BlendAsk {
                edges: [DOWN, COVE, SLOPE, UP]
                    .iter()
                    .map(|p| edge_at(&part, *p))
                    .collect(),
                size: chamfer(d),
                section: Section::Chord,
            }];
            let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
            sound(&out);
            let shown = format!("{} {d}", map.name);
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(counts, cut_at_the_cove([17, 41, 26], false, d), "{shown}");
            // within what the kernel claims of the faces and edges the blend made
            let (v, off) = vol_within_claim(&out, &body, map.affine.apply(TURN));
            for truth in truths {
                assert!(
                    (v - truth).abs() <= off,
                    "{shown}: {v} against {truth}, {off:e}"
                );
            }
            let seam = out
                .edges()
                .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::RibTrace));
            assert!(seam, "{shown}");
        }
    }
}

/// The two blocks joined by the union, the narrow one 20 deep: one cove face up the front of
/// both, and the step between them a sharp edge, with no slope.
fn joined() -> Brep {
    let p = Point2::new;
    let (low, mid, high) = (
        p(-5.257_616_545_573_7, 28.105_958_636_065_74),
        p(TURN.x, TURN.y),
        p(-4.9, 29.962_912_017_836_1),
    );
    let lines = |ps: &[Point2]| -> Vec<Segment> {
        ps.windows(2).map(|w| Segment::line(w[0], w[1])).collect()
    };
    let mut wide = lines(&[mid, p(20.9, 29.0), p(12.9, 9.0), p(-12.9, 9.0), low]);
    wide.push(Segment::arc(CENTRE, low, mid, Sense::Forward));
    let mut narrow = lines(&[high, p(-4.9, 65.0), p(20.9, 65.0), p(20.9, 29.0), mid]);
    narrow.push(Segment::arc(CENTRE, mid, high, Sense::Forward));
    with_cx(|cx| {
        boolean_with(
            &extruded(wide, 14.0),
            &extruded(narrow, 10.0),
            BooleanOp::Union,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap()
        .body
    })
}

/// Where the step's section of height `y` (over the step, `y = 29`) begins: on the cove up to
/// its tangent with the narrow block's front, then on that front.
fn step_start(y: f64) -> f64 {
    if y < CENTRE.y {
        CENTRE.x + (25.0 - (y - CENTRE.y) * (y - CENTRE.y)).sqrt()
    } else {
        -4.9
    }
}

/// `f` integrated over `[a, b]`, Gauss-Legendre on 400 pieces.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 400;
    let h = (b - a) / f64::from(n);
    let mut sum = 0.0;
    for k in 0..n {
        let mid = a + h * (f64::from(k) + 0.5);
        for (x, w) in nodes {
            sum += w * 0.5 * h * f(mid + 0.5 * h * x);
        }
    }
    sum
}

/// What a chamfer (`round` false) or a round of the step's edge adds, of size `d`, as an
/// integral over the height `y - 29` of the section's depth there times the step's length
/// at that height, which runs from [`step_start`] to the far end, `x = 20.9`. Split where
/// the start leaves the cove, both pieces smooth; the round's depth is taken in the angle
/// round its centre.
fn step_added(d: f64, round: bool) -> f64 {
    let length = |h: f64| 20.9 - step_start(29.0 + h);
    let knee = CENTRE.y - 29.0;
    if round {
        // h = d (1 - sin a): depth d (1 - cos a), dh = d cos a da
        let f = |a: f64| {
            let (s, c) = (fmath::sin(a), fmath::cos(a));
            d * (1.0 - c) * length(d * (1.0 - s)) * d * c
        };
        let half = std::f64::consts::FRAC_PI_2;
        if knee < d {
            let at = fmath::asin(1.0 - knee / d);
            integral(0.0, at, f) + integral(at, half, f)
        } else {
            integral(0.0, half, f)
        }
    } else {
        let f = |h: f64| (d - h) * length(h);
        if knee < d {
            integral(0.0, knee, f) + integral(knee, d, f)
        } else {
            integral(0.0, d, f)
        }
    }
}

/// Row `PF953` (A): the step's edge on the union of the two blocks, chamfered or rounded. At
/// the cove its rail on the step's top leaves onto the cove, the one end face, and from a
/// size of about 1 the rail on the narrow block's side runs past the cove onto that block's
/// front: the end is cut by both, the chain of the cove and the face beyond
/// ([`scx_blend`]'s end faces round the vertex and the face a rail runs past onto, one shape
/// with rows `BL16-cove` and `BL7n-b`). Volumes: the pin's, on its body cut from one
/// extrusion (the same part), and an integral of the added sections computed apart from
/// both. Faces, edges and vertices: the pin's; at 4 the chamfer meets the top's edge.
#[test]
fn a_step_whose_rail_runs_past_the_cove_onto_the_front_beyond_is_cut_by_both() {
    // the size, whether a round, the pin's volume and its counts
    let rows = [
        (0.5, false, 33_028.624_181_128_7, [14, 34, 22]),
        (1.0, false, 33_038.313_762_231_8, [14, 34, 22]),
        (2.0, false, 33_077.043_690_414_5, [14, 34, 22]),
        (3.9, false, 33_221.709_553_961_8, [14, 34, 22]),
        (4.0, false, 33_231.903_546_780_0, [13, 31, 20]),
        (0.5, true, 33_026.779_172_066_6, [14, 34, 22]),
        (1.0, true, 33_030.940_330_968_6, [14, 34, 22]),
        (2.0, true, 33_047.572_075_446_0, [14, 34, 22]),
        (3.9, true, 33_109.684_694_883_1, [14, 34, 22]),
        (4.0, true, 33_114.061_215_085_4, [13, 31, 20]),
    ];
    let part = joined();
    let before = vol(&part);
    let edge = edge_at(&part, [7.953_202, 29.0, 10.0]);
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        for (d, round, pin, counts) in rows {
            let size = if round {
                Size::Radius(Length::from_mm(d))
            } else {
                chamfer(d)
            };
            let section = if round {
                Section::Circle
            } else {
                Section::Chord
            };
            let asks = [BlendAsk {
                edges: vec![edge],
                size,
                section,
            }];
            let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
            sound(&out);
            let shown = format!("{} {d} {round}", map.name);
            let got = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(got, counts, "{shown}");
            let v = vol(&out);
            let integral = before + step_added(d, round);
            // Within what the faces claim: every face is within the body's resolution of its
            // surface, so the volume is within the resolution times the area of the faces the
            // blend made. The marched curves' longer proved spans (row `PF968`) moved the
            // mirrored round of 3.9 by 1.5e-6 from the pin's; row `PF1009` restores 1e-6.
            let bound = out.resolution().zone().mm() * super::roll_on::new_area(&body, &out);
            for truth in [pin, integral] {
                assert!(
                    (v - truth).abs() <= bound,
                    "{shown}: {v} against {truth}, {bound}"
                );
            }
        }
    }
}

/// [`part`] with the step's slope a concave arc of radius 6 (its centre outside the upper
/// block, so the arc meets the step's top and the narrow block's top across, not tangent).
fn curved_part() -> Brep {
    let p = Point2::new;
    let low = Point2::new(-5.257_616_545_573_7, 28.105_958_636_065_74);
    // the arc's centre on the chord's bisector, sqrt(36 - 8) from its middle (12, 31)
    let h = 28.0_f64.sqrt() * std::f64::consts::FRAC_1_SQRT_2;
    let slope = Segment::arc(
        p(12.0 + h, 31.0 + h),
        p(14.0, 29.0),
        p(10.0, 33.0),
        Sense::Reversed,
    );
    let part = blocks_sloped(
        low,
        |low, mid| Segment::arc(CENTRE, low, mid, Sense::Forward),
        slope,
    );
    let cove = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 5.5))
        .unwrap()
        .id();
    let step = Surface::Plane(Plane::new(
        Frame::new(TURN, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    with_cx(|cx| {
        split_faces(&part, &[cove], &[Tool::Surface(&step)], cx)
            .unwrap()
            .body
    })
}

/// Row `PF1192` (b): the four edges up the front chamfered over a curved slope. At the step
/// the slope's chamfer is a net beside the slope's cylinder, so the cove's chamfer is cut by
/// that face's own surface (the pin's `curved_split_end_support`, #23831), marched, both ends
/// on the face; the seam the two share is marched as on the flat slope. At 0.25 the volume is
/// the pin's, on its own build of the same part (extrusions, intersection and union, the
/// coves kept apart at the step, its volume 33162.099681139 as here), within what the faces
/// the blend made claim (1.7e-8 apart unmoved, 5.9e-7 turned). At 0.5
/// the pin refuses (`CalcFilletIntSideFace`: its section of the chamfer with the side face
/// fails) and scx builds a sound solid. Faces, edges and vertices: 18, 43 and 27, as the
/// pin's (row `PF1212`): above the step the wall's chamfer rolls off the wall onto the cove
/// over their smooth seam before it reaches the vertex, and the slope's net runs on past the
/// vertex to the section at that crossing, one face to the cone of the wall's chamfer, as
/// the pin's Join puts them. Before, the piece past the crossing was a face of its own on
/// the slope net's surface (19, 46 and 29). At 0.25 the chamfer bends over the
/// cove's end, at 0.5 it is two faces there ([`cut_at_the_cove`]). Turned and mirrored alike: the map keeps the
/// slope edge's certified accuracy (row `PF1628`), so its spine is the centre curve there too.
#[test]
fn a_chamfer_cut_by_a_curved_side_face_stays_on_that_face() {
    // the size and its held volume (the pin leaves 33161.266820 at 0.25 and refuses 0.5)
    let rows = [
        (0.25, Some(33_161.253_439_37)),
        (0.5, Some(33_158.749_633_08)),
    ];
    let part = curved_part();
    assert!(
        (vol(&part) - 33_162.099_681_139_1).abs() <= 1e-6,
        "{}",
        vol(&part)
    );
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let body = moved(&part, &map).unwrap();
        for (d, pin) in rows {
            let asks = [BlendAsk {
                edges: [DOWN, COVE, SLOPE, UP]
                    .iter()
                    .map(|p| edge_at(&part, *p))
                    .collect(),
                size: chamfer(d),
                section: Section::Chord,
            }];
            let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap().done.body;
            sound(&out);
            let shown = format!("{} {d}", map.name);
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(counts, cut_at_the_cove([18, 43, 27], true, d), "{shown}");
            // the seam and the cut by the slope, both marched
            let marched = out
                .edges()
                .filter(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::RibTrace))
                .count();
            assert_eq!(marched, 2, "{shown}");
            if let Some(truth) = pin {
                // within what the faces claim: each is within the zone of its surface
                let v = vol(&out);
                let bound = out.resolution().zone().mm() * super::roll_on::new_area(&body, &out);
                assert!(
                    (v - truth).abs() <= bound,
                    "{shown}: {v} against {truth}, {bound}"
                );
            }
        }
    }
}

/// [`part`] with the wide block's front tilted about the turn's line, `z = 14 + k (y - 29)`,
/// by a slab taken off along x (in the side frame `(z, y)`: `(14 - 29k, 0)`, `(30, 0)`,
/// `(30, 70)`, `(14 + 41k, 70)`). The cove's rim on the front is then a curve, so both chamfers
/// at the turn are nets on the one cove face.
fn tilted(k: f64) -> Brep {
    let p = Point2::new;
    let side = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let pts = [
        p(14.0 - 29.0 * k, 0.0),
        p(30.0, 0.0),
        p(30.0, 70.0),
        p(14.0 + 41.0 * k, 70.0),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let slab = extruded_on(&side, segs, 30.0);
    with_cx(|cx| {
        boolean_with(
            &part(),
            &slab,
            BooleanOp::Subtract,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap()
        .body
    })
}

/// Row `PF1192` (a), the pin's `calc_rail_limited_fillet_pair`: two chamfer nets on one cove
/// whose rails reach the step apart. The one whose side rail ends nearer the vertex is split
/// (the pin's `adjust_topology_nx2`): each of its rails ends where it meets the other net, and
/// the two meet on the seam between. At `k` 0.1 the size of 1.5 is refused by name, its chain not
/// carried on past the cove. Each other result is a sound solid at the held distances'
/// volume (derived as at
/// [`a_blend_that_ends_where_its_cylinder_is_split_runs_on_over_the_split`], the slope's sections
/// less what lies on the edge's side of the front's chamfer; the parts before are
/// 32973.903227584, 32715.902908388 and 32199.902269996). The pin's fixed offsets leave
/// 32960.769058, 32712.566724, 32702.745388, 32686.723090 and 32186.640471.
#[test]
fn two_chamfer_nets_on_one_cove_meet_on_their_rails_crossings() {
    for (k, d, truth) in [
        (0.05, 1.0, 32_960.634_337_9),
        (0.1, 0.5, 32_712.537_712_3),
        (0.1, 1.0, 32_702.606_163_9),
        (0.2, 1.0, 32_186.492_307_1),
    ] {
        let out = chamfered(&tilted(k), &[DOWN, COVE, SLOPE, UP], d).done.body;
        sound(&out);
        let v = vol(&out);
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "k {k} d {d}: {v} against {truth}"
        );
    }
    // the side chamfer rolled on over the split (32686.3577429 once built)
    let body = tilted(0.1);
    let asks = [BlendAsk {
        edges: [DOWN, COVE, SLOPE, UP]
            .iter()
            .map(|p| edge_at(&body, *p))
            .collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.5))),
        section: Section::Chord,
    }];
    let e = with_cx(|cx| blend(&body, &asks, cx)).expect_err("built");
    assert!(
        matches!(
            e,
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::RollOn { .. },
                ..
            })
        ),
        "{e:?}"
    );
}

/// The point TG10 names for the fold between the lower block's side and the step's slope (the
/// pin's fifth edge in `23831-round-fold-and-cove-chain-meet-where-the-cove-is-split`), in the
/// case's own frame. On this part the edge whose middle is nearest it is the wide block's top
/// edge from `(12.9, 9, 14)` to `(20.9, 29, 14)`, not the fold.
const FOLD: [f64; 3] = [14.0, 7.953_202_011_958_373, 29.0];

/// Row `TG10`: the pin's `23831-chamfer-chain-folds-onto-a-step-over-a-cove` against the case's
/// own analytic volume, which the replay does not compare: 1 mm chamfers on the four edges up
/// the side, V = 33218.6226954 from the case's integral over the removed strip. The case
/// itself says the chamfer over the cove section of the step face leaves about 0.12 mm3 more
/// than the 1 mm legs give, the pin's result 0.15 mm3 over; scx's volume is the pin's
/// to 1e-9 (above), so it holds the same bar.
#[test]
fn the_chamfer_chain_over_the_fold_meets_the_cases_analytic_volume() {
    let out = chamfered(&part(), &[DOWN, COVE, SLOPE, UP], 1.0).done.body;
    sound(&out);
    let (v, truth) = (vol(&out), 33_218.622_695_4);
    assert!(v >= truth && v - truth <= 0.16, "{v} against {truth}");
}

/// The sampled twin of the decision site `StepRailMeet` (row PF3833): the chain over the fold
/// stepped at the cove meets its rail on the kept face under `Proofs::Sample` by the pin's
/// seeds and Newton, and builds the body the certified search builds under Prove.
#[test]
fn the_chamfer_chain_over_the_fold_under_sample_meets_the_rail_as_under_prove() {
    let part = part();
    let asks = [BlendAsk {
        edges: [DOWN, COVE, SLOPE, UP]
            .iter()
            .map(|p| edge_at(&part, *p))
            .collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }];
    let under = |proofs: Proofs| {
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&part, &asks, &mut cx).unwrap().done.body
    };
    let (sampled, proved) = (under(Proofs::Sample), under(Proofs::Prove));
    sound(&sampled);
    assert_eq!(counts(&sampled), counts(&proved));
    // the seeded meeting lands within 1e-5 mm3 of the isolated one (5.5e-6 here), both
    // inside the case's analytic bar
    let (v, p, truth) = (vol(&sampled), vol(&proved), 33_218.622_695_4);
    assert!((v - p).abs() <= 1e-5, "{v} against {p}");
    assert!(v >= truth && v - truth <= 0.16, "{v} against {truth}");
}

/// Row `TG10`, `PF2459`: the five-edge call of the pin's
/// `23831-round-fold-and-cove-chain-meet-where-the-cove-is-split` (the four up the side and
/// [`FOLD`]'s edge, rounded 1, `turn: auto`) on this part. It was refused (`ViaSetback`,
/// `Turn(Mitre)`, `NotPlanar` at the step), for the same cause as the four alone
/// ([`the_four_edges_up_the_front_rounded_are_the_pins_blend`]). The case's analytic volume
/// (33225.6523923) is for its recorded body, which the fillets replay builds and meets
/// (`fillets_count.txt`, `#8 built truth`). On this part [`FOLD`] names another edge, so the
/// answer here is the pin's on the same part and the same five edges (pin ba1011fe0d, probed
/// 12-09, the edge picked at its middle): 19 faces, 47 edges and 30 vertices, 33221.575913394.
#[test]
fn the_five_edge_round_on_this_part_is_the_pins() {
    let part = part();
    let asks = set_ask(&part, &[DOWN, COVE, SLOPE, UP, FOLD], round(1.0));
    // the case's `turn: auto`
    let options = BlendOptions {
        turn: TurnChoice::Auto,
        ..BlendOptions::default()
    };
    let out = with_cx(|cx| blend_with(&part, &asks, &options, cx))
        .unwrap()
        .done
        .body;
    sound(&out);
    assert_eq!(counts(&out), [19, 47, 30]);
    let (v, pin) = (vol(&out), 33_221.575_913_394);
    assert!((v - pin).abs() <= 1e-8, "{v} against {pin}");
}

/// The same call with the fold's own edge, between the wide block's side and the step's slope: three
/// rounds of 1 end at [`TURN`], where the slope's and the cove's change support at the cove's split.
/// Each has a support of another there as the one plane beside it. That plane is cut back by the
/// other's round, so it ends no round (#2724): the corner does. The volume is the case's, the middle
/// between the ball in the corner and no blend of it, within half their span. The cove is split at
/// the step, or one face.
#[test]
fn three_rounds_at_the_folds_end_meet_in_their_corner() {
    let fold = [FOLD[1], FOLD[2], FOLD[0]];
    for part in [part(), merged()] {
        let asks = set_ask(&part, &[DOWN, COVE, SLOPE, UP, fold], round(1.0));
        let of = asks[0].edges.iter();
        let ends = of.filter(|e| {
            let ends = part.edge(**e).unwrap().ends();
            (ends.iter()).any(|v| part.vertex(*v).unwrap().point().distance(TURN) < 1e-6)
        });
        assert_eq!(ends.count(), 3);
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        let v = vol(&out);
        let near = (v - 33_225.652_392_3).abs() <= 0.037_053_6;
        assert!(near, "{v} {:?} {:?}", counts(&part), counts(&out));
    }
}

/// The ask for `at`'s edges together, `size` a chamfer or a round.
fn set_ask(part: &Brep, at: &[[f64; 3]], size: Size) -> [BlendAsk; 1] {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    [BlendAsk {
        edges: at.iter().map(|p| edge_at(part, *p)).collect(),
        size,
        section,
    }]
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// Row `TG89`: the pin's answers (pin ba1011fe0d, probed 12-08 on this part made there: 14
/// faces, volume 33231.903546780, as here) for the slope's edge alone, chamfered or rounded
/// 0.5 or 1: every one refused (`TrimLeaks` at 0.5, `TooLarge` of size 0 at 1). scx refuses
/// the chamfer of 1 and both rounds, at the free end (`EndFaces`) and past the end face. The
/// chamfer of 0.5 builds (row PF6231, docs/12 `pin-trimleaks-slope-chamfer`): its end at the
/// step, run on past its rails' ends as the pin's trace runs it, is cut by the step and the
/// cove below it, and its other end runs out along the slope's straight edge, a sound solid
/// one face more.
#[test]
fn the_slope_edge_alone_is_refused_as_the_pin() {
    let part = part();
    let asks = set_ask(&part, &[SLOPE], chamfer(0.5));
    let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
    sound(&out);
    assert_eq!(counts(&out)[0], part.faces().count() + 1);
    assert!(vol(&out) < vol(&part));
    for size in [chamfer(1.0), round(0.5), round(1.0)] {
        let asks = set_ask(&part, &[SLOPE], size.clone());
        let err = with_cx(|cx| blend(&part, &asks, cx)).unwrap_err();
        assert!(
            matches!(err.kind(), ErrorKind::Unsupported | ErrorKind::Refused),
            "{size:?}: {err:?}"
        );
    }
}

/// The volume of `out` and how far it may stand from the truth: what the kernel claims of the
/// faces it made for a chamfer, whose held feet are a sampled net's, else `exact`.
fn volume_and_claim(out: &Brep, part: &Brep, size: &Size, exact: f64) -> (f64, f64) {
    if matches!(size, Size::Chamfer(_)) {
        vol_within_claim(out, part, TURN)
    } else {
        (vol(out), exact)
    }
}

/// Row `TG89`: the edge above the slope alone, which the pin builds with 17 faces, 40 edges
/// and 25 vertices at every size below (pin ba1011fe0d, 12-08). A round's volume is the pin's
/// within 1e-8. A chamfer's is the held distances' (rulings D59, D70 = B): the edge is straight
/// and ends at the vertex where the wall turns into the cove, on the plane square to it, so what
/// comes off is the section's area summed along it: both feet the distance along the faces, the
/// wall's foot over the flat and on along the cove's section (an ellipse) for the first `d` of
/// the edge, by quadrature apart from both kernels: 0.515786002 at 0.5 and 1.976496115 at 1, off
/// the part's 33231.903546780. The pin's fixed offsets leave 33231.389646765 and
/// 33229.954537688.
#[test]
fn the_up_edge_alone_is_the_pins_blend() {
    let part = part();
    // the size, the integral's volume for a chamfer and the pin's for a round
    let rows = [
        (chamfer(0.5), 33_231.387_760_778),
        (chamfer(1.0), 33_229.927_050_665),
        (round(0.5), 33_231.679_827_920),
        (round(1.0), 33_231.040_511_583),
    ];
    for (size, truth) in rows {
        let asks = set_ask(&part, &[UP], size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), [17, 40, 25], "{size:?}");
        let (v, off) = volume_and_claim(&out, &part, &size, 1e-8);
        assert!(
            (v - truth).abs() <= off,
            "{size:?}: {v} against {truth}, {off:e}"
        );
    }
}

/// Row `TG89`, `PF2459`: the slope's edge with the cove's. The pin refuses the chamfer of 0.5
/// (`TrimLeaks`), the chamfer of 1 (`TooLarge`) and both rounds (pin ba1011fe0d, 12-08).
/// scx refuses the chamfer of 1, and builds the chamfer of 0.5 and the rounds of 0.5 and 1
/// (the rounds since the stepped turn takes rounds, row `PF2459`; the round of 1 since a blend
/// that takes away is not judged by its end face before it is built, row `PF9007`): each a
/// sound solid of 16 faces, 39 edges and 25 vertices. The chamfer takes below the part about what two
/// chamfers of 0.5 take (0.78 mm3). The round takes less than the chamfer of its size (its
/// arc lies outside the chamfer's chord on these convex edges) and more than the cove's
/// round alone. The round of 1 is checked against the integral of what a ball rolling along
/// the two edges cannot reach, computed apart from both kernels to 1e-6. The pin's refusal
/// there is its trim, not a limit of the geometry.
#[test]
fn the_slope_and_cove_edges_build_at_half_where_the_pin_refuses() {
    let part = part();
    let before = vol(&part);
    let asks = set_ask(&part, &[SLOPE, COVE], chamfer(0.5));
    let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
    sound(&out);
    assert_eq!(counts(&out), [16, 39, 25]);
    let chamfered = before - vol(&out);
    assert!((0.5..1.0).contains(&chamfered), "{chamfered}");
    let asks = set_ask(&part, &[SLOPE, COVE], round(0.5));
    let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
    sound(&out);
    assert_eq!(counts(&out), [16, 39, 25]);
    let rounded = before - vol(&out);
    let asks = set_ask(&part, &[COVE], round(0.5));
    let cove = before - vol(&with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body);
    assert!(
        cove < rounded && rounded < chamfered,
        "{cove} {rounded} {chamfered}"
    );
    let asks = set_ask(&part, &[SLOPE, COVE], round(1.0));
    let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
    sound(&out);
    assert_eq!(counts(&out), [16, 39, 25]);
    let (v, truth) = (vol(&out), 33_230.563_410);
    assert!((v - truth).abs() <= 2e-6, "{v} against {truth}");
    let asks = set_ask(&part, &[SLOPE, COVE], chamfer(1.0));
    let err = with_cx(|cx| blend(&part, &asks, cx)).unwrap_err();
    assert!(
        matches!(err.kind(), ErrorKind::Unsupported | ErrorKind::Refused),
        "{err:?}"
    );
}

/// Row `TG89`, `PF2326`: the cove's edge alone, which ends at the step where the cove is split.
/// The pin builds every size below (pin ba1011fe0d, probed 12-08 on this part) with 15 faces,
/// 36 edges and 23 vertices: one blend face, its rail on the cove running on over the split
/// to the slope's edge, the end cut on the slope. Its end is the pin's global merge, the
/// round cut by the faces round the vertex; the cut on the cove's upper face is the rail's
/// own curve run on (`Ctx::runs_on_rail`). scx gives the pin's volume within 1e-7.
#[test]
fn the_cove_edge_alone_runs_on_over_the_split_as_the_pin() {
    let part = part();
    // the size, the pin's volume
    let rows = [
        (chamfer(0.5), 33_231.605_007_934),
        (chamfer(1.0), 33_230.320_336_889),
        (round(0.5), 33_231.793_015_315),
        (round(1.0), 33_231.336_729_173),
    ];
    for (size, pin) in rows {
        let asks = set_ask(&part, &[COVE], size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), [15, 36, 23], "{size:?}");
        let v = vol(&out);
        assert!((v - pin).abs() <= 1e-7, "{size:?}: {v} against {pin}");
    }
}

/// Row `TG89`, `PF2326`: the edge above the slope with the cove's, where the cove is split.
/// The pin builds the chamfer and the round of 0.5 (pin ba1011fe0d, 12-08) as the two edges'
/// blends apart: its counts and volume are the sums of the two alone ([`the_up_edge_alone_is_the_pins_blend`],
/// [`the_cove_edge_alone_runs_on_over_the_split_as_the_pin`]). The chamfer's is the sum of the
/// up edge's held volume there and the cove's, whose faces meet at one angle, so that both laws
/// give the pin's 0.298538846; the pin's own sum is 33231.091107918.
#[test]
fn the_up_and_cove_edges_are_the_pins_blend() {
    let part = part();
    // the size, the pin's counts, the two alone's volume for the chamfer and the pin's for the round
    let rows = [
        (chamfer(0.5), [18, 44, 28], 33_231.089_221_932),
        (round(0.5), [18, 44, 28], 33_231.569_296_455),
    ];
    for (size, pin_counts, truth) in rows {
        let asks = set_ask(&part, &[UP, COVE], size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), pin_counts, "{size:?}");
        let (v, off) = volume_and_claim(&out, &part, &size, 1e-7);
        assert!(
            (v - truth).abs() <= off,
            "{size:?}: {v} against {truth}, {off:e}"
        );
    }
}

/// The meet (Boolean intersection) of the blends of `part`'s edges at `a` and at `b`, each
/// built alone by `size`: the truth for the two asked together where neither blend's round
/// lies on a face the other changes.
fn meet_of_alone(part: &Brep, a: [f64; 3], b: [f64; 3], size: &Size) -> Brep {
    let alone = |at: [f64; 3]| {
        let asks = set_ask(part, &[at], size.clone());
        with_cx(|cx| blend(part, &asks, cx)).unwrap().done.body
    };
    let (a, b) = (alone(a), alone(b));
    with_cx(|cx| {
        boolean_with(
            &a,
            &b,
            BooleanOp::Intersect,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
        .unwrap()
        .body
    })
}

/// Row `TG89`, `PF2326`: the chamfer and the round of 1 on the edge above the slope with the
/// cove's. The cove's end then takes the slope's whole edge (its cut crosses the edge past
/// its far vertex), where the up edge's blend ends: scx builds the up edge first, then the
/// cove's on what it left (`past_ends`), whose cut runs over the up blend's end face. Truth
/// is the meet of the two blends built alone (each checked above). scx gives a sound solid
/// of 18 faces, 44 edges and 28 vertices, its volume the meet's within 1e-7. What the chamfers
/// take together is what the two alone take (1.976496115, the held integral above, and the
/// cove's 1.583209891) less the little both take beside the vertex. The pin's own meet of its
/// two, by fixed offsets, has the same counts, 33228.371344786 and 1.7e-5 taken by both (pin
/// ba1011fe0d, 12-08); the pin's blend (21/50/31, 33228.371327797) keeps a sliver
/// of three faces round the slope edge's far vertex (docs/12 `tg89-sliver-at-far-vertex`).
/// The pin refuses the round (`Status(1001)`), and its Boolean of the two alone fails
/// (`LoopLeftOpen`).
#[test]
fn the_up_and_cove_edges_by_one_are_the_meet_of_the_two_alone() {
    let part = part();
    for size in [chamfer(1.0), round(1.0)] {
        let meet = meet_of_alone(&part, UP, COVE, &size);
        sound(&meet);
        let asks = set_ask(&part, &[UP, COVE], size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), [18, 44, 28], "{size:?}");
        let (v, truth) = (vol(&out), vol(&meet));
        assert!(
            (v - truth).abs() <= 1e-7,
            "{size:?}: {v} against the meet's {truth}"
        );
        if matches!(size, Size::Chamfer(_)) {
            let both = v - 33_228.343_840_774;
            assert!(
                (1.5e-5..2e-5).contains(&both),
                "{v}: {both:e} taken by both"
            );
        }
    }
}

/// Row `PF2402`: the slope's edge with the edge above it, one chain through the vertex where
/// the cove meets the wall. The pin builds every size below (pin ba1011fe0d, 12-08, this part
/// made there) with 16 faces, 38 edges and 24 vertices: its one spine through the chain
/// (`create_smooth_edge_sequence`) carries the slope's round on past the vertex to where its
/// rail leaves the cove (the Join's `RailXEdgeuse`). scx gives the pin's volume (within 1e-8)
/// and its counts: the cove's two faces hold one stored surface with one side out, so the
/// slope's round runs on over their split whole, its cove rail split at the crossing (row
/// `PF2402`, ruled 12-09, option (a)), where it was a roll-on piece, one face more. The
/// volumes are checked against the pin's and, where computed, the integral apart from both
/// kernels (the tests above), within what the kernel claims of the faces and edges it made:
/// the chamfer of 0.5 stands 1.08e-8 from the pin's and 1.74e-8 from the integral, between
/// the two.
#[test]
fn the_slope_and_up_edges_are_the_pins_blend() {
    let part = part();
    // the size, the pin's volume and the integral where there is one
    let whole = [16, 38, 24];
    let cut = |d| cut_at_the_cove(whole, false, d);
    let rows: [(Size, [usize; 3], &[f64]); 4] = [
        (
            round(0.5),
            whole,
            &[33_231.618_128_714_4, 33_231.618_128_734_9],
        ),
        (round(1.0), whole, &[33_230.798_149_784_99]),
        (chamfer(0.5), cut(0.5), &[33_231.198_897_75]),
        (chamfer(1.0), cut(1.0), &[33_229.101_572_09]),
    ];
    for (size, want, truths) in rows {
        let asks = set_ask(&part, &[SLOPE, UP], size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), want, "{size:?}");
        let (v, off) = if matches!(size, Size::Radius(_)) {
            let zone = out.resolution().zone().mm();
            (vol(&out), zone * super::roll_on::new_area(&part, &out))
        } else {
            vol_within_claim(&out, &part, TURN)
        };
        for truth in truths {
            assert!(
                (v - truth).abs() <= off,
                "{size:?}: {v} against {truth}, {off:e}"
            );
        }
    }
}

/// Row `PF2402`, the Join side (ruled 12-09, option (a)): where a run's rail crosses the
/// cove's split on its way to a vertex the chain meets (no free end), the round runs on over
/// the split whole and its rail is split at the crossing, the pin's shape (pin ba1011fe0d,
/// probed 12-09 on this part, `RailXEdgeuse`: a vertex on the split whose faces are the
/// cove's two and the one blend face, at the same height as here). The cove edge alone and
/// the four edges up the front, chamfered and rounded where both kernels build. The split
/// is trimmed back to the crossing's vertex; the vertex's two other edges are
/// the rail's, one on each cove face, both on the one face the blend made. The vertex lies
/// on the split's plane (`y = 29`) within its own recorded accuracy (the zone without one).
#[test]
fn a_rail_crossing_the_split_toward_a_join_is_split_there_on_one_blend_face() {
    let part = part();
    let old: Vec<FaceId> = part.faces().map(scx_brep::Face::id).collect();
    // the edges, the size, the crossing's height: the pin's, and on the four edges chamfered
    // where the held foot crosses `y = 29` (the pin's fixed offsets: 13.389184, 12.778369)
    let rows: [(&[[f64; 3]], Size, f64); 6] = [
        (&[COVE], chamfer(0.5), 13.5),
        (&[COVE], chamfer(1.0), 13.0),
        (&[COVE], round(0.5), 13.5),
        (&[COVE], round(1.0), 13.0),
        (&[DOWN, COVE, SLOPE, UP], chamfer(0.5), 13.297_389_23),
        (&[DOWN, COVE, SLOPE, UP], chamfer(1.0), 12.591_723_65),
    ];
    for (at, size, z) in rows {
        let asks = set_ask(&part, at, size.clone());
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        let shown = format!("{} edges {size:?}", at.len());
        let split: Vec<Edge<'_>> = out
            .edges()
            .filter(|e| e.fins().all(|f| on_cove(&out, f.face)))
            .collect();
        assert_eq!(
            split.len(),
            1,
            "{shown}: the split is trimmed back to the rail"
        );
        let v = *split[0]
            .ends()
            .iter()
            .min_by(|a, b| {
                let dz = |v: &VertexId| (out.vertex(*v).unwrap().point().z - z).abs();
                dz(a).total_cmp(&dz(b))
            })
            .unwrap();
        let vertex = out.vertex(v).unwrap();
        let p = vertex.point();
        assert!(
            (p.z - z).abs() <= 1e-6,
            "{shown}: {p:?} against the pin's z {z}"
        );
        let zone = out.resolution().zone().mm();
        let claim = vertex
            .accuracy()
            .map_or(zone, |r| r.acc.length().mm().max(zone));
        assert!(
            (p.y - 29.0).abs() <= claim,
            "{shown}: {p:?} off the split, {claim:e}"
        );
        let rails: Vec<Edge<'_>> = vertex
            .edges()
            .filter(|e| split.iter().all(|s| s.id() != e.id()))
            .collect();
        assert_eq!(rails.len(), 2, "{shown}");
        let mut blend_faces = Vec::new();
        let mut coves = Vec::new();
        for r in &rails {
            let faces: Vec<FaceId> = r.fins().map(|f| f.face).collect();
            assert_eq!(faces.len(), 2, "{shown}");
            coves.extend(faces.iter().copied().filter(|f| on_cove(&out, *f)));
            blend_faces.extend(faces.iter().copied().filter(|f| !old.contains(f)));
        }
        coves.sort();
        coves.dedup();
        blend_faces.dedup();
        assert_eq!(coves.len(), 2, "{shown}: one rail edge on each cove face");
        assert_eq!(blend_faces.len(), 1, "{shown}: both on the one blend face");
    }
}

/// Row `PF2459`: the four edges up the front rounded, which the pin builds with 18 faces, 43
/// edges and 27 vertices (pin ba1011fe0d, probed 12-09 on this part made there) as it builds
/// their chamfers. At the step the cove's round (a torus) and the slope's (a net) share no
/// support: the pin's `calc_rail_limited_fillet_pair` takes them as it takes the chamfers
/// ([`two_chamfers_that_share_no_support_meet_on_a_seam_and_a_cut_each`]), the slope's rail
/// run on over the cove's split to the torus, the seam the two share, and the torus cut by the
/// slope. They were refused (`ViaSetback`, `Turn(Mitre)`, `NotPlanar`). scx gives the pin's
/// counts and its volume within 1e-8.
#[test]
fn the_four_edges_up_the_front_rounded_are_the_pins_blend() {
    let part = part();
    // the radius, the pin's volume
    for (r, pin) in [(0.5, 33_230.470_663_329), (1.0, 33_226.229_875_689)] {
        let asks = set_ask(&part, &[DOWN, COVE, SLOPE, UP], round(r));
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        sound(&out);
        assert_eq!(counts(&out), [18, 43, 27], "{r}");
        let v = vol(&out);
        assert!((v - pin).abs() <= 1e-8, "{r}: {v} against {pin}");
    }
}
