// Written for solidcorex. Apache-2.0.
//! Overflows the pin refuses by their class before building them (rows `PF4427`, `PF4488`; the
//! pin's `choose_cliff_overflow`): under `Proofs::Sample`, a round off its face whose roll is not
//! built, judged by the pin's rules to overflow between the edge's ends
//! (`OffChainOverflowJudged`), is refused typed [`InsertError::NoRoom`] with the pin's
//! [`NoRoomWhy`], or [`InsertError::TooLarge`] where the overflowing edge's rails name a fit.
//! Under Prove the crease trim's answer stands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, NoRoomWhy, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// SolidCraft's `chamfer_curved_holder` holder (#2408): a 20 mm wide stadium bar from `y = 0`
/// to `y = 80`, 60 tall, its top cut by a cylinder of radius 60 along `x` through
/// `(-1, 70, 60)`, 22 long: the top that is left ends at `y = 10` on a straight edge.
fn holder() -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let segs = vec![
        Segment::line(q(0.0, 10.0), q(0.0, 70.0)),
        Segment::arc(q(10.0, 70.0), q(0.0, 70.0), q(20.0, 70.0), Sense::Reversed),
        Segment::line(q(20.0, 70.0), q(20.0, 10.0)),
        Segment::arc(q(10.0, 10.0), q(20.0, 10.0), q(0.0, 10.0), Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let bar = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(60.0)), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-1.0, 70.0, 60.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let tool = made::cylinder(&axis, mm(60.0), mm(22.0), &doc)
        .unwrap()
        .body;
    boolean(
        &bar,
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The pin's `create_pyramid(origin, 20, 10)`: base `[-10, 10]^2` at `z = 0`, apex
/// `(0, 0, 10)`, and its apex edge towards `(10, 10, 0)`.
fn pyramid() -> (Brep, EdgeId) {
    let c = [
        p(10.0, 10.0, 0.0),
        p(-10.0, 10.0, 0.0),
        p(-10.0, -10.0, 0.0),
        p(10.0, -10.0, 0.0),
        p(0.0, 0.0, 10.0),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let e = edge_at(&body, p(5.0, 5.0, 5.0));
    (body, e)
}

/// An L block (floor `y` 0..20, `z` 0..5; wall `y` 0..5, `z` 0..20; `x` 0..40) whose floor
/// is notched from `y = 8` to its front for `x` in 15..25, and its inside corner edge.
fn notched_l() -> (Brep, EdgeId) {
    let doc = Document::default();
    let q = Point2::new;
    let corners = [
        q(0.0, 0.0),
        q(20.0, 0.0),
        q(20.0, 5.0),
        q(5.0, 5.0),
        q(5.0, 20.0),
        q(0.0, 20.0),
    ];
    let segs: Vec<Segment> = (0..corners.len())
        .map(|i| Segment::line(corners[i], corners[(i + 1) % corners.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile in (y, z), swept along x
    let along_x = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let l = made::extrude(&region, &along_x, Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body;
    let at = Frame::new(
        p(15.0, 8.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let notch = scx_make::block(
        &at,
        [mm(10.0), mm(13.0), mm(7.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = boolean(
        &l,
        &notch,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let e = edge_at(&body, p(20.0, 5.0, 5.0));
    (body, e)
}

fn chamfered(body: &Brep, e: EdgeId, d: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let b = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|err| panic!("{d} {proofs:?}: {err}"))
        .done
        .body;
    let report = scx_check::check(&b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{d}: {report:?}");
    assert_eq!(report.class, scx_check::Class::Solid, "{d}");
    b
}

fn vol(b: &Brep) -> f64 {
    let rel = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), scx_num::budget::Budget::unlimited());
    scx_mass::volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn chamfer_with(body: &Brep, e: EdgeId, d: f64, proofs: Proofs) -> Result<(), InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|_| ())
}

/// The pin refuses the notched floor's inside chamfer past the notch as too large, naming
/// 2.99 (`TooLarge { size: 2.99, why: RailLeavesFace }` at 5 and 8), and builds it at 2 and 3.
/// Under Sample its rail off the floor across the notch, between the edge's ends, is judged an
/// overflow (`OffChainOverflowJudged`) and refused so. Under Prove the crease trim's answer
/// stands, and it builds a wrong body: the fill cut at the notch's back-wall plane over the
/// whole edge, not only across the notch (row PF4521), so Prove is not asserted here.
#[test]
fn a_notched_floor_refuses_its_inside_chamfer_too_large_under_sample() {
    let (body, e) = notched_l();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [2.0, 3.0] {
            assert!(chamfer_with(&body, e, d, proofs).is_ok(), "{d} {proofs:?}");
        }
    }
    for d in [5.0, 8.0] {
        match chamfer_with(&body, e, d, Proofs::Sample) {
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert_eq!(edge, e);
                assert!((fits - 2.99).abs() < 1e-9, "{fits}");
            }
            other => panic!("{d}: {other:?}"),
        }
    }
}

/// SolidCraft's `a_chamfer_that_uses_up_the_holder_top_is_refused`: a 30 mm chamfer of the
/// holder's top lip runs off the top between the edge's ends, at a vertex of more than three
/// edges; the pin refuses it `NoRoom` (`OverflowWithGlobalMerge`), and so does Sample. Under
/// Prove it stays the crease trim's refusal.
#[test]
fn the_holder_top_used_up_is_refused_with_no_room_under_sample() {
    let body = holder();
    let e = edge_at(&body, p(10.0, 10.0, 60.0));
    match chamfer_with(&body, e, 30.0, Proofs::Sample) {
        Err(InsertError::NoRoom {
            edge,
            why: NoRoomWhy::OverflowWithGlobalMerge { .. },
        }) => assert_eq!(edge, e),
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        chamfer_with(&body, e, 30.0, Proofs::Prove),
        Err(InsertError::Unrolled { .. })
    ));
}

/// The pin builds the square pyramid's apex chamfer at 15 (volume 1333.333 to 420.867): its
/// rails run off their triangles past the apex, across the side edges there, which the corner
/// trims. The judgement reads it so (no overflow between the ends): it is not refused
/// `NoRoom` in any mode, and the crease trim builds it, running on past the apex (row
/// PF4499; its volume is `apex_trim`'s).
#[test]
fn a_pyramid_apex_chamfer_past_its_faces_is_not_refused_no_room() {
    let (body, e) = pyramid();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(chamfer_with(&body, e, 2.0, proofs).is_ok());
        let got = chamfer_with(&body, e, 15.0, proofs);
        assert!(got.is_ok(), "{proofs:?}: {got:?}");
    }
}

/// What a blend judged by its rails under Sample takes is all on its own budget: at each limit below its work it
/// ends out of it, never as built or refused, and at its work it is the blend without a limit.
#[test]
fn an_apex_chamfer_judged_under_sample_ends_at_every_limit_below_its_work() {
    let (body, e) = pyramid();
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(15.0))),
        section: Section::Chord,
    }];
    let within = |limit: Option<u64>| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = limit.map_or(settings, |units| settings.with_budget(units));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(&body, &asks, &BlendOptions::default(), &mut cx);
        made.map(|made| {
            let Done { body, report, .. } = made.done;
            let faces: Vec<_> = body.faces().map(|f| (f.id(), f.surface())).collect();
            let edges: Vec<_> = body.edges().map(|e| (e.id(), e.shape())).collect();
            (format!("{faces:?} {edges:?}"), report.warnings, report.work)
        })
    };
    let whole = within(None).unwrap();
    let work = whole.2;
    for limit in (0..20).map(|k| work * k / 20).chain([work - 1]) {
        match within(Some(limit)) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}"),
            Ok(_) => panic!("built within {limit} of {work}"),
        }
    }
    assert_eq!(within(Some(work)).unwrap(), whole);
}

/// Row PF4521: under Prove the notched floor's inside chamfer past the notch was built
/// Full-clean but wrong: the fill kept behind the notch's back wall (`y = 8`) continued over
/// the whole edge, a step face along all of it. The pin's fill walls of a concave chamfer are
/// a face's rims only where its rail is nowhere on the face (`concave_blend_rims_of_face`);
/// here the rail runs off the floor across the notch and back, so the back wall is no fill
/// wall and the chamfer is not built (the pin: `TooLarge` 2.99). At 2 and 3, on the floor
/// all along, it builds the exact prism, `40 d^2 / 2` added to 6400.
#[test]
fn a_notched_floor_inside_chamfer_past_the_notch_is_not_cut_over_its_whole_length() {
    let (body, e) = notched_l();
    for d in [2.0, 3.0] {
        let b = chamfered(&body, e, d, Proofs::Prove);
        let want = 6400.0 + 20.0 * d * d;
        let got = vol(&b);
        assert!((got - want).abs() < 1e-6, "{d}: {got}, not {want}");
    }
    for d in [5.0, 8.0] {
        // the region's lip over the notch: refused naming the size, as the pin (row PF6362)
        let got = chamfer_with(&body, e, d, Proofs::Prove);
        assert!(
            matches!(
                got,
                Err(InsertError::TooLarge { fits, .. }) if (fits - 2.99).abs() < 1e-9
            ),
            "{d}: {got:?}"
        );
    }
}

/// SolidCraft's `blend_with-5d1a795292b9` part, simplified: a 100 x 100 x 8 plate pocketed
/// 80 x 80 down to `z = 2`, a boss r 22 standing on the pocket's floor up to `z = 4`, bored
/// r 10 through the plate, a hole r 3 through its margin at (45, 45), and the boss's top
/// outer rim (r 22 at `z = 4`).
fn boss_in_a_pocket() -> (Brep, EdgeId) {
    let doc = Document::default();
    let up = |o: Point3| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let solid = |b: &Brep, tool: &Brep, op: BooleanOp| {
        boolean(b, tool, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let block = |o: Point3, size: [f64; 3]| {
        scx_make::block(&up(o), size.map(mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let cylinder =
        |o: Point3, r: f64, h: f64| made::cylinder(&up(o), mm(r), mm(h), &doc).unwrap().body;
    let plate = block(p(-50.0, -50.0, 0.0), [100.0, 100.0, 8.0]);
    let pocketed = solid(
        &plate,
        &block(p(-40.0, -40.0, 2.0), [80.0, 80.0, 7.0]),
        BooleanOp::Subtract,
    );
    let bossed = solid(
        &pocketed,
        &cylinder(p(0.0, 0.0, 1.0), 22.0, 3.0),
        BooleanOp::Union,
    );
    let bored = solid(
        &bossed,
        &cylinder(p(0.0, 0.0, -1.0), 10.0, 10.0),
        BooleanOp::Subtract,
    );
    // a hole off the boss's axis, as the part's other holes (the analytic roll of a closed rim
    // takes no circle off its axis, `RollWhy::NotLine`)
    let body = solid(
        &bored,
        &cylinder(p(45.0, 45.0, -1.0), 3.0, 10.0),
        BooleanOp::Subtract,
    );
    let e = body
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            ((q.x * q.x + q.y * q.y).sqrt() - 22.0).abs() < 1e-6 && (q.z - 4.0).abs() < 1e-6
        })
        .expect("the boss's top rim")
        .id();
    (body, e)
}

fn round_with(
    body: &Brep,
    e: EdgeId,
    r: f64,
    proofs: Proofs,
    edge_overflow: EdgeOverflow,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blend_with(body, &asks, &opts, &mut cx).map(|b| b.done.body)
}

/// A round of the boss's top rim taller than the boss (r 4.378 over its 2 mm wall) has its rail
/// on the wall nowhere on the wall. The pin refuses it `TooLarge` (`RoundIntoMaterial`), as the
/// ball runs into the material below the pocket's floor. By the cliff-overflow rule of docs/12
/// `cliff-overflow-round-into-wall-refused` the round ends on that floor instead, as it does
/// without the hole off the boss's axis: `c = 22 - r` from the axis and `r - h` up the ball, it
/// takes `pi int (22^2 - (c + sqrt(r^2 - u^2))^2) du` over `u` from `r - h` to `r`. At 1.5 it
/// builds in every mode.
///
/// That is the round rolled past the foot ([`EdgeOverflow::RollPast`]). By default the foot, which
/// runs round with the whole rim, is kept (row `PF7858`, the owner's D134): the ball touches the
/// top `w = sqrt(2 r h - h^2)` in, and `t` down the round stands at `22 - w + s`,
/// `s^2 = 2 r t - t^2`, so it takes `pi int_0^h (22^2 - (22 - w + s)^2) dt`.
#[test]
fn a_boss_rim_round_taller_than_the_boss_ends_on_the_floor() {
    let (body, e) = boss_in_a_pocket();
    let (r, h): (f64, f64) = (4.378, 2.0);
    let a = 22.0 - (2.0 * r * h - h * h).sqrt();
    let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    let (once, twice) = (under(r) - under(r - h), r * h * h - h * h * h / 3.0);
    let takes = core::f64::consts::PI * ((484.0 - a * a) * h - 2.0 * a * once - twice);
    let c = 22.0 - r;
    let squares = r * r * h - (r * r * r - (r - h) * (r - h) * (r - h)) / 3.0;
    let past = core::f64::consts::PI * ((484.0 - c * c) * h - 2.0 * c * once - squares);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let kept = round_with(&body, e, r, proofs, EdgeOverflow::KeepEdges).unwrap();
        crate::sc::sound("kept", &kept);
        let took = crate::sc::vol(&body) - crate::sc::vol(&kept);
        assert!(
            (took - takes).abs() < 1e-6,
            "{proofs:?}: {took}, not {takes}"
        );
    }
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(
            round_with(&body, e, 1.5, proofs, EdgeOverflow::RollPast).is_ok(),
            "{proofs:?}"
        );
    }
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let rolled = round_with(&body, e, r, proofs, EdgeOverflow::RollPast).unwrap();
        crate::sc::sound("rolled past", &rolled);
        let took = crate::sc::vol(&body) - crate::sc::vol(&rolled);
        assert!((took - past).abs() < 1e-6, "{proofs:?}: {took}, not {past}");
    }
}
