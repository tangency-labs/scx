// Written for solidcorex. Apache-2.0.
use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_curve::Line2;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Offset, Plane, Procedural};
use scx_testkit::bodies::joined_block;

use super::*;

/// Knots of the joint: flat on `0.25..0.35` with the third to fifth coefficients 0.
const KNOTS: [f64; 10] = [0.0, 0.0, 0.0, 0.2, 0.25, 0.35, 0.4, 1.0, 1.0, 1.0];

/// The block whose top runs on past a joint 1 from its edge, and that edge.
fn joined(fall: &[f64; 7]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let (draft, [edge, _]) = joined_block(1.0, &KNOTS, fall, &doc).unwrap();
    let made = draft.finish(&doc);
    (made.map_err(|u| u.cause).unwrap().0, edge)
}

fn ball(e: EdgeId, r: f64) -> BlendAsk {
    let size = Size::Radius(Length::from_mm(r));
    BlendAsk {
        edges: vec![e],
        size,
        section: Section::Chord,
    }
}

/// What is read of `asks`, and the units it took; the stop is set after `halt` of them.
fn reading(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    [grant, halt]: [u64; 2],
) -> (Result<Option<Read>, InsertError>, u64) {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(grant);
    let mut reader = Reader::new(body, &mut budget, &cx);
    reader.halt = halt;
    let read = reader.asks(asks);
    (read, budget.used())
}

const FREE: [u64; 2] = [u64::MAX; 2];

/// A ball of 2 stands 2 back, past the joint 1 back. The joint folds by 45 degrees at a tenth, at the
/// middle and at nine tenths of its length either way; on a tenth of it between those the faces run
/// straight on, and the ball rolls on there. Prove keeps the ball; Sample does not see it, and says what
/// it rests on. With the fold all along the joint both read the distance, and owe nothing.
#[test]
fn a_joint_smooth_on_a_stretch_keeps_the_ball() {
    for (fall, proved) in [
        ([1.0; 7], true),
        ([1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0], false),
    ] {
        let (body, e) = joined(&fall);
        let prove = reading(&body, &[ball(e, 2.0)], Proofs::Prove, FREE)
            .0
            .unwrap();
        assert_eq!(prove.is_some(), proved, "{fall:?}");
        let sample = reading(&body, &[ball(e, 2.0)], Proofs::Sample, FREE)
            .0
            .unwrap();
        let sample = sample.unwrap();
        assert_eq!(sample.sampled.is_empty(), proved, "{fall:?}");
        for read in prove.iter().chain([&sample]) {
            assert!((read.sizes[&e][1] - 2.0).abs() < 1e-9);
        }
        // nearer than the joint the foot stays on the flat top, whatever the joint is
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let short = reading(&body, &[ball(e, 0.9)], proofs, FREE).0.unwrap();
            assert!(short.unwrap().sampled.is_empty(), "{fall:?}");
        }
    }
}

/// Whether a stop ended what gave `got`: one set in the last step of it finds it done.
fn stopped<R>(got: &Result<R, InsertError>, used: u64, all: u64) -> bool {
    matches!(got, Err(InsertError::Stopped)) || got.is_ok() && used == all
}

/// Each step of the reading is paid for before it is done, and the stop is asked at each.
#[test]
fn a_short_grant_and_a_stop_end_the_reading_of_a_long_joint() {
    // a joint of 400 spans, folded all along
    let spans = 400;
    let mut knots = vec![0.0, 0.0];
    knots.extend((0..=spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0, 1.0]);
    let doc = Document::default();
    let fall = vec![1.0; knots.len() - 3];
    let (draft, [e, _]) = joined_block(1.0, &knots, &fall, &doc).unwrap();
    let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let asks = [ball(e, 2.0)];
    let (whole, all) = reading(&body, &asks, Proofs::Prove, FREE);
    assert!(whole.unwrap().is_some());
    assert!(all > 2 * u64::try_from(spans).unwrap(), "{all}");
    for part in (0..all).step_by(7) {
        let (short, _) = reading(&body, &asks, Proofs::Prove, [part, u64::MAX]);
        let spent = matches!(short, Err(InsertError::Exhausted(_)));
        assert!(spent, "{part} of {all}");
        // no more than one step past the place it is set at
        let (halted, used) = reading(&body, &asks, Proofs::Prove, [u64::MAX, part]);
        assert!(stopped(&halted, used, all), "{part}");
        assert!(used <= part + 80, "{used} past {part}");
    }
}

/// `read` with a reader of `body` that may take `grant` units and is stopped after `halt`, and what it took.
fn with<R>(
    body: &Brep,
    [grant, halt]: [u64; 2],
    read: impl FnOnce(&mut Reader<'_>) -> R,
) -> (R, u64) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(grant);
    let mut reader = Reader::new(body, &mut budget, &cx);
    reader.halt = halt;
    let got = read(&mut reader);
    (got, budget.used())
}

/// Every grant short of `all` ends `read`, and a stop set at any place of it does within `step` units.
fn ends_short(
    body: &Brep,
    (all, step): (u64, u64),
    read: impl Fn(&mut Reader<'_>) -> Result<bool, InsertError>,
) {
    for part in (0..all).step_by(11).chain([all - 1]) {
        let (short, _) = with(body, [part, u64::MAX], &read);
        let spent = matches!(short, Err(InsertError::Exhausted(_)));
        assert!(spent, "{part} of {all}");
        let (halted, used) = with(body, [u64::MAX, part], &read);
        assert!(stopped(&halted, used, all), "{part}");
        assert!(used <= part + step, "{used} past {part}");
    }
}

/// The knots of 400 even spans.
fn long_knots() -> Vec<f64> {
    let mut knots = vec![0.0, 0.0];
    knots.extend((0..=400).map(|i| f64::from(i) / 400.0));
    knots.extend([1.0, 1.0]);
    knots
}

/// Two nets stored apart are compared once for a pair of faces, each part paid for before it is read, and
/// so is a pair that differs in its last row alone. A net the two share is not read.
#[test]
fn two_long_nets_are_compared_once_and_paid_for() {
    let doc = Document::default();
    let (knots, even) = (long_knots(), vec![1.0; 402]);
    let block = |fall: &[f64]| {
        let (draft, _) = joined_block(1.0, &knots, fall, &doc).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let mut other = even.clone();
    other[401] = 1.5;
    for (second, alike) in [(&even, true), (&other, false)] {
        let mut two = block(&even).into_draft();
        two.append(&block(second)).unwrap();
        let body = two.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let nets = body.faces().filter(|f| f.surface().net().is_some());
        let nets: Vec<FaceId> = nets.map(Face::id).collect();
        let [f, g] = nets[..] else {
            panic!("{nets:?}");
        };
        let ((once, again), all) = with(&body, FREE, |r| {
            let once = (r.one_surface(f, g).unwrap(), r.budget.used());
            let again = (r.one_surface(g, f).unwrap(), r.budget.used());
            (once, again)
        });
        assert_eq!((once.0, again.0), (alike, alike));
        // the 402 rows of three points of either
        assert!(once.1 >= 2 * 402 * 9 / 16, "{}", once.1);
        assert_eq!(again.1, once.1, "read again");
        ends_short(&body, (all, 64), |r| r.one_surface(f, g));
        let (own, none) = with(&body, FREE, |r| r.one_surface(f, f).unwrap());
        assert_eq!((own, none), (true, 0), "a shared net");
    }
}

/// Beside an offset a pcurve's poles are read once for all the pieces of the joint, and paid for. A short
/// one costs what it did.
#[test]
fn the_poles_of_a_long_trim_on_an_offset_are_read_once() {
    let body = joined(&[1.0; 7]).0;
    let patch = body.faces().find_map(|f| {
        let s = f.surface();
        s.net().is_some().then(|| s.clone())
    });
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 4.0).unwrap();
    let (mut free, never) = (Budget::unlimited(), Stop::new());
    let away = Length::from_mm(0.1);
    let offset = Offset::new(patch.unwrap(), away, over, 1e-3, &mut free, &never).unwrap();
    let offset = Surface::Procedural(Arc::new(Procedural::new(offset).unwrap()));
    let top = Surface::Plane(Plane::new(Frame::WORLD));
    let along = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
    for (spans, poles) in [(4, 0), (4000, 2 * 4001 / 16)] {
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(|i| f64::from(i) / f64::from(spans)));
        knots.push(1.0);
        let at = (0..=spans).map(|i| [f64::from(i) / f64::from(spans), 0.0]);
        let trim = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), at.collect(), None);
        let trim = Curve2::Nurbs(Arc::new(trim.unwrap()));
        let sides = || Sides::on([(&top, &along), (&offset, &trim)]);
        let first = [0.2, 0.2 + 1e-4];
        let ((), both) = with(&body, FREE, |r| {
            let sides = sides();
            assert!(r.sharp(Some(&sides), first).unwrap(), "{spans}");
            let once = r.budget.used();
            assert!(once >= poles && once <= poles + 24, "{spans}: {once}");
            assert!(r.sharp(Some(&sides), [0.7, 0.7 + 1e-4]).unwrap());
            assert!(r.budget.used() <= once + 24, "{spans}: read again");
        });
        assert!(both <= poles + 48);
        let (_, all) = with(&body, FREE, |r| r.sharp(Some(&sides()), first).unwrap());
        ends_short(&body, (all, 40), |r| r.sharp(Some(&sides()), first));
    }
}

/// A face's edges that are away are told by their place alone, whatever lies beyond them: of a long joint
/// a foot does not come near nothing is read but the curve, and nothing of the nets that meet in it.
#[test]
fn a_joint_that_is_away_is_not_read() {
    let doc = Document::default();
    let short = joined(&[1.0; 7]);
    let (draft, [e, _]) = joined_block(1.0, &long_knots(), &[1.0; 402], &doc).unwrap();
    let long = (draft.finish(&doc).map_err(|u| u.cause).unwrap().0, e);
    let of = |(body, e): &(Brep, EdgeId)| {
        let (got, used) = reading(body, &[ball(*e, 0.9)], Proofs::Prove, FREE);
        assert!(got.unwrap().is_some());
        used
    };
    let (small, all) = (of(&short), of(&long));
    // the box of an edge and of its sides
    assert!(small < 120, "{small}");
    // the poles once and the spans once or twice, for the joint
    assert!(all < small + 1200, "{all} for {small}");
}

/// The arc of radius 10 from 0 to 300 degrees as four rational pieces, three quadrants and 30 degrees,
/// that end at `at`.
fn three_hundred(at: [f64; 3]) -> Curve {
    let place = |deg: f64, r: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        [r * c, r * s, 0.0]
    };
    let (mut poles, mut weights) = (vec![place(0.0, 10.0)], vec![1.0]);
    for [a, b] in [[0.0, 90.0], [90.0, 180.0], [180.0, 270.0], [270.0, 300.0]] {
        let w = fmath::cos((0.5_f64 * (b - a)).to_radians());
        poles.extend([place(0.5 * (a + b), 10.0 / w), place(b, 10.0)]);
        weights.extend([w, 1.0]);
    }
    let [a, b, c] = at;
    let knots = vec![0.0, 0.0, 0.0, a, a, b, b, c, c, 1.0, 1.0, 1.0];
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, poles, Some(weights)).unwrap(),
    ))
}

/// How far round a rim runs does not hang on how fast its parameter goes: three quadrants in the first
/// 3 hundredths of it and the last 30 degrees in the rest are the arc of 300 degrees as four even pieces
/// are. Sixteen equal steps told it for 60 the other way round, and an edge half way round for one past
/// its ends.
#[test]
fn an_open_rim_runs_its_own_angle_whatever_its_parameter() {
    let body = joined(&[1.0; 7]).0;
    let (doc, settings) = (Document::default(), Settings::new());
    for at in [[0.25, 0.5, 0.75], [0.01, 0.02, 0.03], [0.97, 0.98, 0.99]] {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        let mut reader = Reader::new(&body, &mut budget, &cx);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        let (top, rod) = (
            Surface::Plane(Plane::new(Frame::WORLD)),
            Surface::Cylinder(rod),
        );
        let rim = Beside::new(&three_hundred(at), &over, &top, &rod, false, &mut reader);
        let rim = rim.unwrap().unwrap();
        let Beside::Rim { half, .. } = &rim else {
            panic!("{at:?}: not a rim");
        };
        assert!((half.unwrap().to_degrees() - 150.0).abs() < 1e-9, "{at:?}");
        // a short edge across the rim's plane, half a millimetre inside it
        for (deg, near) in [
            (10.0_f64, true),
            (150.0, true),
            (290.0, true),
            (330.0, false),
        ] {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            let from = Point3::new(9.5 * c, 9.5 * s, -0.1);
            let edge = Curve::Line(scx_curve::Line::new(from, Vec3::Z * 0.2).unwrap());
            let open = reader.open(&edge, &over, &rim, 1.0, None).unwrap();
            assert_eq!(open, near, "{at:?}, at {deg}");
        }
    }
}

/// A lead-in on a circle of 2 is planned as its ball of 3.82. A refusal names the circle again,
/// whatever it is of, and a size it can't name stays unnamed.
#[test]
fn a_refusal_of_a_lead_in_names_the_circle_touched() {
    use scx_surface::blend::{Fullness, LeadIn, SmoothOrder};

    let (edge, face) = (EdgeId::from_raw(1), FaceId::from_raw(2));
    let lead_in = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::new(1.0).unwrap()),
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Touches(Length::from_mm(2.0)),
        section: lead_in,
    };
    let read = crate::touching::read(&[ask], &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    let near = |got: f64, want: f64| assert!((got - want).abs() < 1e-12, "{got} {want}");
    let traced = |cause: TraceError| match read.plan_refused(PlanError::Trace { ask: 0, cause }) {
        PlanError::Trace { cause, .. } => cause,
        e => panic!("{e:?}"),
    };

    for (ball, circle) in [(Some(1.91), Some(1.0)), (None, None)] {
        let TraceError::BallFolds { radius, fits, .. } = traced(TraceError::BallFolds {
            edge,
            radius: 3.82,
            fits: ball,
        }) else {
            panic!("another refusal");
        };
        near(radius, 2.0);
        assert_eq!(fits.is_some(), circle.is_some());
        near(fits.unwrap_or(0.0), circle.unwrap_or(0.0));

        let TraceError::RollsPastEnd { fits, .. } = traced(TraceError::RollsPastEnd {
            edge,
            at: Point3::new(0.0, 0.0, 0.0),
            fits: ball,
        }) else {
            panic!("another refusal");
        };
        assert_eq!(fits.is_some(), circle.is_some());
        near(fits.unwrap_or(0.0), circle.unwrap_or(0.0));
    }
    for (ball, circle) in [(1.91, 1.0), (0.0, 0.0)] {
        let TraceError::OffsetCollapses { fits, .. } = traced(TraceError::OffsetCollapses {
            edge,
            face,
            fits: ball,
        }) else {
            panic!("another refusal");
        };
        near(fits, circle);
        let InsertError::Geom {
            cause: GeomError::Grazes { gap, fits, .. },
            ..
        } = read.refused(InsertError::Geom {
            chain: 0,
            cause: GeomError::Grazes {
                edge,
                face,
                gap: 0.25,
                fits: ball,
            },
        })
        else {
            panic!("another refusal");
        };
        near(gap, 0.25);
        near(fits, circle);
    }
}

/// The size that stays on a wall, and the larger one that builds too, are told as the circle asked and not
/// as its ball.
#[test]
fn the_size_beside_an_opening_is_told_as_asked() {
    use scx_surface::blend::{Fullness, LeadIn, SmoothOrder};

    let edge = EdgeId::from_raw(1);
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Touches(Length::from_mm(2.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::LeadIn(LeadIn::new(1.0).unwrap()),
        },
    }];
    let read = crate::touching::read(&asks, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    let Size::Radius(ball) = read.asks[0].size else {
        panic!("another size");
    };
    let (half, wall) = (ball.mm() / 2.0, FaceId::from_raw(2));
    let InsertError::BesideOpening {
        why: crate::BesideWhy::WallEnds { fits },
        ..
    } = read.refused(InsertError::BesideOpening {
        edge,
        wall,
        why: crate::BesideWhy::WallEnds {
            fits: Length::from_mm(half),
        },
    })
    else {
        panic!("another refusal");
    };
    assert!((fits.mm() - 1.0).abs() < 1e-12, "{fits:?}");
    let InsertError::TooLarge {
        site: Some(site), ..
    } = read.refused(InsertError::TooLarge {
        edge,
        fits: half,
        site: Some(crate::FitSite {
            face: wall,
            at: None,
            from: Some(ball.mm()),
        }),
    })
    else {
        panic!("another refusal");
    };
    assert!((site.from.unwrap() - 2.0).abs() < 1e-12, "{site:?}");
}

/// Among unlike asks a round that rolls past its edge's end names the circle by its own ask's ratio,
/// an edge asked by its radius keeps its size, and an edge of no ask, whose ratio can't be told,
/// names no size: not 0.
#[test]
fn a_roll_past_an_end_names_no_size_where_the_ratio_is_not_told() {
    use scx_surface::blend::{Fullness, LeadIn, SmoothOrder};

    let edge = EdgeId::from_raw;
    let lead_in = |length: f64| Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::new(length).unwrap()),
    };
    let ask = |e: EdgeId, size: Size, section: Section| BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    // balls of 1.91 and 1.728 times their circles
    let asks = [
        ask(edge(1), Size::Touches(Length::from_mm(2.0)), lead_in(1.0)),
        ask(edge(2), Size::Touches(Length::from_mm(3.0)), lead_in(0.8)),
        ask(edge(3), Size::Radius(Length::from_mm(4.0)), Section::Circle),
    ];
    let read = crate::touching::read(&asks, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    let named = |edge: EdgeId, fits: Option<f64>| {
        let at = Point3::new(0.0, 0.0, 0.0);
        match read.trace_refused(TraceError::RollsPastEnd { edge, at, fits }) {
            TraceError::RollsPastEnd { fits, .. } => fits,
            e => panic!("{e:?}"),
        }
    };
    for (e, want) in [(1, 1.0), (2, 1.91 / 1.728), (3, 1.91)] {
        let got = named(edge(e), Some(1.91)).unwrap();
        assert!((got - want).abs() < 1e-12, "{e}: {got} {want}");
    }
    assert_eq!(named(edge(4), Some(1.91)), None);
    for e in 1..=4 {
        assert_eq!(named(edge(e), None), None);
    }
}
