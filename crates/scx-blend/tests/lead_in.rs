// Written for solidcorex. Apache-2.0.
//! Rounds with a lead-in ([`Fullness::LeadIn`]) asked by the circle they touch
//! ([`Size::Touches`]): one size between two faces, on whole bodies.
//!
//! The geometry, known without the kernel. Between two planes at an angle `a` a circle of radius `R`
//! touching both has its middle on the bisector, `R / sin(a/2) - R` from the edge. A lead-in `L`
//! passes through it and starts `(1 + 0.91 L) R cot(a/2)` from the edge on each plane.
//!
//! In a square corner the second-order section leaves out `area(L) R^2`, and that area's moment
//! about either leg is `moment(L) R^3`; both were worked out apart from this code, by quadrature of
//! the closed form in the plane. So a straight edge of length `h` loses `h area R^2`, and by Pappus
//! the rim of a bar of radius `B` loses `2 pi (B area R^2 - moment R^3)`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chain, InsertError, PlanError, ScaleGrid, SetbackError, Size,
    SizeError, Trace, TraceError, blend, blend_ends, blend_step, classify, g1_scale, least_setback,
    open_scale, plan, plan_across_seams, plan_under, setback_hole, setbacks, trace,
    trace_across_seams, trace_past,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Proofs, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, powi, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, LeadIn, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Span};

/// A lead-in's length, and the area and the moment its second-order section leaves out of a square
/// corner (the module's text).
const LEFT_OUT: [(f64, f64, f64); 3] = [
    (1.0, 0.233_181_799_949_913, 0.055_941_063_934_411_6),
    (0.5, 0.223_674_334_317, 0.051_727_398_688),
    (0.3, 0.220_487_441_498, 0.050_353_740_451),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn section(length: f64) -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::new(length).unwrap()),
    }
}

fn round(body: &Brep, edges: Vec<EdgeId>, size: Size, on: Section) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let ask = BlendAsk {
        edges,
        size,
        section: on,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&doc))
}

/// The body with `edges` rounded, checked.
fn sound(body: &Brep, edges: Vec<EdgeId>, touched: f64, length: f64) -> Brep {
    let got = round(body, edges, Size::Touches(mm(touched)), section(length))
        .unwrap_or_else(|e| panic!("lead-in {length} on a circle of {touched}: {e}"))
        .done
        .body;
    let doc = Document::default();
    let report = scx_check::check(&got, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{length} {touched}: {report:?}");
    got
}

fn volume_of(body: &Brep, share: f64) -> (f64, f64) {
    let v = volume(
        body,
        RelAccuracy::new(share).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// The edges whose middles `on` holds of.
fn edges_where(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => on(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn edge_through(body: &Brep, q: Point3) -> EdgeId {
    let found = edges_where(body, |p| (p - q).length() < 1e-9);
    let [e] = found[..] else {
        panic!("{} edges through {q:?}", found.len());
    };
    e
}

/// The block 40 x 30 x 20 with a corner at the origin.
fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [40.0, 30.0, 20.0].map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The prism 40 tall whose upright edge at the origin is the corner of `degrees` between a leg of
/// 30 along x and another of 30.
fn wedge(degrees: f64) -> Brep {
    let a = degrees.to_radians();
    let at = [
        Point2::new(0.0, 0.0),
        Point2::new(30.0, 0.0),
        Point2::new(30.0 * cos(a), 30.0 * sin(a)),
    ];
    prism(&at)
}

/// The step: a floor 30 wide at y = 20 up to a wall 40 high, 40 long along z.
fn step() -> Brep {
    let at = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 60.0],
        [30.0, 60.0],
        [30.0, 20.0],
        [0.0, 20.0],
    ];
    prism(&at.map(|[x, y]| Point2::new(x, y)))
}

/// The prism over the polygon `at`, from z = 0 to z = 40.
fn prism(at: &[Point2]) -> Brep {
    let doc = Document::default();
    let ends = at.iter().cycle().skip(1);
    let sides = at.iter().zip(ends).map(|(&a, &b)| Segment::line(a, b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body
}

/// On a prism's edge between two flat faces the round's edges lie where the lead-in's length says and
/// its section passes through the circle's middle, at each end of it, for angles from sharp to open.
#[test]
fn a_lead_in_on_a_flat_edge_starts_and_touches_where_it_says() {
    let touched = 1.5;
    for degrees in [60.0_f64, 75.0, 90.0, 120.0, 135.0, 150.0] {
        let half = 0.5 * degrees.to_radians();
        let body = wedge(degrees);
        let upright = edge_through(&body, Point3::new(0.0, 0.0, 20.0));
        for length in [0.2, 0.5, 1.0, 3.0] {
            let got = sound(&body, vec![upright], touched, length);
            assert_eq!(got.faces().count(), 6, "{degrees} {length}");
            let start = (1.0 + 0.91 * length) * touched * cos(half) / sin(half);
            let middle = touched / sin(half) - touched;
            for z in [0.0, 40.0] {
                for a in [0.0, 2.0 * half] {
                    let want = Point3::new(start * cos(a), start * sin(a), z);
                    let off = (got.vertices())
                        .map(|v| (v.point() - want).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(off < 1e-9, "{degrees} {length}: a start {off} off");
                }
                let want = Point3::new(middle * cos(half), middle * sin(half), z);
                let off = edges_off(&got, want);
                assert!(off < 1e-7, "{degrees} {length}: the middle {off} off");
            }
        }
    }
}

/// The least distance of `q` from the edges' curves, each read at the middle of its interval.
fn edges_off(body: &Brep, q: Point3) -> f64 {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((curve.point(interval.mid()) - q).length())
            }
            EdgeShape::Collapsed => None,
        })
        .fold(f64::INFINITY, f64::min)
}

/// A block's straight edge loses the section's area along its length, and the round is one more face
/// with an edge of its own at each end.
#[test]
fn a_lead_in_takes_its_area_off_a_blocks_edge() {
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    for (length, area, _) in LEFT_OUT {
        let got = sound(&block, vec![edge], 3.0, length);
        let count = [
            got.faces().count(),
            got.edges().count(),
            got.vertices().count(),
        ];
        assert_eq!(count, [7, 15, 10], "{length}");
        let (v, e) = volume_of(&got, 1e-11);
        let want = 24000.0 - 40.0 * 9.0 * area;
        assert!(
            (v - want).abs() <= 1e-9 * want + e,
            "{length}: {v} (error {e}) against {want}"
        );
    }
}

/// The rim of a round bar, all of it and half of it (between two flat ends through the axis), wherever
/// the wall's seam lies: on the kept half or off it, and at its ends.
#[test]
fn a_lead_in_on_a_curved_wall_is_the_same_wherever_the_seam_lies() {
    let (bar, tall, touched) = (12.0, 14.0, 2.0);
    let doc = Document::default();
    // both ways of crossing between the faces, each with the seam on the kept half and off it
    let (usual, short) = (LEFT_OUT[0], LEFT_OUT[1]);
    for (seam, (length, area, moment)) in [
        (0.0_f64, usual),
        (0.7, short),
        (1.6, usual),
        (2.9, short),
        (4.2, usual),
        (5.5, short),
    ] {
        let x = Vec3::new(cos(seam), sin(seam), 0.0);
        let whole = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let whole = made::cylinder(&whole, mm(bar), mm(tall), &doc)
            .unwrap()
            .body;
        let corner = Frame::new(Point3::new(-20.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let keep = made::block(&corner, [40.0, 20.0, 20.0].map(mm), &doc)
            .unwrap()
            .body;
        let mut plain = PlainCx::new();
        let half = boolean(&whole, &keep, BooleanOp::Intersect, &mut plain.cx(&doc))
            .unwrap()
            .body;
        for (body, turn) in [(&whole, TAU), (&half, PI)] {
            let rim = edges_where(body, |p| {
                (p.z - tall).abs() < 1e-9 && (hypot(p.x, p.y) - bar).abs() < 1e-9
            });
            assert!(!rim.is_empty());
            let got = sound(body, rim, touched, length);
            let (v, e) = volume_of(&got, 1e-9);
            let off = turn * (bar * area * powi(touched, 2) - moment * powi(touched, 3));
            let want = 0.5 * turn * bar * bar * tall - off;
            assert!(
                (v - want).abs() <= 1e-7 * want + e,
                "seam {seam}, {length}, {turn}: {v} (error {e}) against {want}"
            );
        }
    }
}

/// The circle touched is one way of asking: the round is the one of the ball whose feet its rails
/// are, to the bit, and that ball is the made face's own size.
#[test]
fn the_circle_touched_and_its_ball_ask_for_one_round() {
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    for length in [0.2, 1.0, 3.0] {
        let lead_in = LeadIn::new(length).unwrap();
        let ball = lead_in.ball(mm(2.0));
        let by_circle = round(&block, vec![edge], Size::Touches(mm(2.0)), section(length)).unwrap();
        let by_ball = round(&block, vec![edge], Size::Radius(ball), section(length)).unwrap();
        let text = |b: &Blended| scx_record::write_text(&b.done.body).unwrap();
        assert!(text(&by_circle) == text(&by_ball), "{length}");
        let made = by_circle.made.first().unwrap().blend().rolled().unwrap();
        assert_eq!(made.section(), section(length));
        assert_eq!(made.size(), &scx_surface::blend::Size::Constant(ball));
        assert!((lead_in.touched(ball).mm() - 2.0).abs() < 1e-14);
    }
}

/// A body with a lead-in is saved and read back, in both encodings, to the bit.
#[test]
fn a_body_with_a_lead_in_is_saved_and_read_back() {
    use scx_record::{Limits, decode, encode, read_text, write_text};
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    let doc = Document::default();
    for length in [0.2, 0.3, 1.0] {
        let body = sound(&block, vec![edge], 3.0, length);
        let (bytes, text) = (encode(&body).unwrap(), write_text(&body).unwrap());
        let of_bytes = decode(&bytes, &doc, Limits::default()).unwrap();
        let of_text = read_text(&text, &doc, Limits::default()).unwrap();
        assert!(encode(&of_text).unwrap() == bytes, "{length}");
        assert!(write_text(&of_bytes).unwrap() == text, "{length}");
    }
}

/// At the foot of a wall a lead-in fills its area, and one that would start past the end of the floor
/// is refused with the circle that fits, whose round starts at that end and builds.
#[test]
fn a_lead_in_too_large_is_refused_with_the_circle_that_fits() {
    let step = step();
    let foot = edge_through(&step, Point3::new(30.0, 20.0, 20.0));
    let (whole, _) = volume_of(&step, 1e-11);
    assert!((whole - 40.0 * 1200.0).abs() < 1e-6, "{whole}");
    for (length, area, _) in LEFT_OUT {
        let (v, e) = volume_of(&sound(&step, vec![foot], 3.0, length), 1e-11);
        let want = whole + 40.0 * 9.0 * area;
        assert!((v - want).abs() <= 1e-9 * want + e, "{length}: {v} {want}");

        let most = 30.0 / (1.0 + 0.91 * length);
        let ask = Size::Touches(mm(1.2 * most));
        let e = round(&step, vec![foot], ask, section(length)).unwrap_err();
        let InsertError::TooLarge { fits, .. } = e else {
            panic!("{length}: {e:?}");
        };
        assert!(
            (fits - most).abs() < 1e-6,
            "{length}: {fits} against {most}"
        );
        sound(&step, vec![foot], fits, length);
    }
}

/// What can't be asked is refused by name.
#[test]
fn a_circle_touched_is_asked_of_a_lead_in_only_and_above_zero() {
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    let equal_area = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let refused = |size: f64, on: Section| -> SizeError {
        let e = round(&block, vec![edge], Size::Touches(mm(size)), on).unwrap_err();
        let InsertError::Plan(PlanError::Read {
            cause: TraceError::Size { cause, .. },
            ..
        }) = e
        else {
            panic!("{e:?}");
        };
        cause
    };
    for on in [Section::Circle, Section::Chord, equal_area] {
        let e = refused(2.0, on);
        assert_eq!(e, SizeError::TouchesNeedsLeadIn { section: on });
        assert_eq!(e.name(), "size_touches_needs_lead_in");
    }
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(refused(size, section(1.0)).name(), "size_not_positive");
    }
}

/// An ask of no edge is refused as it is for any other size, alone and beside one that has an edge,
/// by every entry that reads the circle.
#[test]
fn a_circle_touched_on_no_edge_is_refused_by_name() {
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    let doc = Document::default();
    let opts = BlendOptions::default();
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: Size::Touches(mm(2.0)),
        section: section(1.0),
    };
    for (asks, nth) in [
        (vec![ask(vec![])], 0),
        (vec![ask(vec![edge]), ask(vec![])], 1),
    ] {
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let blends = [
            blend(&block, &asks, cx).map(drop),
            blend_step(&block, &asks, &opts, cx).map(drop),
        ];
        let (mut budget, stop, tol) = (Budget::unlimited(), Stop::new(), doc.resolution().zone());
        let plans = [
            plan(&block, &asks, tol, &mut budget, &stop),
            plan_under(&block, &asks, tol, &mut budget, &stop, Proofs::Prove.into()),
            plan_across_seams(&block, &asks, tol, &mut budget, &stop),
        ];
        let plans = plans.map(|r| r.map(drop).map_err(InsertError::Plan));
        for got in blends.into_iter().chain(plans) {
            let Err(InsertError::Plan(PlanError::NoEdges { ask })) = got else {
                panic!("{got:?}");
            };
            assert_eq!(ask, nth);
        }
        // it has no end, and those of the edge asked are read
        let ends = blend_ends(&block, &asks, &opts, cx).unwrap();
        assert_eq!(ends.len(), 2 * nth);
    }
}

/// What a corner of two and of three lead-ins is told to be does not hang on how their size is asked:
/// by the circle touched, or by its ball.
#[test]
fn a_corner_is_read_alike_by_the_circle_touched_and_by_its_ball() {
    let block = block();
    let at = Point3::new(40.0, 30.0, 20.0);
    let meet: Vec<EdgeId> = (block.edges())
        .filter(|e| {
            (e.ends().iter()).any(|&v| (block.vertex(v).unwrap().point() - at).length() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(meet.len(), 3);
    let (opts, stop) = (BlendOptions::default(), Stop::new());
    let tol = Document::default().resolution().approx();
    let grid = ScaleGrid::new(10, 12, 10).unwrap();
    for edges in [meet[..2].to_vec(), meet] {
        let asked = |size| {
            [BlendAsk {
                edges: edges.clone(),
                size,
                section: section(1.0),
            }]
        };
        let read = |asks: &[BlendAsk]| {
            let mut budget = Budget::unlimited();
            let plan = plan(&block, asks, tol, &mut budget, &stop).unwrap();
            let corner = (plan.corners().iter())
                .find(|c| (block.vertex(c.vertex()).unwrap().point() - at).length() < 1e-9)
                .unwrap();
            let sets = setbacks(&block, &plan, asks, corner, &opts, &mut budget, &stop);
            assert!(edges.len() < 3 || sets.is_ok(), "{sets:?}");
            (
                classify(&block, &plan, asks, corner, &opts),
                sets,
                least_setback(&block, &plan, asks, corner, &mut budget, &stop),
                setback_hole(&block, &plan, asks, corner, &opts, &mut budget, &stop),
                open_scale(&block, &plan, asks, corner, &opts, grid, &mut budget, &stop),
                g1_scale(&block, &plan, asks, corner, &opts, grid, &mut budget, &stop),
            )
        };
        let ball = LeadIn::new(1.0).unwrap().ball(mm(2.0));
        let (circle, ball) = (asked(Size::Touches(mm(2.0))), asked(Size::Radius(ball)));
        assert_eq!(read(&circle), read(&ball), "{} edges", edges.len());
    }
}

/// Beside a face that bends across the round a lead-in would miss its circle, and a large one would
/// add to the part: it is refused by name, whatever size it is asked by, on the face itself and on
/// its spline. The same edge takes the round of equal area.
#[test]
fn a_lead_in_beside_a_face_that_bends_across_it_is_refused_by_name() {
    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(12.0), mm(14.0), &doc)
        .unwrap()
        .body;
    // a flat along the bar, 6 from its axis
    let corner = Frame::new(Point3::new(-20.0, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&corner, [26.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    let mut plain = PlainCx::new();
    let flat = boolean(&bar, &keep, BooleanOp::Intersect, &mut plain.cx(&doc))
        .unwrap()
        .body;
    // the bar cut on a slant
    let up = Vec3::new(0.5, 0.0, 1.0);
    let slant = Frame::new(Point3::new(0.0, 0.0, 7.0), up, Vec3::new(1.0, 0.0, -0.5)).unwrap();
    let low = slant.to_world(Point3::new(-40.0, -40.0, 0.0));
    let slant = Frame::new(low, up, Vec3::new(1.0, 0.0, -0.5)).unwrap();
    let off = made::block(&slant, [80.0; 3].map(mm), &doc).unwrap().body;
    let slanted = boolean(&bar, &off, BooleanOp::Subtract, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let splines = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let ruling = Point3::new(6.0, 108.0_f64.sqrt(), 7.0);
    let along = |b: &Brep| edges_where(b, |p| (p - ruling).length() < 1e-6);
    let across = edges_where(&slanted, |p| (0.5 * p.x + p.z - 7.0).abs() < 1e-6);
    let ball = LeadIn::USUAL.ball(mm(0.5));
    for (body, edges) in [
        (&flat, along(&flat)),
        (&splines, along(&splines)),
        (&slanted, across),
    ] {
        assert!(!edges.is_empty());
        for size in [Size::Touches(mm(0.5)), Size::Radius(ball)] {
            let e = round(body, edges.clone(), size, section(1.0)).unwrap_err();
            let InsertError::Plan(PlanError::Read {
                cause: TraceError::Size { cause, .. },
                ..
            }) = e
            else {
                panic!("{e:?}");
            };
            assert_eq!(cause.name(), "size_lead_in_beside_bend");
        }
    }
    let equal_area = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    round(&flat, along(&flat), Size::Radius(ball), equal_area).unwrap();
}

/// A caller's own trace, by each of the three entries.
fn traces(body: &Brep, edge: EdgeId, size: &Size, on: Section) -> [Result<Trace, TraceError>; 3] {
    let chain = Chain::new(body, &[edge]).unwrap();
    let (tol, stop) = (body.resolution().approx(), Stop::new());
    let mut spent = [(); 3].map(|()| Budget::unlimited());
    let [a, b, c] = &mut spent;
    [
        trace(body, &chain, size, on, tol, a, &stop),
        trace_across_seams(body, &chain, size, on, tol, b, &stop),
        trace_past(body, &chain, size, on, tol, &[], c, &stop),
    ]
}

/// A trace asked for on its own reads the circle as the blend does: as its ball between flat faces;
/// refused beside a face that bends across it, by the circle and by the ball; and where the ball is
/// too large for its face, with the circle's sizes. On a bar of radius 11 the largest ball is one of
/// 11, whose circle is `11 / 1.91`.
#[test]
fn a_trace_on_its_own_reads_the_circle_as_the_blend_does() {
    let block = block();
    let edge = edge_through(&block, Point3::new(20.0, 30.0, 20.0));
    let ball = |circle: f64| Size::Radius(LeadIn::USUAL.ball(mm(circle)));
    let by_ball = traces(&block, edge, &ball(1.7), section(1.0));
    for (got, want) in traces(&block, edge, &Size::Touches(mm(1.7)), section(1.0))
        .into_iter()
        .zip(by_ball)
    {
        let (got, want) = (got.unwrap(), want.unwrap());
        let [run] = got.runs() else {
            panic!("{} runs", got.runs().len());
        };
        assert_eq!(run.blend().size(), want.runs()[0].blend().size());
        assert_eq!(run.rails(), want.runs()[0].rails());
    }

    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(11.0), mm(9.0), &doc)
        .unwrap()
        .body;
    let corner = Frame::new(Point3::new(-20.0, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&corner, [25.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    let flat = boolean(
        &bar,
        &keep,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let ruling = Point3::new(5.0, 96.0_f64.sqrt(), 4.5);
    let [edge] = edges_where(&flat, |p| (p - ruling).length() < 1e-6)[..] else {
        panic!("one edge along the flat");
    };
    for size in [Size::Touches(mm(0.4)), Size::Touches(mm(2.0)), ball(2.0)] {
        for got in traces(&flat, edge, &size, section(1.0)) {
            let cause = SizeError::LeadInBesideBend { edge };
            assert_eq!(got.map(drop), Err(TraceError::Size { edge, cause }));
        }
    }
    for got in traces(&flat, edge, &ball(2.0), Section::Circle) {
        got.unwrap();
    }
    for got in traces(&flat, edge, &Size::Touches(mm(7.0)), section(1.0)) {
        let Err(TraceError::TooTight {
            offset,
            fits,
            below,
            ..
        }) = got
        else {
            panic!("{:?}", got.map(drop));
        };
        assert!((offset - 7.0).abs() < 1e-12, "{offset}");
        for named in [Some(fits), below].into_iter().flatten() {
            assert!((named - 11.0 / 1.91).abs() < 1e-9, "{named}");
        }
    }
}

/// What reads the circles is paid before it is done: an edge asked many times over costs nothing
/// where nothing is granted, and no more than the first stretch where little is.
#[test]
fn reading_the_circles_is_paid_first() {
    let block = block();
    let meet = edges_where(&block, |p| {
        [p.x, p.y, p.z].iter().filter(|x| x.abs() < 1e-9).count() == 2
    });
    let tol = block.resolution().approx();
    let asks = |edges: Vec<EdgeId>| {
        [BlendAsk {
            edges,
            size: Size::Touches(mm(1.5)),
            section: section(1.0),
        }]
    };
    let once = asks(meet.clone());
    let many = asks(vec![meet[0]; 100_000]);
    let stop = Stop::new();
    let made = plan(&block, &once, tol, &mut Budget::unlimited(), &stop).unwrap();
    let corner = (made.corners().iter())
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let opts = BlendOptions::default();
    for grant in [0, 600] {
        let mut spent = [Budget::new(grant), Budget::new(grant)];
        let [a, b] = &mut spent;
        let got = plan(&block, &many, tol, a, &stop).map(drop);
        assert!(matches!(got, Err(PlanError::Exhausted(_))), "{got:?}");
        let got = setbacks(&block, &made, &many, corner, &opts, b, &stop);
        assert!(matches!(got, Err(SetbackError::Exhausted(_))), "{got:?}");
        for budget in spent {
            assert!(budget.used() <= 2 * grant + 1, "{}", budget.used());
        }
    }
    let halted = Stop::new();
    halted.set();
    let got = setbacks(
        &block,
        &made,
        &many,
        corner,
        &opts,
        &mut Budget::unlimited(),
        &halted,
    );
    assert!(matches!(got, Err(SetbackError::Stopped)), "{got:?}");
}

/// Flat faces and a bar's rim stored as splines are read as what they are.
#[test]
fn a_lead_in_on_splines_is_the_one_on_the_faces_they_are() {
    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(12.0), mm(14.0), &doc)
        .unwrap()
        .body;
    let (length, area, moment) = LEFT_OUT[0];
    let off = TAU * (12.0 * area - moment);
    for (body, on, whole, off) in [
        (block(), Point3::new(20.0, 30.0, 20.0), 24000.0, 40.0 * area),
        (bar, Point3::new(-12.0, 0.0, 14.0), 144.0 * PI * 14.0, off),
    ] {
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let edges = edges_where(&nets, |p| {
            (p.z - on.z).abs() < 1e-6 && (hypot(p.x, p.y) - hypot(on.x, on.y)).abs() < 1e-6
        });
        let (v, e) = volume_of(&sound(&nets, edges, 1.0, length), 1e-9);
        assert!(
            (v - (whole - off)).abs() <= 1e-6 * whole + e,
            "{v} (error {e}) against {}",
            whole - off
        );
    }
}

/// The top outline of a plate, rounded all round, ends each round in the mitre with the next. A
/// round's section stops short on the plane halving the corner, so along an outline of length `P`
/// the plate loses `area R^2 P - 2 moment R^3 (sum of cot(a/2))` over the outline's inside angles
/// `a`; a corner that turns inwards has its `cot(a/2)` below zero and loses more.
#[test]
fn a_lead_in_round_a_plates_top_meets_itself_in_mitres() {
    let touched = 2.0;
    let ring = |n: u32| -> Vec<Point2> {
        (0..n)
            .map(|i| TAU * f64::from(i) / f64::from(n))
            .map(|t| Point2::new(30.0 * cos(t), 30.0 * sin(t)))
            .collect()
    };
    let ell = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 15.0],
        [15.0, 15.0],
        [15.0, 40.0],
        [0.0, 40.0],
    ];
    let ell = ell.map(|[x, y]| Point2::new(x, y)).to_vec();
    let half = |n: f64| PI * (n - 2.0) / (2.0 * n);
    let cot = |a: f64| cos(a) / sin(a);
    let plates = [
        // the outline, its length, and its sum of cot(a/2)
        (ring(3), 90.0 * sin(PI / 3.0) * 2.0, 3.0 * cot(half(3.0))),
        (ring(6), 180.0, 6.0 * cot(half(6.0))),
        (ell, 160.0, 5.0 - 1.0),
    ];
    for ((outline, around, cots), (length, area, moment)) in plates.into_iter().zip(LEFT_OUT) {
        let body = prism(&outline);
        let (whole, _) = volume_of(&body, 1e-12);
        let top = edges_where(&body, |q| (q.z - 40.0).abs() < 1e-9);
        let sides = outline.len();
        assert_eq!(top.len(), sides);
        let got = sound(&body, top, touched, length);
        assert_eq!(got.faces().count(), 2 * sides + 2, "{length}");
        let (v, e) = volume_of(&got, 1e-10);
        let lost = area * powi(touched, 2) * around - 2.0 * moment * powi(touched, 3) * cots;
        let want = whole - lost;
        assert!(
            (v - want).abs() <= 1e-8 * want + e,
            "{sides} sides, {length}: {v} (error {e}) against {want}"
        );
    }
}

/// The cube of side `h` with a corner at the origin.
fn cube(h: f64) -> Brep {
    made::block(&Frame::WORLD, [mm(h); 3], &Document::default())
        .unwrap()
        .body
}

/// The rounds of three edges are set back twice their ball from the corner where each edge has room
/// for that at both ends. On a shorter edge each end takes half of it less a twentieth of the ball,
/// and never less than the 1.5 balls every other section is set back. All twelve edges of such a
/// cube build, short ones too.
#[test]
fn a_lead_in_corner_is_set_back_twice_its_ball_where_there_is_room() {
    let (touched, length) = (2.0, 1.0);
    let ball = 1.91 * touched;
    for (side, want) in [(3.05, 1.5), (3.3, 1.6), (3.7, 1.8), (4.1, 2.0), (9.0, 2.0)] {
        let h = side * ball;
        let body = cube(h);
        let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let even = Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        };
        for (size, on, want) in [
            (Size::Touches(mm(touched)), section(length), want),
            (Size::Radius(mm(ball)), section(length), want),
            (Size::Radius(mm(ball)), even, 1.5),
        ] {
            let asks = [BlendAsk {
                edges: all.clone(),
                size,
                section: on,
            }];
            let opts = BlendOptions::default();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let tol = body.resolution().approx();
            let planned = plan(&body, &asks, tol, &mut budget, &stop).unwrap();
            assert_eq!(planned.corners().len(), 8);
            for corner in planned.corners() {
                let set =
                    setbacks(&body, &planned, &asks, corner, &opts, &mut budget, &stop).unwrap();
                assert_eq!(set.len(), 3);
                for s in set {
                    let got = s.chosen.mm() / ball;
                    assert!((got - want).abs() < 1e-9, "{side}: {got} against {want}");
                }
            }
        }
        sound(&body, all, touched, length);
    }
}

/// Three rounds meet at a corner whose two walls stand at 72, 75 or 78 degrees, at any length of
/// lead-in. Set back 1.5 balls, most of these had no fill whose nets keep from turning back.
#[test]
fn a_lead_in_corner_between_walls_under_a_right_angle_is_filled() {
    for degrees in [72.0, 75.0, 78.0] {
        let body = wedge(degrees);
        let a = f64::to_radians(degrees);
        let at = [
            Point3::new(15.0, 0.0, 40.0),
            Point3::new(15.0 * cos(a), 15.0 * sin(a), 40.0),
            Point3::new(0.0, 0.0, 20.0),
        ];
        let edges = at.map(|q| edge_through(&body, q)).to_vec();
        for length in [0.2, 0.5, 0.7, 1.0, 3.0] {
            sound(&body, edges.clone(), 1.0, length);
        }
    }
}
