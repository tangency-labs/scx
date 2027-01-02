// Written for solidcorex. Apache-2.0.
//! The routes of a corner with Gⁿ rounds (PF1005) and their refusal at a turn (row `BL14c`,
//! PF1969).
//! Truth is closed form: a plane's normal curvature is zero, so a G2 section meets it with
//! zero curvature at its foot; the refusals are the pin's `classify_setback`, decided from the
//! asks and the faces before any work.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, NetError, NetFit, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::{
    CornerFill, CurvedFillWhy, FillError, FillMade, TooShortWhy, Work, arc_bezier, ball_jets,
    corner_fill, curved_graph, off_at_scale, pieces_hold, round_jets, spring_off_face,
};
use crate::corner::curved::{curved_setbacks, distance, gradient};
use crate::corner::quadric_ball::Quadric;
use crate::setback::{scaled_options, setback_hole};
use crate::{BlendAsk, BlendOptions, Corner, Plan, Size, plan};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

const G3: Section = Section::Smooth {
    order: SmoothOrder::G3,
    fullness: Fullness::EqualArea,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running into a quarter cylinder about `(10, 5)`, closed by two lines,
/// 4 high: the corner at `(15, 5, 4)` has the cylinder face beside two of its rounds.
fn line_and_arc() -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// Each edge nearest `at` asked with its size and section, and the plan.
fn asked(
    body: &Brep,
    at: &[Point3],
    sizes: &[Size],
    sections: &[Section],
) -> (Vec<BlendAsk>, Plan) {
    let asks: Vec<BlendAsk> = at
        .iter()
        .zip(sizes)
        .zip(sections)
        .map(|((q, size), section)| BlendAsk {
            edges: vec![edge_at(body, *q)],
            size: size.clone(),
            section: *section,
        })
        .collect();
    let doc = Document::default();
    let plan = plan(
        body,
        &asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (asks, plan)
}

fn corner_at<'a>(body: &Brep, plan: &'a Plan, v: Point3) -> &'a Corner {
    plan.corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|x| (x.point() - v).length() < 1e-6)
        })
        .unwrap()
}

fn radii(r: &[f64]) -> Vec<Size> {
    r.iter().map(|&r| Size::Radius(mm(r))).collect()
}

/// The block's top edges at `(10, 10, 10)`, along x and y: a turn across the upright edge.
const TURN: [Point3; 2] = [Point3::new(5.0, 10.0, 10.0), Point3::new(10.0, 5.0, 10.0)];

/// The block's three edges at `(10, 10, 10)`.
const CORNER: [Point3; 3] = [
    Point3::new(5.0, 10.0, 10.0),
    Point3::new(10.0, 5.0, 10.0),
    Point3::new(10.0, 10.0, 5.0),
];

/// [`corner_fill`] at `v` under `opts`, and the budget it used.
fn routed(
    body: &Brep,
    asks: &[BlendAsk],
    plan: &Plan,
    v: Point3,
    opts: &BlendOptions,
) -> (Result<CornerFill, FillError>, u64) {
    let mut budget = Budget::unlimited();
    let made = corner_fill(
        body,
        plan,
        asks,
        corner_at(body, plan, v),
        opts,
        &mut budget,
        &Stop::new(),
    );
    (made, budget.used())
}

/// `asks` in a request of 512: from there on each look through the asks is a unit of work, so that
/// placing a corner's setbacks is paid.
fn among_many(mut asks: Vec<BlendAsk>) -> Vec<BlendAsk> {
    asks.resize(
        512,
        BlendAsk {
            edges: Vec::new(),
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        },
    );
    asks
}

/// [`corner_fill`] at `v` on `limit` units, and the units it used.
fn routed_within(
    (body, asks, plan): (&Brep, &[BlendAsk], &Plan),
    v: Point3,
    opts: &BlendOptions,
    limit: u64,
) -> (Result<CornerFill, FillError>, u64) {
    let (mut budget, corner) = (Budget::new(limit), corner_at(body, plan, v));
    let made = corner_fill(body, plan, asks, corner, opts, &mut budget, &Stop::new());
    (made, budget.used())
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(s) => (**s).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

/// G2 rounds 1 and 2 turning at a sharp edge are refused before any work, naming the first
/// round (PF1969): the only patch that takes the hole is tangent only, so its seams would be
/// G1 under a G2 ask (it was built, with a curvature jump at a seam), and the pin builds no
/// Setback there (`classify_setback` takes only corners whose every edge is blended).
#[test]
fn g2_rounds_at_a_turn_are_refused_before_any_work() {
    let body = block();
    let (asks, plan) = asked(&body, &TURN, &radii(&[1.0, 2.0]), &[G2, G2]);
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(10.0, 10.0, 10.0),
        &BlendOptions::default(),
    );
    let Err(FillError::TangentOnly { edge }) = made else {
        panic!("not refused: {made:?}");
    };
    assert!(asks.iter().any(|a| a.edges.contains(&edge)), "{edge:?}");
    assert_eq!(used, 0);
}

/// A Gⁿ round under a fit other than exact is refused before any work: a bound proves a
/// position, not an order of contact (62 F16).
#[test]
fn a_gn_round_under_a_reduced_fit_is_refused_before_any_work() {
    let body = block();
    let (asks, plan) = asked(&body, &TURN, &radii(&[1.0, 2.0]), &[G2, G2]);
    let opts = BlendOptions {
        fit: NetFit::Reduce { bound: 1e-3 },
        ..BlendOptions::default()
    };
    let (made, used) = routed(&body, &asks, &plan, p(10.0, 10.0, 10.0), &opts);
    let Err(FillError::Net { cause, .. }) = made else {
        panic!("not refused: {made:?}");
    };
    assert!(matches!(cause, NetError::ContactNeedsExact { .. }));
    assert_eq!(used, 0);
}

/// G2 rounds beside a cylinder face: the pin sets back only circular rounds there
/// (`classify_setback`, smlib#85), so the corner is refused, naming that face, before any
/// work (PF1005; it was a G1 fill under a continuity option that never built). The pin's
/// answers on a half-cylinder block's G2 corner (probe, 12-04: refused `NotFound` with no
/// setback asked, `Unsupported` with one) are recorded by the corpus case
/// `fillets/cov-fillet-g2-corner-beside-a-cylinder#3` (`blend_setback_open`, pin refused,
/// `fillets_pin.txt`), which the difftest suite replays in CI.
#[test]
fn gn_rounds_beside_a_cylinder_are_refused_before_any_work() {
    let body = line_and_arc();
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[G2; 3]);
    let cylinder = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(15.0, 5.0, 4.0),
        &BlendOptions::default(),
    );
    let Err(FillError::BelowG2 { face }) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((face, used), (cylinder, 0));
}

/// A circular round among G2 rounds where three rounds meet: the pin sets back only rounds of
/// A circular round among G2 rounds where three rounds meet: the pin sets back only rounds of
/// one kind there, so the corner is refused, naming the circle's edge, before any work. The
/// pin's answer on this block's corner (circle, G2, G2; probe, 12-04: refused with no setback
/// asked, and at order 1 with one) is not a corpus case: no recorded case holds it, so
/// nothing replays it in CI (row `PF1005`).
#[test]
fn a_circle_among_gn_rounds_is_refused_before_any_work() {
    let body = block();
    let (asks, plan) = asked(
        &body,
        &CORNER,
        &radii(&[1.0, 2.0, 3.0]),
        &[G2, Section::Circle, G2],
    );
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(10.0, 10.0, 10.0),
        &BlendOptions::default(),
    );
    let Err(FillError::UnlikeSections { edge }) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((edge, used), (asks[1].edges[0], 0));
}

/// A G2 round sized by its chord where three rounds meet: the pin's rounds there are of one
/// constant radius, so the corner is refused, naming that edge, before any work.
#[test]
fn a_gn_round_of_no_one_radius_is_refused_before_any_work() {
    let body = block();
    let sizes = [
        Size::Radius(mm(1.0)),
        Size::Radius(mm(2.0)),
        Size::ChordWidth(mm(2.0)),
    ];
    let (asks, plan) = asked(&body, &CORNER, &sizes, &[G2; 3]);
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(10.0, 10.0, 10.0),
        &BlendOptions::default(),
    );
    let Err(FillError::Hole(crate::setback::HoleError::NotCircle { edge })) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((edge, used), (asks[2].edges[0], 0));
}

/// Gⁿ rounds of unlike orders where three rounds meet between planes are the pin's one kind
/// (`SM_FSG_BLEND_CURVE`), so they take the order-2 fill, whose sides carry no span bounds
/// (the old fill's do), as rounds of one section do.
#[test]
fn unlike_gn_sections_take_the_order2_fill() {
    let body = block();
    for sections in [[G2, G2, G2], [G2, G2, G3]] {
        let (asks, plan) = asked(&body, &CORNER, &radii(&[1.0, 2.0, 3.0]), &sections);
        let (made, _) = routed(
            &body,
            &asks,
            &plan,
            p(10.0, 10.0, 10.0),
            &BlendOptions::default(),
        );
        let made = made.unwrap();
        assert!(made.sides.is_empty(), "{sections:?}");
        assert_eq!(made.rims.len(), 6, "{sections:?}");
    }
}

/// The wall into a quarter cylinder with circular rounds of 0.5 along its three edges at
/// `(15, 5, 4)`: the top's arc (a circle about the cylinder's axis), the cylinder's ruling and
/// the top's line.
fn curved_corner() -> (Brep, Vec<BlendAsk>, Plan) {
    let body = line_and_arc();
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    (body, asks, plan)
}

/// Each round's jets at its end section agree with its rails there: the
/// derivative at each foot is along the rail toward the corner (the rail's tangent from the
/// setbacks' own closed form), of speed 1 along a line and `rho / S` about a circle (`rho` the
/// foot's distance from the axis, `S` the feet's mean); the second derivative is square to it
/// and the rail's curvature, `|j2| / |j1|^2`, is `0` along a line and `1 / rho` about a circle.
#[test]
fn round_jets_follow_their_rails() {
    let (body, asks, plan) = curved_corner();
    let corner = corner_at(&body, &plan, p(15.0, 5.0, 4.0));
    let opts = BlendOptions::default();
    let hole = setback_hole(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let curved = curved_setbacks(&body, &plan, &asks, corner, &opts)
        .unwrap()
        .unwrap();
    let axis = Point3::new(10.0, 5.0, 0.0);
    let mut circles = 0;
    for (i, section) in hole.sections.iter().enumerate() {
        let forms = section.faces.map(|f| curved.world_form(f).unwrap().0);
        let [j0, j1, j2] = round_jets(section, i, forms).unwrap();
        let end = curved
            .ends
            .iter()
            .find(|e| e.set.edge == section.edge)
            .unwrap();
        let circle = matches!(
            body.edge(section.edge).unwrap().shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        );
        circles += usize::from(circle);
        let rho = |q: Point3| (Vec3::new(q.x - axis.x, q.y - axis.y, 0.0)).length();
        let s = 0.5 * (rho(section.ends[0]) + rho(section.ends[1]));
        for (k, col) in [0, j0.len() - 1].into_iter().enumerate() {
            let foot = section.ends[k];
            let h = j0[col];
            assert!((h[3] - 1.0).abs() < 1e-15);
            assert!((Point3::new(h[0], h[1], h[2]) - foot).length() < 1e-12);
            let d1 = Vec3::new(j1[col][0], j1[col][1], j1[col][2]);
            let d2 = Vec3::new(j2[col][0], j2[col][1], j2[col][2]);
            assert!(j1[col][3].abs() < 1e-15 && j2[col][3].abs() < 1e-15);
            let r = end
                .set
                .faces
                .iter()
                .position(|&f| f == section.faces[k])
                .unwrap();
            let rail = end.rails[r] * -1.0;
            let speed = if circle { rho(foot) / s } else { 1.0 };
            assert!(
                (d1 - rail * speed).length() < 1e-9,
                "{i} {k}: {d1:?} {rail:?}"
            );
            assert!(d1.dot(d2).abs() < 1e-12, "{i} {k}");
            let kappa = d2.length() / d1.dot(d1);
            let want = if circle { 1.0 / rho(foot) } else { 0.0 };
            assert!((kappa - want).abs() < 1e-12, "{i} {k}: {kappa} {want}");
        }
    }
    assert_eq!(circles, 1);
}

/// The corner beside the cylinder takes the curved graph fill (`2n` faces), and the fill
/// certified by more than its rounding (the growth's trial) is the same fill: its certificate
/// is stricter, its nets are not changed.
#[test]
fn circular_rounds_beside_a_cylinder_take_the_curved_graph_fill() {
    let (body, asks, plan) = curved_corner();
    let v = p(15.0, 5.0, 4.0);
    let opts = BlendOptions::default();
    let (made, used) = routed(&body, &asks, &plan, v, &opts);
    let made = made.unwrap();
    assert_eq!(made.faces.len(), 6);
    assert!(made.sides.is_empty());
    assert!(used > 0);
    let corner = corner_at(&body, &plan, v);
    let curved = curved_setbacks(&body, &plan, &asks, corner, &opts)
        .unwrap()
        .unwrap();
    let fill = |margin| {
        let hole = setback_hole(
            &body,
            &plan,
            &asks,
            corner,
            &opts,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        curved_graph(
            &body,
            hole,
            &curved,
            margin,
            &mut Vec::new(),
            &mut Work {
                budget: &mut budget,
                stop: &stop,
            },
        )
    };
    let (plain, strict) = (fill(false).unwrap(), fill(true).unwrap());
    let (FillMade::Graph(a), FillMade::Graph(b)) = (&plain.made, &strict.made) else {
        panic!("not the graph fill")
    };
    assert_eq!(a.degree, b.degree);
    for (&fa, &fb) in a.faces.iter().zip(&b.faces) {
        let (sa, sb) = (nurbs_of(&plain.sheet, fa), nurbs_of(&strict.sheet, fb));
        assert_eq!(sa, sb);
    }
}

fn holed(c: [f64; 2], half: f64) -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let q = |x: f64, y: f64| Point2::new(c[0] + x * half, c[1] + y * half);
    let hole = vec![
        Segment::line(q(-1.0, -1.0), q(-1.0, 1.0)),
        Segment::line(q(-1.0, 1.0), q(1.0, 1.0)),
        Segment::line(q(1.0, 1.0), q(1.0, -1.0)),
        Segment::line(q(1.0, -1.0), q(-1.0, -1.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![hole], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// A square hole of half side 0.03 through the top at `(14.4, 4.5)`, on the top's spring
/// curve between the arc's and the line's rounds: the spring is not proved clear of the hole's
/// edges, so the corner is refused naming the top and the largest common scale of the
/// setbacks, at or above their least, that keeps every spring clear (#2343 (d), the pin's
/// `springs_refusal`). At that scale the springs are clear (whether the fill certifies there
/// is the fill's to say when that setback is asked); a little past it (by twice the tolerance along the longest setback) a spring is not. A hole
/// beside the spring, clear of it, leaves the corner as it was.
#[test]
fn a_spring_over_a_hole_in_its_face_is_refused_naming_the_scale_that_clears() {
    let v = p(15.0, 5.0, 4.0);
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let tol = Document::default().resolution().approx().mm();
    let body = holed([14.4, 4.5], 0.03);
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    let corner = corner_at(&body, &plan, v);
    let opts = BlendOptions::default();
    let top = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(pl)
                if (pl.frame().origin().z - 4.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let (made, _) = routed(&body, &asks, &plan, v, &opts);
    let Err(FillError::Curved(CurvedFillWhy::SpringLeaves {
        face,
        clear: Some(k),
    })) = made
    else {
        panic!("{made:?}")
    };
    assert_eq!(face, top);
    assert!(k > 0.5 && k < 1.0, "{k}");
    // the springs at `k` times the setbacks, and a little past it
    let off_at = |k: f64| {
        let at = scaled_options(
            &body,
            &plan,
            &asks,
            corner,
            &opts,
            k,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let hole = setback_hole(
            &body,
            &plan,
            &asks,
            corner,
            &at,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let longest = hole
            .setbacks
            .iter()
            .fold(0.0_f64, |m, s| m.max(s.chosen.mm()));
        (
            spring_off_face(&body, &hole, &Stop::new()).unwrap(),
            longest,
        )
    };
    let (clear, longest) = off_at(k);
    assert_eq!(clear, None);
    assert_eq!(off_at(k + 2.0 * tol / longest).0, Some(top));
    let body = holed([14.0, 4.2], 0.03);
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    let (made, _) = routed(&body, &asks, &plan, v, &opts);
    assert_eq!(made.unwrap().faces.len(), 6);
}

/// The body of [`a_spring_over_a_hole_in_its_face_is_refused_naming_the_scale_that_clears`], its
/// three asks and their plan.
fn over_a_hole() -> (Brep, Vec<BlendAsk>, Plan) {
    let body = holed([14.4, 4.5], 0.03);
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    (body, asks, plan)
}

/// The corner of [`a_spring_over_a_hole_in_its_face_is_refused_naming_the_scale_that_clears`] in a
/// request of 512 asks, where each scale tried is paid. On a limit under its work the look for the
/// scale that clears ends as the spent budget, never as a refusal naming another scale or none; on
/// its whole work it is the refusal without a limit.
#[test]
fn a_short_budget_names_no_other_scale_that_clears() {
    let v = p(15.0, 5.0, 4.0);
    let (body, asks, plan) = over_a_hole();
    let (few, _) = routed(&body, &asks, &plan, v, &BlendOptions::default());
    let asks = among_many(asks);
    let at = |limit| routed_within((&body, &asks, &plan), v, &BlendOptions::default(), limit);
    let (free, work) = at(u64::MAX);
    let free = free.unwrap_err();
    assert!(matches!(
        free,
        FillError::Curved(CurvedFillWhy::SpringLeaves { clear: Some(_), .. })
    ));
    assert_eq!(free, few.unwrap_err());
    assert!(work > 10, "{work}");
    for limit in 0..work {
        let (made, _) = at(limit);
        let e = made.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
    }
    let (made, used) = at(work);
    assert_eq!((made.unwrap_err(), used), (free, work));
}

/// A scale is not taken for one that doesn't do where the caller stopped or the budget is spent
/// ([`off_at_scale`]).
#[test]
fn a_stop_or_a_spent_budget_says_nothing_of_a_scale() {
    let (body, asks, plan) = over_a_hole();
    let asks = among_many(asks);
    let corner = corner_at(&body, &plan, p(15.0, 5.0, 4.0));
    let off = |limit: u64, stop: &Stop| {
        let (opts, budget) = (BlendOptions::default(), &mut Budget::new(limit));
        off_at_scale(&body, &plan, &asks, corner, &opts, 0.75, budget, stop)
    };
    // the setbacks, then the hole at them: a unit each
    assert_eq!(off(2, &Stop::new()), Ok(false));
    for limit in [0, 1] {
        let e = off(limit, &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
    }
    let stopped = Stop::new();
    stopped.set();
    let e = off(u64::MAX, &stopped).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// A square hole of half side 0.03 through the top at `(14.7, 4.8)`, between the line's and
/// the arc's edges near the vertex: clear of every spring, but inside the piece the corner
/// takes out of the top between its spring and the vertex, so the fill would be built over
/// it. The corner is refused naming the top (#2343 (d) condition 2, the pin's
/// `pieces_hold`); at the scale it names, if any, the springs keep clear and no piece holds
/// an edge. The hole beside the spring (outside the piece) is decided clear.
#[test]
fn a_hole_inside_the_corners_piece_of_a_face_is_refused() {
    let v = p(15.0, 5.0, 4.0);
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let opts = BlendOptions::default();
    let off_at = |body: &Brep, plan: &Plan, asks: &[BlendAsk], k: f64| {
        let corner = corner_at(body, plan, v);
        let at = scaled_options(
            body,
            plan,
            asks,
            corner,
            &opts,
            k,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let hole = setback_hole(
            body,
            plan,
            asks,
            corner,
            &at,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let curved = curved_setbacks(body, plan, asks, corner, &at)
            .unwrap()
            .unwrap();
        (
            spring_off_face(body, &hole, &Stop::new()).unwrap(),
            pieces_hold(body, &hole, &curved, &Stop::new()).unwrap(),
        )
    };
    let body = holed([14.7, 4.8], 0.03);
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    let top = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(pl)
                if (pl.frame().origin().z - 4.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    assert_eq!(off_at(&body, &plan, &asks, 1.0), (None, Some(top)));
    let (made, _) = routed(&body, &asks, &plan, v, &opts);
    let Err(FillError::Curved(CurvedFillWhy::PieceHolds { face, clear })) = made else {
        panic!("{made:?}")
    };
    assert_eq!(face, top);
    if let Some(k) = clear {
        assert!(k < 1.0, "{k}");
        assert_eq!(off_at(&body, &plan, &asks, k), (None, None));
    }
    // beside the spring, outside the piece
    let body = holed([14.0, 4.2], 0.03);
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[Section::Circle; 3]);
    assert_eq!(off_at(&body, &plan, &asks, 1.0), (None, None));
}

/// Setbacks asked at 0.8 times the corner's beside the cylinder are too short for the curved
/// graph fill to certify: they grow (unheld at their rooms) to the least scale of them on the
/// thousandths grid that certifies, and the corner is refused naming it (the pin's
/// `grow_curved` asked, `SetbackTooShort` `ConcaveFill`). Asked at the setbacks it names,
/// the corner builds.
#[test]
fn asked_setbacks_too_short_beside_a_cylinder_name_the_scale_that_builds() {
    let (body, asks, plan) = curved_corner();
    let v = p(15.0, 5.0, 4.0);
    let corner = corner_at(&body, &plan, v);
    let opts = BlendOptions::default();
    let short = scaled_options(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        0.8,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (made, _) = routed(&body, &asks, &plan, v, &short);
    let Err(FillError::SetbackTooShort {
        builds: Some(k),
        why: TooShortWhy::ConcaveFill,
    }) = made
    else {
        panic!("{made:?}")
    };
    assert!(k > 1.0 && k <= 1.25, "{k}");
    let named = scaled_options(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        0.8 * k,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (made, _) = routed(&body, &asks, &plan, v, &named);
    assert_eq!(made.unwrap().faces.len(), 6);
}

/// The corner of [`asked_setbacks_too_short_beside_a_cylinder_name_the_scale_that_builds`] in a
/// request of 512 asks, on a limit that runs out where its search places the hole at the largest
/// scale: the budget is spent, and that scale has not failed.
#[test]
fn a_short_budget_is_not_a_grown_scale_that_fails() {
    let (body, asks, plan) = curved_corner();
    let (v, asks, stop) = (p(15.0, 5.0, 4.0), among_many(asks), Stop::new());
    let corner = corner_at(&body, &plan, v);
    let (opts, free) = (BlendOptions::default(), &mut Budget::unlimited());
    let short = scaled_options(&body, &plan, &asks, corner, &opts, 0.8, free, &stop).unwrap();
    // what the fill at the setbacks as asked takes, which is not certified
    let hole = setback_hole(&body, &plan, &asks, corner, &short, free, &stop).unwrap();
    let curved = curved_setbacks(&body, &plan, &asks, corner, &short);
    let (mut budget, curved) = (Budget::unlimited(), curved.unwrap().unwrap());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    assert!(curved_graph(&body, hole, &curved, false, &mut Vec::new(), &mut work).is_err());
    // beside it a unit each: the hole for the springs, for that fill and for the rooms, and the
    // setbacks at the largest scale; the hole there is the next
    let limit = budget.used() + 4;
    let (made, used) = routed_within((&body, &asks, &plan), v, &short, limit);
    let e = made.unwrap_err();
    assert_eq!((e.kind(), used), (ErrorKind::Exhausted, limit + 1), "{e:?}");
}

/// Beside a plane and a tilted cone, where the ball's path is no line or circle, the ball's
/// jets ([`ball_jets`]) are the derivatives of its arc along its path by its rails' mean arc
/// length: by a quadratic through the arcs at the centres a thousandth before and after
/// (each solved on the plane square to the path), to 1e-5.
#[test]
fn ball_jets_beside_a_tilted_cone_are_its_arcs_derivatives() {
    let c0 = Vec3::new(1.0, 2.0, -0.5);
    let sr = 0.5;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let plane = Quadric::Plane {
        o: c0 + up * sr,
        n: up,
    };
    let (o, z, k, sign) = (
        Vec3::new(-6.0, 0.0, -3.0),
        Vec3::new(1.0, 0.2, 0.7).normalized().unwrap().as_vec(),
        0.4,
        -1.0,
    );
    let w = c0 - o;
    let h = w.dot(z);
    let rho = (w - z * h).length();
    // the cone through which c0's distance is -sr
    let r = rho - k * h + sign * sr * fmath::hypot(1.0, k);
    let cone = Quadric::Round { o, z, r, k, sign };
    let forms = [plane, cone];
    for q in &forms {
        assert!((distance(q, c0) + sr).abs() < 1e-12);
    }
    let g = |c: Vec3| [gradient(&plane, c).unwrap(), gradient(&cone, c).unwrap()];
    let [a, b] = g(c0);
    let path = a.cross(b).normalized().unwrap().as_vec();
    // the centre on the plane square to the path through c0 + t path
    let centre = |t: f64| {
        let base = c0 + path * t;
        let u = a.normalized().unwrap().as_vec();
        let u = (u - path * u.dot(path)).normalized().unwrap().as_vec();
        let v = path.cross(u);
        let mut x = base;
        for _ in 0..50 {
            let f = [distance(&plane, x) + sr, distance(&cone, x) + sr];
            let [g0, g1] = g(x);
            let (a, b, c, e) = (g0.dot(u), g0.dot(v), g1.dot(u), g1.dot(v));
            let det = a * e - b * c;
            x = x - u * ((f[0] * e - b * f[1]) / det) - v * ((a * f[1] - c * f[0]) / det);
        }
        x
    };
    let arc = |c: Vec3| {
        let [g0, g1] = g(c);
        let feet = [c + g0 * sr, c + g1 * sr].map(|f| Point3::ORIGIN + f);
        (arc_bezier(Point3::ORIGIN + c, feet).unwrap(), feet)
    };
    let (p0, f0) = arc(c0);
    let step = 1e-3;
    let (pp, fp) = arc(centre(step));
    let (pm, fm) = arc(centre(-step));
    let mean = |f: [Point3; 2]| 0.5 * ((f[0] - f0[0]).length() + (f[1] - f0[1]).length());
    let (sp, sm) = (mean(fp), -mean(fm));
    let [j1, j2] = ball_jets(forms, Point3::ORIGIN + c0, path).unwrap();
    // toward the other way: the first derivatives turn, the second do not
    let [k1, k2] = ball_jets(forms, Point3::ORIGIN + c0, -path).unwrap();
    for i in 0..3 {
        for c in 0..4 {
            assert!((j1[i][c] + k1[i][c]).abs() < 1e-12, "{i} {c}");
            assert!((j2[i][c] - k2[i][c]).abs() < 1e-12, "{i} {c}");
        }
    }
    for i in 0..3 {
        for c in 0..4 {
            let (dp, dm) = (pp[i][c] - p0[i][c], pm[i][c] - p0[i][c]);
            let b2 = (dp / sp - dm / sm) / (sp - sm);
            let a1 = dp / sp - b2 * sp;
            assert!(
                (j1[i][c] - a1).abs() < 1e-5,
                "j1 {i} {c}: {} {a1}",
                j1[i][c]
            );
            assert!(
                (j2[i][c] - 2.0 * b2).abs() < 1e-5,
                "j2 {i} {c}: {} {}",
                j2[i][c],
                2.0 * b2
            );
        }
    }
    // not a line or circle: the rails curve and the middle weight moves
    assert!(j1[1][3].abs() > 1e-4, "{:?}", j1[1]);
}
