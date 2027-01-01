// Written for solidcorex. Apache-2.0.
//! [`patch_edges`] (research 88 PT32) on closed-form truths:
//!
//! - a 10 x 20 x 30 block less its top, its four edges picked by points near their middles:
//!   the hole is filled by the plane, the body proved, its volume 6000;
//! - a 30 x 20 x 10 block rounded at 3 on every edge, less one ball corner, asked G1: the
//!   hole is filled by the patch made tangent to the three cylinders round it, the body
//!   proved, the ball's corner cube bounding the change in volume; through scx-repair's
//!   `patch_loop` the same hole asked G0 is the plain n-sided patch, asked G1 its joins to
//!   the cylinders are ten times nearer tangent and its inner joins proved G1, and asked G2
//!   each curvature jump is bounded;
//! - the pin's refusals of a spec out of range or picks off the loop, by name, and what has
//!   no fill here yet refused as unsupported;
//! - patches through points (rows PF1797, PF1849, the pin's general fill's `points`):
//!   SolidCraft's Form Surface box top (10 x 10 x 2) through one guide at G0, the
//!   10 x 20 x 30 block's top through a point, a cylinder's end through 4 and 64 guides and a
//!   pentagon's top through one, at G0 the pin's general fill with the pin's volumes, and the
//!   ball corner G1 through a point on the ball (the ball is a surface through it, G1 to the
//!   rounds): each closes the body, passes within the fill's tolerance of every point (its
//!   own measure and the face's surface's certified foot), and holds what the rim asks; a
//!   point outside the
//!   loop, too many points, and points on a loop whose faces stand along its plane's normal
//!   (PF1799) refused by name.
//! - the Form Surface box top and the cylinder's end through the ring of 4 guides asked
//!   G1 and G2 (rows PF1799, PF1848): the pin's general fill, its volume and guide gap
//!   checked against the pin's (303f928276).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId};
use scx_make::{G1_ANGLE, Tangency};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_repair::{self as repair, Fill, PatchCause, RepairCause, RepairError, patch_loop};
use scx_stitch::open_edges;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surfacing::fill::{Continuity, FillCause, Filled, MAX_FILL_POINTS, PatchSpec, patch_edges};
use scx_surfacing::{FeatureError, Stage};
use scx_testkit::bodies::made::{Span, extrude};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` less `faces`, a sheet, and the middles of its open edges.
fn opened(body: &Brep, faces: &[FaceId]) -> (Brep, Vec<Point3>) {
    let r = with_cx(|cx| scx_local::remove_faces(body, faces, cx)).unwrap();
    let b = r.done.body;
    let middles = r
        .open
        .iter()
        .map(|&e| match b.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => panic!("{e}"),
        })
        .collect();
    (b, middles)
}

fn block() -> Brep {
    scx_make::block(
        &Frame::WORLD,
        [10.0, 20.0, 30.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The block less its top face (the one at z = 30), and its open edges' middles.
fn open_box() -> (Brep, Vec<Point3>) {
    let b = block();
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 30.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    opened(&b, &[top])
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<FillCause>>) -> (Stage, FillCause) {
    match r.unwrap_err() {
        FeatureError::Op { step, cause } => (step.stage, cause),
        e => panic!("{e:?}"),
    }
}

#[test]
fn a_box_less_its_top_is_patched_by_picks_near_its_edges() {
    let (b, middles) = open_box();
    assert_eq!(middles.len(), 4);
    // Picks a little off the edges, within the reach; one picked twice.
    let mut at: Vec<Point3> = middles
        .iter()
        .map(|p| *p + Vec3::new(0.2, -0.1, 0.3))
        .collect();
    at.push(middles[0]);
    let p = with_cx(|cx| patch_edges(&b, &at, &PatchSpec::default(), cx)).unwrap();
    let s = p.body.solid().unwrap().body.body();
    assert_eq!(s.faces().count(), 6);
    assert!((vol(s) - 6000.0).abs() < 1e-6, "{}", vol(s));
    assert_eq!((p.hole.fill, p.hole.edges.len()), (Fill::Plane, 4));
}

/// The 30 x 20 x 10 block with every edge rounded at 3, less one ball corner, and the
/// rounded block's volume.
fn ball_less() -> (Brep, Vec<Point3>, f64) {
    let b = scx_make::block(
        &Frame::WORLD,
        [30.0, 20.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ask = scx_blend::BlendAsk {
        edges: b.edges().map(Edge::id).collect(),
        size: scx_blend::Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let r = with_cx(|cx| scx_blend::blend(&b, &[ask], cx))
        .unwrap()
        .done
        .body;
    let ball = r
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let (open, at) = opened(&r, &[ball]);
    (open, at, vol(&r))
}

#[test]
fn a_ball_corner_is_patched_tangent_to_its_rounds() {
    let (b, at, truth) = ball_less();
    assert_eq!(at.len(), 3);
    let spec = PatchSpec {
        continuity: Continuity::G1,
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body();
    // The corner stands as a height field over its plane: the matched fill with its tangent
    // rows (row PF1792), one face.
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Matched, 1));
    let m = p.hole.matched.unwrap();
    assert!(m.angle <= m.angle_tol, "{m:?}");
    // The patch stays in the ball's corner cube of side 3.
    assert!((vol(s) - truth).abs() < 27.0, "{} {truth}", vol(s));
    // The same asked edge by edge.
    let spec = PatchSpec {
        continuity: Continuity::G0,
        edges: at.iter().map(|p| (*p, Continuity::G1)).collect(),
        ..PatchSpec::default()
    };
    let q = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    assert_eq!(q.hole, p.hole);
}

/// The largest angle sampled across `joins`.
fn worst(joins: &[scx_repair::Join]) -> f64 {
    joins
        .iter()
        .map(|j| match j.tangency {
            Tangency::Within { angle } => angle,
            Tangency::Unproven { sampled } => sampled,
        })
        .fold(0.0, f64::max)
}

/// Every one of `joins` proved within [`G1_ANGLE`]: a sampled angle is not a proof.
fn proved(joins: &[scx_repair::Join]) {
    assert!(!joins.is_empty());
    for j in joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{j:?}"
        );
    }
}

/// The ball corner's hole through scx-repair's `patch_loop` at each order it fills.
#[test]
fn the_ball_corner_at_g0_g1_and_g2() {
    let (b, _, truth) = ball_less();
    let open = open_edges(&b);
    assert_eq!(open.len(), 3);
    let picked = |edges: &[EdgeId], c| with_cx(|cx| patch_loop(&b, edges, c, &[], 0.0, cx));
    // Asked G0 the hole is its height field over its plane (the pin's `fill_loop`, row
    // PF3248), made with no regard to the cylinders.
    let plain = picked(&open, repair::Continuity::G0).unwrap();
    assert_eq!(
        (plain.holes[0].fill, plain.holes[0].faces.len()),
        (Fill::Matched, 1)
    );
    assert!(plain.holes[0].jumps.is_empty());
    let p = picked(&open, repair::Continuity::G1).unwrap();
    let s = &p.done.body;
    assert!(open_edges(s).is_empty());
    assert_eq!(p.holes.len(), 1);
    let h = &p.holes[0];
    // The corner stands as a height field over its plane, so asked G1 it takes the matched
    // fill with its tangent rows only (row PF1792; it was the tangent n-sided patch of three
    // faces, made tangent at its sides' ends and middles only): one face, every join far
    // nearer tangent than the plain patch's.
    assert_eq!(
        (h.fill, h.edges.len(), h.faces.len()),
        (Fill::Matched, 3, 1)
    );
    assert!(h.jumps.is_empty() && h.inner.is_empty());
    let m1 = h.matched.unwrap();
    assert!(
        m1.angle <= m1.angle_tol && m1.curvature_tol.is_infinite(),
        "{m1:?}"
    );
    assert_eq!(h.joins.len(), 3, "{:?}", h.joins);
    for j in &h.joins {
        assert!(h.faces.contains(&j.faces[0]), "{j:?}");
    }
    assert!(
        worst(&h.joins) < worst(&plain.holes[0].joins) / 10.0,
        "{:?} {:?}",
        h.joins,
        plain.holes[0].joins
    );
    // The patch stays in the ball's corner cube of side 3.
    assert!((vol(s) - truth).abs() < 27.0, "{} {truth}", vol(s));
    // The picks in any order, repeated, are the same hole.
    let mut again: Vec<EdgeId> = open.iter().rev().copied().collect();
    again.push(open[0]);
    let q = picked(&again, repair::Continuity::G1).unwrap();
    assert_eq!(q.holes, p.holes);
    // Asked G2, the pin's curvature-matching fill: one face meeting each cylinder within
    // the angle tolerance and the curvature bound at its stations (it was the G1 patch with
    // its jumps only measured, which is not G2).
    let g2 = picked(&open, repair::Continuity::G2).unwrap();
    let h2 = &g2.holes[0];
    assert_eq!(
        (h2.fill, h2.faces.len(), h2.jumps.len()),
        (Fill::Matched, 1, 0)
    );
    let m = h2.matched.unwrap();
    eprintln!("ball corner matched: {m:?}");
    assert!(
        m.angle <= m.angle_tol && m.curvature <= m.curvature_tol,
        "{m:?}"
    );
    for j in &h2.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{j:?}"
        );
    }
    let (ang, all, clear) = seams(&g2.done.body, h2.faces[0], scx_make::FADE_SHARE);
    eprintln!(
        "ball corner seams: angle {:.4e} deg, jump {all:.4e} all, {clear:.4e} clear",
        ang.to_degrees()
    );
    assert!(
        ang < 0.05f64.to_radians() && clear <= m.curvature_tol,
        "{ang} {clear}"
    );
    assert!(open_edges(&g2.done.body).is_empty());
}

#[test]
fn a_spec_out_of_range_is_refused_by_name() {
    let (b, at) = open_box();
    let run = |at: &[Point3], spec: &PatchSpec| with_cx(|cx| patch_edges(&b, at, spec, cx));
    let plain = PatchSpec::default();
    let refused = |r, want: FillCause| {
        let (stage, c) = cause(r);
        assert_eq!((stage, &c), (Stage::Params, &want));
        assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Refused);
    };
    refused(run(&[], &plain), FillCause::Picks { count: 0 });
    for crown in [3.5, -1.0] {
        refused(
            run(
                &at,
                &PatchSpec {
                    crown,
                    ..PatchSpec::default()
                },
            ),
            FillCause::Crown { crown },
        );
    }
    let (stage, c) = cause(run(
        &at,
        &PatchSpec {
            crown: f64::NAN,
            ..PatchSpec::default()
        },
    ));
    assert!(matches!(
        (stage, c),
        (Stage::Params, FillCause::Crown { .. })
    ));
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    refused(
        run(
            &at,
            &PatchSpec {
                edges: vec![(nan, Continuity::G1)],
                ..PatchSpec::default()
            },
        ),
        FillCause::EdgePicks { count: 1 },
    );
    let many = vec![Point3::new(5.0, 5.0, 5.0); MAX_FILL_POINTS + 1];
    refused(
        run(
            &at,
            &PatchSpec {
                points: many,
                ..PatchSpec::default()
            },
        ),
        FillCause::Points {
            count: MAX_FILL_POINTS + 1,
        },
    );
    let far = Point3::new(100.0, 0.0, 0.0);
    refused(run(&[at[0], far], &plain), FillCause::NoEdgeAt { at: far });
    // An edge of the block, not of the hole: the bottom's.
    let bottom = Point3::new(5.0, 0.0, 0.0);
    refused(
        run(
            &at,
            &PatchSpec {
                edges: vec![(bottom, Continuity::G1)],
                ..PatchSpec::default()
            },
        ),
        FillCause::NotOnLoop { at: bottom },
    );
}

#[test]
fn what_has_no_fill_yet_is_unsupported_by_name() {
    let (b, at) = open_box();
    let run = |spec: &PatchSpec| cause(with_cx(|cx| patch_edges(&b, &at, spec, cx)));
    let unsupported = |spec: PatchSpec, want: FillCause| {
        let (stage, c) = run(&spec);
        assert_eq!((stage, &c), (Stage::Params, &want));
        assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Unsupported);
    };
    unsupported(
        PatchSpec {
            edges: vec![(at[0], Continuity::G2)],
            ..PatchSpec::default()
        },
        FillCause::MixedOrders,
    );
}

/// Row PF3029: G3 and G4 take the pin's general fill, which no patch of the box's top meets:
/// the walls meet at right angles at its corners, and holding the walls' jets to order three
/// or four leaves the normal turned past the angle tolerance between them. Refused as the pin
/// refuses it (`IsoShort`, the pin's "normals within 1.8474°" at G3 and "6.3302°" at G4).
#[test]
fn a_box_less_its_top_patched_g3_and_g4_is_refused_as_the_pin_refuses_it() {
    let (b, at) = open_box();
    for (g, pin_deg) in [(Continuity::G3, 1.8474), (Continuity::G4, 6.3302)] {
        let spec = PatchSpec {
            continuity: g,
            ..PatchSpec::default()
        };
        let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
        assert_eq!(stage, Stage::Make, "{g}");
        let FillCause::Patch(RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
            cause:
                scx_make::PatchError::Unsupported(scx_make::PatchUnsupported::IsoShort {
                    angle, ..
                }),
            ..
        }))) = c
        else {
            panic!("{g}: {c:?}")
        };
        eprintln!("{g}: angle {} deg, the pin's {pin_deg}", angle.to_degrees());
        assert!((angle.to_degrees() - pin_deg).abs() < 1e-3, "{g}: {angle}");
    }
}

#[test]
fn picks_that_are_not_one_open_loop_fail_at_the_patch() {
    let (b, at) = open_box();
    let (stage, c) = cause(with_cx(|cx| {
        patch_edges(&b, &at[..2], &PatchSpec::default(), cx)
    }));
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(
                PatchCause::NotALoop { .. }
            )))
        ),
        "{c:?}"
    );
    // One edge of a block is no loop (a loop of a solid's edges is a rim, patched alone,
    // row PF2701).
    let solid = block();
    let (stage, c) = cause(with_cx(|cx| {
        patch_edges(
            &solid,
            &[Point3::new(5.0, 0.0, 0.0)],
            &PatchSpec::default(),
            cx,
        )
    }));
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(
                PatchCause::NotALoop { .. }
            )))
        ),
        "{c:?}"
    );
}

/// A loop of a solid's edges (the block's top rim, row PF2701) is patched alone: the result is
/// the one-face sheet the pin's `patch_edges` gives, returned as a sheet, its four edges open
/// (row PF3221: no solid contract on a sheet).
#[test]
fn a_solids_rim_gives_its_patch_alone_as_a_sheet() {
    let solid = block();
    let at = [
        Point3::new(5.0, 0.0, 30.0),
        Point3::new(10.0, 10.0, 30.0),
        Point3::new(5.0, 20.0, 30.0),
        Point3::new(0.0, 10.0, 30.0),
    ];
    let p = with_cx(|cx| patch_edges(&solid, &at, &PatchSpec::default(), cx)).unwrap();
    assert_eq!(p.hole.fill, Fill::Plane);
    let Filled::Sheet(done) = &p.body else {
        panic!("a rim's patch is a sheet");
    };
    assert_eq!(done.body.faces().len(), 1);
    assert_eq!(open_edges(&done.body).len(), 4);
}

/// Row KC-5: [`scx_surfacing::patches::patch_sheet`] (SolidCraft's `tspline_sheet` /
/// `patch_faces`) on three pieces of one bilinear saddle laid as a T-junction: one piece below
/// two, its top side cut at the others' shared corner. The sheet is one open shell with ten
/// edges (each inner piece shared once), none left open between patches, and its area is the
/// whole saddle's.
#[test]
fn patches_meeting_at_a_t_junction_sew_into_the_whole_saddle() {
    use scx_mass::{MassSpec, mass};
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surfacing::patches::{PatchSheetError, patch_sheet};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 4.0],
        ],
    )
    .unwrap();
    let whole = NurbsSurface::new(k(), k(), net, None).unwrap();
    let piece = |s0, s1, t0, t1| {
        whole
            .restrict(&Extent2d::from_bounds(s0, t0, s1, t1).unwrap())
            .unwrap()
    };
    let patches = [
        piece(0.0, 2.0, 0.0, 1.0),
        piece(0.0, 1.0, 1.0, 2.0),
        piece(1.0, 2.0, 1.0, 2.0),
    ];
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let sewn = patch_sheet(&patches, &mut plain.cx(&doc)).unwrap();
    assert!(sewn.report.left.is_empty(), "{:?}", sewn.report.left);
    let body = &sewn.done.body;
    assert_eq!(body.faces().count(), 3);
    assert_eq!(body.edges().count(), 10);
    // Only the outer boundary (seven pieces) stays open.
    assert_eq!(open_edges(body).len(), 7);
    let area = |b: &Brep| {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
        mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .area
    };
    let one = scx_make::nurbs_sheet(whole.clone(), None, &mut plain.cx(&doc)).unwrap();
    let (got, want) = (area(body), area(&one.body));
    assert!((got - want).abs() <= 1e-10 * want, "{got} vs {want}");
    assert_eq!(
        patch_sheet(&[], &mut plain.cx(&doc)).map(|_| ()),
        Err(PatchSheetError::Empty)
    );
}

/// Where the patches lie in their parameter plane changes nothing: four long patches round nine
/// small ones, so that one side of each long one is cut at two or four corners, with parameters
/// from 0 up, on both sides of 0, and from 0 down.
#[test]
fn patches_at_negative_parameters_are_cut_in_order_along_a_side() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surfacing::patches::patch_sheet;
    // The saddle z = x y / 4 over a box, its parameters x + from and y + from.
    let patch = |[x0, x1]: [f64; 2], [y0, y1]: [f64; 2], from: f64| {
        let knots = |a: f64, b: f64| {
            let (a, b) = (a + from, b + from);
            KnotVector::new(1, vec![a, a, b, b]).unwrap()
        };
        let at = |x: f64, y: f64| [x, y, 0.25 * x * y];
        let net = vec![at(x0, y0), at(x0, y1), at(x1, y0), at(x1, y1)];
        let net = Net::new(2, 2, net).unwrap();
        NurbsSurface::new(knots(x0, x1), knots(y0, y1), net, None).unwrap()
    };
    for from in [0.0, -2.0, -5.0] {
        let mut patches = vec![
            patch([0.0, 5.0], [0.0, 1.0], from),
            patch([0.0, 5.0], [4.0, 5.0], from),
            patch([0.0, 1.0], [1.0, 4.0], from),
            patch([4.0, 5.0], [1.0, 4.0], from),
        ];
        for x in [1.0, 2.0, 3.0] {
            for y in [1.0, 2.0, 3.0] {
                patches.push(patch([x, x + 1.0], [y, y + 1.0], from));
            }
        }
        let sewn = with_cx(|cx| patch_sheet(&patches, cx)).unwrap();
        let left = &sewn.report.left;
        assert!(left.is_empty(), "from {from}: {left:?}");
        let body = &sewn.done.body;
        assert_eq!(body.faces().count(), 13, "from {from}");
        // Each of the 28 inner edges has a face on either side; the rim is in 8 pieces.
        let uses: Vec<usize> = body.edges().map(|e| e.uses().count()).collect();
        let with = |n: usize| uses.iter().filter(|&&u| u == n).count();
        assert_eq!([uses.len(), with(2), with(1)], [36, 28, 8], "from {from}");
    }
}

/// A 5 x 1 strip with five unit squares along one long side, so that this side is cut at four
/// places: 6 faces, 19 edges, 10 of them on the rim, area 10. So for every place of the strip
/// along its parameter, whether the side is run up or down, along either parameter, in either
/// order of the patches, and with a zero of either sign.
#[test]
fn a_side_is_cut_in_order_wherever_its_parameters_lie() {
    use scx_mass::{MassSpec, mass};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surfacing::patches::patch_sheet;
    let patch = |x: [f64; 2], y: [f64; 2], swapped: bool| {
        let knots = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let (s, t) = if swapped { (y, x) } else { (x, y) };
        let net = vec![
            [s[0], t[0], 0.0],
            [s[0], t[1], 0.0],
            [s[1], t[0], 0.0],
            [s[1], t[1], 0.0],
        ];
        NurbsSurface::new(knots(s), knots(t), Net::new(2, 2, net).unwrap(), None).unwrap()
    };
    let area = |b: &Brep| {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
            .unwrap()
            .area
    };
    let mut wrong = Vec::new();
    for from in [-7.0, -5.0, -4.0, -2.5, -1.0, 0.0, 3.0] {
        for (above, swapped, turned, minus) in (0..16).map(|k| (k & 1, k & 2, k & 4, k & 8)) {
            // the squares' own zero, which the strip has as +0
            let at = |x: f64| if x == 0.0 && minus != 0 { -0.0 } else { x };
            let (strip, squares) = if above == 0 {
                ([-1.0, 0.0], [at(0.0), 1.0])
            } else {
                ([0.0, 1.0], [-1.0, at(0.0)])
            };
            let mut patches = vec![patch([from, from + 5.0], strip, swapped != 0)];
            for k in 0..5 {
                let x = from + f64::from(k);
                patches.push(patch([at(x), at(x + 1.0)], squares, swapped != 0));
            }
            if turned != 0 {
                patches.reverse();
            }
            let sewn = with_cx(|cx| patch_sheet(&patches, cx)).unwrap();
            let body = &sewn.done.body;
            let counts = [
                body.faces().count(),
                body.edges().count(),
                open_edges(body).len(),
                sewn.report.left.len(),
            ];
            let size = area(body);
            if counts != [6, 19, 10, 0] || (size - 10.0).abs() > 1e-10 {
                wrong.push((from, [above, swapped, turned, minus], counts, size));
            }
        }
    }
    assert!(wrong.is_empty(), "{} of 112: {wrong:?}", wrong.len());
}

/// The worst normal angle (radians) and normal-curvature jump (1/mm) across the edges of
/// `face` to the faces beside it, read at 65 stations an edge from the two faces' own
/// surfaces (each use's pcurve), the jump also clear of the hole's corners: at least
/// `share` of the loop's run between its corners (vertices where the loop turns) from each.
fn seams(body: &Brep, face: FaceId, share: f64) -> (f64, f64, f64) {
    use scx_brep::UseGeom;
    use scx_nurbs::Approach;
    let f = body.face(face).unwrap();
    // The loop's edges in order, their 3D points sampled.
    let mut runs: Vec<Vec<(f64, f64, f64)>> = Vec::new();
    let mut lengths = Vec::new();
    let mut tangents = Vec::new();
    for u in &f.record().loops[0].uses {
        let e = body.edge(u.edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!()
        };
        let mut uses = e.uses();
        let (a, b) = (uses.next().unwrap(), uses.next().unwrap());
        let (mine, other) = if a.face().id() == face {
            (a, b)
        } else {
            (b, a)
        };
        let pc = |x: scx_brep::Use<'_>, s: f64| match x.geom() {
            UseGeom::Pcurve { curve, .. } => curve.point(s),
            UseGeom::Point(p) => *p,
        };
        let side = [Approach::Above; 2];
        let mut rows = Vec::new();
        let mut len = 0.0;
        let mut last: Option<Point3> = None;
        for i in 0..=64 {
            let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
            let p = curve.point(s);
            if let Some(q) = last {
                len += (p - q).length();
            }
            last = Some(p);
            let t = curve
                .jet::<1>(
                    s,
                    if i == 64 {
                        Approach::Below
                    } else {
                        Approach::Above
                    },
                )
                .d[0];
            let (s1, s2) = (mine.face().surface(), other.face().surface());
            let (uv1, uv2) = (pc(mine, s), pc(other, s));
            let n1 = s1.normal(uv1, side).unwrap().as_vec();
            let n2 = s2.normal(uv2, side).unwrap().as_vec();
            let flip = if n1.dot(n2) < 0.0 { -1.0 } else { 1.0 };
            let ang = scx_num::fmath::acos(n1.dot(n2 * flip).clamp(-1.0, 1.0));
            let across = t.cross(n1);
            let k1 = s1.normal_curvature(uv1, side, across).unwrap().along;
            let k2 = s2.normal_curvature(uv2, side, across).unwrap().along * flip;
            rows.push((len, ang, (k1 - k2).abs()));
        }
        let t0 = curve.jet::<1>(interval.min(), Approach::Above).d[0] * u.sense.sign();
        let t1 = curve.jet::<1>(interval.max(), Approach::Below).d[0] * u.sense.sign();
        let rows = if u.sense.sign() > 0.0 {
            rows
        } else {
            rows.iter()
                .rev()
                .map(|&(l, a, k)| (len - l, a, k))
                .collect()
        };
        runs.push(rows);
        lengths.push(len);
        let [t0, t1] = [t0, t1].map(|t| t.normalized().unwrap().as_vec());
        // where the loop enters the edge, and where it leaves it
        tangents.push(if u.sense.sign() > 0.0 {
            (t0, t1)
        } else {
            (t1, t0)
        });
    }
    let n = runs.len();
    // Corners: where the loop turns more than a degree.
    let corner: Vec<bool> = (0..n)
        .map(|k| {
            tangents[(k + n - 1) % n].1.dot(tangents[k].0) < scx_num::fmath::cos(1f64.to_radians())
        })
        .collect();
    let starts: Vec<f64> = (0..n).map(|k| lengths[..k].iter().sum()).collect();
    let total: f64 = lengths.iter().sum();
    let marks: Vec<f64> = (0..n).filter(|&k| corner[k]).map(|k| starts[k]).collect();
    let (mut ang, mut all, mut clear) = (0.0f64, 0.0f64, 0.0f64);
    for (k, rows) in runs.iter().enumerate() {
        for &(l, a, j) in rows {
            let x = starts[k] + l;
            ang = ang.max(a);
            all = all.max(j);
            let back = marks
                .iter()
                .map(|c| (x - c).rem_euclid(total))
                .fold(f64::INFINITY, f64::min);
            let ahead = marks
                .iter()
                .map(|c| (c - x).rem_euclid(total))
                .filter(|d| *d > 0.0)
                .fold(total, f64::min);
            if marks.is_empty() || back.min(ahead) >= share * (back + ahead) {
                clear = clear.max(j);
            }
        }
    }
    (ang, all, clear)
}

/// The SolidCraft G2 fillet corner (PF1704): a 60 x 40 x 20 block rounded at 5 on the three
/// edges at (60, 40, 20), set back 7 and left open (`blend_open`), its hole patched G2. The
/// pin (SolidCraft `fillet_g2_corners`, its matched fill) on the same corner: largest
/// normal angle 2.44e-2 degrees, curvature jump 3.08e-4 per mm clear of the corners (0.184 at
/// them, the round's 1 / r against the plane's 0). Here the fill is one face, every join
/// proved or measured within a tenth of a degree, its stations within 0.05 degrees and
/// within 5e-3 / r = 1e-3 per mm of the faces' curvature clear of the corners' fades, and
/// the seams read from the result's own surfaces agree.
#[test]
fn the_r5_box_corner_is_filled_g2() {
    let b = scx_make::block(
        &Frame::WORLD,
        [60.0, 40.0, 20.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let at = |p: Point3| {
        b.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let es = vec![
        at(Point3::new(30.0, 40.0, 20.0)),
        at(Point3::new(60.0, 20.0, 20.0)),
        at(Point3::new(60.0, 40.0, 10.0)),
    ];
    let ask = scx_blend::BlendAsk {
        edges: es.clone(),
        size: scx_blend::Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let opts = scx_blend::BlendOptions {
        setbacks: es
            .iter()
            .map(|&edge| scx_blend::SetBack {
                edge,
                vertex: None,
                distance: mm(7.0),
            })
            .collect(),
        ..scx_blend::BlendOptions::default()
    };
    let o = with_cx(|cx| scx_blend::blend_open(&b, &[ask], &opts, cx)).unwrap();
    assert_eq!(o.holes.len(), 1);
    let edges: Vec<EdgeId> = o.holes[0].edges.iter().map(|x| x.edge).collect();
    let p = with_cx(|cx| patch_loop(&o.done.body, &edges, repair::Continuity::G2, &[], 0.0, cx))
        .unwrap();
    let s = &p.done.body;
    assert!(open_edges(s).is_empty());
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1));
    let m = h.matched.unwrap();
    eprintln!("matched: {m:?}");
    assert!(
        m.angle <= m.angle_tol && m.curvature <= m.curvature_tol,
        "{m:?}"
    );
    assert!((m.curvature_tol - 1e-3).abs() < 1e-12, "{m:?}");
    let (ang, all, clear) = seams(s, h.faces[0], scx_make::FADE_SHARE);
    eprintln!(
        "seams: angle {:.4e} deg, jump {all:.4e} all, {clear:.4e} clear",
        ang.to_degrees()
    );
    // Every join proved G1 (its enclosure stops once under the G1 angle, so its bound is
    // not the angle: the seams' samples are).
    assert_eq!(h.joins.len(), 9);
    for j in &h.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{j:?}"
        );
    }
    assert!(ang < 0.05f64.to_radians(), "{ang}");
    // read at an eighth of the fill's own stations: never over what it states
    assert!(clear <= m.curvature, "{clear} {}", m.curvature);
    // The corner stays between the planes' rounds: inside the block.
    let v = vol(s);
    eprintln!("volume {v}");
    assert!(v < 48_000.0 && v > 47_000.0, "{v}");
}

/// The distance from `p` to the surface of `face` of `b`: its certified foot.
fn off_face(b: &Brep, face: FaceId, p: Point3) -> f64 {
    b.face(face)
        .unwrap()
        .surface()
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

/// A matched patch through `points` asked by `spec`: the body closed and proved, every
/// point within the fill's tolerance by the fill's own measure and by the face's certified
/// foot. The patch and its figures.
fn through(b: &Brep, at: &[Point3], spec: &PatchSpec) -> (Brep, FaceId, repair::Matched) {
    let p = with_cx(|cx| patch_edges(b, at, spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Matched, 1));
    let m = p.hole.matched.unwrap();
    eprintln!("through {} points: {m:?}", spec.points.len());
    assert!(m.points <= m.tol && m.deviation <= m.tol, "{m:?}");
    let face = p
        .body
        .solid()
        .unwrap()
        .body
        .body()
        .faces()
        .last()
        .unwrap()
        .id();
    for q in &spec.points {
        let d = off_face(&s, face, *q);
        assert!(d <= m.tol, "{q:?} is {d} off the patch");
    }
    (s, face, m)
}

/// The block `[0, w] x [0, d] x [0, h]` less its top face, and its open edges' middles.
fn open_top(w: f64, d: f64, h: f64) -> (Brep, Vec<Point3>) {
    let b = scx_make::block(
        &Frame::WORLD,
        [w, d, h].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - h).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    opened(&b, &[top])
}

/// SolidCraft's Form Surface fit (repro `patch_through_points_form_surface`): a 10 x 10 x 2
/// box less its top, its rim picked at the edges' middles, G0 through the 3 x 3 cage's
/// middle guide moved by (0.7, -0.4, 1.0). The patch rises through the guide, so the body
/// holds more than the box and less than the box under a slab 1 mm thick.
#[test]
fn a_form_surface_box_top_passes_through_its_guide() {
    let (b, at) = open_top(10.0, 10.0, 2.0);
    let (_, _, v) = iso_through(&b, &at, &[Point3::new(5.7, 4.6, 3.0)], Continuity::G0, 1);
    // The pin's general fill on this case (row PF1849, 303f928276): 245.6249700190 mm^3.
    assert!((v - 245.624_970_019_0).abs() <= 1e-9 * v, "box top {v}");
}

/// The same box top G1 through its guide (row PF1799): no height field is tangent to walls
/// standing square to the top, so the pin's general fill (`fill_iso`) takes it, one tensor
/// patch leaving each wall upward. It closes the body, passes within the tolerance of the
/// guide (the face's certified foot) and holds the walls' tangent planes clear of the
/// corners, where the walls' planes clash (no surface is tangent to two walls at right
/// angles there).
#[test]
fn a_form_surface_box_top_g1_passes_through_its_guide() {
    let (b, at) = open_top(10.0, 10.0, 2.0);
    let guide = Point3::new(5.7, 4.6, 3.0);
    let spec = PatchSpec {
        continuity: Continuity::G1,
        points: vec![guide],
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, 1));
    let face = p.hole.faces[0];
    let d = off_face(&s, face, guide);
    eprintln!("guide off the patch {d:e}");
    // The pin's face tolerance: 1e-6 of the body's size, at least 1e-5 mm.
    assert!(d <= 1e-5, "{d}");
    for j in &p.hole.joins {
        eprintln!("{j:?}");
    }
    let v = vol(&s);
    eprintln!("volume {v}");
    // The pin's general fill on this case (303f928276): 305.4300873285 mm^3, through the
    // guide within 3.24e-7. More than the box (200), less than the box 4 mm tall (400).
    assert!((v - 305.430_087_328_5).abs() <= 1e-6, "{v}");
}

/// The 10 x 20 x 30 block's top through a point 1 above its middle (G0), and the points the
/// fill refuses: one outside the rim, and more than [`MAX_FILL_POINTS`].
#[test]
fn a_box_top_through_a_point_and_points_refused() {
    let (b, at) = open_box();
    let (_, _, v) = iso_through(&b, &at, &[Point3::new(5.0, 10.0, 31.0)], Continuity::G0, 1);
    // The pin's general fill on this case (row PF1849, 303f928276): 6088.8888874030 mm^3.
    assert!((v - 6_088.888_887_403_0).abs() <= 1e-9 * v, "block top {v}");
    let (stage, c) = cause(with_cx(|cx| {
        patch_edges(
            &b,
            &at,
            &PatchSpec {
                points: vec![Point3::new(5.0, 10.0, 31.0), Point3::new(15.0, 10.0, 31.0)],
                ..PatchSpec::default()
            },
            cx,
        )
    }));
    // At G0 through points the pin's general fill takes it (row PF1849) and, as the pin's
    // (303f928276, "not supported yet ... points within 5.10e0"), finds no patch passing
    // within the tolerance of the point outside: its gap is the point's 5.10 from the
    // nearest the fill reaches.
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
                cause: scx_make::PatchError::Unsupported(scx_make::PatchUnsupported::IsoShort {
                    points,
                    folded: false,
                    ..
                }),
                ..
            }))) if (points - 5.1).abs() < 0.01
        ),
        "{c:?}"
    );
    let many = PatchSpec {
        points: vec![Point3::new(5.0, 10.0, 31.0); MAX_FILL_POINTS + 1],
        ..PatchSpec::default()
    };
    let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &many, cx)));
    assert_eq!(
        (stage, c),
        (
            Stage::Params,
            FillCause::Points {
                count: MAX_FILL_POINTS + 1
            }
        )
    );
}

/// A cylinder's end (radius 10, 20 high, turned so its rim's seam is the pin's) through
/// guides over it at G0: 4 on a ring of radius 5 raised 1, and an 8 x 8 grid of 64 inside
/// radius 7 on a dome `1 - (r / 8)^2`. SolidCraft's circular Form Surface cases (4 to 64
/// guides). The pin's general fill takes both (row PF1849): its ring layout, five patches;
/// its volumes (303f928276) 6459.6465219649 and 6401.2360006818 mm^3, here within 6e-7 of
/// them (the wall read from the exact cylinder here, from the pin's forms there, as at G1).
#[test]
fn a_cylinder_end_passes_through_4_and_64_guides() {
    let (b, at, ring) = cylinder_end_ring();
    let (_, _, v) = iso_through(&b, &at, &ring, Continuity::G0, 5);
    assert!((v - 6_459.646_521_964_9).abs() <= 6e-7 * v, "ring {v}");
    let dome: Vec<Point3> = (0..8)
        .flat_map(|i| (0..8).map(move |j| (i, j)))
        .map(|(i, j)| {
            let (x, y) = (-4.9 + 1.4 * f64::from(i), -4.9 + 1.4 * f64::from(j));
            let r2 = x * x + y * y;
            Point3::new(x, y, 21.0 - r2 / 64.0)
        })
        .collect();
    assert_eq!(dome.len(), MAX_FILL_POINTS);
    let (_, _, v) = iso_through(&b, &at, &dome, Continuity::G0, 5);
    // 2.0e-4 of the volume over the pin's (1.29 mm^3), every guide passed (1.3e-6 here,
    // 4.2e-6 the pin's). Both fills are right: here 8 x 8 spans pass every guide. The pin's
    // nearest foot is on the patch of its nearest grid sample, and there it reports a guide
    // 0.119 off a fill passing within 2.1e-6, so it halves to 16 x 16 spans
    // (bug:fill-point-foot-on-first-grid-patch, row PF2022).
    assert!((v - 6_401.236_000_681_8).abs() <= 3e-4 * v, "dome {v}");
}

/// The same cylinder's end G1 to its wall through the ring of 4 guides (row PF1799): no
/// height field leaves an upright wall tangent, and the rim is one closed edge with no
/// corner, so the pin's general fill takes its ring layout (`fill_iso::iso_fill`): the rim
/// in four equal pieces of its parameter, four patches round it and one inside. The
/// cylinder is turned so its rim's seam is where the pin's is (its frame's x towards
/// `(-8.1787, -5.7541)`), the pieces' ends the pin's.
/// The cylinder's end of [`a_cylinder_end_g1_passes_through_4_guides_in_a_ring`] opened,
/// its rim's picks and the ring of 4 guides.
fn cylinder_end_ring() -> (Brep, Vec<Point3>, Vec<Point3>) {
    let x = Vec3::new(-8.178_681_931_579_773, -5.754_056_122_601_736, 0.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let c = scx_make::cylinder(
        &frame,
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let top = c
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 20.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let (b, at) = opened(&c, &[top]);
    let ring: Vec<Point3> = (0..4)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::FRAC_PI_2 + 0.3;
            Point3::new(
                5.0 * scx_num::fmath::cos(a),
                5.0 * scx_num::fmath::sin(a),
                21.0,
            )
        })
        .collect();
    (b, at, ring)
}

#[test]
fn a_cylinder_end_g1_passes_through_4_guides_in_a_ring() {
    let (b, at, ring) = cylinder_end_ring();
    let spec = PatchSpec {
        continuity: Continuity::G1,
        points: ring.clone(),
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, 5));
    let gap = ring
        .iter()
        .map(|g| {
            p.hole
                .faces
                .iter()
                .map(|f| off_face(&s, *f, *g))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    for j in p.hole.joins.iter().chain(&p.hole.inner) {
        eprintln!("{j:?}");
    }
    let v = vol(&s);
    eprintln!("guides off the patch {gap:e}, volume {v}");
    // The pin's face tolerance: 1e-6 of the body's size, at least 1e-5 mm.
    assert!(gap <= 1e-5, "{gap}");
    // The pin's general fill on this case: 6696.1790165574 mm^3 (22d4cd3e4c, its fill solved
    // about a point of the fill, #2501467; 303f928276: 6696.1835821933), through the guides
    // within 1.385e-6, five faces. Here 6696.1777 (1.3845e-6): the faces across are read from
    // the exact cylinder, the pin's from its own forms (2e-7 of the volume apart).
    assert!((v - 6_696.179_016_557_4).abs() <= 5e-3, "{v}");
}

/// A regular pentagonal prism (radius 10, 5 high) less its top, G1 to its walls through a
/// point 1 above (row PF1799): five sides each a corner take the pin's centre layout
/// (`fill_iso::iso_fill`), five patches about the middle. The walls stand at 108 degrees, so
/// no surface is tangent to both at a corner; past the corners' shares the patches cannot
/// turn upright within the angle tolerance in the finest space, and the fill is refused as
/// short (the pin refuses it too, at 303f928276: its normals 0.4103 degrees off the walls'
/// beyond the edges' lean, here 0.18).
#[test]
fn a_pentagon_top_g1_is_short_as_the_pins() {
    let d = Document::default();
    let c: Vec<Point2> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point2::new(10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a))
        })
        .collect();
    let segs = (0..5)
        .map(|k| Segment::line(c[k], c[(k + 1) % 5]))
        .collect();
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let prism = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &d)
        .unwrap()
        .body;
    let top = prism
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - 5.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    let (b, at) = opened(&prism, &[top]);
    let guide = Point3::new(0.5, -0.5, 6.0);
    let spec = PatchSpec {
        continuity: Continuity::G1,
        points: vec![guide],
        ..PatchSpec::default()
    };
    let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
                cause: scx_make::PatchError::Unsupported(scx_make::PatchUnsupported::IsoShort {
                    folded: false,
                    ..
                }),
                ..
            })))
        ),
        "{c:?}"
    );
}

/// The ball corner G1 through the ball's own point on the corner's diagonal: the ball is a
/// surface G1 to the rounds through it, so the fill exists; it stays within the corner cube.
#[test]
fn the_ball_corner_g1_through_a_point_on_the_ball() {
    let (b, at, truth) = ball_less();
    // The ball's centre is 3 in from the block's corner it rounds; the open edges' middles
    // lie on the ball's three rims, so the corner they surround is the nearest block corner.
    let mid = at
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |a, p| a + p.to_vec())
        * (1.0 / 3.0);
    let corner = Point3::new(
        if mid.x > 15.0 { 30.0 } else { 0.0 },
        if mid.y > 10.0 { 20.0 } else { 0.0 },
        if mid.z > 5.0 { 10.0 } else { 0.0 },
    );
    let inward = Vec3::new(
        if corner.x > 0.0 { -1.0 } else { 1.0 },
        if corner.y > 0.0 { -1.0 } else { 1.0 },
        if corner.z > 0.0 { -1.0 } else { 1.0 },
    );
    let centre = corner + inward * 3.0;
    let on_ball = centre - inward * (3.0 / 3f64.sqrt());
    let spec = PatchSpec {
        continuity: Continuity::G1,
        points: vec![on_ball],
        ..PatchSpec::default()
    };
    let (s, _, m) = through(&b, &at, &spec);
    assert!(
        m.angle <= m.angle_tol && m.curvature_tol.is_infinite(),
        "{m:?}"
    );
    assert!((vol(&s) - truth).abs() < 27.0, "{} {truth}", vol(&s));
}

/// The fill's faces through `guides` at `continuity` (the pin's general fill, `Fill::Iso`,
/// `faces` faces): the body closed, every guide within the pin's face tolerance (1e-6 of the
/// body's size, at least 1e-5 mm) of the nearest face's certified foot. The body, the
/// largest guide gap and the volume.
fn iso_through(
    b: &Brep,
    at: &[Point3],
    guides: &[Point3],
    continuity: Continuity,
    faces: usize,
) -> (Brep, f64, f64) {
    let spec = PatchSpec {
        continuity,
        points: guides.to_vec(),
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(b, at, &spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, faces));
    // The record (PF3322): the general fill's jumps from order 2 are read at its stations, so
    // its faces owe their proof (`Owed::IsoOrderJump`) at G2 and not below.
    let iso = p
        .hole
        .iso
        .unwrap_or_else(|| panic!("an iso fill carries what it reached"));
    let owes = scx_brep::op::sampled_warnings(&s).iter().any(|w| {
        w.kind
            == scx_brep::op::WarningKind::Sampled {
                owed: scx_num::cert::Owed::IsoOrderJump,
            }
    });
    if continuity == Continuity::G2 {
        assert!(owes, "G2 iso fill: jumps[2] is sampled");
        assert!(iso.jumps[2].is_finite(), "{iso:?}");
        assert!(iso.jumps[3..].iter().all(|&j| j == 0.0), "{iso:?}");
    } else {
        assert!(!owes, "below G2 no order-k jump is read");
        assert!(iso.jumps.iter().all(|&j| j == 0.0), "{iso:?}");
    }
    let gap = guides
        .iter()
        .map(|g| {
            p.hole
                .faces
                .iter()
                .map(|f| off_face(&s, *f, *g))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    let v = vol(&s);
    eprintln!("guides off the patch {gap:e}, volume {v}");
    assert!(gap <= 1e-5, "{gap}");
    (s, gap, v)
}

/// The Form Surface box top asked G2 through its guide (row PF1848): the pin's general fill
/// at order 2 (`fill_iso`'s jets and `linkage_rows`), one patch whose height jet across each
/// wall is the wall's (flat) clear of the corners. The walls are planes, so G2 to them is a
/// patch leaving each wall upright and straight across it: a little less volume than G1's.
#[test]
fn a_form_surface_box_top_g2_passes_through_its_guide() {
    let (b, at) = open_top(10.0, 10.0, 2.0);
    let (_, _, v) = iso_through(&b, &at, &[Point3::new(5.7, 4.6, 3.0)], Continuity::G2, 1);
    // The pin's general fill on this case (303f928276): 305.3041556195 mm^3, through the
    // guide within 1.48e-6 (G1: 305.4300873285).
    assert!((v - 305.304_155_619_5).abs() <= 1e-6, "{v}");
}

/// The cylinder's end G2 to its wall through the ring of 4 guides (row PF1848): the pin's
/// ring layout at order 2, five faces, each patch on the rim matching the wall's height jet
/// across it (the wall curves along the rim, so the patch must too).
#[test]
fn a_cylinder_end_g2_passes_through_4_guides_in_a_ring() {
    let (b, at, ring) = cylinder_end_ring();
    let (_, _, v) = iso_through(&b, &at, &ring, Continuity::G2, 5);
    // The pin's general fill on this case (bce254529d, its ring cut at the rim's own vertex
    // since #27981; 6677.3843693363 before): 6677.3796429602 mm^3, through the guides within
    // 1.29e-7, five faces (G1: 6696.1787611316). The faces across are read from the exact
    // cylinder here, the pin's from its own forms, as at G1.
    assert!((v - 6_677.379_642_960_2).abs() <= 5e-3, "{v}");
}

/// The largest angle between the two faces' normals at 63 stations inside each of `joins` (a
/// pole at an end has no normal).
fn turned(body: &Brep, joins: &[repair::Join]) -> f64 {
    let mut worst = 0.0f64;
    for j in joins {
        let e = body.edge(j.edge).unwrap();
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            panic!("{j:?}");
        };
        for i in 1..64 {
            let t = interval.min() + interval.length() * f64::from(i) / 64.0;
            let n: Vec<Vec3> = e
                .uses()
                .map(|u| {
                    let scx_brep::UseGeom::Pcurve { curve, .. } = u.geom() else {
                        panic!("{j:?}");
                    };
                    let side = [scx_nurbs::Approach::Above; 2];
                    let s = u.face().surface();
                    s.normal(curve.point(t), side).unwrap().as_vec()
                })
                .collect();
            let sine = n[0].cross(n[1]).length();
            worst = worst.max(scx_num::fmath::atan2(sine, n[0].dot(n[1]).abs()));
        }
    }
    worst
}

/// `spec` with its crown on the hole picked by `at` of `b`: the general fill (`Fill::Iso`,
/// `faces` faces), the body closed. The hole, the body's volume and the largest angle measured
/// across the hole's edges.
fn crowned(b: &Brep, at: &[Point3], spec: &PatchSpec, faces: usize) -> (repair::Hole, f64, f64) {
    let p = with_cx(|cx| patch_edges(b, at, spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, faces));
    let v = vol(&s);
    eprintln!(
        "crown {} {:?}: volume {v}, joins {:e} rad, inner {:e} rad",
        spec.crown,
        spec.continuity,
        worst(&p.hole.joins),
        worst(&p.hole.inner)
    );
    let wall = turned(&s, &p.hole.joins);
    (p.hole, v, wall)
}

/// The Form Surface box top crowned at G1 with no guide (row PF1848): the pin's general fill
/// crowned (`fill_iso::crowned`), one patch, its middle raised (lowered) by the crown times
/// the loop's size where the walls' tangent rows are kept, so it still meets each wall G1.
#[test]
fn a_box_top_crowned_at_g1_is_the_pins_general_fill_crowned() {
    let (b, at) = open_top(10.0, 10.0, 2.0);
    // The pin's general fill on this case (303f928276): crown 0.25 614.8722344698 mm^3,
    // -0.25 192.8054380114 mm^3, normals within 0.0374 degrees of the walls'.
    for (crown, pin) in [(0.25, 614.872_234_469_8), (-0.25, 192.805_438_011_4)] {
        let spec = PatchSpec {
            continuity: Continuity::G1,
            crown,
            ..PatchSpec::default()
        };
        let (_, v, _) = crowned(&b, &at, &spec, 1);
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{crown}: {v} vs the pin's {pin}"
        );
    }
    // At G2 the pin's general fill holds no patch within its tolerances on this loop, crowned
    // or not ("not supported yet: a patch on these edges within the tolerances").
    let spec = PatchSpec {
        continuity: Continuity::G2,
        crown: 0.25,
        ..PatchSpec::default()
    };
    let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
    eprintln!("G2 crowned: {c:?}");
    assert_eq!(stage, Stage::Make);
    assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Unsupported);
}

/// The cylinder's end crowned at G1 and G2 with no guide (row PF1848): the ring layout
/// crowned, five faces, each held to the wall. The pin's crown moves each patch's control
/// points along that patch's own normals, so the patches no longer meet tangent across the
/// spokes: scx proves the same kink on the inner joins as the pin's report gives
/// (`normal_deviation` across the spokes), recorded in docs/12 (`fill-crown-spoke-kink`).
#[test]
fn a_cylinder_end_crowned_is_the_pins_ring_crowned() {
    let (b, at, _) = cylinder_end_ring();
    // The pin's general fill on this case: its volume (pin 22d4cd3e4c, which solves the free
    // points about a point of the fill, #2501467; 303f928276's were 12977.3160242299,
    // 5939.6954368490, 12929.8649183892 and 5959.2297694409) and its report's largest normal
    // angle at a station (radians; the spokes', 303f928276).
    let pin = [
        (Continuity::G1, 0.25, 12_977.415_159_269_8, 0.254_023),
        (Continuity::G1, -0.25, 5_939.717_065_641_9, 1.060_746),
        (Continuity::G2, 0.25, 12_929.991_155_331_9, 0.420_330),
        (Continuity::G2, -0.25, 5_959.268_366_297_4, 2.261_804),
    ];
    for (g, crown, volume, spoke) in pin {
        let spec = PatchSpec {
            continuity: g,
            crown,
            ..PatchSpec::default()
        };
        let (hole, v, wall) = crowned(&b, &at, &spec, 5);
        // The faces across are read from the exact cylinder here, the pin's from its own
        // forms, as uncrowned (a few parts in a million).
        assert!(
            (v - volume).abs() <= 5e-6 * volume,
            "{g:?} {crown}: {v} vs {volume}"
        );
        // The wall is held as uncrowned: the crown keeps the rows the sides hold.
        // Measured, and every edge proved (the proof stops at the first bound under G1's).
        assert!(wall <= 1e-3, "{g:?} {crown}: {wall}");
        proved(&hole.joins);
        let kink = worst(&hole.inner);
        assert!(kink > G1_ANGLE, "{g:?} {crown}: {kink}");
        assert!(
            (kink - spoke).abs() <= 0.25 * spoke,
            "{g:?} {crown}: {kink} vs {spoke}"
        );
    }
}

/// A crown through guides (row PF1848): the crown moves the fill off its guides, refused
/// as the pin refuses it ("the crowned fill does not meet the guide tolerance"); at G0 a
/// crown through points is refused as the pin's "a crown on a patch through points with no
/// g1 or higher edge".
#[test]
fn a_crown_through_guides_is_refused_as_the_pins() {
    let (b, at) = open_top(10.0, 10.0, 2.0);
    let guide = vec![Point3::new(5.7, 4.6, 3.0)];
    for g in [Continuity::G1, Continuity::G2] {
        let spec = PatchSpec {
            continuity: g,
            points: guide.clone(),
            crown: 0.25,
            ..PatchSpec::default()
        };
        let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
        eprintln!("{g:?}: {c:?}");
        assert_eq!(stage, Stage::Make);
        assert!(
            matches!(
                c,
                FillCause::Patch(RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
                    cause: scx_make::PatchError::Refused(
                        scx_make::PatchRefusal::CrownMissesPoints { .. }
                    ),
                    ..
                })))
            ),
            "{g:?}: {c:?}"
        );
    }
    let spec = PatchSpec {
        points: guide,
        crown: 0.25,
        ..PatchSpec::default()
    };
    let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
    assert_eq!(stage, Stage::Make);
    assert_eq!(
        c,
        FillCause::Patch(RepairError::Cause(RepairCause::Patch(
            PatchCause::CrownAtG0 {
                crown: 0.25,
                points: 1
            }
        )))
    );
    assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Unsupported);
}

/// The right triangle (0, 0), (10, 0), (0, 10) extruded 0 to 2, less its top: the rim and
/// its picks.
fn triangle_top() -> (Brep, Vec<Point3>) {
    let d = Document::default();
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(0.0, 10.0),
    ];
    let segs = (0..3)
        .map(|k| Segment::line(c[k], c[(k + 1) % 3]))
        .collect();
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let prism = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(2.0)), &d)
        .unwrap()
        .body;
    let top = prism
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - 2.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    opened(&prism, &[top])
}

/// The 10 x 10 x 2 prism whose side on `y = 0` is two edges split at `(5, 0)`, less its top,
/// and its open edges' middles.
fn split_top() -> (Brep, Vec<Point3>) {
    top_of(&[
        Point2::new(0.0, 0.0),
        Point2::new(5.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(10.0, 10.0),
        Point2::new(0.0, 10.0),
    ])
}

/// The regular hexagon of radius 10 about the origin, a corner on `+x`, its first side
/// split at its middle (seven edges, six corners), as a prism 2 tall less its top.
fn split_hexagon_top(at: f64) -> (Brep, Vec<Point3>) {
    let mut c = Vec::new();
    for k in 0..6 {
        let a = f64::from(k) * core::f64::consts::TAU / 6.0;
        c.push(Point2::new(
            10.0 * scx_num::fmath::cos(a),
            10.0 * scx_num::fmath::sin(a),
        ));
        if k == 0 {
            let b = core::f64::consts::TAU / 6.0;
            c.push(Point2::new(
                10.0 * (1.0 - at) + 10.0 * at * scx_num::fmath::cos(b),
                10.0 * at * scx_num::fmath::sin(b),
            ));
        }
    }
    top_of(&c)
}

/// The prism 2 tall on the polygon `c`, less its top, and its open edges' middles.
fn top_of(c: &[Point2]) -> (Brep, Vec<Point3>) {
    let d = Document::default();
    let n = c.len();
    let segs = (0..n)
        .map(|k| Segment::line(c[k], c[(k + 1) % n]))
        .collect();
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let prism = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(2.0)), &d)
        .unwrap()
        .body;
    let top = prism
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - 2.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    opened(&prism, &[top])
}

/// A regular pentagon's top (radius 10, the prism 2 tall) G0 through a guide off its
/// middle (row PF1849): the pin's general fill, five patches about a centre. The guide
/// stands over a patch beside a seam, where the pin's nearest point is the seam's on either
/// patch by rounding. The pin's volume (22d4cd3e4c, its fill solved about a point of the
/// fill, #2501467): 584.1228091675 mm^3 (303f928276: 584.1228018428).
#[test]
fn a_pentagon_top_g0_through_a_guide_is_the_pins_general_fill() {
    let pentagon: Vec<Point2> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point2::new(10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a))
        })
        .collect();
    let (b, at) = top_of(&pentagon);
    let (_, _, v) = iso_through(&b, &at, &[Point3::new(0.5, -0.5, 3.0)], Continuity::G0, 5);
    // 5.0e-9 off: the fill's tolerance is 1e-6 of the vertices' enclosing ball's diameter,
    // as the pin's (PF2023; with their box diagonal, 2.77e-5 against 2.01e-5, it was 3.2e-8
    // off, the guide's weight scaling with the tolerance).
    assert!((v - 584.122_809_167_5).abs() <= 6e-9 * v, "pentagon {v}");
}

/// A top whose side on `y = 0` is two edges (five edges, four corners) G1 through a guide
/// (row PF1848): the pin's `loop_sides` chains the two edges into one side of one patch,
/// laid on it by their lengths, so the fill is one tensor patch as on a plain box top. The
/// pin's general fill on this case through `(3, 3, 3)`: 318.2495743468 mm^3 (22d4cd3e4c, its
/// fill solved about a point of the fill, #2501467; 303f928276: 318.2500707070), its normals
/// within 0.0371 degrees of the walls' clear of the corners (303f928276).
#[test]
fn a_top_with_a_side_of_two_edges_takes_one_patch() {
    let (b, at) = split_top();
    let guide = Point3::new(3.0, 3.0, 3.0);
    let spec = PatchSpec {
        continuity: Continuity::G1,
        points: vec![guide],
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    let s = p.body.solid().unwrap().body.body().clone();
    assert!(open_edges(&s).is_empty());
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, 1));
    assert_eq!(p.hole.edges.len(), 5);
    assert!(off_face(&s, p.hole.faces[0], guide) <= 1e-5);
    let v = vol(&s);
    eprintln!(
        "split top: volume {v}, joins {:e} rad",
        worst(&p.hole.joins)
    );
    let pin = 318.249_574_346_8;
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} vs the pin's {pin}");
}

/// Crowned at G1 with no guide (row PF1848), a side of two edges: the crown moves the
/// control points either side of the joint by different amounts, so the patch creases
/// across it, refused as the pin's stitch refuses it ("a G1 or C0 discontinuity across a
/// knot value", 303f928276). The box top's joint is inside its one patch; on the hexagon
/// with its first side split three tenths along, inside the first patch about the centre.
#[test]
fn a_side_of_two_edges_crowned_is_refused_as_the_pins() {
    for (b, at) in [split_top(), split_hexagon_top(0.3)] {
        let spec = PatchSpec {
            continuity: Continuity::G1,
            crown: 0.25,
            ..PatchSpec::default()
        };
        let (stage, c) = cause(with_cx(|cx| patch_edges(&b, &at, &spec, cx)));
        assert_eq!(stage, Stage::Make);
        assert!(
            matches!(
                c,
                FillCause::Patch(RepairError::Cause(RepairCause::Patch(PatchCause::Patch {
                    cause: scx_make::PatchError::Unsupported(
                        scx_make::PatchUnsupported::Creased { .. }
                    ),
                    ..
                })))
            ),
            "{c:?}"
        );
        assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Unsupported);
    }
}

/// The hexagon top with its first side split at its middle (seven edges, six corners)
/// crowned at G1 (row PF1848): the joint falls where the side's two patches about the
/// centre meet, so the fill is the plain hexagon's, as the pin's is (3167.8379181598 and
/// 3167.8379181642 mm^3 at 303f928276). Row PF1909: each half side takes as many stations
/// as its patch side's space asks, as the pin's; with half as many the fill stood 6.5e-5 of
/// the volume off the pin's (3168.0435907368).
#[test]
fn a_hexagon_top_split_at_a_spoke_crowned_is_the_plain_hexagons() {
    let corners: Vec<Point2> = (0..6)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 6.0;
            Point2::new(10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a))
        })
        .collect();
    let spec = PatchSpec {
        continuity: Continuity::G1,
        crown: 0.25,
        ..PatchSpec::default()
    };
    let mut volumes = Vec::new();
    for (b, at) in [top_of(&corners), split_hexagon_top(0.5)] {
        let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
        let s = p.body.solid().unwrap().body.body().clone();
        assert!(open_edges(&s).is_empty());
        assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Iso, 6));
        assert_eq!(p.hole.edges.len(), at.len());
        volumes.push(vol(&s));
    }
    let [plain, split] = volumes[..] else {
        unreachable!()
    };
    assert!((split - plain).abs() <= 1e-9 * plain, "{split} vs {plain}");
    let pin = 3_167.837_918_159_8;
    assert!(
        (split - pin).abs() <= 1e-9 * pin,
        "{split} vs the pin's {pin}"
    );
}

/// The triangle's top crowned at G1 (row PF1848): three corners take the pin's general fill
/// on one patch about a pole (its side `u = 0` collapsed to the first corner), crowned, one
/// face meeting each wall G1. A crowned pole is not symmetric, so the volume turns on which
/// corner is the pole: here the loop's first, `(0, 0)`, whatever the picks' order; the pin
/// takes the first corner of the last edge picked (docs/12 `fill-pole-pick-order`). The pin's
/// general fill on this case (303f928276) with its pole at `(0, 0)` (the open edges picked in
/// record order rotated by two): crown 0.25 279.3433288116 mm^3, its normals within 0.0231
/// degrees of the walls' clear of the corners; at its default `(10, 0)`, 297.5676665111.
#[test]
fn a_triangle_top_crowned_at_g1_is_the_pins_pole_crowned() {
    let (b, at) = triangle_top();
    let spec = PatchSpec {
        continuity: Continuity::G1,
        crown: 0.25,
        ..PatchSpec::default()
    };
    let pin = 279.343_328_811_6;
    for turn in 0..3 {
        let mut at = at.clone();
        at.rotate_left(turn);
        let (h, v, _) = crowned(&b, &at, &spec, 1);
        assert!((v - pin).abs() <= 1e-6 * pin, "{v} vs the pin's {pin}");
        assert_eq!(h.edges.len(), 3);
    }
}

/// Tops G1 to their walls with no guide and no crown (row PF1910): the pin's
/// `patch_edges_report` sends every spec but the plain G0 one to its general fill, so these
/// loops, no height field tangent to upright walls, take `iso_fill` as the pin's do (they
/// were the tangent n-sided patch's, which refused each). The pin's volumes (22d4cd3e4c, its
/// fill solved about a point of the fill, #2501467; 303f928276's in brackets): the box top
/// 353.5201040164 (the same), the top with a side of two edges 353.3993694792
/// (353.3994432702), the triangle with its pole at `(0, 0)` 138.2264174816 (the same; at the
/// pin's default pole, the first corner of the last edge picked, 141.9309557588: docs/12
/// `fill-pole-pick-order`), the hexagon 1309.3624758790 (1309.3624760128; split at a spoke
/// 1309.3624758808, 1309.3624760139), the pentagon 2 tall 1137.9326313579 (1137.9326315693),
/// and the cylinder's end in a ring 7316.6725894376 (7316.6494770939; here 3.1e-7 of it off:
/// its wall read from the exact cylinder here, from the pin's forms there, and its rim's
/// pieces in standard form where the pin's carry `corner_scales`, row PF4900; 1.4e-7 of it is
/// the last place of a spoke's gluing, row PF11841).
#[test]
fn tops_g1_with_no_guide_are_the_pins_general_fill() {
    let ring = |n: u32| -> Vec<Point2> {
        (0..n)
            .map(|k| {
                let a = f64::from(k) * core::f64::consts::TAU / f64::from(n);
                Point2::new(10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a))
            })
            .collect()
    };
    let (cylinder, rim, _) = cylinder_end_ring();
    let cases = [
        (
            "box top",
            open_top(10.0, 10.0, 2.0),
            1,
            353.520_104_016_4,
            1e-9,
        ),
        ("split side", split_top(), 1, 353.399_369_479_2, 1e-8),
        ("triangle", triangle_top(), 1, 138.226_417_481_6, 1e-9),
        ("hexagon", top_of(&ring(6)), 6, 1_309.362_475_879_0, 1e-9),
        (
            "hexagon split",
            split_hexagon_top(0.5),
            6,
            1_309.362_475_880_8,
            1e-9,
        ),
        ("pentagon", top_of(&ring(5)), 5, 1_137.932_631_357_9, 1e-9),
        (
            "cylinder end",
            (cylinder, rim),
            5,
            7_316.672_589_437_6,
            4e-7,
        ),
    ];
    let spec = PatchSpec {
        continuity: Continuity::G1,
        ..PatchSpec::default()
    };
    for (name, (b, at), faces, pin, rel) in cases {
        let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
        let s = p.body.solid().unwrap().body.body().clone();
        assert!(open_edges(&s).is_empty(), "{name}");
        assert_eq!(
            (p.hole.fill, p.hole.faces.len()),
            (Fill::Iso, faces),
            "{name}"
        );
        let v = vol(&s);
        eprintln!("{name}: volume {v}, inner {:e} rad", worst(&p.hole.inner));
        assert!(
            (v - pin).abs() <= rel * pin,
            "{name}: {v} vs the pin's {pin}"
        );
    }
}
