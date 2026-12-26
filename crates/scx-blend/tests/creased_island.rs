// Written for solidcorex. Apache-2.0.
//! Row `PF2725`: an island on a rod whose wall profile's lines and arcs meet within a crease
//! far below what the chamfer resolves, chamfered round its foot.
//!
//! The part is a rod of radius 19.75 about z with an island standing out of it along x: a
//! rounded rectangle 5 by 8 with corners of radius 1.5, extruded along x from the rod's axis
//! to x = 21. The floor loop, where the island's walls meet the rod, is eight edges. Each arc of
//! the profile starts `CREASE` radians round from the point where it would meet its line
//! tangent, so the wall's line and arc faces fold by that much along their side edges, as a
//! profile's endpoints rounded to a few `1e-8` leave them (SolidCraft's thin groove). A
//! chamfer of 0.3 cannot tell the fold from tangency: the balls either side stand within the
//! body's zone of each other, so the side edges read smooth and the chamfer runs round the
//! loop as it does on the tangent profile. Read sharp, the side edges joined the chamfers
//! across them on a plane that one wall's rail leaves its face before reaching, and the
//! chamfer was refused (`JoinUncrossed`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, Chamfer, InsertError, PlanError, Size, SizeError, TraceEnd, TraceError, blend, plan,
    sides,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The fold (radians) at each of the profile's four line-to-arc joins: SolidCraft's groove
/// walls fold by 3.7e-8 to 1.0e-7.
const CREASE: f64 = 4e-8;

/// The floor's radius.
const FLOOR: f64 = 19.75;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::default(), f)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn extruded(segs: Vec<Segment>, frame: &Frame, from: f64, to: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// The island's profile, `(y, z)`, counter-clockwise: each arc runs from `crease` radians on
/// from its tangent point to `crease` radians short of the other, and the lines between them
/// meet its ends, folded by `crease` there.
fn profile(crease: f64) -> Vec<Segment> {
    let p = Point2::new;
    let r = 1.5;
    // each corner's centre and the angle (half turns) its arc starts at, were it tangent
    let corners = [
        (p(1.0, -2.5), -0.5),
        (p(1.0, 2.5), 0.0),
        (p(-1.0, 2.5), 0.5),
        (p(-1.0, -2.5), 1.0),
    ];
    let at = |c: Point2, turns: f64| {
        let a = turns * core::f64::consts::PI;
        p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a))
    };
    let off = crease / core::f64::consts::PI;
    let mut segs = Vec::new();
    for (k, (c, a0)) in corners.iter().enumerate() {
        let (next, b0) = corners[(k + 1) % 4];
        let end = at(*c, a0 + 0.5 - off);
        segs.push(Segment::arc(*c, at(*c, a0 + off), end, Sense::Forward));
        segs.push(Segment::line(end, at(next, b0 + off)));
    }
    segs
}

/// The rod with the island of `profile(crease)` on it.
fn part(crease: f64) -> Brep {
    // the rod's seam on its far side, away from the island
    let back = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let rod = extruded(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            FLOOR,
            Sense::Forward,
        )],
        &back,
        -10.0,
        10.0,
    );
    let across = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let island = extruded(profile(crease), &across, 0.0, 21.0);
    with_cx(|cx| boolean(&rod, &island, BooleanOp::Union, cx).unwrap().body)
}

/// Whether `e`'s faces are two, one of them the floor.
fn on_floor(body: &Brep, e: EdgeId) -> bool {
    let edge = body.edge(e).unwrap();
    let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
    let floor = |f| match body.face(f).unwrap().surface() {
        Surface::Cylinder(c) => (c.radius().mm() - FLOOR).abs() < 1e-9,
        _ => false,
    };
    let mid_z = match edge.shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z,
        EdgeShape::Collapsed => f64::INFINITY,
    };
    faces.len() == 2 && faces[0] != faces[1] && faces.iter().any(|f| floor(*f)) && mid_z.abs() < 5.0
}

/// The floor loop: the eight edges where the island's walls meet the rod.
fn floor_loop(body: &Brep) -> Vec<EdgeId> {
    let edges: Vec<_> = body
        .edges()
        .map(Edge::id)
        .filter(|e| on_floor(body, *e))
        .collect();
    assert_eq!(edges.len(), 8);
    edges
}

/// How far apart the two links joined at each vertex of the floor loop end on the floor, as
/// planned.
fn floor_gaps(body: &Brep, asks: &[BlendAsk]) -> Vec<(Point3, f64)> {
    let tol = body.resolution().approx();
    let plan = plan(body, asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let runs = plan.chains()[0].trace().unwrap().runs();
    let floor = runs[0]
        .faces()
        .into_iter()
        .find(|f| runs.iter().all(|r| r.faces().contains(f)))
        .unwrap();
    let mut ends = Vec::new();
    for r in runs {
        let j = usize::from(r.faces()[1] == floor);
        let s = &r.blend().supports()[j];
        for (end, t) in r.ends()[j].into_iter().zip(r.rails()[j]) {
            let TraceEnd::Join { vertex } = end else {
                panic!("{end:?}");
            };
            ends.push((vertex, s.surface().point(s.rail().point(t))));
        }
    }
    let mut gaps = Vec::new();
    for (k, (v, p)) in ends.iter().enumerate() {
        if let Some((_, q)) = ends[..k].iter().find(|(w, _)| w == v) {
            gaps.push((body.vertex(*v).unwrap().point(), p.distance(*q)));
        }
    }
    assert_eq!(gaps.len(), 8);
    gaps
}

/// The island's side edges: where its walls' lines and arcs meet, along x.
fn side_edges(body: &Brep) -> Vec<EdgeId> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
            (b - a).normalized().is_some_and(|along| {
                along.as_vec().x.abs() > 1.0 - 1e-12 && a.z.abs() > 2.4 && a.y.abs() > 0.9
            })
        })
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 8, "four lines met at both ends of four arcs");
    edges
}

/// The chamfer of 0.3 round the part's floor loop.
fn floor_chamfer(part: &Brep) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: floor_loop(part),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.3))),
        section: Section::Chord,
    }]
}

/// The volume and its estimated error.
fn vol(b: &Brep) -> (f64, f64) {
    let v = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// The part chamfered 0.3 round its floor loop, checked Full and Solid: the volume the
/// chamfer adds, and the most it may stand from the true one's by the measures' estimated
/// errors and what the kernel claims of the faces the chamfer made (each within its recorded
/// accuracy, at least the zone, of its true surface, moving the volume by that times its
/// area).
fn chamfer_added(part: &Brep) -> (f64, f64) {
    chamfer_added_under(part, Proofs::default())
}

/// [`chamfer_added`] under `proofs`.
fn chamfer_added_under(part: &Brep, proofs: Proofs) -> (f64, f64) {
    let out = under(proofs, |cx| blend(part, &floor_chamfer(part), cx))
        .unwrap()
        .done
        .body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    let zone = out.resolution().zone().mm();
    let mut claimed = 0.0;
    for f in out.faces().filter(|f| part.face(f.id()).is_none()) {
        let claim = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
        let area = face_area(
            f,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        claimed += claim * (area.value + area.error);
    }
    let ((after, e0), (before, e1)) = (vol(&out), vol(part));
    (after - before, e0 + e1 + claimed)
}

/// The side edges read as blended edges ([`sides`]) keep the knife-edge rule to rounding:
/// the fold of `CREASE` shows its sides at any size, so a round of such an edge builds or
/// refuses as it did; only a side edge beside or across a round reads it smooth.
#[test]
fn a_creased_edge_read_for_rounding_it_shows_its_sides() {
    let part = part(CREASE);
    for e in side_edges(&part) {
        for size in [0.3, 3000.0] {
            let read = sides(&part, e, size, &mut Budget::unlimited(), &Stop::new());
            assert!(read.is_ok(), "{e:?} at {size}: {read:?}");
        }
    }
}

/// A fold just past what the chamfer resolves, `ABOVE` (the bound at 0.3 is
/// `2 atan(1e-5 / 0.6)`, 3.33e-5): the side edges stay sharp, and the Joins across them join on one
/// section. At four of them it stands past the arc's end, on the line's length of the loop, and the
/// arc's chamfer runs on along the line to it: carried on round the arc it missed the line's by
/// `l^2 / 2r`, and the chamfer was refused. It adds the derived volume ([`HELD_FROM_EDGE`]). The Full
/// check finds no fault, and leaves two pairs open: at two of the joints, the arc's chamfer and its
/// piece past the vertex, whose nets it has no room to cross. Once it decides them, this asks for
/// a clean body.
#[test]
fn a_chamfer_across_a_crease_just_past_its_resolution_adds_the_derived_volume() {
    const ABOVE: f64 = 4e-5;
    let truth = HELD_FROM_EDGE[0].1;
    let part = part(ABOVE);
    for (at, gap) in floor_gaps(&part, &floor_chamfer(&part)) {
        assert!(gap < 1e-8, "{at:?}: {gap}");
    }
    let out = with_cx(|cx| blend(&part, &floor_chamfer(&part), cx))
        .unwrap()
        .done
        .body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert_eq!((found.class, found.list.len()), (Class::Solid, 0));
    let open = &found.undecided;
    assert!(
        open.len() == 2
            && open
                .iter()
                .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{open:?}"
    );
    // both volumes to 1e-12, the derived one to 1e-7
    let added = vol(&out).0 - vol(&part).0;
    assert!(
        (added - truth).abs() < 1e-6,
        "{added} against the derived {truth}"
    );
}

/// The chamfer round the creased island builds, Full-clean, and adds what it adds round the
/// tangent island, within both builds' claims: the creased profile stands within
/// `1.5 CREASE^2` of the tangent one, far below what they resolve.
#[test]
fn a_chamfer_round_a_creased_island_runs_on_as_round_a_tangent_one() {
    let (creased, e0) = chamfer_added(&part(CREASE));
    let (tangent, e1) = chamfer_added(&part(0.0));
    assert!(tangent > 0.9, "{tangent}");
    assert!(
        (creased - tangent).abs() <= e0 + e1,
        "{creased} against {tangent}, within {}",
        e0 + e1
    );
}

/// The chamfer of 0.3 round the floor loop held from the edge (rows `PF4992`, `PF5145`, ruling
/// D50 b, ruling D59: the floor, the rod of radius [`FLOOR`], bends in the section, so each
/// foot is the distance asked along its face's section from the loop's point in the plane
/// square to it), derived
/// independently of scx: the sections in the loop's normal planes (the region between the
/// rod's and the wall's section curves, read from their closed forms, and the chord between
/// the feet) swept along the loop (the area less the loop's curvature against the section's
/// first moment), Gauss-Legendre over each of the profile's eight pieces, plus at each fold
/// the mitre's wedge (twice the half fold's tangent against the section's first moment
/// across the turn), each foot's arc by polylines (Richardson), converged to 1e-7 (research
/// 88, "PF5145 slice 3"): the tangent island and the folds of a thousandth, of 8e-5 and of a
/// hundredth add 1.0756781 (held straight from the loop, slice 2: 1.0756840 and 1.0756841). The same integrator with the pin's law (setbacks back from where the feet's
/// tangent lines meet, #30528) gives 1.0802951 and 1.0802949 against the pin's own
/// 1.0803149 and 1.0803143 (12-15), within 2e-5: the pin's law lands the rod's foot past the
/// distance asked, 0.43% more volume (docs/12 `chamfer-held-at-feet-short-on-a-round`).
const HELD_FROM_EDGE: [(f64, f64); 4] = [
    (0.0, 1.075_678_1),
    (1e-2, 1.075_678_1),
    (1e-3, 1.075_678_1),
    (8e-5, 1.075_678_1),
];

/// Row `PF2754`: a fold of a hundredth of a radian, well past what the chamfer resolves. The
/// side edges are sharp and each line-to-arc joint is mitred, but the floor loop's edges still
/// run on into each other within the pin's tangency tolerance, so the chamfer is measured
/// along the whole loop (the pin's `chains_among`): a closed chain with no planar link whose
/// links' wedges vary, held at every station (row `PF4066`), from the edge (row `PF5145`).
/// Each joint's rails then meet on the side edge, as the pin's `adjust_topology_nx2` finds
/// them, and the mitre needs no split. Measured link by link, the arcs' rails missed the
/// lines' by 0.02 at the joints and the stepped mitre was refused (`NotNet`). Under Sample
/// the mitre is the intersector's sampled branch: the chamfer adds the derived volume
/// ([`HELD_FROM_EDGE`]) within the build's claims.
#[test]
fn a_chamfer_round_an_island_folded_a_hundredth_holds_its_setbacks_round_the_loop() {
    let truth = HELD_FROM_EDGE[1].1;
    let (added, e) = chamfer_added_under(&part(1e-2), Proofs::Sample);
    assert!(
        (added - truth).abs() <= e,
        "{added} against the derived {truth}, within {e}"
    );
}

/// Row `PF4332`: the tangent island (a fold of 0 or `CREASE`) chamfered 0.3 adds the derived
/// volume ([`HELD_FROM_EDGE`]), under Prove and under Sample, within the build's claims.
/// Main once added 0.9055478138 (-16%): the y = +-2.5 wall chamfer held an offset of 0.3 and
/// a setback of 0.264 where the pin holds setback 0.3 on the closed unanchored chain
/// (`PF2754`, `PF4066`).
#[test]
fn a_chamfer_round_a_tangent_island_adds_the_derived_volume() {
    let truth = HELD_FROM_EDGE[0].1;
    for crease in [0.0, CREASE] {
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let (added, e) = chamfer_added_under(&part(crease), proofs);
            assert!(
                (added - truth).abs() <= e,
                "fold {crease} under {proofs:?}: {added} against the derived {truth}, within {e}"
            );
        }
    }
}

/// Rows `PF4352` and `PF4395`: folds of a thousandth and of 8e-5 radians, past what the
/// chamfer resolves (3.33e-5) but far below the hundredth of `PF2754`. Each side edge's mitre
/// joins two chamfer nets meeting within 7e-4 radians of tangent at its side point, where the
/// march declines it as a tangent end and the intersector's branch is refused (the sampled
/// split's depth at 1e-3, `on_both_lines` at 8e-5). Under Sample the mitre is traced between
/// two points as the pin's `two_pnts_intersection` traces it (`MitreTwoPointTrace`): from the
/// side point to A's shared row. The chamfer then adds the derived volume held from the edge
/// ([`HELD_FROM_EDGE`]; the pin's chamfers of this part, 12-15, add 1.0803144523 at 1e-3 and
/// 1.0803144560 at 8e-5 by its setbacks) within the build's claims. Prove keeps its refusal:
/// there is no certified trace of the mitre yet.
#[test]
#[ignore = "PF5145: the Sample mitre at vertex 2 is Untraced"]
fn a_creased_chamfer_mitre_is_traced_between_two_points_under_sample_only() {
    for (fold, truth) in [HELD_FROM_EDGE[2], HELD_FROM_EDGE[3]] {
        let part = part(fold);
        let (added, e) = chamfer_added_under(&part, Proofs::Sample);
        assert!(
            (added - truth).abs() <= e,
            "fold {fold}: {added} against the derived {truth}, within {e}"
        );
        let err = under(Proofs::Prove, |cx| blend(&part, &floor_chamfer(&part), cx)).unwrap_err();
        assert!(
            matches!(err, InsertError::Mitre { .. }),
            "fold {fold} under Prove: {err:?}"
        );
    }
}

/// Review 1218zz51's control: a distance and angle round the creased island's floor loop,
/// 0.3 mm along the rod's cylindrical floor at 0.65 rad, as chords under Sample. Its second
/// setback follows the wedge, so it is never held at every station (the pin's
/// `equal_chamfer` takes only two distances, `two_offsets.rs`, #34313): the loop keeps its
/// one unfolded wedge, whose section bends on the floor, and the angle is refused where the
/// bent section cannot hold it, on the floor edge 35, as before the two-distance gate.
#[test]
fn a_distance_and_angle_round_the_creased_island_is_not_held_at_every_station() {
    let part = part(0.0);
    let edges = floor_loop(&part);
    // the floor: the rod's face that every edge of the loop holds
    let faces_of = |e: EdgeId| -> Vec<scx_brep::FaceId> {
        part.edge(e).unwrap().fins().map(|f| f.face).collect()
    };
    let floor = faces_of(edges[0])
        .into_iter()
        .find(|f| edges.iter().all(|&e| faces_of(e).contains(f)))
        .unwrap();
    assert!(matches!(
        part.face(floor).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    let ask = [BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: Length::from_mm(0.3),
            angle: 0.65,
            along: floor,
        }),
        section: Section::Chord,
    }];
    let err = under(Proofs::Sample, |cx| blend(&part, &ask, cx)).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Size {
                edge,
                cause: SizeError::AngleNotHeld { edge: at },
            },
        ..
    }) = err
    else {
        panic!("{err:?}");
    };
    assert_eq!(edge, at);
    assert_eq!(edge, EdgeId::from_raw(35));
    assert!(edges.contains(&edge));
}
