// Written for solidcorex. Apache-2.0.
//! A blend's edge pick at a vertex where two pieces of a spline meet on a tapered extrusion
//! (row PF5574): SolidCraft's `model_cache` test
//! `a_fast_model_saved_without_the_face_list_marks_its_blends_and_certify_on_rebuilds_them`
//! extrudes a profile of three lines and a spline through five points (four cubic pieces)
//! 20 mm with a 0.3 degree taper, built fast (Certify geometry off), and rounds the edge picked
//! at (30, 20, 20), where the second and third pieces meet. The walls are draft walls: the
//! join between the two is proved tangent from their definitions (row PF7701), and its
//! curvature read at stations, as the pin reads both. The pin's blend picks pass over a smooth join (G2: one tangent
//! plane and one curvature across it), not a join only tangent (G1): the test's spline joins
//! its pieces with no curvature on either side, so its join is passed over and a top edge
//! taken; the same profile with the third piece's inner control point moved bends one side
//! only, and its join is kept. (The round of the picked edge, traced against a draft wall, is a
//! later step of the same test.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{
    PickRule, Shown, Tangency, Tie, hidden_join, join_sampled, pick_by_points, proof_reads,
    tangent_all_along, tangent_sampled,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc::{frame, p2};

/// SolidCraft's blend picks' smooth angle: half a degree.
const SMOOTH: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// `f` under an operation context with `proofs` (SolidCraft's Certify geometry off is Sample).
pub(crate) fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The test's profile as SolidCraft hands it to scx: the spline's four cubic pieces (each
/// piece's inner control points a sixth of the chord to its neighbours' through points along,
/// the spline's Catmull-Rom form), then the three lines, extruded 20 with a 0.3 degree taper.
/// `third` is the third piece's second control point, (20, 10) in the test; `corner` the
/// taper's corner rule.
fn profile(corner: scx_planar::Corner, third: [f64; 2]) -> Brep {
    let c = |q: [[f64; 2]; 4]| {
        Segment::cubic(
            p2(q[0][0], q[0][1]),
            p2(q[1][0], q[1][1]),
            p2(q[2][0], q[2][1]),
            p2(q[3][0], q[3][1]),
        )
    };
    let outline = vec![
        c([[60.0, 20.0], [55.0, 25.0], [50.0, 30.0], [45.0, 30.0]]),
        c([[45.0, 30.0], [40.0, 30.0], [35.0, 25.0], [30.0, 20.0]]),
        c([[30.0, 20.0], [25.0, 15.0], third, [15.0, 10.0]]),
        c([[15.0, 10.0], [10.0, 10.0], [5.0, 15.0], [0.0, 20.0]]),
        Segment::line(p2(0.0, 20.0), p2(0.0, 0.0)),
        Segment::line(p2(0.0, 0.0), p2(60.0, 0.0)),
        Segment::line(p2(60.0, 0.0), p2(60.0, 20.0)),
    ];
    with_proofs(Proofs::Sample, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let t = scx_taper::Taper::new(-(0.3f64.to_radians()), corner);
        scx_taper::extrude(&region, &f, span, t, cx).unwrap().body
    })
}

/// The test's profile with the taper's corners `corner` (row PF5601's round).
pub(crate) fn tapered_with(corner: scx_planar::Corner) -> Brep {
    profile(corner, TEST)
}

/// The profile with the third piece's second control point `third`, corners rounded.
fn tapered(third: [f64; 2]) -> Brep {
    profile(scx_planar::Corner::Round, third)
}

fn procedural(b: &Brep, f: scx_brep::FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Procedural(_))
}

/// The edge both of whose faces are walls of the spline, through `p`: the seam at a vertex.
fn seam_at(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .filter(|e| e.fins().all(|f| procedural(b, f.face)))
        .find(|e| {
            e.ends()
                .iter()
                .any(|v| b.vertex(*v).unwrap().point().distance(p) < 0.2)
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

#[test]
fn a_pick_where_two_spline_pieces_meet_on_a_tapered_extrusion_takes_a_top_edge() {
    let b = tapered(TEST);
    let at = Point3::new(30.0, 20.0, 20.0);
    let rule = PickRule {
        tie: Tie::First,
        smooth: Some(SMOOTH),
        splits: &[],
    };
    let picked = pick_by_points(
        &b,
        &[at],
        EntityKind::Edge,
        Length::from_mm(3.0),
        rule,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let Some(Entity::Edge(e)) = picked.entity_of(0) else {
        panic!("{picked:?}")
    };
    // a top edge: one wall of the spline and the top cap, not the seam between two walls
    let walls = b
        .edge(e)
        .unwrap()
        .fins()
        .filter(|f| procedural(&b, f.face))
        .count();
    assert_eq!(walls, 1, "{picked:?}");
    assert_eq!(picked.owed, Some(Owed::TangentSampled));
    // The join between the second and third pieces is smooth: both pieces leave (30, 20) along
    // (-1, -1) with no curvature (each's end second difference is zero), so the two draft walls
    // share their normal and their curvature across it. A top edge meets the cap at about a
    // right angle.
    let seam = seam_at(&b, at);
    assert!(proof_reads(&b, seam));
    let proved = tangent_all_along(&b, seam, SMOOTH, &mut Budget::unlimited(), &Stop::new());
    assert!(matches!(proved, Ok(Tangency::Tangent { .. })), "{proved:?}");
    let sampled =
        |e: EdgeId| tangent_sampled(&b, e, SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(sampled(seam), Some(true));
    assert_eq!(sampled(e), Some(false));
    let join = join_sampled(&b, seam, SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(join.is_some_and(|j| j.tangent && j.smooth), "{join:?}");
}

/// The test's third control point, and the control with it moved to (18, 10).
const TEST: [f64; 2] = [20.0, 10.0];
const BENT: [f64; 2] = [18.0, 10.0];

/// A point on the join between the spline's second and third walls `by` mm down from its top
/// end, towards its other end.
fn down_the_join(b: &Brep, by: f64) -> Point3 {
    let join = b.edge(seam_at(b, Point3::new(30.0, 20.0, 20.0))).unwrap();
    let [p, q] = join.ends().map(|v| b.vertex(v).unwrap().point());
    let (top, foot) = if p.z > q.z { (p, q) } else { (q, p) };
    top + (foot - top).normalized().unwrap().as_vec() * by
}

fn blend_pick(b: &Brep, at: Point3, splits: &[EdgeId]) -> (EdgeId, Option<Owed>) {
    let rule = PickRule {
        tie: Tie::First,
        smooth: Some(SMOOTH),
        splits,
    };
    let picked = pick_by_points(
        b,
        &[at],
        EntityKind::Edge,
        Length::from_mm(3.0),
        rule,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let Some(Entity::Edge(e)) = picked.entity_of(0) else {
        panic!("{picked:?}")
    };
    (e, picked.owed)
}

/// Review 1218zz57's control: a pick 1e-6 mm down the join from its top end is nearest the
/// join, and as near a top edge (within their coincidence). On the test's profile the join is
/// smooth (G2) and passed over: a top edge is the pick. With the third piece's control point at
/// (18, 10) instead of (20, 10), the walls are still tangent across the join (both pieces leave
/// (30, 20) along (-15, -15)) but the third piece's second derivative there is
/// 6 ((30, 20) - 2 (25, 15) + (18, 10)) = (-12, 0) where the second's is zero: the profile's
/// curvature jumps from 0 to |d x d''| / |d|^3 = 180 / (15 sqrt 2)^3 = 0.01886 /mm, and the
/// walls' curvature across the join (the profile's, turned by the 0.3 degree draft) with it,
/// far over the pin's allowance (half a degree times the larger of that and 1 / the join's
/// 20 mm, 0.00044 /mm). The pin keeps such a join: it is the pick, the nearest.
#[test]
fn a_pick_down_a_tangent_join_keeps_it_unless_the_walls_bend_alike() {
    for (third, keeps) in [(TEST, false), (BENT, true)] {
        let b = tapered(third);
        let seam = seam_at(&b, Point3::new(30.0, 20.0, 20.0));
        let join = join_sampled(&b, seam, SMOOTH, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        assert!(join.tangent, "{third:?}");
        assert_eq!(join.smooth, !keeps, "{third:?}");
        let (e, owed) = blend_pick(&b, down_the_join(&b, 1e-6), &[]);
        assert_eq!(owed, Some(Owed::TangentSampled), "{third:?}");
        if keeps {
            assert_eq!(e, seam, "{third:?}");
        } else {
            let walls = b
                .edge(e)
                .unwrap()
                .fins()
                .filter(|f| procedural(&b, f.face))
                .count();
            assert_eq!(walls, 1, "{third:?}: a top edge");
        }
        // clearly nearest, the join is the pick either way
        assert_eq!(
            blend_pick(&b, down_the_join(&b, 1.0), &[]).0,
            seam,
            "{third:?}"
        );
    }
}

/// An authored split (a line Split Face made, named by the caller) is never passed over: the
/// test's smooth join named as one is the pick 1e-6 mm down it.
#[test]
fn a_smooth_join_named_as_an_authored_split_is_kept() {
    let b = tapered(TEST);
    let seam = seam_at(&b, Point3::new(30.0, 20.0, 20.0));
    let (e, _) = blend_pick(&b, down_the_join(&b, 1e-6), &[seam]);
    assert_eq!(e, seam);
    let shown = hidden_join(
        &b,
        seam,
        SMOOTH,
        &[seam],
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(
        shown,
        Ok(Shown {
            hidden: false,
            owed: None
        })
    );
}

/// A plane wall tangent to a cylinder wall (a stadium extruded): the join is tangent (G1,
/// proved) but the plane is flat across it and the cylinder bends 1 / 5 mm: a feature line the
/// pin's blend picks keep, so a pick at its top end, as near the join and the two top edges,
/// takes the first of the three as with no smooth rule.
#[test]
fn a_plane_tangent_to_a_cylinder_is_no_smooth_join() {
    let outline = vec![
        Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
        Segment::arc(p2(20.0, 5.0), p2(20.0, 0.0), p2(20.0, 10.0), Sense::Forward),
        Segment::line(p2(20.0, 10.0), p2(0.0, 10.0)),
        Segment::arc(p2(0.0, 5.0), p2(0.0, 10.0), p2(0.0, 0.0), Sense::Forward),
    ];
    let b = with_proofs(Proofs::Sample, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        scx_make::extrude(&region, &f, span, cx).unwrap().body
    });
    let top = Point3::new(20.0, 0.0, 10.0);
    let foot = Point3::new(20.0, 0.0, 0.0);
    let at = |e: &scx_brep::Edge<'_>, p: Point3| {
        e.ends()
            .iter()
            .any(|v| b.vertex(*v).unwrap().point().distance(p) < 1e-9)
    };
    let join = b
        .edges()
        .find(|e| at(e, top) && at(e, foot))
        .map(scx_brep::Edge::id)
        .unwrap();
    assert!(matches!(
        tangent_all_along(&b, join, SMOOTH, &mut Budget::unlimited(), &Stop::new()),
        Ok(Tangency::Tangent { .. })
    ));
    let shown = hidden_join(
        &b,
        join,
        SMOOTH,
        &[],
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(
        shown,
        Ok(Shown {
            hidden: false,
            owed: Some(Owed::TangentSampled)
        })
    );
    let (e, _) = blend_pick(&b, top, &[]);
    let first = PickRule {
        tie: Tie::First,
        smooth: None,
        splits: &[],
    };
    let plain = pick_by_points(
        &b,
        &[top],
        EntityKind::Edge,
        Length::from_mm(3.0),
        first,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(plain.entity_of(0), Some(Entity::Edge(e)));
}

/// `outline` in the xy plane extruded `h` along +z, exact (Prove).
fn extruded(outline: Vec<Segment>, h: f64) -> Brep {
    with_proofs(Proofs::Prove, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
        scx_make::extrude(&region, &f, span, cx).unwrap().body
    })
}

/// The edge of `b` from `p` to `q`.
fn edge_between(b: &Brep, p: Point3, q: Point3) -> EdgeId {
    let at = |e: &scx_brep::Edge<'_>, p: Point3| {
        e.ends()
            .iter()
            .any(|v| b.vertex(*v).unwrap().point().distance(p) < 1e-9)
    };
    b.edges()
        .find(|e| at(e, p) && at(e, q))
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// Whether edge `e` of `b` bounds a plane face at height `z` (a top edge or rim).
fn on_cap(b: &Brep, e: EdgeId, z: f64) -> bool {
    b.edge(e).unwrap().fins().any(|f| {
        matches!(b.face(f.face).unwrap().surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9)
    })
}

fn hidden(b: &Brep, e: EdgeId, splits: &[EdgeId]) -> Shown {
    hidden_join(b, e, SMOOTH, splits, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// Review 1218zz68's first control: two convex quarter arcs meet tangent at the origin, one of
/// radius 1 about (-1, 0), the other of radius `r` about (-r, 0); closed by lines through
/// (-100, r) and (-100, -1) and extruded 20. The walls' axes and radii differ by r - 1, inside
/// the pin's surface tolerance (ten times 1e-4 of the body's size, the diagonal of its box,
/// about 102 mm: 0.102 mm) for r = 1.005, 1.012 and 1.040, so the pin reads the join between
/// them as a seam of one cylinder (`topo::is_seam` with `Surf::same`) and hides it, whatever
/// the curvature does (at r = 1.012 the curvature jumps 1 - 1 / 1.012 = 0.0119 /mm, over the
/// smooth allowance of half a degree, 0.0087 /mm). A pick 1e-6 mm below the join's top end is
/// strictly nearest the join and as near the top edges: a top edge is the pick. At r = 1.2 the
/// radii differ by more than the tolerance: no seam, the curvature jump keeps the join, and the
/// join is the pick.
#[test]
fn two_arcs_on_one_cylinder_within_the_surface_tolerance_meet_at_a_seam() {
    for (r, seam) in [(1.005, true), (1.012, true), (1.040, true), (1.2, false)] {
        let b = extruded(
            vec![
                Segment::arc(p2(-1.0, 0.0), p2(-1.0, -1.0), p2(0.0, 0.0), Sense::Forward),
                Segment::arc(p2(-r, 0.0), p2(0.0, 0.0), p2(-r, r), Sense::Forward),
                Segment::line(p2(-r, r), p2(-100.0, r)),
                Segment::line(p2(-100.0, r), p2(-100.0, -1.0)),
                Segment::line(p2(-100.0, -1.0), p2(-1.0, -1.0)),
            ],
            20.0,
        );
        let join = edge_between(&b, Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 20.0));
        assert!(
            b.edge(join)
                .unwrap()
                .fins()
                .all(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_))),
            "{r}"
        );
        let shown = hidden(&b, join, &[]);
        assert_eq!(shown.hidden, seam, "{r}");
        if seam {
            assert_eq!(shown.owed, None, "{r}: a seam is exact");
        }
        let (e, _) = blend_pick(&b, Point3::new(0.0, 0.0, 20.0 - 1e-6), &[]);
        if seam {
            assert!(on_cap(&b, e, 20.0), "{r}: a top edge");
        } else {
            assert_eq!(e, join, "{r}");
        }
    }
}

/// The R8 cylinder, z 0 to 10, its wall split by the plane x = 0 (a Split Face line).
fn split_cylinder() -> Brep {
    let (east, west) = (p2(8.0, 0.0), p2(-8.0, 0.0));
    let o = p2(0.0, 0.0);
    let whole = extruded(
        vec![
            Segment::arc(o, east, west, Sense::Forward),
            Segment::arc(o, west, east, Sense::Forward),
        ],
        10.0,
    );
    let walls: Vec<_> = whole
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let cut = scx_num::frame::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let tool = Surface::Plane(scx_surface::Plane::new(cut));
    with_proofs(Proofs::Prove, |cx| {
        scx_boolean::split_faces(&whole, &walls, &[scx_boolean::Tool::Surface(&tool)], cx)
    })
    .unwrap()
    .body
}

/// Review 1218zz68's second control: a split of a cylinder's wall is still a seam of the
/// cylinder (the pin computes seams apart from splits and hides the union), so a pick 1e-6 mm
/// below the split line's top end, as near the rim, takes the rim, with the split named or not.
#[test]
fn a_split_across_a_cylinder_is_still_a_seam() {
    let b = split_cylinder();
    let lines =
        [8.0, -8.0].map(|y| edge_between(&b, Point3::new(0.0, y, 0.0), Point3::new(0.0, y, 10.0)));
    for splits in [&[][..], &lines[..]] {
        for (y, line) in [8.0, -8.0].into_iter().zip(lines) {
            assert_eq!(
                hidden(&b, line, splits),
                Shown {
                    hidden: true,
                    owed: None
                },
                "{y} {splits:?}"
            );
            let (e, _) = blend_pick(&b, Point3::new(0.0, y, 10.0 - 1e-6), splits);
            assert!(on_cap(&b, e, 10.0), "{y} {splits:?}: the rim");
        }
    }
}

/// Review 1218zz68's whole-join case: the join cut 0.5% of its length below its top end. On the
/// bent profile the short top piece alone reads smooth but the long piece does not: the short
/// piece's whole join (the long piece continues it between the same walls) is not smooth, so
/// the short piece is kept and is the pick 1e-6 mm below the top. The long piece named as an
/// authored split leaves the whole join: the short piece alone is smooth and a top edge is
/// the pick. On the test's profile both pieces are smooth: a top edge is the pick.
#[test]
fn a_join_cut_near_its_top_is_kept_while_the_rest_of_it_bends() {
    for (third, keeps) in [(BENT, true), (TEST, false)] {
        let whole = tapered(third);
        let join = seam_at(&whole, Point3::new(30.0, 20.0, 20.0));
        let at = down_the_join(&whole, 1e-6);
        let e = whole.edge(join).unwrap();
        let [p, q] = e.ends().map(|v| whole.vertex(v).unwrap().point());
        let scx_brep::EdgeShape::Curve { interval, .. } = e.shape() else {
            panic!("{third:?}")
        };
        let (lo, hi) = (interval.min(), interval.max());
        let t = if p.z > q.z {
            lo + 0.005 * (hi - lo)
        } else {
            hi - 0.005 * (hi - lo)
        };
        let (top, foot) = if p.z > q.z { (p, q) } else { (q, p) };
        let b = with_proofs(Proofs::Sample, |cx| {
            scx_local::split_edge(&whole, join, t, cx)
        })
        .unwrap()
        .done
        .body;
        let piece = |end: Point3| {
            b.edges()
                .filter(|e| e.fins().all(|f| procedural(&b, f.face)))
                .find(|e| {
                    e.ends()
                        .iter()
                        .any(|v| b.vertex(*v).unwrap().point().distance(end) < 1e-9)
                })
                .map(scx_brep::Edge::id)
                .unwrap()
        };
        let (short, long) = (piece(top), piece(foot));
        assert_ne!(short, long, "{third:?}");
        let (picked, owed) = blend_pick(&b, at, &[]);
        assert_eq!(owed, Some(Owed::TangentSampled), "{third:?}");
        if keeps {
            assert_eq!(picked, short, "{third:?}");
            let (named, _) = blend_pick(&b, at, &[long]);
            assert!(on_cap(&b, named, 20.0), "{third:?}: a top edge");
        } else {
            assert!(on_cap(&b, picked, 20.0), "{third:?}: a top edge");
        }
    }
}

/// Two R8-R4 frustums of height 10 on the R8 rim at z = 0, one up (axis +z) and one down,
/// less the half x < 0 (the block (-15, -15, -15) to (0, 15, 15)). The lower frustum is built
/// downwards (axis -z) or as the upper one's reflection in z = 0, which keeps the frame's
/// z (+z) and reverses the cone's sense.
fn double_frustum(mirrored: bool) -> Brep {
    with_proofs(Proofs::Prove, |cx| {
        let len = Length::from_mm;
        let radii = [len(8.0), len(4.0)];
        let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let upper = scx_make::cone(&up, radii, len(10.0), cx).unwrap().body;
        let lower = if mirrored {
            let place = scx_num::math::Affine::reflection(
                Point3::new(0.0, 0.0, 0.0),
                scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            let mut d = upper.edit();
            d.transform(&place, cx.doc).unwrap();
            d.finish(cx.doc).unwrap().0
        } else {
            let down = frame([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
            scx_make::cone(&down, radii, len(10.0), cx).unwrap().body
        };
        let both = scx_boolean::boolean(&upper, &lower, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let corner = frame([-15.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let half = scx_make::block(&corner, [len(15.0), len(30.0), len(30.0)], cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&both, &half, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// Review 1218zz81's mirrored cones: the R8 crease between the two frustums is sharp, their
/// walls' outward normals across it differing by 2 atan(0.4) = 0.761 rad (each wall leans
/// atan(4 / 10) off the axis), so it is no seam and no smooth join. A pick 1e-6 mm off the
/// crease's end at (0, 8, 0) is nearest the crease and as near the cut's straight edge from
/// (0, 8, 0) to (0, 4, 10): the crease is the pick, the lower frustum built downwards or
/// mirrored. The seam test reads each cone's apex and opening axis along its kind's axis (frame
/// z times its sense): read off the frame z alone, the mirrored lower cone's apex is put at
/// z = +20 with the upper one's (its own is at z = -20), the two cones read as one, and the
/// crease was hidden as a seam.
#[test]
fn a_crease_between_a_frustum_and_its_mirror_image_is_no_seam() {
    for mirrored in [false, true] {
        let b = double_frustum(mirrored);
        let crease = b
            .edges()
            .find(|e| {
                e.ends().iter().all(|v| {
                    let p = b.vertex(*v).unwrap().point();
                    p.z.abs() < 1e-9 && (p.x * p.x + p.y * p.y - 64.0).abs() < 1e-7
                }) && e
                    .fins()
                    .all(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cone(_)))
            })
            .map(scx_brep::Edge::id)
            .unwrap();
        let shown = hidden(&b, crease, &[]);
        assert!(!shown.hidden, "mirrored {mirrored}: {shown:?}");
        let (e, _) = blend_pick(&b, Point3::new(1e-6, 8.0, 0.0), &[]);
        assert_eq!(e, crease, "mirrored {mirrored}");
    }
}
