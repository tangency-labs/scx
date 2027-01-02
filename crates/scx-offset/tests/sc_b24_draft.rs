// Written for solidcorex. Apache-2.0.
//! SolidCraft's draft tests of batch B24 (row PF3018, SolidCraft 3ca17ff6e4), restated on
//! [`draft_faces`]: each held to its closed form (or exact counts, or a named refusal), every
//! built body to the full check. SolidCraft's picks are points on faces ([`face_at`]); its
//! angle is scx's (positive turns the face's outward normal toward the pull, so a side leans
//! in going along it).
//!
//! Not restated: SolidCraft's refusal of a zero angle (scx's draft at angle 0 hands the body
//! back, checked here), its face names across the operation (an app record), and its
//! `Rigor::Fast` run (scx has one rigor).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::closest_to_point;
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_local::{DraftRefusal, Drafted, LocalError, LocalRefusal, ReplaceRefusal};
use scx_make::{Span, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{OffsetError, draft_faces};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Plane;

use crate::sc_b12::{
    at, block, counts, cut, cylinder, extrude_in, extrude_xy, face_at, faces_at, fillet, frame, mm,
    offset_at, p2, polygon, rel, shelled, solid_shells, sound, vol, with_cx,
};

const DEG: f64 = PI / 180.0;

/// The plane through `o` with normal `n`.
fn neutral(o: [f64; 3], n: [f64; 3]) -> Plane {
    let hint = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    Plane::new(frame(o, n, hint))
}

/// The plane `z = h`.
fn level(h: f64) -> Plane {
    neutral([0.0, 0.0, h], [0.0, 0.0, 1.0])
}

/// SolidCraft's `solid.draft`: the faces at `picks` drafted by `angle` radians about their
/// trace on `n`, pulled along `pull`.
fn draft_at(
    b: &Brep,
    picks: &[[f64; 3]],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
) -> Result<Done<Drafted>, OffsetError> {
    let faces = faces_at(b, picks);
    with_cx(|cx| {
        draft_faces(
            b,
            &faces,
            n,
            pull,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
}

/// [`draft_at`], which must build a body that passes the full check.
fn drafted(case: &str, b: &Brep, picks: &[[f64; 3]], n: &Plane, angle: f64) -> Brep {
    let done =
        draft_at(b, picks, n, UnitVec3::Z, angle).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &done.body);
    done.body
}

/// `∫ (a + 2 z t)(b + 2 z t) dz` over `0..h`: a rectangle `a x b` whose sides move out by
/// `z t` (in for a negative `t`).
fn grown_rectangle(a: f64, b: f64, h: f64, t: f64) -> f64 {
    h * (a * b + t * h * (a + b) + 4.0 * t * t * h * h / 3.0)
}

/// The frustum of a cone `h` high between radii `r0` and `r1`.
fn frustum(h: f64, r0: f64, r1: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

fn local_refusal(r: Result<Done<Drafted>, OffsetError>) -> LocalError {
    match r {
        Err(OffsetError::Local(e)) => e,
        other => panic!("not a local refusal: {:?}", other.map(|d| d.report.work)),
    }
}

/// `a_cylinder_drafted_until_it_closes_is_refused_with_the_reason`
/// (`engine/src/cmd/features_more_tests.rs`) and
/// `draft_cylinder_closing_below_top_is_refused_with_reason`
/// (`kernel-solidcore/src/modify_history_tests.rs`), #22807: an Ø20 x 100 cylinder drafted 6
/// degrees about its base closes to its apex at `10 / tan 6 = 95.14 < 100`: refused, naming the
/// wall whose top would lie past the new cone's apex. At 5 degrees (apex 114.3) it is the
/// frustum.
#[test]
fn a_cylinder_drafted_until_it_closes_is_refused_naming_the_cone() {
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 100.0);
    let wall = face_at(&rod, [10.0, 0.0, 50.0]);
    let e = local_refusal(draft_at(
        &rod,
        &[[10.0, 0.0, 50.0]],
        &level(0.0),
        UnitVec3::Z,
        6.0 * DEG,
    ));
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ConePastApex { face }))
                if face == wall
        ),
        "{e:?}"
    );
    let b = drafted("5 deg", &rod, &[[10.0, 0.0, 50.0]], &level(0.0), 5.0 * DEG);
    let want = frustum(100.0, 10.0, 10.0 - 100.0 * fmath::tan(5.0 * DEG));
    assert!(rel(vol(&b), want) < 1e-9, "{} vs {want}", vol(&b));
}

/// A zero angle straightens a previously drafted plane. Its round has
/// to follow it back onto the upright support.
#[test]
fn straightening_a_side_remakes_its_round() {
    let b = block([0.; 3], [20.; 3]);
    let rounded = fillet(&b, &[[0., 10., 20.]], 2.);
    let side = [[0., 10., 10.]];
    let floor = level(0.);
    let tilted = drafted("tilted", &rounded, &side, &floor, 7. * DEG);
    let pick = [[10. * fmath::tan(7. * DEG), 10., 10.]];
    let back = drafted("upright", &tilted, &pick, &floor, 0.);
    assert_eq!(counts(&back), counts(&rounded));
    assert!(rel(vol(&back), vol(&rounded)) < 1e-10);
    // PF5888: the side is named once, with its 7 degrees before, through the round's
    // removal and remaking.
    let done = draft_at(&tilted, &pick, &floor, UnitVec3::Z, 0.).unwrap();
    let face = faces_at(&tilted, &pick)[0];
    let named: Vec<_> = done
        .report
        .warnings
        .iter()
        .map(|w| match (w.entity, w.kind) {
            (Entity::Face(f), scx_brep::op::WarningKind::DraftStraightened { tilt }) => {
                (f, tilt.rad())
            }
            other => panic!("not a straightened face: {other:?}"),
        })
        .collect();
    assert_eq!(named.len(), 1, "{named:?}");
    assert_eq!(named[0].0, face);
    assert!((named[0].1 - 7. * DEG).abs() < 1e-12, "{named:?}");
}

/// A side already upright at zero need not carry its variable round.
/// Picking it as well must give the same edit as straightening the
/// opposite side alone.
#[test]
fn straightening_a_side_leaves_an_upright_picks_round_alone() {
    use scx_blend::{BlendAsk, EdgeLaw, Size, blend};
    use scx_surface::blend::{LawRound, Measure, Section};

    let b = block([0.; 3], [20.; 3]);
    let floor = level(0.);
    let tilted = drafted("tilted", &b, &[[0., 10., 10.]], &floor, 7. * DEG);
    let edge = crate::sc_b12::edge_at(&tilted, [20., 10., 20.]);
    let from = tilted.edge(edge).unwrap().ends()[0];
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        2,
        &[0., 0., 0., 1., 1., 1.],
        &[mm(1.), mm(2.), mm(1.)],
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::law(law),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&tilted, &[ask], cx)).unwrap().done.body;
    let left = [10. * fmath::tan(7. * DEG), 10., 10.];
    let right = [20., 10., 10.];
    let one = drafted("one", &rounded, &[left], &floor, 0.);
    let both = drafted("both", &rounded, &[right, left], &floor, 0.);
    assert!(scx_record::encode(&both).unwrap() == scx_record::encode(&one).unwrap());
}

/// A pocket enclosed in the wider top of the tilted block opens through
/// the side as that side comes upright.
#[test]
fn straightening_a_side_can_open_a_pocket() {
    let b = block([0.; 3], [20.; 3]);
    let floor = level(0.);
    let side = [[0., 10., 10.]];
    let tilted = drafted("out", &b, &side, &floor, -7. * DEG);
    let tool = block([-1., 5., 15.], [4., 10., 6.]);
    let pocket = cut(&tilted, &tool);
    let pick = [[-10. * fmath::tan(7. * DEG), 10., 10.]];
    let back = drafted("open pocket", &pocket, &pick, &floor, 0.);
    let want = cut(&b, &tool);
    assert_eq!(counts(&back), counts(&want));
    assert!(rel(vol(&back), 8000. - 3. * 10. * 5.) < 1e-10);
}

/// `a_draft_angle_of_zero_is_refused_naming_the_angles_a_draft_takes`
/// (`engine/src/cmd/features_more_tests.rs`): a right angle is refused by name; a zero angle
/// (SolidCraft refuses it in the command; scx's draft hands the body back, its 8000 mm3
/// unchanged), and the smallest angle either side of zero still drafts the 20 mm block's wall
/// at `x = 0` about its foot: `8000 -+ 20^3 tan(a) / 2`.
#[test]
fn a_draft_angle_of_zero_or_a_right_angle_moves_nothing_and_the_least_angle_drafts() {
    let pick = [[0.0, 10.0, 10.0]];
    let b = block([0.0; 3], [20.0; 3]);
    for a in [FRAC_PI_2, -FRAC_PI_2] {
        let e = local_refusal(draft_at(&b, &pick, &level(0.0), UnitVec3::Z, a));
        assert!(
            matches!(
                e,
                LocalError::Refused(LocalRefusal::Draft(DraftRefusal::AngleOutOfRange))
            ),
            "{a}: {e:?}"
        );
    }
    for a in [0.0, -0.0] {
        let same = draft_at(&b, &pick, &level(0.0), UnitVec3::Z, a).unwrap();
        assert_eq!(vol(&same.body), vol(&b), "{a}");
        assert_eq!(same.report.work, 0, "{a}");
    }
    for deg in [1e-4, -1e-4] {
        let a = deg * DEG;
        let d = drafted("least", &b, &pick, &level(0.0), a);
        let want = 8000.0 - 4000.0 * fmath::tan(a);
        assert!(
            (vol(&d) - want).abs() < 1e-9,
            "{deg}: {} vs {want}",
            vol(&d)
        );
        assert!((vol(&d) - 8000.0).abs() > 1e-3, "{deg}: {}", vol(&d));
    }
}

/// `a_draft_past_where_a_short_walls_sides_meet_ends_the_wall_in_a_point`
/// (`engine/src/cmd/features_more_tests.rs`), #1126: a teardrop (a circle of radius 20 and its
/// two tangents from `(0, 40)`, cut by a wall 10 wide at `y = 40 - h`, `h = 5 sqrt 3`) 36 high;
/// the wall drafted 15 degrees about its top closes its bottom edge at depth `h / tan 15 < 36`,
/// adding `900 sqrt 3 - 125 / (2 - sqrt 3)` (SolidCraft's derivation in its doc). Still 6
/// faces, 12 edges and 8 vertices: the sides meet along a new edge where the wall's bottom was.
#[test]
fn a_draft_past_where_a_short_walls_sides_meet_ends_the_wall_in_a_point() {
    let r3 = 3.0_f64.sqrt();
    let (wall, tangent) = (40.0 - 5.0 * r3, 10.0 * r3);
    let mut outer = polygon(&[[tangent, 10.0], [5.0, wall], [-5.0, wall], [-tangent, 10.0]]);
    outer.pop();
    outer.push(Segment::arc(
        p2(0.0, 0.0),
        p2(-tangent, 10.0),
        p2(tangent, 10.0),
        Sense::Forward,
    ));
    let drop = extrude_xy(outer, 0.0, 36.0);
    let outline = 375.0 * r3 + 800.0 * PI / 3.0;
    assert!(rel(vol(&drop), 36.0 * outline) < 1e-9, "{}", vol(&drop));
    let top = neutral([0.0, 0.0, 36.0], [0.0, 0.0, 1.0]);
    let d = drafted("teardrop", &drop, &[[0.0, wall, 18.0]], &top, 15.0 * DEG);
    let want = 36.0 * outline + 900.0 * r3 - 125.0 / (2.0 - r3);
    assert!(rel(vol(&d), want) < 1e-9, "{} vs {want}", vol(&d));
    assert_eq!(solid_shells(&d), 1);
    assert_eq!(counts(&d), [6, 12, 8]);
}

/// `a_draft_whose_sides_meet_in_a_point_at_the_top_makes_a_pyramid`
/// (`engine/src/cmd/features_more_tests.rs`), #30176: a block's four sides drafted `atan 0.8`
/// about the bottom lean in 0.8 a unit of height. On 40 x 40 x 25 they meet in a point at the
/// top: the pyramid `40^2 25 / 3`, 5 faces, 8 edges, 5 vertices. On 60 x 40 they meet in a
/// ridge 20 long: `40 20 25 / 2 + 40^2 25 / 3`, 5 faces, 9 edges, 6 vertices.
#[test]
fn a_draft_whose_sides_meet_in_a_point_at_the_top_makes_a_pyramid() {
    pyramid(40.0, 40.0 * 40.0 * 25.0 / 3.0, [5, 8, 5]);
}

/// The 60 x 40 case of [`a_draft_whose_sides_meet_in_a_point_at_the_top_makes_a_pyramid`]: the
/// sides meet in a ridge 20 long.
#[test]
fn a_draft_whose_sides_meet_in_a_ridge_at_the_top_makes_a_roof() {
    pyramid(
        60.0,
        40.0 * 20.0 * 25.0 / 2.0 + 40.0 * 40.0 * 25.0 / 3.0,
        [5, 9, 6],
    );
}

/// A `length` x 40 x 25 block's four sides drafted `atan 0.8` about the bottom.
fn pyramid(length: f64, want: f64, n: [usize; 3]) {
    let b = block([0.0; 3], [length, 40.0, 25.0]);
    let sides = [
        [0.0, 20.0, 12.5],
        [length, 20.0, 12.5],
        [length / 2.0, 0.0, 12.5],
        [length / 2.0, 40.0, 12.5],
    ];
    let d = drafted(
        &format!("{length}"),
        &b,
        &sides,
        &level(0.0),
        fmath::atan(0.8),
    );
    assert!(rel(vol(&d), want) < 1e-9, "{length}: {} vs {want}", vol(&d));
    assert_eq!(solid_shells(&d), 1, "{length}");
    assert_eq!(counts(&d), n, "{length}");
}

/// `a_spline_sides_draft_narrows_each_section_by_its_inward_offset`
/// (`engine/src/cmd/features_more_tests.rs`), #22809: a closed spline through eight points
/// extruded 20 and its side drafted 3 degrees about the bottom: the section at `z` is the
/// outline moved in by `d = z tan 3`, whose area is `A0 - L d + pi d^2` (Green's theorem; `d`
/// stays under the outline's least radius of curvature), so
/// `V = A0 H - L t H^2 / 2 + pi t^2 H^3 / 3` with `A0`, `L` read off the straight extrusion.
/// SolidCraft's spline gives 36140.077 mm3; still three faces.
#[test]
fn a_spline_sides_draft_narrows_each_section_by_its_inward_offset() {
    let pts = [
        [30.0, 0.0],
        [20.0, 15.0],
        [0.0, 20.0],
        [-20.0, 15.0],
        [-30.0, 0.0],
        [-20.0, -15.0],
        [0.0, -20.0],
        [20.0, -15.0],
        [30.0, 0.0],
    ];
    let pts: Vec<Point2> = pts.iter().map(|q| p2(q[0], q[1])).collect();
    let pieces: Vec<Segment> = fit_beziers(&pts, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|[a, b, c, d]| Segment::cubic(a, b, c, d))
        .collect();
    let joins = vec![vec![true; pieces.len()]];
    let h = 20.0;
    let part = with_cx(|cx| {
        let region = Region::new(pieces, Vec::new(), cx.doc.resolution()).unwrap();
        extrude_joined(
            &region,
            &joins,
            &at([0.0; 3]),
            Span::new(mm(0.0), mm(h)),
            cx,
        )
        .unwrap()
        .body
    });
    assert_eq!(part.faces().len(), 3);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = |b: &Brep| {
        mass(
            b,
            &spec,
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let before = m(&part);
    let a0 = before.volume / h;
    let l = (before.area - 2.0 * a0) / h;
    let t = fmath::tan(3.0 * DEG);
    let want = a0 * h - l * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
    assert!((want - 36140.077).abs() < 1e-3, "{want}");
    let d = drafted(
        "spline",
        &part,
        &[[30.0, 0.0, 10.0]],
        &level(0.0),
        3.0 * DEG,
    );
    assert!(rel(m(&d).volume, want) < 1e-9, "{} vs {want}", m(&d).volume);
    assert_eq!((solid_shells(&d), d.faces().len()), (1, 3));
    // row `PF3130`: the side asked with the top (across the pull) is the same body, the top
    // named; the side's wall is read up front without its net (`draft_picks`) and made once
    let top = face_at(&part, [0.0, 0.0, h]);
    let both = [[30.0, 0.0, 10.0], [0.0, 0.0, h]];
    let done = draft_at(&part, &both, &level(0.0), UnitVec3::Z, 3.0 * DEG).unwrap();
    assert_eq!(
        done.report.warnings,
        [scx_brep::op::Warning {
            entity: Entity::Face(top),
            kind: scx_brep::op::WarningKind::PickNotHonoured {
                why: scx_brep::op::NotHonoured::NotDrafted {
                    why: scx_brep::op::Undrafted::PlaneAcrossPull,
                },
            },
        }]
    );
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&d).unwrap()
    );
}

/// `draft_on_a_cylinder_side_makes_a_frustum` (`engine/src/tests.rs`), #547: a cylinder's side
/// drafted 5 degrees about its base is the frustum from radius 10 to `10 - 20 tan 5`.
#[test]
fn draft_on_a_cylinder_side_makes_a_frustum() {
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let d = drafted(
        "frustum",
        &rod,
        &[[10.0, 0.0, 10.0]],
        &level(0.0),
        5.0 * DEG,
    );
    let want = frustum(20.0, 10.0, 10.0 - 20.0 * fmath::tan(5.0 * DEG));
    assert!(rel(vol(&d), want) < 1e-9, "{} vs {want}", vol(&d));
}

/// `a_top_face_ending_in_a_tangent_tip_drafts_and_offsets`
/// (`kernel-solidcore/src/modify_history_tests.rs`): a 1 mm plate 31.785 x 3.05 whose far end
/// is an R4.65 arc tangent to its long side at `(31.785, 3.05)`, so its top ends in a tip that
/// thins as `d^2 / 2R`. Its top drafted 10 degrees about its line on `y = w`, pull `+y`, rises
/// `(w - y) tan 10`: the plate's area plus `tan 10` times the outline's moment about `y = w`.
/// Its top moved up 0.2: 1.2 times the area.
#[test]
fn a_top_face_ending_in_a_tangent_tip_drafts_and_offsets() {
    let (l, w, r) = (31.785_f64, 3.05_f64, 4.65_f64);
    let c = w - r;
    let h = (r * r - c * c).sqrt();
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(l - h, 0.0)),
        Segment::arc(p2(l, c), p2(l - h, 0.0), p2(l, w), Sense::Reversed),
        Segment::line(p2(l, w), p2(0.0, w)),
        Segment::line(p2(0.0, w), p2(0.0, 0.0)),
    ];
    let plate = extrude_xy(outer, 0.0, 1.0);
    // The outline is 0 <= x <= l - sqrt(r^2 - (y - c)^2) over 0 <= y <= w: its area and its
    // moment about y = w, from the antiderivatives of sqrt(r^2 - t^2) and t sqrt(r^2 - t^2).
    let s = |t: f64| 0.5 * (t * (r * r - t * t).sqrt() + r * r * fmath::asin(t / r));
    let ts = |t: f64| -fmath::powf(r * r - t * t, 1.5) / 3.0;
    let area = l * w - (s(w - c) - s(-c));
    let moment = l * w * w / 2.0 - ((w - c) * (s(w - c) - s(-c)) - (ts(w - c) - ts(-c)));
    assert!(rel(vol(&plate), area) < 1e-12, "{} vs {area}", vol(&plate));
    let top = [0.4 * l, w / 2.0, 1.0];
    let hinge = neutral([0.0, w, 0.0], [0.0, 1.0, 0.0]);
    let done = draft_at(&plate, &[top], &hinge, UnitVec3::Y, 10.0 * DEG).unwrap();
    sound("drafted", &done.body);
    let exact = area + fmath::tan(10.0 * DEG) * moment;
    assert!(
        rel(vol(&done.body), exact) < 1e-9,
        "{} vs {exact}",
        vol(&done.body)
    );
    let moved = offset_at(&plate, &[(top, 0.2)]).unwrap();
    sound("moved", &moved);
    assert!(
        rel(vol(&moved), 1.2 * area) < 1e-9,
        "{} vs {}",
        vol(&moved),
        1.2 * area
    );
}

/// `draft_tilts_a_side_and_keeps_its_name` (`kernel-solidcore/src/modify_history_tests.rs`):
/// the 40 x 30 x 20 block's side at `x = 40` drafted 5 degrees about the bottom leans in
/// `20 tan 5` at the top: a wedge `20 (20 tan 5) / 2 x 30` comes off, the face keeping its id
/// among six. A rod r 5 x 10 drafts to the frustum to `5 - 10 tan 5`. The top, across the pull,
/// is refused by name.
#[test]
fn draft_tilts_a_side_and_keeps_its_id() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let side = face_at(&b, [40.0, 15.0, 10.0]);
    let t = fmath::tan(5.0 * DEG);
    let done = draft_at(
        &b,
        &[[40.0, 15.0, 10.0]],
        &level(0.0),
        UnitVec3::Z,
        5.0 * DEG,
    )
    .unwrap();
    sound("block", &done.body);
    let want = 24000.0 - 0.5 * 20.0 * 20.0 * t * 30.0;
    assert!(
        rel(vol(&done.body), want) < 1e-12,
        "{} vs {want}",
        vol(&done.body)
    );
    assert_eq!(done.body.faces().len(), 6);
    assert!(done.body.face(side).is_some());
    assert!(done.changes.faces.created.is_empty() && done.changes.faces.removed.is_empty());
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let f = drafted("rod", &rod, &[[5.0, 0.0, 5.0]], &level(0.0), 5.0 * DEG);
    let want = frustum(10.0, 5.0, 5.0 - 10.0 * t);
    assert!(rel(vol(&f), want) < 1e-9, "{} vs {want}", vol(&f));
    let top = face_at(&b, [20.0, 15.0, 20.0]);
    let e = local_refusal(draft_at(
        &b,
        &[[20.0, 15.0, 20.0]],
        &level(0.0),
        UnitVec3::Z,
        5.0 * DEG,
    ));
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Draft(DraftRefusal::PlaneAcrossPull { face }))
                if face == top
        ),
        "{e:?}"
    );
}

/// Row `PF3130` (07 §12 rule 4): the same block's side asked with its top, which is across the
/// pull and has no draft of its own, drafts the side alone (the same body, to the record
/// bytes) and names the top by `PickNotHonoured { NotDrafted { PlaneAcrossPull } }`; the top
/// meets the side at a right angle, a crease, so leaving it changes nothing the side asks.
/// At a zero angle the block comes back as it was, the top still named.
#[test]
fn a_top_asked_with_a_side_is_named_and_the_side_drafted() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let top = face_at(&b, [20.0, 15.0, 20.0]);
    let named = vec![scx_brep::op::Warning {
        entity: Entity::Face(top),
        kind: scx_brep::op::WarningKind::PickNotHonoured {
            why: scx_brep::op::NotHonoured::NotDrafted {
                why: scx_brep::op::Undrafted::PlaneAcrossPull,
            },
        },
    }];
    let both = [[40.0, 15.0, 10.0], [20.0, 15.0, 20.0]];
    let alone = draft_at(&b, &both[..1], &level(0.0), UnitVec3::Z, 5.0 * DEG).unwrap();
    let done = draft_at(&b, &both, &level(0.0), UnitVec3::Z, 5.0 * DEG).unwrap();
    sound("side and top", &done.body);
    assert_eq!(done.report.warnings, named);
    assert!(alone.report.warnings.is_empty());
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&alone.body).unwrap()
    );
    let flat = draft_at(&b, &both, &level(0.0), UnitVec3::Z, 0.0).unwrap();
    assert_eq!(flat.report.warnings, named);
    assert!(rel(vol(&flat.body), 24000.0) < 1e-12);
}

/// The ring of `kernel-solidcore/src/modify_history_tests.rs`'s `thin_ring`: radii 50 and 25,
/// `h` high.
fn thin_ring(h: f64) -> Brep {
    extrude_in(
        &at([0.0; 3]),
        vec![Segment::circle(p2(0.0, 0.0), 50.0, Sense::Forward)],
        vec![vec![Segment::circle(p2(0.0, 0.0), 25.0, Sense::Reversed)]],
        0.0,
        h,
    )
}

/// `shell_and_draft_on_a_thin_ring_take_the_outer_wall_and_not_the_bottom`
/// (`kernel-solidcore/src/modify_history_tests.rs`): a ring 0.1 high picked on its outer wall.
/// Shelled 0.02 open there, the skins of the top, bottom and bore are left:
/// `pi (50^2 - 25^2) h - pi (50^2 - 25.02^2)(h - 0.04)`. Drafted 5 degrees about the bottom,
/// the outer wall leans in to `50 - h tan 5`: the frustum less the bore.
#[test]
fn shell_and_draft_on_a_thin_ring_take_the_outer_wall_and_not_the_bottom() {
    let h = 0.1;
    let ring = thin_ring(h);
    let outer = [50.0, 0.0, h / 2.0];
    let t = 0.02;
    let s = shelled(&ring, &[outer], t).unwrap();
    sound("shell", &s);
    let want = PI * (2500.0 - 625.0) * h - PI * (2500.0 - (25.0 + t) * (25.0 + t)) * (h - 2.0 * t);
    assert!(rel(vol(&s), want) < 1e-9, "shell: {} vs {want}", vol(&s));
    let d = drafted("draft", &ring, &[outer], &level(0.0), 5.0 * DEG);
    let want = frustum(h, 50.0, 50.0 - h * fmath::tan(5.0 * DEG)) - PI * 625.0 * h;
    assert!(rel(vol(&d), want) < 1e-9, "draft: {} vs {want}", vol(&d));
}

/// The four walls of a pocket 30 x 20 x 10 in the top of an 80 x 60 x 25 block, from `x = 25`,
/// `y = 20`.
const POCKET_WALLS: [[f64; 3]; 4] = [
    [25.0, 30.0, 20.0],
    [40.0, 20.0, 20.0],
    [55.0, 30.0, 20.0],
    [40.0, 40.0, 20.0],
];

/// `draft_of_a_pocket_on_a_body_with_a_far_rounded_edge` (`kernel-solidcore/src/tests.rs`): a
/// round r 2 on the block's bottom edge along `y = 0` does not stop the pocket's walls drafting
/// 5 degrees about the top: the pocket narrows going down, `30 - 2 s t` by `20 - 2 s t` at depth
/// `s`, and the round takes `(r^2 - pi r^2 / 4) 80`. Every face survives.
#[test]
fn draft_of_a_pocket_on_a_body_with_a_far_rounded_edge() {
    let b = cut(
        &block([0.0; 3], [80.0, 60.0, 25.0]),
        &block([25.0, 20.0, 15.0], [30.0, 20.0, 15.0]),
    );
    let r = 2.0;
    let b = fillet(&b, &[[40.0, 0.0, 0.0]], r);
    let before = b.faces().len();
    let d = drafted("pocket", &b, &POCKET_WALLS, &level(25.0), 5.0 * DEG);
    let pocket = grown_rectangle(30.0, 20.0, 10.0, -fmath::tan(5.0 * DEG));
    let want = 80.0 * 60.0 * 25.0 - (r * r - PI * r * r / 4.0) * 80.0 - pocket;
    assert!(rel(vol(&d), want) < 1e-9, "{} vs {want}", vol(&d));
    assert_eq!(
        d.faces().len(),
        before,
        "the round and every other face survive"
    );
}

/// Drafting the three main walls remakes both upright rounds as blends.
/// Each meets the top and the pocket floor only on its shared edge.
/// Check all four pairs on a budget that the height proofs fit. Tracing
/// the edges as surface intersections used to exhaust it.
#[test]
fn the_remade_rounds_meet_the_lids_only_along_their_edges() {
    use scx_surface::Surface;

    let a = -(900.0_f64 - 144.0).sqrt();
    let outline = vec![
        Segment::line(p2(12., -60.), p2(12., a)),
        Segment::arc(p2(0., 0.), p2(12., a), p2(-12., a), Sense::Reversed),
        Segment::line(p2(-12., a), p2(-12., -60.)),
        Segment::line(p2(-12., -60.), p2(12., -60.)),
    ];
    let sharp = cut(
        &block([-35., -80., 0.], [70., 80., 20.]),
        &extrude_xy(outline, 10., 25.),
    );
    let pocket = fillet(&sharp, &[[12., a, 15.], [-12., a, 15.]], 2.);
    let walls = [[12., -50., 15.], [-12., -50., 15.], [0., -30., 15.]];
    let out = drafted(
        "pocket with two rounds",
        &pocket,
        &walls,
        &level(10.),
        2. * DEG,
    );
    let lids = faces_at(&out, &[[0., -50., 10.], [20., -50., 20.]]);
    let mut pairs = Vec::new();
    for face in out.faces() {
        if matches!(face.surface(), Surface::Procedural(p) if p.exact_net().is_some()) {
            pairs.extend(lids.iter().map(|&lid| (face.id(), lid)));
        }
    }
    assert_eq!(pairs.len(), 4);
    let (hits, open) =
        scx_check::faces_cross_pairs(&out, &pairs, &mut Budget::new(8192), &Stop::new()).unwrap();
    assert!(hits.is_empty() && open.is_empty(), "{hits:?} {open:?}");
}

/// `draft_of_a_round_ended_pocket` (`kernel-solidcore/src/tests.rs`): the pocket is a slot, two
/// lines 30 long and half circles r 10, 10 deep; its walls drafted 5 degrees about the top
/// narrow it by `e = s t` at depth `s`: `30 (20 - 2 e) + pi (10 - e)^2`, integrated.
#[test]
fn draft_of_a_round_ended_pocket() {
    let slot = vec![
        Segment::line(p2(25.0, 20.0), p2(55.0, 20.0)),
        Segment::arc(
            p2(55.0, 30.0),
            p2(55.0, 20.0),
            p2(55.0, 40.0),
            Sense::Forward,
        ),
        Segment::line(p2(55.0, 40.0), p2(25.0, 40.0)),
        Segment::arc(
            p2(25.0, 30.0),
            p2(25.0, 40.0),
            p2(25.0, 20.0),
            Sense::Forward,
        ),
    ];
    let b = cut(
        &block([0.0; 3], [80.0, 60.0, 25.0]),
        &extrude_xy(slot, 15.0, 30.0),
    );
    let walls = [
        [15.0, 30.0, 20.0],
        [40.0, 20.0, 20.0],
        [65.0, 30.0, 20.0],
        [40.0, 40.0, 20.0],
    ];
    let d = drafted("slot", &b, &walls, &level(25.0), 5.0 * DEG);
    let t = fmath::tan(5.0 * DEG);
    let pocket =
        30.0 * (200.0 - 100.0 * t) + PI * (1000.0 - fmath::powi(10.0 - 10.0 * t, 3)) / (3.0 * t);
    let want = 80.0 * 60.0 * 25.0 - pocket;
    assert!(rel(vol(&d), want) < 1e-9, "{} vs {want}", vol(&d));
}

/// #97: the pocket between two cylinders and the lines x = ±12, its four
/// upright corners rounded before drafting. At height h each wall advances
/// into the material by s = h tan(theta), so the pocket gains area
/// perimeter * s + pi * s^2 (the signed turns sum to one turn).
#[test]
fn the_rounds_of_a_pocket_draft_with_the_planes_and_cylinders() {
    let a = -(900.0_f64 - 144.0).sqrt();
    let b = -80.0 + (256.0_f64 - 144.0).sqrt();
    let outline = vec![
        Segment::line(p2(12., b), p2(12., a)),
        Segment::arc(p2(0., 0.), p2(12., a), p2(-12., a), Sense::Reversed),
        Segment::line(p2(-12., a), p2(-12., b)),
        Segment::arc(p2(0., -80.), p2(-12., b), p2(12., b), Sense::Reversed),
    ];
    let sharp = cut(
        &block([-35., -105., 0.], [70., 140., 20.]),
        &extrude_xy(outline, 10., 25.),
    );
    let corners = [[12., a, 15.], [-12., a, 15.], [12., b, 15.], [-12., b, 15.]];
    let pocket = fillet(&sharp, &corners, 2.);
    let mut walls = vec![
        [12., -50., 15.],
        [-12., -50., 15.],
        [0., -30., 15.],
        [0., -64., 15.],
    ];
    // Each round's centre is at |x| = 10 and R + 2 from the cylinder's.
    // The cylinder subtends 2 alpha, the round pi/2 + alpha.
    let mut perimeter = 160.;
    for (y, sign, r) in [(0., -1., 32.), (-80., 1., 18.)] {
        let h = (r * r - 100.0_f64).sqrt();
        let alpha = fmath::asin(10. / r);
        perimeter += 2. * (r * alpha + PI - h);
        let (s, c) = fmath::sin_cos((FRAC_PI_2 + alpha) * 0.5);
        for x in [-1., 1.] {
            walls.push([x * (10. + 2. * c), y + sign * (h - 2. * s), 15.]);
        }
    }
    let angle = 2. * DEG;
    let result = drafted("rounded pocket", &pocket, &walls, &level(10.), angle);
    let t = fmath::tan(angle);
    let want = vol(&pocket) - 50. * perimeter * t - 1000. * PI * t * t / 3.;
    assert!(rel(vol(&result), want) < 1e-10);
    assert_eq!(result.faces().len(), 15);

    // Keep the same tangent junctions on a part placed far from
    // the origin, where a radius uses the difference of large points.
    let f = frame([1000.; 3], [1., 2., 3.], [1., 1., -1.]);
    let doc = scx_brep::Document::default();
    let mut placed = pocket.edit();
    placed.transform(&f.to_affine(), &doc).unwrap();
    let body = placed.finish(&doc).unwrap().0;
    let ids = faces_at(&pocket, &walls);
    let plane = Plane::new(
        scx_num::frame::Frame::new(
            f.origin() + f.z().as_vec() * 10.,
            f.z().as_vec(),
            f.x().as_vec(),
        )
        .unwrap(),
    );
    let turned = with_cx(|cx| {
        draft_faces(
            &body,
            &ids,
            &plane,
            f.z(),
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .unwrap();
    sound("placed rounded pocket", &turned.body);
    assert!(rel(vol(&turned.body), want) < 1e-10);
    assert_eq!(turned.body.faces().len(), 15);
}

/// PF5841: the same rounded pocket built in place in a turned frame
/// 10 m out (#154 placed it 1 m out afterwards). The upright edge lines
/// are then differences of far points 15 apart: their velocity is off
/// the pull by up to 1.25e-13 rad (eps * 1e4 / 15 is 1.5e-13), past a
/// fixed 64 eps (1.4e-14). The walls still meet along their common rulings. The pocket
/// area is Green's theorem over the eight segments: (p x q) / 2 for a
/// line, (r^2 s + c x (q - p)) / 2 for an arc turning s about c.
#[test]
fn a_rounded_pocket_built_in_place_far_out_drafts_along_its_rulings() {
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let sub = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let on = |c: [f64; 2], r: f64, t: f64| [c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t)];
    let toward = |c: [f64; 2], o: [f64; 2]| fmath::atan2(o[1] - c[1], o[0] - c[0]);
    // Rounds r 2 at x = +-10, tangent to the lines x = +-12 and outside
    // the circles r 30 about (0, 0) and r 16 about (0, -80).
    let (ca, cb) = (
        -(1024.0_f64 - 100.).sqrt(),
        -80. + (324.0_f64 - 100.).sqrt(),
    );
    let (oa, ob) = ([0., 0.], [0., -80.]);
    let rounds = [
        ([10., ca], 0., toward([10., ca], oa)),
        ([-10., ca], toward([-10., ca], oa), PI),
        ([-10., cb], PI, toward([-10., cb], ob) + 2. * PI),
        ([10., cb], toward([10., cb], ob) + 2. * PI, 2. * PI),
    ];
    let ends = rounds.map(|(c, a0, a1)| (on(c, 2., a0), on(c, 2., a1)));
    let p = |q: [f64; 2]| p2(q[0], q[1]);
    let round = |i: usize| Segment::arc(p(rounds[i].0), p(ends[i].0), p(ends[i].1), Sense::Forward);
    let outline = vec![
        Segment::line(p(ends[3].1), p(ends[0].0)),
        round(0),
        Segment::arc(p(oa), p(ends[0].1), p(ends[1].0), Sense::Reversed),
        round(1),
        Segment::line(p(ends[1].1), p(ends[2].0)),
        round(2),
        Segment::arc(p(ob), p(ends[2].1), p(ends[3].0), Sense::Reversed),
        round(3),
    ];
    let arc_area = |c: [f64; 2], r: f64, s: f64, a: [f64; 2], b: [f64; 2]| {
        0.5 * (r * r * s + cross(c, sub(b, a)))
    };
    // The big arcs turn clockwise, by -2 asin(10 / R) with R = r + 2.
    let big = |c: [f64; 2], r: f64, a: [f64; 2], b: [f64; 2]| {
        arc_area(c, r, -2. * fmath::asin(10. / (r + 2.)), a, b)
    };
    let mut area = 0.5 * (cross(ends[3].1, ends[0].0) + cross(ends[1].1, ends[2].0));
    for (i, &(c, a0, a1)) in rounds.iter().enumerate() {
        area += arc_area(c, 2., a1 - a0, ends[i].0, ends[i].1);
    }
    area += big(oa, 30., ends[0].1, ends[1].0) + big(ob, 16., ends[2].1, ends[3].0);
    let mut perimeter = 160.;
    for r in [32.0_f64, 18.] {
        let h = (r * r - 100.0_f64).sqrt();
        perimeter += 2. * (r * fmath::asin(10. / r) + PI - h);
    }

    // Turned 0.7 about (1, 2, 3), then moved 1e4 (1, 1, 1).
    let m = Affine::translation(Vec3::new(1e4, 1e4, 1e4))
        * Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7).unwrap();
    let place = |q: [f64; 3]| m.apply(Point3::new(q[0], q[1], q[2])).to_array();
    let (z, x) = (
        m.apply_vec(Vec3::new(0., 0., 1.)).to_array(),
        m.apply_vec(Vec3::new(1., 0., 0.)).to_array(),
    );
    let f = frame(place([0.; 3]), z, x);
    let blk = with_cx(|cx| {
        let corner = frame(place([-35., -105., 0.]), z, x);
        scx_make::block(&corner, [mm(70.), mm(140.), mm(20.)], cx)
            .unwrap()
            .body
    });
    let body = cut(&blk, &extrude_in(&f, outline, Vec::new(), 10., 25.));
    let mut picks = vec![
        [12., -50., 15.],
        [-12., -50., 15.],
        [0., -30., 15.],
        [0., -64., 15.],
    ];
    for &(c, a0, a1) in &rounds {
        let q = on(c, 2., 0.5 * (a0 + a1));
        picks.push([q[0], q[1], 15.]);
    }
    let picks: Vec<[f64; 3]> = picks.into_iter().map(place).collect();
    let ids = faces_at(&body, &picks);
    let plane = Plane::new(
        scx_num::frame::Frame::new(
            f.origin() + f.z().as_vec() * 10.,
            f.z().as_vec(),
            f.x().as_vec(),
        )
        .unwrap(),
    );
    let angle = 2. * DEG;
    let out = with_cx(|cx| {
        draft_faces(
            &body,
            &ids,
            &plane,
            f.z(),
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
    .unwrap();
    sound("rounded pocket built far out", &out.body);
    let t = fmath::tan(angle);
    let want = 70. * 140. * 20. - 10. * area - 50. * perimeter * t - 1000. * PI * t * t / 3.;
    assert!(
        rel(vol(&out.body), want) < 1e-10,
        "{} vs {want}",
        vol(&out.body)
    );
    assert_eq!(out.body.faces().len(), 15);
}

/// Two tangent quarter cylinders on a long extrusion. After rotation the
/// common line's velocity is 1005 times the pull, up to rounding.
#[test]
fn a_long_oblique_ruling_stays_common_to_both_drafted_walls() {
    use scx_surface::Surface;

    let outline = vec![
        Segment::arc(p2(-5., 0.), p2(-5., -5.), p2(0., 0.), Sense::Forward),
        Segment::arc(p2(10., 0.), p2(0., 0.), p2(10., 10.), Sense::Reversed),
        Segment::line(p2(10., 10.), p2(10., 15.)),
        Segment::line(p2(10., 15.), p2(-5., 15.)),
        Segment::line(p2(-5., 15.), p2(-5., -5.)),
    ];
    let h = 1005.;
    let b = extrude_xy(outline, 0., h);
    let f = frame([10., -38., 70.], [0.2, -0.5, 0.3], [1., 1., 1.]);
    let doc = scx_brep::Document::default();
    let mut turned = b.edit();
    turned.transform(&f.to_affine(), &doc).unwrap();
    let body = turned.finish(&doc).unwrap().0;
    let faces: Vec<_> = body
        .faces()
        .filter(|g| matches!(g.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(faces.len(), 2);
    let a = 0.1 * DEG;
    let out = with_cx(|cx| {
        draft_faces(
            &body,
            &faces,
            &Plane::new(f),
            f.z(),
            scx_local::DraftAngle::FromPull(a),
            cx,
        )
    })
    .unwrap();
    sound("oblique ruling", &out.body);
    // At height z the 15 x 15 square gains a quarter disc of radius
    // 5 - z tan(a) and loses one of radius 10 + z tan(a).
    let want = h * (225. - PI * 0.25 * (75. + 15. * h * fmath::tan(a)));
    assert!(rel(vol(&out.body), want) < 1e-10);
}

/// `draft_of_a_round_hole_from_one_pick` (`kernel-solidcore/src/tests.rs`), #547: one pick drafts
/// the whole round wall of a hole r 10 through a 60 x 60 x 25 block; drafted 5 degrees about the
/// top it narrows going down to `10 - 25 tan 5`.
#[test]
fn draft_of_a_round_hole_from_one_pick() {
    let b = cut(
        &block([0.0; 3], [60.0, 60.0, 25.0]),
        &cylinder([30.0, 30.0, -1.0], [0.0, 0.0, 1.0], 10.0, 27.0),
    );
    let d = drafted("hole", &b, &[[40.0, 30.0, 12.5]], &level(25.0), 5.0 * DEG);
    let want = 60.0 * 60.0 * 25.0 - frustum(25.0, 10.0, 10.0 - 25.0 * fmath::tan(5.0 * DEG));
    assert!(rel(vol(&d), want) < 1e-9, "{} vs {want}", vol(&d));
}

/// `draft_of_arc_slightly_past_semicircle` (`kernel-solidcore/src/tests.rs`), #25712: a 10 x 20
/// slot (lines 20 long, ends r 5) drawn with its arcs' ends about 1e-11 off their circles,
/// extruded 8 and drafted 1 degree in about the bottom:
/// `2 L h (R - h t / 2) + pi h (R^2 - R h t + h^2 t^2 / 3)`.
#[test]
fn draft_of_arc_slightly_past_semicircle() {
    let (q1, q2) = (p2(5.0, -10.0), p2(5.0, 10.0));
    let q3 = p2(-4.999_999_999_993_383, 9.999_999_999_985_83);
    let q4 = p2(-4.999_999_999_988_708, -10.000_000_000_020_03);
    let outer = vec![
        Segment::line(q1, q2),
        Segment::arc(p2(0.0, 10.0), q2, q3, Sense::Forward),
        Segment::line(q3, q4),
        Segment::arc(p2(0.0, -10.0), q4, q1, Sense::Forward),
    ];
    let pad = extrude_xy(outer, -4.0, 4.0);
    let walls = [
        [5.0, 0.0, 0.0],
        [-5.0, 0.0, 0.0],
        [0.0, 15.0, 0.0],
        [0.0, -15.0, 0.0],
    ];
    let d = drafted("slot", &pad, &walls, &level(-4.0), 1.0 * DEG);
    let (h, r, l, t) = (8.0, 5.0, 20.0, fmath::tan(1.0 * DEG));
    let want = 2.0 * l * h * (r - 0.5 * h * t) + PI * h * (r * r - r * h * t + h * h * t * t / 3.0);
    assert!(rel(vol(&d), want) < 1e-9, "got {}, want {want}", vol(&d));
}

/// The face or edge of `b` nearest `q`, which must be within `reach` of it (SolidCraft's picks
/// given to two decimals).
fn nearest(b: &Brep, q: [f64; 3], faces: bool, reach: f64) -> Entity {
    let fs: Vec<FaceId> = if faces {
        b.faces().map(scx_brep::Face::id).collect()
    } else {
        Vec::new()
    };
    let es: Vec<EdgeId> = if faces {
        Vec::new()
    } else {
        b.edges().map(scx_brep::Edge::id).collect()
    };
    let p = Point3::new(q[0], q[1], q[2]);
    let near = closest_to_point(b, &fs, &es, p, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < reach, "nothing at {q:?}: {near:?}");
    near.member
}

/// The ball of radius `r` that `round` (a face of `b`) is swept by, read at the foot of `q` (a
/// point inside the new material, on the edge the round replaced): its centre is `r` along the
/// round's normal on the side away from `q`. Returns the centre's distances from the two
/// support faces `sides` of `drafted`, each of which a rolling ball touches at `r`.
fn ball_gaps(
    b: &Brep,
    round: FaceId,
    drafted: &Brep,
    sides: [FaceId; 2],
    q: [f64; 3],
    r: f64,
) -> [f64; 2] {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let fs = scx_bodyq::face_surface(b, round).unwrap();
    let foot = fs
        .closest_point(Point3::new(q[0], q[1], q[2]), None, &mut budget, &stop)
        .unwrap();
    let n = fs.normal(foot.uv).unwrap().unwrap();
    let n = n * (1.0 / n.length());
    let away = if n.dot(Point3::new(q[0], q[1], q[2]) - foot.point) > 0.0 {
        -1.0
    } else {
        1.0
    };
    let c = foot.point + n * (away * r);
    sides.map(|f| {
        let s = scx_bodyq::face_surface(drafted, f).unwrap();
        s.closest_point(c, None, &mut budget, &stop)
            .unwrap()
            .distance
            .mm()
    })
}

/// `fillet_drafted_plane_meets_drafted_cylinder` (`kernel-solidcore/src/tests.rs`), #25714: a
/// disc r 50 x 16 along y and a web on it, the disc's rim and the web's slanted side drafted 1.5
/// degrees about `y = -8` pulling `+y`; the concave edge where they meet (a drafted plane on a
/// cone of the same draft) rounded at 2, 5, 10 and 19.05: each passes the full check and adds
/// more than the one before (row PF3215: the round's end ribs on the web's faces lie past those
/// faces' boxes, which a concave round grows). The rolling ball touches both drafted faces at
/// each radius, read across the web; the volumes are the pin's (no closed form: the round
/// runs between a plane and a cone at a varying angle).
#[test]
fn fillet_drafted_plane_meets_drafted_cylinder() {
    let disk = cylinder([0.0, -8.0, 0.0], [0.0, 1.0, 0.0], 50.0, 16.0);
    let xz = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    // The frame's y axis is -z: its outline (0, -30), (30, -30), (10, -100), (0, -100) is
    // (0, 30), (30, 30), (10, 100), (0, 100) in x and z.
    let web = extrude_in(
        &xz,
        polygon(&[[0.0, -30.0], [30.0, -30.0], [10.0, -100.0], [0.0, -100.0]]),
        Vec::new(),
        -1.6,
        1.6,
    );
    let part = crate::sc_b12::union(&disk, &web);
    let picks = [[35.14, 1.92, 35.57], [26.02, 0.04, 43.93]];
    let faces: Vec<FaceId> = picks
        .iter()
        .map(|&q| match nearest(&part, q, true, 1e-2) {
            Entity::Face(f) => f,
            other => panic!("{other:?}"),
        })
        .collect();
    let hinge = neutral([0.0, -8.0, 0.0], [0.0, 1.0, 0.0]);
    let drafted = with_cx(|cx| {
        draft_faces(
            &part,
            &faces,
            &hinge,
            UnitVec3::Y,
            scx_local::DraftAngle::FromPull(1.5 * DEG),
            cx,
        )
    })
    .unwrap()
    .body;
    sound("drafted", &drafted);
    // the drafted faces, each found from its pick, which the draft moved off it by up to
    // (8 + 1.92) tan 1.5 (0.26)
    let sides = picks.map(|q| match nearest(&drafted, q, true, 0.3) {
        Entity::Face(f) => f,
        other => panic!("{other:?}"),
    });
    // The pick is on the edge before the draft; drafted about y = -8 it lies 8 tan 1.5 (0.21)
    // off it at y = 0.
    let on_edge = [26.45, 0.0, 42.43];
    let edge = match nearest(&drafted, on_edge, false, 0.25) {
        Entity::Edge(e) => e,
        other => panic!("{other:?}"),
    };
    let base = vol(&drafted);
    let mut prev = base;
    // the pin's volumes (its drafted part: 127515.3361534350)
    let pin = [
        (2.0, 127_515.552_061_201_1),
        (5.0, 127_516.605_164_603_2),
        (10.0, 127_519.949_186_249_2),
        (19.05, 127_529.667_612_168_1),
    ];
    for (r, want) in pin {
        let ask = scx_blend::BlendAsk {
            edges: vec![edge],
            size: scx_blend::Size::Radius(mm(r)),
            section: scx_surface::blend::Section::Circle,
        };
        let b = with_cx(|cx| scx_blend::blend(&drafted, &[ask], cx))
            .unwrap_or_else(|e| panic!("R={r}: {e:?}"))
            .done
            .body;
        sound(&format!("R={r}"), &b);
        let v = vol(&b);
        // the volume the round adds, to the pin's within a millionth of itself
        assert!(
            (v - want).abs() <= 1e-6 * (want - base),
            "R={r}: {v} vs the pin's {want}"
        );
        assert!(
            v > prev,
            "concave fillet R={r} must add volume: {v} <= {prev}"
        );
        prev = v;
        let round = match nearest(&b, on_edge, true, r) {
            Entity::Face(f) => f,
            other => panic!("{other:?}"),
        };
        for y in [-1.2, 0.0, 1.2] {
            let at = Point3::new(on_edge[0], y, on_edge[2]);
            let q = closest_to_point(
                &drafted,
                &[],
                &[edge],
                at,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap()
            .point;
            let gaps = ball_gaps(&b, round, &drafted, sides, [q.x, q.y, q.z], r);
            assert!(
                gaps.iter().all(|g| (g - r).abs() <= 1e-9 * r),
                "R={r} y={y}: the ball off its faces by {gaps:?}"
            );
        }
    }
}

/// `polyhedra_shell_and_draft` (`kernel-solidcore/src/tests.rs`): a 50 x 40 x 30 block shelled 2
/// open at the top: `60000 - 46 36 28`, 11 faces; its two end sides drafted 5 degrees in about
/// the bottom: a trapezoid prism, `40 30 (50 + 50 - 2 t) / 2`, `t = 30 tan 5`; the tetrahedron
/// of the axes' planes and `x + y + z = 6`: 36; a cylinder r 5 x 5 shelled 1 open at the top:
/// `pi (25 5 - 16 4)`.
#[test]
fn polyhedra_shell_and_draft() {
    let b = block([0.0; 3], [50.0, 40.0, 30.0]);
    let s = shelled(&b, &[[25.0, 20.0, 30.0]], 2.0).unwrap();
    sound("shell", &s);
    assert!(
        rel(vol(&s), 60000.0 - 46.0 * 36.0 * 28.0) < 1e-12,
        "{}",
        vol(&s)
    );
    assert_eq!(s.faces().len(), 11);
    let d = drafted(
        "draft",
        &b,
        &[[0.0, 20.0, 15.0], [50.0, 20.0, 15.0]],
        &level(0.0),
        5.0 * DEG,
    );
    let t = 30.0 * fmath::tan(5.0 * DEG);
    let want = 40.0 * 30.0 * (100.0 - 2.0 * t) / 2.0;
    assert!(rel(vol(&d), want) < 1e-12, "{} vs {want}", vol(&d));
    let corners = [
        Point3::ORIGIN,
        Point3::new(6.0, 0.0, 0.0),
        Point3::new(0.0, 6.0, 0.0),
        Point3::new(0.0, 0.0, 6.0),
    ];
    let rings: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
    let tet = with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body;
    sound("tetrahedron", &tet);
    assert!(rel(vol(&tet), 36.0) < 1e-12, "{}", vol(&tet));
    let cup = shelled(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 5.0),
        &[[0.0, 0.0, 5.0]],
        1.0,
    )
    .unwrap();
    sound("cup", &cup);
    let want = PI * (25.0 * 5.0 - 16.0 * 4.0);
    assert!(rel(vol(&cup), want) < 1e-9, "cup: {} vs {want}", vol(&cup));
}

/// A parabola (rho 1/2, weight 1) from `a` to `b` whose tangents meet at `apex`.
fn parabola(a: [f64; 2], apex: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::conic(p2(a[0], a[1]), p2(apex[0], apex[1]), p2(b[0], b[1]), 1.0).unwrap()
}

/// SolidCraft #33787 (#7794, repin-c22): every side wall of an extruded outline of four
/// parabolas joined tangent drafted 5 degrees about the mid-height plane, each wall a net
/// beside the next, tangent to it along their edge (the outline of a text glyph). The
/// parabolas run between the midpoints of a square's sides, 10 from its centre, with its
/// corners as apexes: each cuts off 2/3 of the triangle of its chord and apex, 50, so the
/// outline's area is 200 + 4 (100 / 3) = 1000 / 3. A section at height z is the outline offset
/// by d = -t (z - 1.5), t = tan 5 degrees, of area A0 + P d + pi d^2 (a smooth closed outline);
/// over the height the first-order term cancels: 3 A0 + pi t^2 3^3 / 12 = 1000.0541048198627,
/// exact for this smooth outline (the offset stays well inside its least radius of curvature,
/// 5 sqrt 2). The `5e-3` is SolidCraft's regression allowance.
#[test]
fn a_draft_on_every_wall_of_a_tangent_conic_outline_changes_the_volume_by_its_second_order_term() {
    let outline = vec![
        parabola([10.0, 0.0], [10.0, 10.0], [0.0, 10.0]),
        parabola([0.0, 10.0], [-10.0, 10.0], [-10.0, 0.0]),
        parabola([-10.0, 0.0], [-10.0, -10.0], [0.0, -10.0]),
        parabola([0.0, -10.0], [10.0, -10.0], [10.0, 0.0]),
    ];
    let part = extrude_xy(outline, 0.0, 3.0);
    let area = 1000.0 / 3.0;
    assert!(rel(vol(&part), 3.0 * area) < 1e-9, "{}", vol(&part));
    let picks = [
        [7.5, 7.5, 1.5],
        [-7.5, 7.5, 1.5],
        [-7.5, -7.5, 1.5],
        [7.5, -7.5, 1.5],
    ];
    let d = drafted("glyph", &part, &picks, &level(1.5), 5.0 * DEG);
    let t = fmath::tan(5.0 * DEG);
    let want = 3.0 * area + PI * t * t * 27.0 / 12.0;
    assert!((vol(&d) - want).abs() < 5e-3, "{} vs {want}", vol(&d));
    assert_eq!((solid_shells(&d), d.faces().len()), (1, 6));
}

/// How far a drafted wall's net may stand from the wall it is fitted to, a tenth of the zone,
/// over a nominal 140 mm2, about the area of the two walls of a lens `20` long and `3` high
/// (`46 x 3` as extruded; a section drafted outward is a little longer), mm3.
const LENS_FIT: f64 = 1.0e-6 * 140.0;

/// SolidCraft #33787 (#7794, repin-c22), row `PF6187`: two drafted net walls crossing at sharp
/// corners, as the tip of a glyph's tail: the parabolas from (-10, 0) to (10, 0) with apexes
/// (0, 10) and (0, -10), extruded 3 and drafted 5 degrees about the bottom, the middle or the
/// top, either way. The section `d` out from the outline has the area A(d):
///
/// - `d >= 0`: `A0 + P d + (pi / 2 + 2) d^2`, exact: the two smooth pieces turn `pi / 2` each,
///   and each square corner is filled by the walls run straight on along their end tangents,
///   a square of side `d`. `A0 = 400 / 3`, `P = 20 (sqrt 2 + asinh 1)`.
/// - `d < 0`: four times the area under the moved parabola `(x + d x / (10 h),
///   5 - x^2 / 20 + d / h)`, `h = sqrt(1 + x^2 / 100)`, from the axis to where it meets `y = 0`,
///   by Simpson's rule.
///
/// The volumes are A(d) integrated over the height (a script apart from scx). Before the walls
/// were continued past their corners each corner was cut off flat where the walls lean out:
/// 6 faces, and 400.05291 for the first.
#[test]
fn a_draft_on_two_conic_walls_crossing_at_corners_runs_them_on_to_their_crossing() {
    let outline = vec![
        parabola([-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]),
        parabola([10.0, 0.0], [0.0, -10.0], [-10.0, 0.0]),
    ];
    let part = extrude_xy(outline, 0.0, 3.0);
    let area = 400.0 / 3.0;
    assert!(rel(vol(&part), 3.0 * area) < 1e-9, "{}", vol(&part));
    for (z, degrees, want) in [
        (1.5, 5.0, 400.061_516_772_383),
        (1.5, -5.0, 400.061_516_772_383),
        (0.0, 5.0, 382.170_905_484_261),
        (3.0, 5.0, 418.321_393_085_834),
        (0.0, -5.0, 418.321_393_085_834),
        (3.0, -5.0, 382.170_905_484_261),
    ] {
        let case = format!("lens about {z} by {degrees}");
        let picks = [[0.0, 5.0, 1.5], [0.0, -5.0, 1.5]];
        let d = drafted(&case, &part, &picks, &level(z), degrees * DEG);
        assert_eq!((solid_shells(&d), d.faces().len()), (1, 4), "{case}");
        assert!(
            (vol(&d) - want).abs() < LENS_FIT,
            "{case}: {} vs {want}",
            vol(&d)
        );
    }
}

/// One of the lens's walls beside a flat face that stays (row `PF6187`): the lens cut along its
/// chord `y = 0`, only the curved wall drafted. Its sections are half the lens's, whose two
/// walls cross on that plane by symmetry, so the volumes are half of
/// [`a_draft_on_two_conic_walls_crossing_at_corners_runs_them_on_to_their_crossing`]'s.
#[test]
fn a_draft_on_a_conic_wall_beside_a_kept_flat_runs_it_on_to_the_flat() {
    let outline = vec![
        parabola([-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]),
        Segment::line(p2(10.0, 0.0), p2(-10.0, 0.0)),
    ];
    let part = extrude_xy(outline, 0.0, 3.0);
    for (z, want) in [
        (1.5, 400.061_516_772_383),
        (0.0, 382.170_905_484_261),
        (3.0, 418.321_393_085_834),
    ] {
        let case = format!("half lens about {z}");
        let d = drafted(&case, &part, &[[0.0, 5.0, 1.5]], &level(z), 5.0 * DEG);
        assert_eq!((solid_shells(&d), d.faces().len()), (1, 4), "{case}");
        assert!(
            (vol(&d) - 0.5 * want).abs() < 0.5 * LENS_FIT,
            "{case}: {} vs {}",
            vol(&d),
            0.5 * want
        );
    }
}

/// The work of drafting a lens (row `PF6187`, t2's review 1222jR): the picks are checked before
/// the feet at its creases are read, those feet are charged to the draft's one budget however it
/// ends, and what is left of it is what the walls are built on.
#[test]
fn a_draft_reads_its_creases_after_its_picks_and_on_one_budget() {
    let outline = vec![
        parabola([-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]),
        parabola([10.0, 0.0], [0.0, -10.0], [-10.0, 0.0]),
    ];
    let part = extrude_xy(outline, 0.0, 3.0);
    let faces = faces_at(&part, &[[0.0, 5.0, 1.5], [0.0, -5.0, 1.5]]);
    let doc = scx_brep::Document::default();
    let draft = |faces: &[FaceId], limit: Option<u64>| {
        let mut own = limit.map_or_else(PlainCx::new, PlainCx::with_budget);
        let mut cx = own.cx(&doc);
        let made = scx_local::draft_faces(
            &part,
            faces,
            &level(1.5),
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(5.0 * DEG),
            &mut cx,
        );
        (made, cx.scratch.charged(), cx.scratch.unreported())
    };
    let (whole, charged, lost) = draft(&faces, None);
    let work = whole.unwrap().report.work;
    assert_eq!((charged, lost), (work, 0));
    // One unit less ends where the walls are met, whose work is then told as unreported alone: what
    // is charged is the creases' feet.
    let (short, creases, _) = draft(&faces, Some(work - 1));
    assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
    assert!(creases > 0 && work > creases);

    // One pick twice: refused before a foot is read, whatever the budget.
    let twice = [faces[0], faces[1], faces[0]];
    let (refused, charged, _) = draft(&twice, Some(0));
    assert!(
        matches!(
            refused,
            Err(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::Repeated { face }
            ))) if face == faces[0]
        ),
        "{refused:?}"
    );
    assert_eq!(charged, 0);

    // The creases' feet alone: nothing is left for the walls to be met on. One unit less: the
    // feet themselves run out. Either way what they spent is accounted for.
    for limit in [creases, creases - 1] {
        let (spent, charged, lost) = draft(&faces, Some(limit));
        let e = spent.expect_err("the budget covers the creases alone");
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
        assert!(
            charged >= creases - 1 && lost == charged,
            "{limit}: {charged}, {lost}"
        );
    }
}
