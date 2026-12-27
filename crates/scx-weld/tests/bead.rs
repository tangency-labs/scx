// Written for solidcorex. Apache-2.0.
//! `scx_weld::bead` (research 86 WE1) against closed-form truth. The corner is an arm
//! profile extruded along z, its inside edge on the z axis between a floor along +x and a
//! wall at the wedge `α` (both reaching `REACH`).
//!
//! The pin's `blend_bead_section.rs` rows as outcomes here, every expectation derived from
//! the section's closed forms (never the pin's printed numbers):
//! - the square and 60° chord triangles: [`square_flat_bead_is_the_right_triangle`],
//!   [`sixty_degree_chord_bead_is_equilateral`];
//! - section areas: [`convex_crown_is_the_cylinder_through_both_toes`],
//!   [`concave_crown_takes_the_segment_away`], [`distance_angle_legs_follow_the_law_of_sines`];
//! - the sagitta bounds: [`sagitta_past_its_bound_names_the_fit`];
//! - the leg past the face: [`leg_past_the_face_names_its_room`] (exact room 40, where the
//!   pin's halving gave about 40 less its tolerance);
//! - outside and tangent edges, an outside curved joint, the obtuse toe, a leg below the
//!   resolution, unequal legs along the picked face: one test each below.
//!
//! The pin's foot blend (#15129) along a curved joint, row `LP1a`: a rod standing in a plate,
//! the bead round its foot, against Pappus's volume of the section turned about the rod's
//! axis ([`rod_bead_is_the_section_turned_about_the_axis`]), its sagitta bound
//! ([`rod_bead_sagitta_past_its_bound_names_the_fit`]) and the legs it takes
//! ([`rod_bead_takes_two_distances`]).
//! - "the body is left unchanged": the signature takes `&Brep`; no test is needed.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    Bead, BeadEnd, BeadError, BeadRefusal, BeadRun, BeadUnsupported, Crown, Joint, JointError,
    Legs, Section, bead, inside_corners, pair_angle,
};

const LENGTH: f64 = 30.0;
const REACH: f64 = 40.0;
const THICK: f64 = 10.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Segment {
    Segment::Line { start: a, end: b }
}

struct Corner {
    body: Brep,
    floor: FaceId,
    wall: FaceId,
    other: FaceId,
    edge: EdgeId,
    outside: EdgeId,
}

fn edge_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| (q.x - x).abs() < 1e-9 && (q.y - y).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The arm profile with an inside corner of `alpha` at the origin, extruded over `LENGTH`.
fn corner(alpha: f64) -> Corner {
    let (s, c) = fmath::sin_cos(alpha);
    let (hs, hc) = fmath::sin_cos(0.5 * alpha);
    let o = p(0.0, 0.0);
    let b = p(REACH, 0.0);
    let b2 = p(REACH, -THICK);
    let back = p(-2.0 * REACH * hc, -2.0 * REACH * hs);
    let a = p(REACH * c, REACH * s);
    let a2 = p(REACH * c - THICK * s, REACH * s + THICK * c);
    let outer = vec![
        line(o, b),
        line(b, b2),
        line(b2, back),
        line(back, a2),
        line(a2, a),
        line(a, o),
    ];
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let made = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(LENGTH)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let walls = &made.faces.walls[0];
    let (floor, wall, other) = (walls[0], walls[5], walls[1]);
    let edge = edge_at(&made.body, 0.0, 0.0);
    let outside = edge_at(&made.body, REACH, 0.0);
    Corner {
        body: made.body,
        floor,
        wall,
        other,
        edge,
        outside,
    }
}

fn run(body: &Brep, joint: Joint, crown: Crown) -> Result<Bead, BeadError> {
    run_along(body, joint, crown, &BeadRun::whole())
}

fn run_along(body: &Brep, joint: Joint, crown: Crown, along: &BeadRun) -> Result<Bead, BeadError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    bead(body, joint, crown, along, &mut cx)
}

fn joint(c: &Corner, legs: Legs) -> Joint {
    Joint {
        edge: c.edge,
        legs,
        along: Some(c.floor),
        across: None,
    }
}

fn legs(d1: f64, d2: f64) -> Legs {
    Legs::Distances([mm(d1), mm(d2)])
}

fn assert_solid(b: &Brep) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn built(c: &Corner, legs: Legs, crown: Crown) -> Bead {
    let b = run(&c.body, joint(c, legs), crown).unwrap();
    assert_solid(&b.done.body);
    b
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// The plane of `face` holds `q` (distance below 1e-9).
fn on_plane(b: &Brep, face: FaceId, q: Point3) {
    let Surface::Plane(pl) = b.face(face).unwrap().surface() else {
        panic!("not a plane")
    };
    let d = (q - pl.frame().origin()).dot(pl.frame().z().as_vec());
    assert!(d.abs() < 1e-9, "{d}");
}

/// The radius and turn of an arc of sagitta `h` over chord `c`.
fn arc(c: f64, h: f64) -> (f64, f64) {
    (
        (c * c / 4.0 + h * h) / (2.0 * h),
        4.0 * fmath::atan(2.0 * h / c),
    )
}

#[test]
fn square_flat_bead_is_the_right_triangle() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Flat);
    close(volume(&b.done.body), 12.5 * LENGTH, 1e-9);
    close(b.section.unwrap().area(), 12.5, 1e-14);
    close(b.section.unwrap().chord(), f64::sqrt(50.0), 1e-14);
    for z in [0.0, LENGTH] {
        on_plane(&b.done.body, b.faces.crowns[0], Point3::new(5.0, 0.0, z));
        on_plane(&b.done.body, b.faces.crowns[0], Point3::new(0.0, 5.0, z));
        on_plane(&b.done.body, b.faces.sides[0][0], Point3::new(5.0, 0.0, z));
        on_plane(&b.done.body, b.faces.sides[1][0], Point3::new(0.0, 5.0, z));
    }
    on_plane(&b.done.body, b.faces.ends[0], Point3::new(1.0, 1.0, 0.0));
    on_plane(&b.done.body, b.faces.ends[1], Point3::new(1.0, 1.0, LENGTH));
    assert!(b.done.report.work > 0);
}

#[test]
fn sixty_degree_chord_bead_is_equilateral() {
    let c = corner(FRAC_PI_3);
    let b = built(&c, Legs::Chord(mm(6.0)), Crown::Flat);
    for leg in b.section.unwrap().legs() {
        close(leg.mm(), 6.0, 1e-14);
    }
    let area = f64::sqrt(3.0) / 4.0 * 36.0;
    close(volume(&b.done.body), area * LENGTH, 1e-9);
}

#[test]
fn convex_crown_is_the_cylinder_through_both_toes() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Convex(mm(1.0)));
    let chord = f64::sqrt(50.0);
    let (r, turn) = arc(chord, 1.0);
    // The apex lies 1 past the chord's middle (2.5, 2.5) along (1, 1)/√2, the centre R
    // back from it.
    let k = (1.0 - r) / f64::sqrt(2.0);
    let centre = Point3::new(2.5 + k, 2.5 + k, 0.0);
    let Surface::Cylinder(cyl) = b.done.body.face(b.faces.crowns[0]).unwrap().surface() else {
        panic!("the crown is a cylinder")
    };
    close(cyl.radius().mm(), r, 1e-12);
    let axis = cyl.frame().z().as_vec();
    assert!((axis.dot(Vec3::new(0.0, 0.0, 1.0)).abs() - 1.0).abs() < 1e-14);
    let off = cyl.frame().origin() - centre;
    assert!(fmath::hypot(off.x, off.y) < 1e-9);
    for toe in [Point3::new(5.0, 0.0, 0.0), Point3::new(0.0, 5.0, 0.0)] {
        let d = toe - centre;
        close(fmath::hypot(d.x, d.y), r, 1e-12);
    }
    let area = 12.5 + 0.5 * r * r * (turn - fmath::sin(turn));
    close(b.section.unwrap().area(), area, 1e-13);
    close(volume(&b.done.body), area * LENGTH, 1e-9);
}

#[test]
fn concave_crown_takes_the_segment_away() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Concave(mm(1.0)));
    let (r, turn) = arc(f64::sqrt(50.0), 1.0);
    let area = 12.5 - 0.5 * r * r * (turn - fmath::sin(turn));
    close(volume(&b.done.body), area * LENGTH, 1e-9);
    assert!(matches!(
        b.done.body.face(b.faces.crowns[0]).unwrap().surface(),
        Surface::Cylinder(_)
    ));
}

#[test]
fn distance_angle_legs_follow_the_law_of_sines() {
    let c = corner(FRAC_PI_2);
    let b = built(
        &c,
        Legs::DistanceAngle {
            distance: mm(6.0),
            angle: FRAC_PI_6,
        },
        Crown::Flat,
    );
    // The toe angle 30° on the floor's leg 6 in a right corner: the wall's leg 6 tan 30°.
    let d2 = 6.0 * fmath::tan(FRAC_PI_6);
    close(b.section.unwrap().legs()[1].mm(), d2, 1e-14);
    close(volume(&b.done.body), 0.5 * 6.0 * d2 * LENGTH, 1e-9);
}

#[test]
fn unequal_legs_run_along_the_picked_face() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        along: Some(c.wall),
        across: None,
        ..joint(&c, legs(8.0, 3.0))
    };
    let b = run(&c.body, j, Crown::Flat).unwrap();
    on_plane(&b.done.body, b.faces.crowns[0], Point3::new(0.0, 8.0, 1.0));
    on_plane(&b.done.body, b.faces.crowns[0], Point3::new(3.0, 0.0, 1.0));
    close(volume(&b.done.body), 12.0 * LENGTH, 1e-9);
}

#[test]
fn sagitta_past_its_bound_names_the_fit() {
    let c = corner(FRAC_PI_2);
    let half = f64::sqrt(50.0) / 2.0;
    // Toe angles 45°: convex below (c/2) tan(67.5°), concave below (c/2) tan(22.5°).
    for (crown, bound) in [
        (
            Crown::Convex as fn(Length) -> Crown,
            half * fmath::tan(3.0 * PI / 8.0),
        ),
        (Crown::Concave, half * fmath::tan(PI / 8.0)),
    ] {
        let err = run(&c.body, joint(&c, legs(5.0, 5.0)), crown(mm(bound + 0.01))).unwrap_err();
        let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
            panic!("{err:?}")
        };
        close(asked.mm(), bound + 0.01, 1e-15);
        assert!(fit.mm() < bound);
        close(fit.mm(), bound, 1e-14);
        built(&c, legs(5.0, 5.0), crown(mm(0.99 * bound)));
    }
}

#[test]
fn leg_past_the_face_names_its_room() {
    let c = corner(FRAC_PI_2);
    for (d, face) in [([50.0, 5.0], c.floor), ([5.0, 50.0], c.wall)] {
        let err = run(&c.body, joint(&c, legs(d[0], d[1])), Crown::Flat).unwrap_err();
        let BeadError::Refused(BeadRefusal::LegPastFace { face: f, leg, room }) = err else {
            panic!("{err:?}")
        };
        assert_eq!(f, face);
        assert_eq!(leg.mm(), 50.0);
        close(room.mm(), REACH, 1e-12);
    }
    // The toe on the face's far edge fits.
    built(&c, legs(REACH, 5.0), Crown::Flat);
}

/// PF592: on spans a straight joint between planes is the toes' (the pin's
/// `beads_together`, its `planar_and_foot` only for whole runs), so a leg past its face is
/// refused as a toe off it, with the same room as the whole run's closed form, to the
/// face's accuracy, and that room builds on the spans.
#[test]
fn a_leg_past_its_face_on_spans_names_the_whole_runs_room() {
    let c = corner(FRAC_PI_2);
    let spans = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    for (d, face) in [([50.0, 5.0], c.floor), ([5.0, 50.0], c.wall)] {
        let err = run_along(&c.body, joint(&c, legs(d[0], d[1])), Crown::Flat, &spans).unwrap_err();
        let BeadError::Refused(BeadRefusal::ToeOffFace {
            face: f, leg, room, ..
        }) = err
        else {
            panic!("{err:?}")
        };
        assert_eq!(f, face);
        assert_eq!(leg.mm(), 50.0);
        // the room less the face's accuracy (2.4e-6 here), so the size named builds
        assert!(room.mm() <= REACH && room.mm() > REACH - 1e-5, "{room:?}");
        let fits = if face == c.floor {
            legs(room.mm(), 5.0)
        } else {
            legs(5.0, room.mm())
        };
        run_along(&c.body, joint(&c, fits), Crown::Flat, &spans).unwrap();
    }
}

#[test]
fn outside_and_tangent_edges_are_refused() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        edge: c.outside,
        legs: legs(5.0, 5.0),
        along: None,
        across: None,
    };
    assert!(matches!(
        run(&c.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
    // A straight corner (the faces coplanar): the wedge is π, not inside.
    let flat = corner(PI - 1e-12);
    assert!(matches!(
        run(&flat.body, joint(&flat, legs(5.0, 5.0)), Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}

#[test]
fn outside_curved_joint_is_refused() {
    // A half disc extruded: its rim edges are circles, outside corners.
    let doc = Document::default();
    let outer = vec![
        line(p(-5.0, 0.0), p(5.0, 0.0)),
        Segment::Arc {
            centre: p(0.0, 0.0),
            start: p(5.0, 0.0),
            end: p(-5.0, 0.0),
            sense: Sense::Forward,
        },
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let made = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let rim = made
        .body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    let j = Joint {
        edge: rim,
        legs: legs(1.0, 1.0),
        along: None,
        across: None,
    };
    assert!(matches!(
        run(&made.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}

#[test]
fn obtuse_toe_is_built_by_the_foot() {
    // 60°, legs 8 and 3: 3 < 8 cos 60°, so the planar crown's toe on the wall is obtuse and
    // the foot blend lays the bead (the pin's `planar_and_foot`): its flat section is still
    // the triangle of the two legs, and its edges carry the certified net's bound.
    let c = corner(FRAC_PI_3);
    let b = run(&c.body, joint(&c, legs(8.0, 3.0)), Crown::Flat).unwrap();
    assert!(b.section.is_none());
    assert_solid(&b.done.body);
    let area = 0.5 * 8.0 * 3.0 * fmath::sin(FRAC_PI_3);
    close(volume(&b.done.body), area * LENGTH, 1e-6);
    assert!(b.done.body.edges().any(|e| {
        e.accuracy()
            .is_some_and(|r| matches!(r.basis, Basis::Certified(_)))
    }));
}

#[test]
fn leg_below_the_resolution_is_refused() {
    let c = corner(FRAC_PI_2);
    assert!(matches!(
        run(&c.body, joint(&c, legs(1e-9, 5.0)), Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::BelowResolution { .. }))
    ));
}

#[test]
fn hostile_sizes_are_refused() {
    let c = corner(FRAC_PI_2);
    let refused = |legs: Legs, crown: Crown| {
        matches!(
            run(&c.body, joint(&c, legs), crown),
            Err(BeadError::Refused(
                BeadRefusal::Size { .. } | BeadRefusal::Crown { .. }
            ))
        )
    };
    assert!(refused(legs(f64::NAN, 5.0), Crown::Flat));
    assert!(refused(legs(f64::INFINITY, 5.0), Crown::Flat));
    assert!(refused(legs(5.0, 5.0), Crown::Convex(mm(f64::NAN))));
    assert!(refused(legs(5.0, 5.0), Crown::Concave(mm(0.0))));
    for angle in [0.0, FRAC_PI_2, -1.0, f64::NAN] {
        let l = Legs::DistanceAngle {
            distance: mm(5.0),
            angle,
        };
        assert!(refused(l, Crown::Flat), "{angle}");
    }
}

/// SolidCraft's `kernel-solidcore/src/foot_blend.rs::a_chord_foot_blend_in_a_corner_is_the_prism_under_its_chord`
/// (row `PF3018` batch B5): a 2 mm wall standing on a 20 x 10 x 2 plate as one body (here the
/// L prism, the same solid as SolidCraft's union), 3 mm legs and no sagitta along the inside
/// corner make the prism under the chord, half of 3 x 3 over the 10 mm corner, 45 mm³; a leg
/// of zero is refused.
#[test]
fn a_chord_foot_blend_in_a_corner_is_the_prism_under_its_chord() {
    let outer = vec![
        line(p(0.0, 0.0), p(20.0, 0.0)),
        line(p(20.0, 0.0), p(20.0, 2.0)),
        line(p(20.0, 2.0), p(2.0, 2.0)),
        line(p(2.0, 2.0), p(2.0, 12.0)),
        line(p(2.0, 12.0), p(0.0, 12.0)),
        line(p(0.0, 12.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let ell = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let joint = |l: Legs| Joint {
        edge: edge_at(&ell, 2.0, 2.0),
        legs: l,
        along: None,
        across: None,
    };
    let b = run(&ell, joint(legs(3.0, 3.0)), Crown::Flat).unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 45.0, 1e-9);
    assert!(matches!(
        run(&ell, joint(legs(0.0, 3.0)), Crown::Flat),
        Err(BeadError::Refused(_))
    ));
}

#[test]
fn along_off_the_edge_is_refused() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        along: Some(c.other),
        across: None,
        ..joint(&c, legs(5.0, 5.0))
    };
    assert!(matches!(
        run(&c.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::AlongNotOnEdge { .. }))
    ));
}

/// The rod's radius, and the legs along the plate (outward) and up the rod.
const ROD: f64 = 10.0;
const ON_PLATE: f64 = 3.0;
const UP_ROD: f64 = 4.0;

/// A rod of radius [`ROD`] about the z axis standing in a 60 square plate whose top is
/// z = 0, and the joint between them, the circle of radius [`ROD`] at z = 0.
fn rod_on_plate() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let rod = {
        let arc = |a: Point2, b: Point2| Segment::Arc {
            centre: p(0.0, 0.0),
            start: a,
            end: b,
            sense: Sense::Forward,
        };
        let outer = vec![
            arc(p(ROD, 0.0), p(-ROD, 0.0)),
            arc(p(-ROD, 0.0), p(ROD, 0.0)),
        ];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(-5.0), mm(20.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    on_plate(&rod)
}

/// A ball of radius [`ROD`] about the origin half sunk in the plate: the joint is its
/// equator and the ball rises [`ROD`] above the plate.
fn ball_on_plate() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let ball = scx_make::sphere(&Frame::WORLD, mm(ROD), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    on_plate(&ball)
}

/// `body` joined to a 60 square plate whose top is z = 0, the joint between them the
/// circle of radius [`ROD`] about the z axis at z = 0, and the plate's top.
fn on_plate(body: &Brep) -> (Brep, EdgeId, FaceId) {
    let body = plate_with(body);
    let (joint, plate_top) = joint_at(&body, ROD);
    (body, joint, plate_top)
}

/// `body` joined to a 60 square plate 10 thick whose top is z = 0.
fn plate_with(body: &Brep) -> Brep {
    let doc = Document::default();
    let plate = {
        let r = [
            p(-30.0, -30.0),
            p(30.0, -30.0),
            p(30.0, 30.0),
            p(-30.0, 30.0),
        ];
        let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(-10.0), Length::ZERO),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean_with(
        &plate,
        body,
        scx_boolean::BooleanOp::Union,
        scx_brep::op::MergeFaces::AcrossOperandEdges,
        &mut cx,
    )
    .unwrap()
    .body
}

/// The circle of radius `radius` about the z axis at z = 0 on `body`, and the plate's top
/// along it.
fn joint_at(body: &Brep, radius: f64) -> (EdgeId, FaceId) {
    let joint = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| q.z.abs() < 1e-9 && (fmath::hypot(q.x, q.y) - radius).abs() < 1e-6)
        })
        .unwrap_or_else(|| panic!("no joint of radius {radius}"));
    let plate_top = joint
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (joint.id(), plate_top)
}

/// The pin's `a_convex_bead_under_a_face_beyond_its_toe_is_refused`, scaled to the rod of
/// radius 10: a hook stands on the plate 8 beyond the rod and reaches back over the plate's
/// toe of legs 4, to 3 from the rod and 2.2 above the plate, above the chord there and below
/// the arc of a sagitta of 1, which would cut it. The convex bead is not built, naming a
/// face that is not one of its supports; the flat bead, under the chord, builds.
#[test]
fn a_convex_bead_under_a_face_beyond_its_toe_is_refused() {
    let doc = Document::default();
    let block = |o: [f64; 3], s: [f64; 3]| {
        let r = [
            p(o[0], o[1]),
            p(o[0] + s[0], o[1]),
            p(o[0] + s[0], o[1] + s[1]),
            p(o[0], o[1] + s[1]),
        ];
        let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(o[2]), mm(o[2] + s[2])),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let (mut part, _, _) = rod_on_plate();
    // the hook: a post sunk in the plate, and on it a lip back towards the rod
    for (o, s) in [
        ([ROD + 8.0, -8.0, -1.0], [3.0, 16.0, 3.3]),
        ([ROD + 3.0, -10.0, 2.2], [9.0, 20.0, 2.0]),
    ] {
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        part = scx_boolean::boolean(&part, &block(o, s), scx_boolean::BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
    }
    let (edge, plate) = joint_at(&part, ROD);
    let joint = rod_joint(edge, plate, legs(4.0, 4.0));
    let err = run(&part, joint, Crown::Convex(mm(1.0))).unwrap_err();
    let BeadError::Unsupported(BeadUnsupported::FaceBeyondToe { face, .. }) = err else {
        panic!("{err:?}")
    };
    let supports: Vec<FaceId> = part
        .edge(edge)
        .unwrap()
        .uses()
        .map(|u| u.face().id())
        .collect();
    assert!(!supports.contains(&face), "{face:?}");
    let flat = run(&part, joint, Crown::Flat).unwrap();
    assert_solid(&flat.done.body);
}

fn rod_joint(edge: EdgeId, plate: FaceId, legs: Legs) -> Joint {
    Joint {
        edge,
        legs,
        along: Some(plate),
        across: None,
    }
}

/// The section in the (r, z) half plane: the triangle on the plate's toe `(R + z1, 0)`, the
/// rod's toe `(R, z2)` and the joint `(R, 0)`, with the crown's circular segment over the
/// chord added (convex) or taken away (concave). Pappus: the volume is the area times the
/// turn of its centroid, `2π r̄ A`.
fn turned_volume(sagitta: f64) -> f64 {
    let (z1, z2) = (ON_PLATE, UP_ROD);
    let triangle = 0.5 * z1 * z2;
    let mut moment = triangle * (ROD + z1 / 3.0);
    if sagitta != 0.0 {
        let h = sagitta.abs();
        let chord = fmath::hypot(z1, z2);
        let (r, turn) = arc(chord, h);
        let segment = 0.5 * r * r * (turn - fmath::sin(turn));
        // the segment's centroid lies from the chord's middle along the chord's normal
        // away from the joint, at `d - (r - h)`, `d` its distance from the arc's centre
        let d =
            4.0 * r * fmath::powi(fmath::sin(0.5 * turn), 3) / (3.0 * (turn - fmath::sin(turn)));
        let off = d - (r - h);
        // the unit normal away from the joint in (r, z): along (z2, z1) / chord
        let mid_r = ROD + 0.5 * z1;
        let sign = sagitta.signum();
        moment += sign * segment * (mid_r + sign * off * z2 / chord);
    }
    2.0 * PI * moment
}

#[test]
fn rod_bead_is_the_section_turned_about_the_axis() {
    let (body, edge, plate) = rod_on_plate();
    for crown in [Crown::Flat, Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown).unwrap();
        assert_solid(&b.done.body);
        let sagitta = match crown {
            Crown::Flat => 0.0,
            Crown::Convex(h) => h.mm(),
            Crown::Concave(h) => -h.mm(),
            Crown::Halves(_) => unreachable!("one crown"),
        };
        // the net holds to 0.01 mm at samples; its volume is within 2e-4 here
        close(volume(&b.done.body), turned_volume(sagitta), 5e-4);
        assert_eq!(b.faces.crowns.len(), 4, "a ring in four segments");
        assert_eq!(b.faces.sides[0].len(), 4);
        assert!(b.faces.ends.is_empty());
        assert!(b.section.is_none());
        for &f in &b.faces.sides[0] {
            assert!(matches!(
                b.done.body.face(f).unwrap().surface(),
                Surface::Plane(_)
            ));
        }
        for &f in &b.faces.sides[1] {
            assert!(matches!(
                b.done.body.face(f).unwrap().surface(),
                Surface::Cylinder(_)
            ));
        }
        assert!(b.done.report.work > 0);
    }
}

/// SolidCraft's `weld_build::tests::a_fillet_round_a_stud_away_from_the_origin_builds_from_its_record`:
/// the bead round a rod standing on its plate builds with the part laid out 850 from the origin
/// as it does there, flat, convex and concave: the same section turned about the rod's axis.
#[test]
fn a_rod_bead_far_from_the_origin_is_the_one_at_the_origin() {
    let (body, edge, plate) = rod_on_plate();
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(&Affine::translation(Vec3::new(650.0, -550.0, 0.0)), &doc)
        .unwrap();
    let far = d.finish(&doc).unwrap().0;
    for (crown, sagitta) in [
        (Crown::Flat, 0.0),
        (Crown::Convex(mm(0.5)), 0.5),
        (Crown::Concave(mm(0.5)), -0.5),
    ] {
        let j = || rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let [here, there] = [&body, &far].map(|b| run(b, j(), crown).unwrap().done.body);
        assert_solid(&there);
        // the net holds to 0.01 mm at samples; its volume is within 2e-4 here
        close(volume(&there), turned_volume(sagitta), 5e-4);
        close(volume(&there), volume(&here), 1e-4);
    }
}

/// A bead on a curved joint keeps its faces' exact surfaces when the body is moved and when
/// it is written and read back: the pin keeps each foot blend face's definition to rebuild,
/// recertify and transform it (`FootBlendDefinition`); here the record and the move carry
/// the surfaces themselves. Moved by a turn and a shift, and read back, the bead stays a
/// solid of the same faces and volume, and reads back to the same bytes.
#[test]
fn a_rod_bead_moved_or_read_back_keeps_its_faces() {
    let (body, edge, plate) = rod_on_plate();
    let doc = Document::default();
    for crown in [Crown::Flat, Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown).unwrap().done.body;
        let v = volume(&b);
        let kinds = |x: &Brep| {
            let mut k: Vec<String> = x
                .faces()
                .map(|f| {
                    let d = format!("{:?}", f.surface());
                    d.split(['(', ' ', '{']).next().unwrap_or("").to_string()
                })
                .collect();
            k.sort();
            k
        };
        let turn = Affine::translation(Vec3::new(4.0, -7.0, 2.5))
            * Affine::rotation(Point3::new(1.0, 2.0, -3.0), Vec3::new(0.3, -1.0, 0.8), 0.91)
                .unwrap();
        let mut d = b.edit();
        d.transform(&turn, &doc).unwrap();
        let moved = d.finish(&doc).unwrap().0;
        assert_solid(&moved);
        assert_eq!(kinds(&moved), kinds(&b), "{crown:?}: moved");
        close(volume(&moved), v, 1e-9);
        let bytes = scx_record::encode(&b).unwrap();
        let back = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
        assert_solid(&back);
        assert_eq!(kinds(&back), kinds(&b), "{crown:?}: read back");
        close(volume(&back), v, 1e-12);
        assert!(
            scx_record::encode(&back).unwrap() == bytes,
            "{crown:?}: the bytes read back differ"
        );
    }
}

#[test]
fn rod_bead_sagitta_past_its_bound_names_the_fit() {
    let (body, edge, plate) = rod_on_plate();
    // the chord (-3, 4) in (r, z): the toe angles atan(4/3) on the plate and atan(3/4) on
    // the rod, both bounds (c / 2) tan(atan(3/4) / 2) = 2.5 / 3; the fit is the lower end
    // enclosed over the joint (the pin's `bound_over`), below the bound and within 2e-4 of
    // it (the pin's share, 1e-4, where no limit runs out: the concave bound reaches the
    // parts' limit 1.5e-4 below), and a bead at it builds
    let bound = 2.5 / 3.0;
    for crown in [Crown::Convex as fn(Length) -> Crown, Crown::Concave] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let err = run(&body, j, crown(mm(bound + 0.01))).unwrap_err();
        let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
            panic!("{err:?}")
        };
        close(asked.mm(), bound + 0.01, 1e-15);
        assert!(fit.mm() < bound, "{}", fit.mm());
        close(fit.mm(), bound, 2e-4);
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown(fit)).unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
        assert_solid(&b.done.body);
    }
}

/// Pin `a_leg_past_the_end_of_a_rod_is_refused_with_the_leg_that_fits` and
/// `a_toe_past_its_face_is_refused_with_the_leg_that_fits`: a leg past the face's end names
/// the largest leg that keeps its toe on the face, and that leg builds. The rod stands 20
/// above the plate and the plate reaches 20 past the rod's side along its axes.
#[test]
fn rod_leg_past_its_face_names_the_leg_that_fits() {
    let (body, edge, plate) = rod_on_plate();
    for (d, i) in [([ON_PLATE, 25.0], 1), ([25.0, UP_ROD], 0)] {
        let err = run(&body, rod_joint(edge, plate, legs(d[0], d[1])), Crown::Flat).unwrap_err();
        let BeadError::Refused(refusal) = &err else {
            panic!("{err:?}")
        };
        let fit = refusal
            .largest_leg(mm(0.0))
            .unwrap_or_else(|| panic!("{err:?}"));
        assert!(fit.mm() <= 20.0 && fit.mm() > 19.9, "{err:?}");
        let mut d = d;
        d[i] = fit.mm();
        let bead = run(&body, rod_joint(edge, plate, legs(d[0], d[1])), Crown::Flat)
            .unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
        assert_solid(&bead.done.body);
    }
}

/// Pin #23874: a leg up a ball past its reach finds no toe, and the refusal names the
/// largest leg with a toe found, its feet proved and the bead's flat face clear of the ball:
/// there the face is the tangent at the toe, `ROD / cos t` from the axis at the plate, `t` the
/// ball's turn to the toe. (The pin at d917cbe37f names 13.94, at which
/// its feet are not proved and the face would pass through the ball.) A bead at the leg named builds.
#[test]
fn ball_leg_past_its_reach_names_the_leg_that_fits() {
    let (body, edge, plate) = ball_on_plate();
    let err = run(
        &body,
        rod_joint(edge, plate, legs(ON_PLATE, 25.0)),
        Crown::Flat,
    )
    .unwrap_err();
    let BeadError::Refused(refusal @ BeadRefusal::NoToe { .. }) = &err else {
        panic!("{err:?}")
    };
    let fit = refusal
        .largest_leg(mm(0.0))
        .unwrap_or_else(|| panic!("{err:?}"));
    let touches = 2.0 * ROD * fmath::sin(0.5 * fmath::acos(ROD / (ROD + ON_PLATE)));
    assert!(
        fit.mm() < touches && fit.mm() > touches * (1.0 - 1e-4),
        "{err:?} {touches}"
    );
    let bead = run(
        &body,
        rod_joint(edge, plate, legs(ON_PLATE, fit.mm())),
        Crown::Flat,
    )
    .unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
    assert_solid(&bead.done.body);
}

/// A leg up a ball whose top is cut flat, past its cap's rim (#23874): the toe stays off the
/// pole (a ball's toe at its pole is `NotCertified`), so the refusal is `ToeOffFace` naming
/// the room, the leg that reaches the rim. The ball of radius [`ROD`] is cut at height
/// `H = 3` above its equator, and the rim's nearest point to the root `(R, 0, 0)` is in the
/// meridian plane at `(sqrt(R^2 - H^2), 0, H)`: the room is its distance,
/// `sqrt((R - sqrt(R^2 - H^2))^2 + H^2) = 3.0352`. A leg of 8 is refused with that room; a
/// bead at the room builds, and just past it is refused with the same room.
#[test]
fn a_leg_up_a_capped_ball_past_its_rim_names_the_room() {
    let doc = Document::default();
    let ball = scx_make::sphere(&Frame::WORLD, mm(ROD), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let h = 3.0;
    let cutter = scx_make::cylinder(
        &Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap(),
        mm(2.0 * ROD),
        mm(ROD),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let capped = scx_boolean::boolean(&ball, &cutter, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let body = plate_with(&capped);
    let (edge, plate) = joint_at(&body, ROD);
    let want = fmath::hypot(ROD - (ROD * ROD - h * h).sqrt(), h);
    let room_of = |leg: f64| {
        let err = run(
            &body,
            rod_joint(edge, plate, legs(ON_PLATE, leg)),
            Crown::Flat,
        )
        .unwrap_err();
        let BeadError::Refused(BeadRefusal::ToeOffFace { room, .. }) = err else {
            panic!("leg {leg}: {err:?}")
        };
        room.mm()
    };
    let room = room_of(8.0);
    assert!((room - want).abs() <= 1e-5, "room {room}, rim at {want}");
    let bead = run(
        &body,
        rod_joint(edge, plate, legs(ON_PLATE, room)),
        Crown::Flat,
    )
    .unwrap_or_else(|e| panic!("at the room {room}: {e:?}"));
    assert_solid(&bead.done.body);
    assert!(volume(&bead.done.body) > 0.0);
    assert!((room_of(room + 0.1) - room).abs() <= 1e-5);
}

#[test]
fn rod_bead_takes_two_distances() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(
        edge,
        plate,
        Legs::DistanceAngle {
            distance: mm(ON_PLATE),
            angle: FRAC_PI_6,
        },
    );
    assert!(matches!(
        run(&body, j, Crown::Flat),
        Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint { .. }))
    ));
    // a leg past the rod's top: no toe there
    let j = rod_joint(edge, plate, legs(ON_PLATE, 25.0));
    let err = run(&body, j, Crown::Flat).unwrap_err();
    assert!(
        matches!(
            err,
            BeadError::Refused(BeadRefusal::NoToe { .. } | BeadRefusal::ToeOffFace { .. })
        ),
        "{err:?}"
    );
}

// ---- FB-c: spans and shaped ends -------------------------------------------------------

/// The square corner's bead with legs 5 along `spans`, each end `ends`.
fn along(crown: Crown, spans: &[(f64, f64)], ends: [BeadEnd; 2]) -> Result<Bead, BeadError> {
    let c = corner(FRAC_PI_2);
    let run = BeadRun::new(spans, ends)?;
    run_along(&c.body, joint(&c, legs(5.0, 5.0)), crown, &run)
}

/// The area of a circular segment of sagitta `h` over the square corner's chord, `sqrt(50)`.
fn segment_area(h: f64) -> f64 {
    let (r, turn) = arc(f64::sqrt(50.0), h);
    0.5 * r * r * (turn - fmath::sin(turn))
}

#[test]
fn a_run_refuses_bad_spans() {
    let refusal = |spans: &[(f64, f64)]| match BeadRun::new(spans, [BeadEnd::Square; 2]) {
        Err(BeadError::Refused(r)) => r,
        other => panic!("{other:?}"),
    };
    assert_eq!(refusal(&[]), BeadRefusal::NoSpan);
    for (from, to) in [
        (0.5, 0.5),
        (0.6, 0.5),
        (-0.1, 0.5),
        (0.5, 1.1),
        (f64::NAN, 1.0),
    ] {
        assert!(matches!(refusal(&[(from, to)]), BeadRefusal::Span { .. }));
    }
    assert_eq!(
        refusal(&[(0.0, 0.5), (0.4, 0.8)]),
        BeadRefusal::SpansOverlap { at: 1 }
    );
    // spans that meet are one
    let run = BeadRun::new(
        &[(0.0, 0.25), (0.25, 0.5), (0.75, 1.0)],
        [BeadEnd::Taper; 2],
    )
    .unwrap();
    assert_eq!(run.spans().len(), 2);
    assert_eq!((run.spans()[0].from(), run.spans()[0].to()), (0.0, 0.5));
    assert!(BeadRun::whole().is_whole());
    assert!(
        !BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Taper; 2])
            .unwrap()
            .is_whole()
    );
}

#[test]
fn square_spans_are_the_prism_over_their_lengths() {
    let b = along(
        Crown::Flat,
        &[(0.0, 0.2), (0.3, 0.5), (0.9, 1.0)],
        [BeadEnd::Square; 2],
    )
    .unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 12.5 * LENGTH * 0.5, 1e-9);
    assert_eq!(b.faces.ends.len(), 6);
    assert_eq!(b.faces.crowns.len(), 3);
}

#[test]
fn tapered_ends_take_a_third_of_their_zone() {
    // over a zone of the bead's height H the section is the whole one shrunk by s / H, its
    // area by (s / H)^2: each zone holds A H / 3, so the span (0.1, 0.6) holds A (15 - 4H / 3)
    let half = f64::sqrt(50.0) / 2.0;
    for (crown, area, height) in [
        (Crown::Flat, 12.5, half),
        (Crown::Convex(mm(1.0)), 12.5 + segment_area(1.0), half + 1.0),
        (Crown::Concave(mm(1.0)), 12.5 - segment_area(1.0), half),
    ] {
        let b = along(crown, &[(0.1, 0.6)], [BeadEnd::Taper; 2]).unwrap();
        assert_solid(&b.done.body);
        close(
            volume(&b.done.body),
            area * (15.0 - 4.0 * height / 3.0),
            1e-5,
        );
        assert!(b.faces.ends.is_empty(), "no caps at shaped ends");
    }
}

#[test]
fn rounded_ends_take_two_thirds_of_their_zone() {
    // over a zone of the reach R = 5 the legs shrink as sqrt(x (2 - x)), x = s / R, the area
    // as x (2 - x): each zone holds 2 A R / 3, so the span (0.1, 0.6) holds A (15 - 2R / 3)
    let b = along(Crown::Flat, &[(0.1, 0.6)], [BeadEnd::Round; 2]).unwrap();
    assert_solid(&b.done.body);
    // the zones' nets hold to 0.01 mm at samples (FootRamp, sampled): the volume misses by
    // 0.027 mm^3, 1.9e-4 of this short bead (the pin's miss on its longer one is as large)
    close(volume(&b.done.body), 12.5 * (15.0 - 10.0 / 3.0), 3e-4);
}

/// A rounded end's toes follow a round of the bead's reach (#18495, the pin's
/// `a_rounded_end_shrinks_the_section_to_the_tip_in_a_round`): on the square corner (legs 5,
/// the reach R = 5), each toe on the floor at its distance `d` from the edge, `b` back from
/// where its zone's full section stands, keeps `d^2 + b^2 = R^2`. The span (0.1, 0.6) of the
/// 30 long edge runs z 3 to 18, so the zones are z 3 to 8 and 13 to 18. Checked at 41 points
/// of each toe edge on the floor within a zone, to twice the zones' fit (0.01 mm, sampled).
#[test]
fn a_rounded_end_s_toes_follow_a_round_of_its_reach() {
    let reach = 5.0;
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let b = along(crown, &[(0.1, 0.6)], [BeadEnd::Round; 2]).unwrap();
        assert_solid(&b.done.body);
        let mut checked = 0;
        for e in b.done.body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 40.0);
            // a toe on the floor y = 0: not the root edge x = 0, nor a seam across at one z
            let (a, b) = (at(0), at(40));
            if !(0..=40).all(|i| at(i).y.abs() < 1e-6)
                || (0..=40).all(|i| at(i).x < 1e-6)
                || (a.z - b.z).abs() < 1e-6
            {
                continue;
            }
            for i in 0..=40 {
                let q = at(i);
                let back = if q.z > 3.0 && q.z < 8.0 {
                    8.0 - q.z
                } else if q.z > 13.0 && q.z < 18.0 {
                    q.z - 13.0
                } else {
                    continue;
                };
                checked += 1;
                let off = (q.x * q.x + back * back).sqrt() - reach;
                assert!(
                    off.abs() <= 2.0 * 0.01,
                    "{crown:?}: toe {q:?} is {off} off the round"
                );
            }
        }
        assert!(checked > 20, "{crown:?}: {checked} toe points in the zones");
    }
}

#[test]
fn mixed_ends_cap_only_the_square_one() {
    let b = along(
        Crown::Flat,
        &[(0.1, 0.6)],
        [BeadEnd::Square, BeadEnd::Taper],
    )
    .unwrap();
    assert_solid(&b.done.body);
    let half = f64::sqrt(50.0) / 2.0;
    close(volume(&b.done.body), 12.5 * (15.0 - 2.0 * half / 3.0), 1e-5);
    assert_eq!(b.faces.ends.len(), 1);
}

#[test]
fn a_span_shorter_than_its_ends_is_refused() {
    let err = along(Crown::Flat, &[(0.5, 0.52)], [BeadEnd::Taper; 2]).unwrap_err();
    let BeadError::Refused(BeadRefusal::SpanShort { length, needs }) = err else {
        panic!("{err:?}")
    };
    close(length.mm(), 0.6, 1e-9);
    close(needs.mm(), f64::sqrt(50.0), 1e-9);
}

#[test]
fn a_sagitta_too_high_for_the_span_names_the_fit() {
    // the convex bound is (c / 2) tan(67.5°) = 8.54; at 9 the zones (each about the section's
    // height, 3.54 + 9) outrun the span (0.4, 0.55), 4.5 long
    let half = f64::sqrt(50.0) / 2.0;
    let bound = half * fmath::tan(3.0 * PI / 8.0);
    let err = along(Crown::Convex(mm(9.0)), &[(0.4, 0.55)], [BeadEnd::Taper; 2]).unwrap_err();
    assert!(
        matches!(err, BeadError::Refused(BeadRefusal::SpanShort { .. })),
        "{err:?}"
    );
    // over (0.05, 0.95) the ends fit: the sagitta past the bound names a fit that builds
    let spans = [(0.05, 0.95)];
    let err = along(Crown::Convex(mm(9.0)), &spans, [BeadEnd::Taper; 2]).unwrap_err();
    let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
        panic!("{err:?}")
    };
    close(asked.mm(), 9.0, 1e-15);
    assert!(fit.mm() <= bound + 1e-9, "{fit:?}");
    let b = along(Crown::Convex(fit), &spans, [BeadEnd::Taper; 2]).unwrap();
    assert_solid(&b.done.body);
}

#[test]
fn rod_spans_across_the_seam_are_one_piece() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
    let run = BeadRun::new(&[(0.0, 0.3), (0.7, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let b = run_along(&body, j, Crown::Flat, &run).unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 0.6 * turned_volume(0.0), 5e-4);
    assert_eq!(b.faces.ends.len(), 2, "one piece, capped at its two ends");
}

#[test]
fn rod_shaped_spans_take_less_than_square() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
    let square = 0.4 * turned_volume(0.0);
    for ends in [[BeadEnd::Taper; 2], [BeadEnd::Round; 2]] {
        let run = BeadRun::new(&[(0.2, 0.6)], ends).unwrap();
        let b = run_along(&body, j, Crown::Flat, &run).unwrap();
        assert_solid(&b.done.body);
        let v = volume(&b.done.body);
        assert!(v < square && v > 0.5 * square, "{v} vs {square}");
    }
}

/// TG12 (FB-c, `ramp_sagitta`): a convex bead on a curved joint with tapered ends. The ball
/// half sunk in the plate, legs 3 and 3: a station at share `f` of the zone has legs `3 f`
/// and sagitta `h f`, and its toes lean differently with `f` (the ball curves away under the
/// chord), so its own bound `(c / 2) tan(lean / 2)` over `f` falls from the whole section's
/// 1.0439 (`f = 1`) to the flat corner's limit `(sqrt 18 / 2) tan(pi / 8) = 0.8787` (`f -> 0`,
/// the plate against the ball's vertical tangent plane, toes 45 degrees). So `h = 0.95` is
/// under the whole section's bound, and a square-ended bead builds, but a tapered end's zone
/// has a station past its own: refused as `EndCutsFace` at that station's root, on the joint
/// (the circle of radius 10 at the plate's top). Under the limit, `h = 0.85`, the same
/// tapered bead builds.
#[test]
fn a_tapered_end_on_a_curved_joint_refuses_a_sagitta_past_its_stations_bound() {
    let (body, edge, plate) = ball_on_plate();
    let whole = 1.0438;
    let limit = f64::sqrt(18.0) / 2.0 * fmath::tan(PI / 8.0);
    assert!((limit - 0.8787).abs() < 1e-4, "{limit}");
    let sagitta = 0.95;
    assert!(limit < sagitta && sagitta < whole);
    let joint = || rod_joint(edge, plate, legs(3.0, 3.0));
    let square = BeadRun::new(&[(0.1, 0.9)], [BeadEnd::Square; 2]).unwrap();
    let b = run_along(&body, joint(), Crown::Convex(mm(sagitta)), &square)
        .unwrap_or_else(|e| panic!("square ends at {sagitta}: {e:?}"));
    assert_solid(&b.done.body);
    let tapered = BeadRun::new(&[(0.1, 0.9)], [BeadEnd::Taper; 2]).unwrap();
    let err = run_along(&body, joint(), Crown::Convex(mm(sagitta)), &tapered).unwrap_err();
    let BeadError::Refused(BeadRefusal::EndCutsFace { at }) = err else {
        panic!("{err:?}")
    };
    assert!(at.z.abs() < 1e-6, "{at:?}");
    close(fmath::hypot(at.x, at.y), ROD, 1e-6);
    let b = run_along(&body, joint(), Crown::Convex(mm(0.85)), &tapered)
        .unwrap_or_else(|e| panic!("tapered at 0.85: {e:?}"));
    assert_solid(&b.done.body);
}

/// TG13 (FB-c, `weigh_tips`): a rational (arc) crown tapered to its tips. On the square
/// corner (legs 5, chord `sqrt 50`) a convex arc of sagitta 1 turns `4 atan(2 h / c)` and a
/// two-piece rational quadratic holds it with weights `1, cos(turn / 4), 1, cos(turn / 4), 1`
/// (each half turns `turn / 2`). Every station's arc is the whole one scaled (legs and
/// sagitta by the same share), so every row of the zone's net, the tip's (the root five
/// times over, on the edge's own line, 3 from the start and 18 along it) included, carries
/// those weights: the tip's weights are the next row's, not the root's 1s, which would bend
/// the net's weights along the zone.
#[test]
fn a_rational_crown_tapered_to_its_tip_keeps_its_arc_weights_at_the_tip() {
    let b = along(Crown::Convex(mm(1.0)), &[(0.1, 0.6)], [BeadEnd::Taper; 2]).unwrap();
    assert_solid(&b.done.body);
    let turn = 4.0 * fmath::atan(2.0 * 1.0 / f64::sqrt(50.0));
    let w = fmath::cos(turn / 4.0);
    let want = [1.0, w, 1.0, w, 1.0];
    let mut tips = Vec::new();
    for &id in &b.faces.crowns {
        let Surface::Nurbs(net) = b.done.body.face(id).unwrap().surface() else {
            panic!("a crown that is not a net")
        };
        let weights = net.weights().expect("an arc crown is rational");
        assert_eq!(weights.ncols(), 5);
        for (i, row) in weights.rows().enumerate() {
            for (got, want) in row.iter().zip(want) {
                assert!((got - want).abs() < 1e-9, "row {i}: {row:?} against {want}");
            }
        }
        let points = net.points();
        for i in [0, points.nrows() - 1] {
            let row = points.row(i).unwrap();
            if row.iter().all(|q| {
                (q[0] - row[0][0]).abs() < 1e-9
                    && (q[1] - row[0][1]).abs() < 1e-9
                    && (q[2] - row[0][2]).abs() < 1e-9
            }) {
                tips.push(row[0]);
            }
        }
    }
    assert_eq!(tips.len(), 2, "a tip row at each end: {tips:?}");
    for q in tips {
        assert!(q[0].abs() < 1e-9 && q[1].abs() < 1e-9, "{q:?}");
        let along = q[2];
        assert!(
            (along - 3.0).abs() < 1e-9 || (along - 18.0).abs() < 1e-9,
            "{q:?}"
        );
    }
}

/// TG14, part a (FB-c, `Joint::plan` / `ends_fit`, mixed ends): a taper at the end alone holds one
/// zone, not two. On the square corner a convex sagitta of 9 (past the bound, 8.54) has the
/// zone of the section's height `sqrt(50) / 2 + 9`. Over (0, 0.6), 18 long, `[Taper; 2]`
/// needs two of them, 25.08, and is refused as `SpanShort`; `[Square, Taper]` needs one,
/// 12.54, so the sagitta is refused for its bound, the fit named is below the bound and a
/// bead at it builds with the same ends. With two tapers the bound's refusal is not the one
/// given: the fit's zones are checked first (a fit is named only where its retry builds), and
/// the refusal is `SpanShort` at the fit's own zones, `2 (sqrt(50) / 2 + fit)`, not the
/// asked sagitta's.
#[test]
fn a_square_start_and_a_taper_end_need_one_zone_for_the_fit() {
    let half = f64::sqrt(50.0) / 2.0;
    let bound = half * fmath::tan(3.0 * PI / 8.0);
    let spans = [(0.0, 0.6)];
    let err = along(Crown::Convex(mm(9.0)), &spans, [BeadEnd::Taper; 2]).unwrap_err();
    let BeadError::Refused(BeadRefusal::SpanShort { length, needs }) = err else {
        panic!("{err:?}")
    };
    close(length.mm(), 18.0, 1e-9);
    assert!(
        needs.mm() < 2.0 * (half + 9.0) && needs.mm() > 18.0,
        "{needs:?}"
    );
    close(needs.mm(), 2.0 * (half + bound), 1e-3);
    let ends = [BeadEnd::Square, BeadEnd::Taper];
    let err = along(Crown::Convex(mm(9.0)), &spans, ends).unwrap_err();
    let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
        panic!("{err:?}")
    };
    close(asked.mm(), 9.0, 1e-15);
    assert!(fit.mm() <= bound + 1e-9, "{fit:?}");
    let b = along(Crown::Convex(fit), &spans, ends).unwrap();
    assert_solid(&b.done.body);
    assert_eq!(b.faces.ends.len(), 1, "capped at the square end only");
}

/// TG14, part b (FB-c, `Joint::is_ring`): the whole of a closed joint is a ring, built with no ends:
/// a tapered whole run of the rod's joint (one span of (0, 1), not `BeadRun::whole`) is the
/// same bead as the square one, the section turned about the axis ([`turned_volume`]) with
/// no end faces and no zone. (The pin's `FootBlend` reads the same: `ring = closed && whole`,
/// no ends on a ring.)
#[test]
fn a_whole_rod_ring_with_shaped_ends_is_built_with_none() {
    let (body, edge, plate) = rod_on_plate();
    for ends in [
        [BeadEnd::Taper; 2],
        [BeadEnd::Round; 2],
        [BeadEnd::Square, BeadEnd::Taper],
    ] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let run = BeadRun::new(&[(0.0, 1.0)], ends).unwrap();
        let b = run_along(&body, j, Crown::Flat, &run).unwrap();
        assert_solid(&b.done.body);
        close(volume(&b.done.body), turned_volume(0.0), 5e-4);
        assert!(b.faces.ends.is_empty(), "{ends:?}: a ring has no ends");
    }
}

#[test]
fn a_tapered_end_s_toes_are_checked_under_its_leg_law() {
    // the floor cut back to x = 8 over the last 5 mm of the joint (z from 25): with square
    // ends the toe at leg 10 lies in the cut; tapered, the zone is the bead's height
    // 10 / sqrt(2) long and the toe at z is 10 (30 - z) / 7.07, below 7.08 in the cut
    let c = corner(FRAC_PI_2);
    let doc = Document::default();
    let r = [p(8.0, -12.0), p(45.0, -12.0), p(45.0, 1.0), p(8.0, 1.0)];
    let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let cut = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(25.0), mm(31.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&c.body, &cut, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let j = Joint {
        edge: edge_at(&body, 0.0, 0.0),
        legs: legs(10.0, 10.0),
        along: None,
        across: None,
    };
    let err = run(&body, j, Crown::Flat).unwrap_err();
    let BeadError::Refused(BeadRefusal::LegPastFace { room, .. }) = err else {
        panic!("{err:?}")
    };
    close(room.mm(), 8.0, 1e-9);
    let tapered = BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Taper; 2]).unwrap();
    let b = run_along(&body, j, Crown::Flat, &tapered).unwrap();
    assert_solid(&b.done.body);
}

/// `c.body` with every plane written as its NURBS image over the face's box (some
/// exporters write every plane so), each net's first point moved `off` along the plane's
/// normal (0: exactly flat), and, with `lines`, every edge written as a NURBS line of
/// degree 1 over an interval that is not its length, its pcurves fitted again.
fn as_flat_nurbs(c: &Corner, off: f64, lines: bool) -> Brep {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let doc = Document::default();
    let mut draft = c.body.clone().into_draft();
    for f in c.body.faces() {
        let Surface::Plane(pl) = f.surface() else {
            continue;
        };
        let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let n = pl.frame().z().as_vec();
        let mut net = image.points().clone();
        let first = &mut net.row_mut(0).unwrap()[0];
        *first = [
            first[0] + n.x * off,
            first[1] + n.y * off,
            first[2] + n.z * off,
        ];
        draft.face_mut(f.id()).unwrap().surface =
            Surface::Nurbs(Arc::new(image.with_points(net).unwrap()));
    }
    if lines {
        for g in c.body.edges() {
            let ends = [g.start().point(), g.end().point()].map(|p| [p.x, p.y, p.z]);
            let knots = KnotVector::new(1, vec![12.9, 12.9, 38.7, 38.7]).unwrap();
            let line = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
            draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
                interval: line.domain(),
                curve: Curve::Nurbs(Arc::new(line)),
            };
        }
        for f in c.body.faces() {
            draft
                .write_pcurves_fitting(
                    f.id(),
                    &doc,
                    scx_brep::op::Proofs::Prove,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
        }
    }
    draft.finish(&doc).unwrap().0
}

/// The pin's `flat_faces_written_as_b_splines_get_the_bead_of_their_plane` (`flat_plane`,
/// `straight`): faces written as NURBS images of their planes, bent at most half the
/// approximation tolerance off them, and with `lines` every edge a NURBS line too, get the
/// closed-form bead of the planes (its section, the plain corner's volume, the room of the
/// faces' NURBS trims). Bent 1.5 times that far (inside the zone, so the part stands), they
/// are not proved flat and the bead is the toes': flat, its net certified through their
/// proved paths (the pin refuses it, there as a curved joint, its toes off the rounding box
/// of their proof); convex, the arc's clearance is not proved (typed unsupported).
#[test]
fn flat_faces_written_as_nurbs_get_the_bead_of_their_plane() {
    let c = corner(FRAC_PI_2);
    let approx = Document::default().resolution().approx().mm();
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let plain = built(&c, legs(5.0, 5.0), crown);
        let want = volume(&plain.done.body);
        for (times, lines) in [(0.0, false), (0.5, false), (0.0, true), (0.5, true)] {
            let body = as_flat_nurbs(&c, times * approx, lines);
            let b = run(&body, joint(&c, legs(5.0, 5.0)), crown)
                .unwrap_or_else(|e| panic!("{times} {lines} {crown:?}: {e:?}"));
            assert_solid(&b.done.body);
            assert_eq!(b.section, plain.section, "{times} {lines} {crown:?}");
            close(volume(&b.done.body), want, 1e-9);
        }
        let body = as_flat_nurbs(&c, 1.5 * approx, false);
        let got = run(&body, joint(&c, legs(5.0, 5.0)), crown);
        match crown {
            // Flat: the toes' path is proved on the bent faces and the net certified
            // through it, a hair off the plain bead. The pin refuses: its toes miss the
            // rounding-wide box their feet are proved in, and it takes the faces' end
            // knots for knots the feet' series may not cross
            Crown::Flat => {
                let b = got.unwrap_or_else(|e| panic!("{e:?}"));
                assert_solid(&b.done.body);
                close(volume(&b.done.body), want, 1e-4);
                assert!(b.done.body.edges().any(|e| {
                    e.accuracy()
                        .is_some_and(|r| matches!(r.basis, Basis::Certified(_)))
                }));
            }
            // convex: the arc's clearance of a support that is no plane is not proved
            _ => assert!(
                matches!(
                    got,
                    Err(BeadError::Unsupported(BeadUnsupported::ArcOnSupport { .. }))
                ),
                "{crown:?}: {got:?}"
            ),
        }
        // The NURBS trims' room is the lines' own, in closed form.
        let body = as_flat_nurbs(&c, 0.0, true);
        let err = run(&body, joint(&c, legs(50.0, 5.0)), crown).unwrap_err();
        let BeadError::Refused(BeadRefusal::LegPastFace { face, room, .. }) = err else {
            panic!("{err:?}")
        };
        assert_eq!(face, c.floor);
        close(room.mm(), REACH, 1e-12);
    }
}

// ---- sheets (#24127) -------------------------------------------------------------------

/// `c`'s part with every face but `keep` taken away: a sheet of those two faces, turned over
/// with `turned` (the pin's `sheet`, `turn_over_sheet`).
fn sheet_of(c: &Corner, keep: [FaceId; 2], turned: bool) -> Brep {
    let doc = Document::default();
    let others: Vec<FaceId> = c
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    let mut body = scx_local::remove_faces(&c.body, &others, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    if turned {
        let mut d = body.edit();
        d.reverse_sheet(&doc).unwrap();
        body = d.finish(&doc).unwrap().0;
    }
    body
}

/// Whether every vertex of `b` lies where `side` holds it, within 1e-9.
fn all_vertices(b: &Brep, side: impl Fn(Point3) -> bool) -> bool {
    b.vertices().all(|v| side(v.point()))
}

/// The bead along `edge` of the sheet `body` with legs 5 between faces at a right angle,
/// flat and convex, with each face first or none named: built whole (the closed form) and
/// on half the edge (the toes along the joint), each the section's area along its length
/// and every vertex where `side` holds it.
fn sheet_beads(body: &Brep, edge: EdgeId, faces: [FaceId; 2], side: impl Fn(Point3) -> bool) {
    let half = BeadRun::new(&[(0.0, 0.5)], [BeadEnd::Square; 2]).unwrap();
    for along in [None, Some(faces[0]), Some(faces[1])] {
        for (crown, area) in [
            (Crown::Flat, 12.5),
            (Crown::Convex(mm(1.0)), 12.5 + segment_area(1.0)),
        ] {
            for (run, share) in [(BeadRun::whole(), 1.0), (half.clone(), 0.5)] {
                let what = format!("along {along:?}, {crown:?}, share {share}");
                let j = Joint {
                    edge,
                    legs: legs(5.0, 5.0),
                    along,
                    across: None,
                };
                let b = run_along(body, j, crown, &run).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_solid(&b.done.body);
                let got = volume(&b.done.body);
                let want = area * LENGTH * share;
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{what}: {got} against {want}"
                );
                assert!(all_vertices(&b.done.body, &side), "{what}: off its corner");
            }
        }
    }
}

/// An L of two sheet faces, the corner's floor and wall: the bead lies in its right angle
/// (x, y > 0) with either face first or none named, as made and turned over, flat and
/// convex, exact. Before the pin read the face toward the other, one order was refused as
/// an outside corner. The pin's
/// `a_bead_on_an_l_of_sheets_builds_in_its_corner_with_either_face_first`.
#[test]
fn a_bead_on_an_l_of_sheets_builds_in_its_corner_with_either_face_first() {
    let c = corner(FRAC_PI_2);
    for turned in [false, true] {
        let body = sheet_of(&c, [c.floor, c.wall], turned);
        sheet_beads(&body, c.edge, [c.floor, c.wall], |q| {
            q.x >= -1e-9 && q.y >= -1e-9
        });
    }
}

/// The corner's outside edge on a sheet of its two faces (the floor and the face down from
/// its end): on the part the edge is outside, but a sheet's faces have the void on both
/// sides, so the bead lies in their right angle, where the part's material was
/// (x < `REACH`, y < 0).
#[test]
fn a_sheet_s_bead_lies_in_the_angle_under_180_degrees() {
    let c = corner(FRAC_PI_2);
    for turned in [false, true] {
        let body = sheet_of(&c, [c.floor, c.other], turned);
        sheet_beads(&body, c.outside, [c.floor, c.other], |q| {
            q.x <= REACH + 1e-9 && q.y <= 1e-9
        });
    }
}

/// Two sheet faces meeting flat (a straight corner): refused as not an inside corner.
#[test]
fn a_flat_sheet_joint_is_refused() {
    let c = corner(PI - 1e-12);
    let body = sheet_of(&c, [c.floor, c.wall], false);
    let j = Joint {
        edge: c.edge,
        legs: legs(5.0, 5.0),
        along: None,
        across: None,
    };
    assert!(matches!(
        run(&body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}

// ---- beads on a ball, a cone and a torus (pin parity) ----------------------------------

/// The legs of the beads on a ball, a cone and a torus.
const LEG: f64 = 2.0;

/// The frame at `(0, 0, z)` with the world's axes.
fn up_at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A cone standing in the plate: radius 12 at z = -5 to 4 at z = 15, so the joint is the
/// circle of radius 10 at z = 0, and the cone's line from the joint runs up at
/// `(-8, 20)` in the (r, z) half plane.
fn cone_on_plate() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let cone = scx_make::cone(
        &up_at(-5.0),
        [mm(12.0), mm(4.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = plate_with(&cone);
    let (joint, top) = joint_at(&body, ROD);
    (body, joint, top)
}

/// The bead of legs [`LEG`] on the joint of radius [`ROD`], its section in the (r, z) half
/// plane turned about the axis (Pappus, `2π r̄ A`): the triangle on the joint `(R, 0)`, the
/// plate's toe `(R + L, 0)` and the support's toe `toe`, less the support's own bulge into
/// it (`bulge`: its area and the r of its centroid), with the crown's circular segment over
/// the chord added (convex, `sagitta > 0`) or taken away.
fn bead_turned(toe: (f64, f64), bulge: (f64, f64), sagitta: f64) -> f64 {
    let (o, q) = ((ROD, 0.0), (ROD + LEG, 0.0));
    let triangle = 0.5 * ((q.0 - o.0) * (toe.1 - o.1) - (toe.0 - o.0) * (q.1 - o.1)).abs();
    let mut moment = triangle * (o.0 + q.0 + toe.0) / 3.0 - bulge.0 * bulge.1;
    if sagitta != 0.0 {
        let h = sagitta.abs();
        let (dr, dz) = (toe.0 - q.0, toe.1 - q.1);
        let chord = fmath::hypot(dr, dz);
        let (r, turn) = arc(chord, h);
        let segment = 0.5 * r * r * (turn - fmath::sin(turn));
        let d =
            4.0 * r * fmath::powi(fmath::sin(0.5 * turn), 3) / (3.0 * (turn - fmath::sin(turn)));
        // the chord's normal away from the joint, and the segment's centroid along it
        let (nr, nz) = (dz / chord, -dr / chord);
        let mid = (0.5 * (q.0 + toe.0), 0.5 * (q.1 + toe.1));
        let away = if nr * (mid.0 - o.0) + nz * (mid.1 - o.1) < 0.0 {
            -nr
        } else {
            nr
        };
        let sign = sagitta.signum();
        moment += sign * segment * (mid.0 + sign * (d - (r - h)) * away);
    }
    2.0 * PI * moment
}

/// Pin parity on a ball and a cone (#15129's beads on the outside of a sphere and a cone,
/// probed on the pin with the same bodies): a ball of radius 10 half sunk in the plate and
/// the cone of [`cone_on_plate`], legs 2. Each bead is the section turned about the axis,
/// against Pappus to 5e-4 (the net holds to 0.01 mm), and against the pin's volume to 1e-4.
/// The concave bead on the ball is past its bound: both refuse it, naming a fit at or below
/// the bound in closed form, `(c/2) tan(β/2)` at the ball's toe (0.4875388).
#[test]
fn beads_on_a_ball_and_a_cone_are_their_sections_turned() {
    // the ball's toe at chord LEG up its meridian, and the ball's segment under that chord
    let t = 2.0 * fmath::asin(0.5 * LEG / ROD);
    let ball_toe = (ROD * fmath::cos(t), ROD * fmath::sin(t));
    let d = 4.0 * ROD * fmath::powi(fmath::sin(0.5 * t), 3) / (3.0 * (t - fmath::sin(t)));
    let ball_bulge = (
        0.5 * ROD * ROD * (t - fmath::sin(t)),
        d * fmath::cos(0.5 * t),
    );
    // the cone's toe LEG up its line, which has no bulge
    let run_len = fmath::hypot(8.0, 20.0);
    let cone_toe = (ROD - LEG * 8.0 / run_len, LEG * 20.0 / run_len);
    let ball = ball_on_plate();
    let cases = [
        (
            "ball",
            &ball,
            ball_toe,
            ball_bulge,
            0.0,
            Some(128.366436459127016),
        ),
        (
            "ball",
            &ball,
            ball_toe,
            ball_bulge,
            0.5,
            Some(198.464583481425478),
        ),
        ("ball", &ball, ball_toe, ball_bulge, -0.5, None),
    ];
    let cone = cone_on_plate();
    let cone_cases = [
        (
            "cone",
            &cone,
            cone_toe,
            (0.0, 0.0),
            0.0,
            Some(121.565383652893999),
        ),
        (
            "cone",
            &cone,
            cone_toe,
            (0.0, 0.0),
            0.5,
            Some(197.423100244723884),
        ),
        (
            "cone",
            &cone,
            cone_toe,
            (0.0, 0.0),
            -0.5,
            Some(47.303262323473106),
        ),
    ];
    for (what, (body, edge, top), toe, bulge, h, pin) in cases.into_iter().chain(cone_cases) {
        let crown = match h {
            0.0 => Crown::Flat,
            h if h > 0.0 => Crown::Convex(mm(h)),
            h => Crown::Concave(mm(-h)),
        };
        let got = run(body, rod_joint(*edge, *top, legs(LEG, LEG)), crown);
        let Some(pin) = pin else {
            let Err(BeadError::Refused(BeadRefusal::BeadCutsFace { fit, .. })) = &got else {
                panic!("{what} {h}: {got:?}");
            };
            assert!(
                fit.mm() > 0.4874 && fit.mm() <= 0.487_538_83,
                "{what} {h}: {fit:?}"
            );
            continue;
        };
        let b = got.unwrap_or_else(|e| panic!("{what} {h}: {e:?}"));
        assert_solid(&b.done.body);
        let v = volume(&b.done.body);
        close(v, bead_turned(toe, bulge, h), 5e-4);
        close(v, pin, 1e-4);
    }
}

/// On a torus lying in the plate (major radius 15, minor 4, its centre 2 above the top, so
/// the outer joint is the circle of radius `15 + sqrt 12`) the flat bead of legs 2 builds at
/// its closed form, and an arc is refused as the pin refuses it: not proved off the torus,
/// whose sections are not convex. The pin (d917cbe37f) builds the flat one too, at 213.915877
/// for 213.747126; before #29531's halving up the leg both refused it as not certified.
///
/// The volume is `pi` times the integral of `rho^2 dz` round the section: up the face from the
/// plate's toe to the torus's, less up the torus from the root at -30 degrees to its toe.
#[test]
fn a_flat_bead_on_a_torus_builds_and_an_arc_is_refused() {
    let doc = Document::default();
    let torus = scx_make::torus(&up_at(2.0), mm(15.0), mm(4.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = plate_with(&torus);
    let (edge, top) = joint_at(&body, 15.0 + 12.0_f64.sqrt());
    let j = || rod_joint(edge, top, legs(LEG, LEG));
    let flat = run(&body, j(), Crown::Flat).unwrap();
    assert_solid(&flat.done.body);
    let (r, tube) = (15.0_f64, 4.0_f64);
    let root = -FRAC_PI_6;
    let toe = root + 2.0 * fmath::asin(0.5 * LEG / tube);
    let up = |phi: f64| {
        let (s, c) = (fmath::sin(phi), fmath::cos(phi));
        tube * (r * r * s + r * tube * (phi + s * c) + tube * tube * (s - s * s * s / 3.0))
    };
    let (low, high) = (r + 12.0_f64.sqrt() + LEG, r + tube * fmath::cos(toe));
    let rise = 2.0 + tube * fmath::sin(toe);
    let face = rise * (low * low + low * high + high * high) / 3.0;
    let want = PI * (face - (up(toe) - up(root)));
    // the ring's face is fitted to its accuracy
    close(volume(&flat.done.body), want, 2e-5);
    for crown in [Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
        let got = run(&body, j(), crown);
        assert!(
            matches!(
                got,
                Err(BeadError::Unsupported(BeadUnsupported::ArcOnSupport { .. }))
            ),
            "{crown:?}: {got:?}"
        );
    }
}

/// Naming the second face instead of the first picks the same corner the other way round;
/// a face named twice, or a second face off the edge, is refused like a first one off it.
#[test]
fn the_second_face_may_be_named_instead_of_the_first() {
    let c = corner(FRAC_PI_2);
    let by_along = run(&c.body, joint(&c, legs(3.0, 5.0)), Crown::Flat).unwrap();
    let by_across = Joint {
        along: None,
        across: Some(c.wall),
        ..joint(&c, legs(3.0, 5.0))
    };
    let b = run(&c.body, by_across, Crown::Flat).unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), volume(&by_along.done.body), 1e-12);
    assert_eq!(b.section, by_along.section);
    for (along, across) in [
        (Some(c.floor), Some(c.floor)),
        (None, Some(c.other)),
        (Some(c.floor), Some(c.other)),
    ] {
        let j = Joint {
            along,
            across,
            ..joint(&c, legs(5.0, 5.0))
        };
        assert!(
            matches!(
                run(&c.body, j, Crown::Flat),
                Err(BeadError::Refused(BeadRefusal::AlongNotOnEdge { .. }))
            ),
            "{along:?} {across:?}"
        );
    }
}

/// A block in the third quadrant joined to blocks turned about the z axis by `turns`
/// degrees (each a square with its corner at the origin, from `turn` to `turn + 90`),
/// touching only along the z axis: the edge there carries two faces per block.
fn blocks_on_a_line(turns: &[f64]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let prism = |corners: [Point2; 4]| {
        let outer = (0..4)
            .map(|i| line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, mm(LENGTH)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut body = prism([p(0.0, 0.0), p(0.0, -10.0), p(-10.0, -10.0), p(-10.0, 0.0)]);
    for &turn in turns {
        let (ax, ay) = ray(turn, 10.0);
        let (bx, by) = ray(turn + 90.0, 10.0);
        let block = prism([p(0.0, 0.0), p(ax, ay), p(ax + bx, ay + by), p(bx, by)]);
        body = scx_boolean::boolean(&body, &block, scx_boolean::BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
    }
    let edge = edge_at(&body, 0.0, 0.0);
    let fins = body.edge(edge).unwrap().uses().len();
    assert_eq!(fins, 2 + 2 * turns.len());
    (body, edge)
}

/// The point `l` from the origin at `deg` degrees in the xy plane.
fn ray(deg: f64, l: f64) -> (f64, f64) {
    let a = deg.to_radians();
    (l * fmath::cos(a), l * fmath::sin(a))
}

/// The face of `edge` going into which from the edge is `deg` degrees.
fn face_at(body: &Brep, edge: EdgeId, deg: f64) -> FaceId {
    let (c, s) = ray(deg, 1.0);
    let probe = Point3::new(c, s, LENGTH / 2.0);
    body.edge(edge)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| {
            let Surface::Plane(pl) = f.surface() else {
                return false;
            };
            (probe - pl.frame().origin())
                .dot(pl.frame().z().as_vec())
                .abs()
                < 1e-9
        })
        .unwrap_or_else(|| panic!("no face at {deg} degrees"))
        .id()
}

fn pair_joint(edge: EdgeId, pair: Option<[FaceId; 2]>, l: [f64; 2]) -> Joint {
    Joint {
        edge,
        legs: legs(l[0], l[1]),
        along: pair.map(|p| p[0]),
        across: pair.map(|p| p[1]),
    }
}

/// Beads on an edge of four faces (the pin's `bead_pair`), a square block and one turned 30
/// degrees, its faces going in at 30, 120, 180 and 270 degrees: the faces must be named, as
/// a pair; the two air corners (270 to 30, 120 to 180) build either way round, a flat bead
/// of legs 2 being the triangle of area `2 sin(angle)` swept along the edge, the pin's
/// volume; a pair round material, a block's own or across the other's, is not an inside
/// corner, as the pin answers; a face of the edge named with no other is not a pair.
/// Unequal legs (the obtuse toe, built by toes) build too.
#[test]
fn beads_on_an_edge_of_four_faces_take_a_named_pair() {
    let (body, edge) = blocks_on_a_line(&[30.0]);
    let [d30, d120, d180, d270] = [30.0, 120.0, 180.0, 270.0].map(|d| face_at(&body, edge, d));
    let j = |pair, l| pair_joint(edge, pair, l);
    for (pair, angle) in [
        ([d270, d30], 2.0 * FRAC_PI_3),
        ([d30, d270], 2.0 * FRAC_PI_3),
        ([d120, d180], FRAC_PI_3),
        ([d180, d120], FRAC_PI_3),
    ] {
        let b = run(&body, j(Some(pair), [2.0, 2.0]), Crown::Flat)
            .unwrap_or_else(|e| panic!("{pair:?}: {e}"));
        assert_solid(&b.done.body);
        close(volume(&b.done.body), 2.0 * fmath::sin(angle) * LENGTH, 1e-9);
        // the pin's volume
        close(volume(&b.done.body), 51.961524227066, 1e-11);
    }
    let b = run(&body, j(Some([d270, d30]), [0.5, 4.0]), Crown::Flat).unwrap();
    assert_solid(&b.done.body);
    close(
        volume(&b.done.body),
        fmath::sin(2.0 * FRAC_PI_3) * LENGTH,
        1e-6,
    );
    for pair in [
        [d270, d120],
        [d180, d30],
        [d30, d180],
        [d270, d180],
        [d30, d120],
    ] {
        let got = run(&body, j(Some(pair), [2.0, 2.0]), Crown::Flat);
        assert!(
            matches!(
                got,
                Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
            ),
            "{pair:?}: {got:?}"
        );
    }
    for joint in [
        j(None, [2.0, 2.0]),
        Joint {
            across: None,
            ..j(Some([d270, d30]), [2.0, 2.0])
        },
    ] {
        assert!(
            matches!(
                run(&body, joint, Crown::Flat),
                Err(BeadError::Refused(BeadRefusal::NotTwoFaces { .. }))
            ),
            "{joint:?}"
        );
    }
}

/// A third block in the air corner of the four-face edge, turned 285 degrees (its faces at
/// 285 and 15): the corner from 270 to 30 is an inside corner by its faces, but holds that
/// block, and is refused naming one of its faces, as the pin refuses it (`another face of
/// the edge stands in the corner`); the 15 degree corner from 270 to 285 builds, the
/// triangle `2 sin(15°)` swept along the edge.
#[test]
fn a_bead_whose_corner_holds_another_face_is_refused() {
    let (body, edge) = blocks_on_a_line(&[30.0, 285.0]);
    let [d15, d30, d270, d285] = [15.0, 30.0, 270.0, 285.0].map(|d| face_at(&body, edge, d));
    for pair in [[d270, d30], [d30, d270]] {
        match run(&body, pair_joint(edge, Some(pair), [2.0, 2.0]), Crown::Flat) {
            Err(BeadError::Refused(BeadRefusal::FaceInCorner { edge: e, face })) => {
                assert_eq!(e, edge);
                assert!(face == d15 || face == d285, "{pair:?}: {face:?}");
            }
            other => panic!("{pair:?}: {other:?}"),
        }
    }
    let b = run(
        &body,
        pair_joint(edge, Some([d270, d285]), [2.0, 2.0]),
        Crown::Flat,
    )
    .unwrap();
    assert_solid(&b.done.body);
    close(
        volume(&b.done.body),
        2.0 * fmath::sin(15f64.to_radians()) * LENGTH,
        1e-9,
    );
}

// ---- joint queries (PF1393) ------------------------------------------------------------

/// `f` given a plain context.
fn with_cx<T>(f: impl FnOnce(&Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&cx)
}

/// The reads an application sizes and places a bead by, on a solid corner at 60 and 90
/// degrees: the angle between the pair's faces is the corner's, named or not, and the edge
/// has its one inside corner. The solid half of the pin's
/// `the_pair_angle_and_the_inside_corners_are_read_without_changing_the_part` (the
/// signatures take `&Brep`, so "without changing the part" needs no test).
#[test]
fn the_pair_angle_and_the_inside_corners_of_a_solid_corner() {
    for alpha in [FRAC_PI_3, FRAC_PI_2] {
        let c = corner(alpha);
        with_cx(|cx| {
            let got = pair_angle(&c.body, c.edge, None, cx).unwrap();
            assert!((got - alpha).abs() < 1e-12, "{alpha}: {got}");
            let corners = inside_corners(&c.body, c.edge, cx).unwrap();
            assert_eq!(corners.len(), 1, "{alpha}: {corners:?}");
            assert!(corners[0].contains(&c.floor) && corners[0].contains(&c.wall));
            let got = pair_angle(&c.body, c.edge, Some(corners[0]), cx).unwrap();
            assert!(
                (got - alpha).abs() < 1e-12,
                "{alpha}: {got} on the corner's pair"
            );
        });
    }
}

/// An outside edge has no inside corner and no angle; a pair not of the edge, or a face
/// named twice, is refused by name.
#[test]
fn an_outside_edge_has_no_corner_and_a_wrong_pair_is_named() {
    let c = corner(FRAC_PI_2);
    with_cx(|cx| {
        assert_eq!(
            inside_corners(&c.body, c.outside, cx).unwrap(),
            Vec::<[FaceId; 2]>::new()
        );
        assert!(matches!(
            pair_angle(&c.body, c.outside, None, cx),
            Err(JointError::NotInsideCorner { .. })
        ));
        assert_eq!(
            pair_angle(&c.body, c.edge, Some([c.floor, c.floor]), cx),
            Err(JointError::NotOnEdge { face: c.floor })
        );
        assert_eq!(
            pair_angle(&c.body, c.edge, Some([c.floor, c.other]), cx),
            Err(JointError::NotOnEdge { face: c.other })
        );
    });
}

/// An L of two sheet faces, as made and turned over: its right angle is the corner (the
/// sheet's faces take the side toward each other); two sheet faces meeting flat have none.
#[test]
fn an_l_of_sheets_has_its_right_angle_and_a_flat_sheet_none() {
    let c = corner(FRAC_PI_2);
    for turned in [false, true] {
        let body = sheet_of(&c, [c.floor, c.wall], turned);
        with_cx(|cx| {
            let got = pair_angle(&body, c.edge, None, cx).unwrap();
            assert!((got - FRAC_PI_2).abs() < 1e-12, "turned {turned}: {got}");
            assert_eq!(
                inside_corners(&body, c.edge, cx).unwrap().len(),
                1,
                "turned {turned}"
            );
        });
    }
    let flat = corner(PI - 1e-12);
    let body = sheet_of(&flat, [flat.floor, flat.wall], false);
    with_cx(|cx| {
        assert_eq!(
            inside_corners(&body, flat.edge, cx).unwrap(),
            Vec::<[FaceId; 2]>::new()
        );
    });
}

// ---- shaped ends on a T of sheets (#18495, TG36) -----------------------------------------

/// A T of sheets on the z axis: the right flange (the plane y = 0 over x from 0 to 10), the
/// stem (x = 0 over y from 0 to 10) and a quarter circle arm leaving the joint along -x
/// (centre (0, -10), radius 10, from 90 to 180 degrees), each `LENGTH` long. A stitch does
/// not build an edge of three fins, so the sheets are the three faces kept of a square block
/// in the first quadrant and a quarter-disc block in the third, touching only along the z
/// axis (as `blocks_on_a_line`), every other face taken away. Returns the body, the joint
/// edge and the flange, stem and arm faces.
fn tee_of_sheets() -> (Brep, EdgeId, [FaceId; 3]) {
    let doc = Document::default();
    let prism = |outer: Vec<Segment>| {
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, mm(LENGTH)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let block = prism(vec![
        line(p(0.0, 0.0), p(10.0, 0.0)),
        line(p(10.0, 0.0), p(10.0, 10.0)),
        line(p(10.0, 10.0), p(0.0, 10.0)),
        line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    let sector = prism(vec![
        Segment::arc(p(0.0, -10.0), p(0.0, 0.0), p(-10.0, -10.0), Sense::Forward),
        line(p(-10.0, -10.0), p(0.0, -10.0)),
        line(p(0.0, -10.0), p(0.0, 0.0)),
    ]);
    let both = scx_boolean::boolean(
        &block,
        &sector,
        scx_boolean::BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let joint = edge_at(&both, 0.0, 0.0);
    assert_eq!(both.edge(joint).unwrap().uses().len(), 4);
    // the plane face of the block holding `at` in its plane `axis` (the plane's normal) and
    // reaching out to `far`
    let flat = |at: Point3, axis: Vec3, far: Point3| {
        both.faces()
            .find(|f| {
                let Surface::Plane(pl) = f.surface() else {
                    return false;
                };
                (at - pl.frame().origin())
                    .dot(pl.frame().z().as_vec())
                    .abs()
                    < 1e-9
                    && pl.frame().z().as_vec().dot(axis).abs() > 1.0 - 1e-9
                    && f.uses().any(|u| {
                        let q = u.start().point();
                        (q.x - far.x).abs() < 1e-9 && (q.y - far.y).abs() < 1e-9
                    })
            })
            .unwrap()
            .id()
    };
    let right = flat(Point3::ORIGIN, Vec3::Y, Point3::new(10.0, 0.0, 0.0));
    let stem = flat(Point3::ORIGIN, Vec3::X, Point3::new(0.0, 10.0, 0.0));
    let curved = both
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let others: Vec<FaceId> = both
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| ![right, stem, curved].contains(f))
        .collect();
    let t = scx_local::remove_faces(&both, &others, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(t.faces().count(), 3);
    (t, joint, [right, stem, curved])
}

/// The pin's `shaped_ends_read_only_the_bead_s_two_faces`: on a T of sheets whose left arm is
/// a quarter circle leaving the joint along -x, tapered and rounded ends build between the
/// flange and the stem (either first) with the curved arm not one of the bead's faces, in the
/// right angle (x, y > 0). The volumes are the closed forms of the square corner's shaped
/// ends (the bead is the same right triangle of legs 4 over the two spans): a taper holds
/// `A (l - 4H/3)` of a span of length `l` with `H = 4 / sqrt 2` the bead's height, a round
/// `A (l - 2R/3)` with `R = 4`, `A = 8` (the rounded ends' nets hold to 0.01 mm, sampled, as
/// `rounded_ends_take_two_thirds_of_their_zone` allows). With the curved arm named, a shaped
/// end is the leg law's on any joint: the bead is built sound, or refused for another reason
/// than its ends. The pin's check read every face of the joint, so the curved arm refused the
/// planes' bead too.
#[test]
fn shaped_ends_read_only_the_bead_s_two_faces() {
    let (t, joint, [right, stem, curved]) = tee_of_sheets();
    let spans = [(0.1, 0.4), (0.6, 0.95)];
    let lengths: f64 = spans.iter().map(|(a, b)| (b - a) * LENGTH).sum();
    let height = 4.0 / f64::sqrt(2.0);
    for (ends, want, rel) in [
        (BeadEnd::Taper, 8.0 * (lengths - 8.0 * height / 3.0), 1e-5),
        (BeadEnd::Round, 8.0 * (lengths - 4.0 * 4.0 / 3.0), 3e-4),
    ] {
        let run = BeadRun::new(&spans, [ends; 2]).unwrap();
        for pair in [[right, stem], [stem, right]] {
            let j = Joint {
                edge: joint,
                legs: legs(4.0, 4.0),
                along: Some(pair[0]),
                across: Some(pair[1]),
            };
            let b = run_along(&t, j, Crown::Flat, &run)
                .unwrap_or_else(|e| panic!("{ends:?}, {pair:?}: {e}"));
            assert_solid(&b.done.body);
            close(volume(&b.done.body), want, rel);
            assert!(
                all_vertices(&b.done.body, |q| q.x > -1e-9 && q.y > -1e-9),
                "{ends:?}, {pair:?}: off its corner"
            );
            assert!(b.faces.ends.is_empty(), "no caps at shaped ends");
        }
        let j = Joint {
            edge: joint,
            legs: legs(4.0, 4.0),
            along: Some(curved),
            across: Some(stem),
        };
        match run_along(&t, j, Crown::Flat, &run) {
            Ok(b) => {
                println!("{ends:?} between the curved arm and the stem: built");
                assert_solid(&b.done.body);
                assert!(volume(&b.done.body) > 0.0, "{ends:?}");
            }
            Err(e) => {
                println!("{ends:?} between the curved arm and the stem: refused, {e:?}");
                assert!(
                    !matches!(
                        e,
                        BeadError::Refused(
                            BeadRefusal::EndCutsFace { .. } | BeadRefusal::SpanShort { .. }
                        )
                    ),
                    "{ends:?}: a shaped end refused for its ends: {e:?}"
                );
            }
        }
    }
}

// ---- either side of the stem of a T of sheets (#24127, TG104) -----------------------------

/// A flat T of sheets on the z axis: the left flange (the plane y = 0 over x from -10 to 0),
/// the right flange (y = 0 over x from 0 to 10) and the stem (x = 0 over y from 0 to 10),
/// each `LENGTH` long. A stitch does not build an edge of three fins, so the sheets are the
/// three faces kept of a square block in the first quadrant and one in the third, touching
/// only along the z axis (as `blocks_on_a_line`), every other face taken away. Returns the
/// body, the joint edge and the left flange, right flange and stem faces.
fn flat_tee_of_sheets() -> (Brep, EdgeId, [FaceId; 3]) {
    let doc = Document::default();
    let prism = |corners: [Point2; 4]| {
        let outer = (0..4)
            .map(|i| line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, mm(LENGTH)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let first = prism([p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)]);
    let third = prism([p(0.0, 0.0), p(0.0, -10.0), p(-10.0, -10.0), p(-10.0, 0.0)]);
    let both = scx_boolean::boolean(
        &first,
        &third,
        scx_boolean::BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let joint = edge_at(&both, 0.0, 0.0);
    assert_eq!(both.edge(joint).unwrap().uses().len(), 4);
    // the plane face through the z axis with `axis` its normal that reaches out to `far`
    let flat = |axis: Vec3, far: Point3| {
        both.faces()
            .find(|f| {
                let Surface::Plane(pl) = f.surface() else {
                    return false;
                };
                (Point3::ORIGIN - pl.frame().origin())
                    .dot(pl.frame().z().as_vec())
                    .abs()
                    < 1e-9
                    && pl.frame().z().as_vec().dot(axis).abs() > 1.0 - 1e-9
                    && f.uses().any(|u| {
                        let q = u.start().point();
                        (q.x - far.x).abs() < 1e-9 && (q.y - far.y).abs() < 1e-9
                    })
            })
            .unwrap()
            .id()
    };
    let left = flat(Vec3::Y, Point3::new(-10.0, 0.0, 0.0));
    let right = flat(Vec3::Y, Point3::new(10.0, 0.0, 0.0));
    let stem = flat(Vec3::X, Point3::new(0.0, 10.0, 0.0));
    let others: Vec<FaceId> = both
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| ![left, right, stem].contains(f))
        .collect();
    let t = scx_local::remove_faces(&both, &others, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(t.faces().count(), 3);
    (t, joint, [left, right, stem])
}

/// The pin's `beads_on_a_t_of_sheets_take_either_side_of_the_stem` (#24127), on the T made by
/// a union of two blocks' sheets (a stitch leaves its three sheets along one line open, so
/// the pin's stitched T has no scx maker). Either side of the stem builds with the stem and
/// that side's flange named, in either order, flat and convex: the right angle between them,
/// the section's area (legs 5: a right triangle of 12.5, a convex crown adding its segment)
/// along the edge, every vertex on that side of the stem. No pair is refused as naming no two
/// faces, and the two flanges (a straight angle, the pin's tangent edge) as no inside corner.
#[test]
fn beads_on_a_t_of_sheets_take_either_side_of_the_stem() {
    let (t, joint, [left, right, stem]) = flat_tee_of_sheets();
    for (pair, sx) in [
        ([left, stem], -1.0),
        ([stem, left], -1.0),
        ([right, stem], 1.0),
        ([stem, right], 1.0),
    ] {
        for (crown, area) in [
            (Crown::Flat, 12.5),
            (Crown::Convex(mm(1.0)), 12.5 + segment_area(1.0)),
        ] {
            let what = format!("{pair:?}, {crown:?}");
            let j = Joint {
                edge: joint,
                legs: legs(5.0, 5.0),
                along: Some(pair[0]),
                across: Some(pair[1]),
            };
            let b = run(&t, j, crown).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_solid(&b.done.body);
            let (got, want) = (volume(&b.done.body), area * LENGTH);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{what}: {got} against {want}"
            );
            assert!(
                all_vertices(&b.done.body, |q| q.x * sx >= -1e-9 && q.y >= -1e-9),
                "{what}: off its corner"
            );
        }
    }
    let named = |along, across| Joint {
        edge: joint,
        legs: legs(5.0, 5.0),
        along,
        across,
    };
    assert!(matches!(
        run(&t, named(None, None), Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotTwoFaces { .. }))
    ));
    for pair in [[left, right], [right, left]] {
        let got = run(&t, named(Some(pair[0]), Some(pair[1])), Crown::Flat);
        assert!(
            matches!(
                got,
                Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
            ),
            "{pair:?}: {got:?}"
        );
    }
}

/// A bead sized by its throat (ops `bead::Size::Throat`, the pin's `equal_legs_for_throat`
/// at the angle `pair_angle` reads): on solid corners of 60, 90 and 120 degrees the legs are
/// `a / cos(α / 2)` and the bead is the triangle of those legs along the edge, its throat the
/// one asked. The pin's `one_weld_s_beads_are_one_body_sized_by_legs_or_throat_along_spans`
/// throat row (90 degrees, `a = LEG / sqrt 2`, the triangle `LEG² / 2` along the edge), at
/// three angles.
#[test]
fn a_throat_gives_equal_legs_at_the_corner_s_angle() {
    let throat = 4.0;
    for alpha in [FRAC_PI_3, FRAC_PI_2, 2.0 * FRAC_PI_3] {
        let c = corner(alpha);
        let angle = with_cx(|cx| pair_angle(&c.body, c.edge, None, cx).unwrap());
        let legs = Legs::for_throat(mm(throat), angle, Crown::Flat).unwrap();
        let d = throat / fmath::cos(0.5 * alpha);
        let Legs::Distances([d1, d2]) = legs else {
            panic!("{alpha}: {legs:?}")
        };
        close(d1.mm(), d, 1e-14);
        assert_eq!(d1, d2, "{alpha}");
        let b = built(&c, legs, Crown::Flat);
        let want = 0.5 * d * d * fmath::sin(alpha) * LENGTH;
        close(volume(&b.done.body), want, 1e-9);
        let section = Section::new(legs, angle, Crown::Flat, mm(1e-6)).unwrap();
        close(section.throat(), throat, 1e-14);
    }
    // the pin's 90-degree row: a throat of LEG / sqrt 2 is the legs LEG
    let leg = 10.0;
    let at_square = Legs::for_throat(mm(leg / core::f64::consts::SQRT_2), FRAC_PI_2, Crown::Flat);
    let Ok(Legs::Distances([d, _])) = at_square else {
        panic!("{at_square:?}")
    };
    close(d.mm(), leg, 1e-15);
}

/// The throat read back from a section ([`Section::throat`], the pin's
/// `BeadDefinition::throat`) is the one [`Legs::for_throat`] was asked for, flat, convex and
/// concave (where the face dips toward the root); with unequal legs on a flat crown it is the
/// triangle's height over the chord (3, 4 at 90 degrees: 12 / 5). A throat or a wedge out of
/// range is refused by its value.
#[test]
fn the_throat_round_trips_through_every_crown_and_bad_sizes_are_named() {
    let floor = mm(1e-6);
    for wedge in [FRAC_PI_3, FRAC_PI_2, 2.0 * FRAC_PI_3] {
        for crown in [Crown::Flat, Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
            let legs = Legs::for_throat(mm(4.0), wedge, crown).unwrap();
            let section = Section::new(legs, wedge, crown, floor).unwrap();
            close(section.throat(), 4.0, 1e-13);
        }
    }
    let right = Section::new(legs(3.0, 4.0), FRAC_PI_2, Crown::Flat, floor).unwrap();
    close(right.throat(), 2.4, 1e-15);
    // a concave crown over unequal legs: the root's distance to the arc, against the circle
    // through both toes (centre found from the chord's perpendicular bisector)
    let crown = Crown::Concave(mm(0.3));
    let s = Section::new(legs(3.0, 4.0), FRAC_PI_2, crown, floor).unwrap();
    let (t1, t2) = ((3.0_f64, 0.0_f64), (0.0_f64, 4.0_f64));
    let (r, _) = s.arc().unwrap();
    let (mx, my) = (0.5 * (t1.0 + t2.0), 0.5 * (t1.1 + t2.1));
    let half = 2.5;
    // the centre lies on the root's side of the chord's far side: away from the root by
    // `r - h` past the chord, along the chord's normal pointing away from the root
    let (nx, ny) = (4.0 / 5.0, 3.0 / 5.0);
    let off = (r * r - half * half).sqrt();
    let (cx, cy) = (mx + nx * off, my + ny * off);
    let want = fmath::hypot(cx, cy) - r;
    close(s.throat(), want, 1e-12);
    assert!(s.throat() < 2.4, "{}", s.throat());
    for (throat, wedge) in [
        (f64::NAN, FRAC_PI_2),
        (0.0, FRAC_PI_2),
        (-1.0, FRAC_PI_2),
        (1.0, 0.0),
        (1.0, PI),
        (1.0, f64::INFINITY),
    ] {
        assert!(
            matches!(
                Legs::for_throat(mm(throat), wedge, Crown::Flat),
                Err(BeadRefusal::Size { .. })
            ),
            "{throat} at {wedge}"
        );
    }
}

/// A 60 x 60 x 10 plate whose +x side is the cubic Bezier (30,-30) (40,-10) (40,10) (30,30),
/// `x = 30 + 30 t (1 - t)` at `y = 60 t - 30`, with a 10 x 10 block standing on it (z 9 to
/// 29), unioned (umbrella-scan-1's case, row PF2968). The joint is the block's +x foot edge,
/// x = 5 at z = 10, and the plate's top its first face: a face with a free-form trim far from
/// the joint, which the room reads by its hulls.
fn plate_with_a_cubic_side() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let ext = |outer: Vec<Segment>, z0: f64, z1: f64| {
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(z0), mm(z1)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let side = Segment::Cubic {
        start: p(30.0, -30.0),
        c1: p(40.0, -10.0),
        c2: p(40.0, 10.0),
        end: p(30.0, 30.0),
    };
    let plate = ext(
        vec![
            line(p(-30.0, -30.0), p(30.0, -30.0)),
            side,
            line(p(30.0, 30.0), p(-30.0, 30.0)),
            line(p(-30.0, 30.0), p(-30.0, -30.0)),
        ],
        0.0,
        10.0,
    );
    let r = [p(-5.0, -5.0), p(5.0, -5.0), p(5.0, 5.0), p(-5.0, 5.0)];
    let block = ext(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        9.0,
        29.0,
    );
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&plate, &block, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let edge = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| (q.x - 5.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9)
        })
        .unwrap();
    let top = edge
        .uses()
        .map(scx_brep::Use::face)
        .find(
            |f| matches!(f.surface(), Surface::Plane(pl) if pl.frame().z().as_vec().z.abs() > 0.9),
        )
        .unwrap()
        .id();
    (body.clone(), edge.id(), top)
}

#[test]
fn a_plate_with_a_cubic_side_takes_a_bead_beside_its_block() {
    // The bead is a body of its own. The pin builds 45.000000000000 here and 480 at leg 32,
    // and names 32.2916665 at leg 33; closed forms 4.5 x 10, 48 x 10 and the room below.
    let (body, edge, top) = plate_with_a_cubic_side();
    let j = |d: f64| Joint {
        edge,
        legs: legs(d, 3.0),
        along: Some(top),
        across: None,
    };
    let b = run(&body, j(3.0), Crown::Flat).unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 45.0, 1e-9);
    // The room on the top is the cubic's least x in the slab less the joint's 5: at
    // y = +-5, t = 7/12, x = 30 + 30 (7/12) (5/12). The slab stops the zone short of the
    // joint's ends and the hulls read it within the zone below, so it is held to the zone.
    let room = 30.0 + 30.0 * (7.0 / 12.0) * (5.0 / 12.0) - 5.0;
    let b = run(&body, j(32.0), Crown::Flat).unwrap();
    close(volume(&b.done.body), 0.5 * 32.0 * 3.0 * 10.0, 1e-9);
    match run(&body, j(33.0), Crown::Flat) {
        Err(BeadError::Refused(BeadRefusal::LegPastFace {
            face, room: got, ..
        })) => {
            assert_eq!(face, top);
            let zone = Document::default().resolution().zone().mm();
            assert!(
                (got.mm() - room).abs() <= zone,
                "room {} want {room}",
                got.mm()
            );
        }
        other => panic!("{:?}", other.map(|b| b.done.body.faces().len())),
    }
}

// PF4929: a face of two halves (the pin's `BeadFace::Halves`, #29353), each an arc over its
// half-chord at its own sagitta, meeting on the chord's middle. In the square corner with legs
// 6 the toes are (6, 0) and (0, 6), the chord's middle (3, 3), each half-chord `l = 3 sqrt 2`.

/// The area of the segment of sagitta `h` (either sign) over `chord`.
fn segment_over(chord: f64, h: f64) -> f64 {
    if h == 0.0 {
        return 0.0;
    }
    let (r, turn) = arc(chord, h.abs());
    0.5 * r * r * (turn - fmath::sin(turn))
}

#[test]
fn two_halves_build_each_arc_over_its_half_chord() {
    let c = corner(FRAC_PI_2);
    let l = 3.0 * f64::sqrt(2.0);
    // a convex first half and a flat second: the triangle (18) plus the first half's segment
    let b = built(&c, legs(6.0, 6.0), Crown::Halves([mm(1.0), mm(0.0)]));
    assert_eq!(b.faces.crowns.len(), 2);
    let area = 18.0 + segment_over(l, 1.0);
    close(b.section.unwrap().area(), area, 1e-13);
    close(volume(&b.done.body), area * LENGTH, 1e-9);
    // the first half is the cylinder through (6, 0) and (3, 3), its apex 1 past (4.5, 1.5)
    // along (1, 1) / sqrt 2: radius (l^2 / 4 + 1) / 2
    let (r, _) = arc(l, 1.0);
    let Surface::Cylinder(cyl) = b.done.body.face(b.faces.crowns[0]).unwrap().surface() else {
        panic!("the first half is a cylinder")
    };
    close(cyl.radius().mm(), r, 1e-12);
    for end in [Point3::new(6.0, 0.0, 0.0), Point3::new(3.0, 3.0, 0.0)] {
        let d = end - cyl.frame().origin();
        close(fmath::hypot(d.x, d.y), r, 1e-12);
    }
    on_plane(&b.done.body, b.faces.crowns[1], Point3::new(3.0, 3.0, 0.0));
    on_plane(&b.done.body, b.faces.crowns[1], Point3::new(0.0, 6.0, 0.0));
    // a concave half and a convex one of the same depth: their segments cancel
    let b = built(&c, legs(6.0, 6.0), Crown::Halves([mm(-0.5), mm(0.5)]));
    close(volume(&b.done.body), 18.0 * LENGTH, 1e-9);
    // both halves straight: the flat bead, one crown
    let b = built(&c, legs(6.0, 6.0), Crown::Halves([mm(0.0), mm(0.0)]));
    assert_eq!(b.faces.crowns.len(), 1);
    close(volume(&b.done.body), 18.0 * LENGTH, 1e-9);
}

#[test]
fn a_concave_half_takes_the_throat_to_its_arc() {
    let floor = mm(1e-6);
    let at = |crown| Section::new(legs(6.0, 6.0), FRAC_PI_2, crown, floor).unwrap();
    // a convex or a flat half leaves the triangle's height over the chord, twice its area 18
    // over the chord 6 sqrt 2
    let height = 36.0 / (6.0 * f64::sqrt(2.0));
    close(
        at(Crown::Halves([mm(1.0), mm(0.0)])).throat(),
        height,
        1e-14,
    );
    // a concave first half of 0.5: its circle (radius (4.5 + 0.25) / 1 = 4.75) has its centre
    // 4.25 past the half's middle (4.5, 1.5) along (1, 1) / sqrt 2, away from the root; the
    // root's nearest point on the circle lies between the half's ends (checked by angle), so
    // the throat is the root's distance to the centre less the radius
    let k = 4.25 / f64::sqrt(2.0);
    let centre = Point2::new(4.5 + k, 1.5 + k);
    let angle = |q: Point2| fmath::atan2(q.y - centre.y, q.x - centre.x);
    let (a, b, root) = (
        angle(Point2::new(6.0, 0.0)),
        angle(Point2::new(3.0, 3.0)),
        angle(Point2::new(0.0, 0.0)),
    );
    assert!(a.min(b) < root && root < a.max(b), "{a} {b} {root}");
    let want = fmath::hypot(centre.x, centre.y) - 4.75;
    let s = at(Crown::Halves([mm(-0.5), mm(0.0)]));
    close(s.throat(), want, 1e-13);
    assert!(s.throat() < height);
    // the area less the concave half's segment
    close(
        s.area(),
        18.0 - segment_over(3.0 * f64::sqrt(2.0), 0.5),
        1e-13,
    );
}

#[test]
fn halves_sized_by_their_throat_grow_the_legs_by_the_dip() {
    let floor = mm(1e-6);
    let crown = Crown::Halves([mm(1.7), mm(-0.5)]);
    let Legs::Distances([a, b]) = Legs::for_throat(mm(3.9), FRAC_PI_2, crown).unwrap() else {
        panic!("equal distances")
    };
    assert_eq!(a, b);
    // past the flat bead's legs for the throat (3.9 sqrt 2), less than with the whole dip
    assert!(
        a.mm() > 3.9 * f64::sqrt(2.0) && a.mm() < 4.4 * f64::sqrt(2.0),
        "{a:?}"
    );
    let s = Section::new(Legs::Distances([a, b]), FRAC_PI_2, crown, floor).unwrap();
    close(s.throat(), 3.9, 1e-12);
    // convex and flat halves keep the flat legs
    let Legs::Distances([a, _]) =
        Legs::for_throat(mm(3.9), FRAC_PI_2, Crown::Halves([mm(1.0), mm(0.0)])).unwrap()
    else {
        panic!("equal distances")
    };
    close(a.mm(), 3.9 * f64::sqrt(2.0), 1e-12);
}

#[test]
fn a_half_past_its_bound_names_the_half_and_its_fit() {
    let c = corner(FRAC_PI_2);
    // legs 5: half-chord l = 5 / sqrt 2, toes 45°. Concave: its own toe's law (l / 2)
    // tan(22.5°) is the least (the other face's is (1 + sqrt 2)^2 times it, the piece's
    // (l / 2) 0.951). Convex: the piece's (l / 2) sqrt(0.95 / 1.05), under its own toe's
    // (l / 2) tan(67.5°).
    let l = 5.0 / f64::sqrt(2.0);
    let concave = 0.5 * l * fmath::tan(PI / 8.0);
    let convex = 0.5 * l * f64::sqrt(0.95 / 1.05);
    for (half, h, bound) in [(1_u8, -1.0, concave), (2, 1.0, convex)] {
        let asked = h * (bound + 0.01);
        let crown = if half == 1 {
            Crown::Halves([mm(asked), mm(0.0)])
        } else {
            Crown::Halves([mm(0.0), mm(asked)])
        };
        let err = run(&c.body, joint(&c, legs(5.0, 5.0)), crown).unwrap_err();
        let BeadError::Refused(BeadRefusal::HalfCutsFace {
            half: got,
            asked: a,
            fit,
        }) = err
        else {
            panic!("{err:?}")
        };
        assert_eq!(got, half);
        close(a.mm(), bound + 0.01, 1e-15);
        // the fit is the bound as the build computes it, an ulp under it, to rounding
        close(fit.mm(), bound, 1e-14);
        let inside = h * 0.99 * bound;
        let crown = if half == 1 {
            Crown::Halves([mm(inside), mm(0.0)])
        } else {
            Crown::Halves([mm(0.0), mm(inside)])
        };
        built(&c, legs(5.0, 5.0), crown);
    }
}

#[test]
fn halves_along_a_span_are_not_built_by_the_toes_yet() {
    let c = corner(FRAC_PI_2);
    let spans = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    let crown = Crown::Halves([mm(1.0), mm(0.0)]);
    let err = run_along(&c.body, joint(&c, legs(6.0, 6.0)), crown, &spans).unwrap_err();
    assert!(
        matches!(
            err,
            BeadError::Unsupported(BeadUnsupported::HalvesAlongToes)
        ),
        "{err:?}"
    );
}

/// The pin's cup (#35311, SM14): a cylinder of radius 20 and height 40 less a blind hole of
/// radius 15 from z = 10 up. The joint is the hole's rim on its floor, the circle of radius 15
/// at z = 10, between the bore (inside a cylinder) and the floor (a plane square to its axis).
fn cup() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let disc = |r: f64, from: f64, to: f64| {
        let arc = |a: Point2, b: Point2| Segment::Arc {
            centre: p(0.0, 0.0),
            start: a,
            end: b,
            sense: Sense::Forward,
        };
        let outer = vec![arc(p(r, 0.0), p(-r, 0.0)), arc(p(-r, 0.0), p(r, 0.0))];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(from), mm(to)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let mut cx = PlainCx::new();
    let body = scx_boolean::boolean(
        &disc(20.0, 0.0, 40.0),
        &disc(15.0, 10.0, 50.0),
        scx_boolean::BooleanOp::Subtract,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let joint = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| (q.z - 10.0).abs() < 1e-9 && (fmath::hypot(q.x, q.y) - 15.0).abs() < 1e-6)
        })
        .unwrap_or_else(|| panic!("no rim on the hole's floor"));
    let floor = joint
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let joint = joint.id();
    (body, joint, floor)
}

/// The bead of legs 3 in the cup's corner turned half about the axis (Pappus; the rim is the
/// two half circles the discs were drawn with, the joint one of them, its square ends in the
/// axis's planes): the triangle on the corner `(15, 10)`, the floor's toe `(12, 10)` and the
/// bore's `(15, 13)`, with the crown's circular segment over the chord added (convex, towards
/// the axis) or taken away (concave, into the corner).
fn bore_volume(sagitta: f64) -> f64 {
    let leg = 3.0;
    let mut moment = 0.5 * leg * leg * (15.0 - leg / 3.0);
    if sagitta != 0.0 {
        let h = sagitta.abs();
        let chord = leg * 2.0_f64.sqrt();
        let (r, turn) = arc(chord, h);
        let segment = 0.5 * r * r * (turn - fmath::sin(turn));
        let d =
            4.0 * r * fmath::powi(fmath::sin(0.5 * turn), 3) / (3.0 * (turn - fmath::sin(turn)));
        let off = d - (r - h);
        // the chord's middle at r = 13.5; away from the corner is towards the axis
        let sign = sagitta.signum();
        moment += sign * segment * (15.0 - 0.5 * leg - sign * off / 2.0_f64.sqrt());
    }
    PI * moment
}

/// #35311 (SM14, the pin's `a_concave_bead_is_refused_where_its_bound_is_not_proved` and
/// `a_convex_bead_is_refused_where_its_bound_is_not_proved`, their blind-hole halves): an arc
/// in a blind hole's corner, the bore against its floor square to the axis, is proved clear of
/// the bore (each station cuts it in two rulings: the arc clear of the near one as of a plane
/// and short of the far one) and builds; it was refused as not proved (`ArcOnSupport`). The
/// beads are sound solids of the section turned about the axis.
#[test]
fn a_bead_in_a_blind_hole_s_corner_builds() {
    let (body, edge, floor) = cup();
    // the joint is half the rim: its ends across the bore
    let e = body.edge(edge).unwrap();
    close(e.start().point().distance(e.end().point()), 30.0, 1e-12);
    for sagitta in [-0.5, 0.0, 0.5] {
        let crown = match sagitta {
            s if s < 0.0 => Crown::Concave(mm(-s)),
            s if s > 0.0 => Crown::Convex(mm(s)),
            _ => Crown::Flat,
        };
        let b = run(&body, rod_joint(edge, floor, legs(3.0, 3.0)), crown)
            .unwrap_or_else(|e| panic!("{sagitta}: {e:?}"));
        assert_solid(&b.done.body);
        // an empirical regression threshold, not a bound the fit gives: the toes are fitted
        // along the joint to 0.01 mm, which bounds no relative volume; measured 3.5e-7, 3.6e-6
        // and 1.6e-7 (t2 1221zzPO), so 1e-5 keeps a margin
        close(volume(&b.done.body), bore_volume(sagitta), 1e-5);
    }
}

/// #35311 (SM15, the pin's `a_concave_half_in_a_blind_hole_s_corner_builds`): a crown of two
/// halves with a concave half builds in the blind hole's corner, whichever half is the concave
/// one, where it was refused as not proved. A half deeper than its toe allows is refused as
/// that half's fit, never as not proved, and builds at the fit. scx builds halves on the
/// planar section only yet (`HalvesAlongToes`).
#[test]
#[ignore = "PF4929 #35311 halves along the toes"]
fn a_concave_half_in_a_blind_hole_s_corner_builds() {
    let (body, edge, floor) = cup();
    for halves in [[0.5, -0.5], [-0.5, 0.5]] {
        let mut at = halves;
        for _ in 0..3 {
            let crown = Crown::Halves(at.map(mm));
            let Err(err) = run(&body, rod_joint(edge, floor, legs(3.0, 3.0)), crown) else {
                break;
            };
            let BeadError::Refused(BeadRefusal::HalfCutsFace { half, fit, .. }) = err else {
                panic!("{at:?}: {err:?}")
            };
            let i = usize::from(half) - 1;
            assert!(fit.mm() > 0.0 && fit.mm() < at[i].abs(), "{at:?}: {err:?}");
            at[i] = fit.mm().copysign(at[i]);
        }
        let b = run(
            &body,
            rod_joint(edge, floor, legs(3.0, 3.0)),
            Crown::Halves(at.map(mm)),
        )
        .unwrap_or_else(|e| panic!("{at:?} from {halves:?}: {e:?}"));
        assert_solid(&b.done.body);
    }
}

/// Until PF4929 builds halves along the toes, the cup's crown of two halves is refused as such,
/// in both orders, never built wrong or refused as not proved (the live control of the
/// ignored `a_concave_half_in_a_blind_hole_s_corner_builds`).
#[test]
fn halves_in_a_blind_hole_s_corner_are_refused_until_built_along_the_toes() {
    let (body, edge, floor) = cup();
    for halves in [[0.5, -0.5], [-0.5, 0.5]] {
        let err = run(
            &body,
            rod_joint(edge, floor, legs(3.0, 3.0)),
            Crown::Halves(halves.map(mm)),
        )
        .unwrap_err();
        assert!(
            matches!(
                err,
                BeadError::Unsupported(BeadUnsupported::HalvesAlongToes)
            ),
            "{halves:?}: {err:?}"
        );
    }
}

/// A cylinder of radius 20 and height 40 less a hole of radius `r` from z = 10 up, its axis
/// leaning `lean` radians about x and its floor the plane z = 10 (the hole's tool a leaning
/// rod cut off below z = 10); the floor's rim and the floor.
fn leaning_cup(r: f64, lean: f64) -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let up = |o: [f64; 3], z: Vec3| Frame::new(Point3::new(o[0], o[1], o[2]), z, Vec3::X).unwrap();
    let rod = |frame: &Frame, r: f64, h: f64, cx: &mut PlainCx| {
        scx_make::cylinder(frame, mm(r), mm(h), &mut cx.cx(&doc))
            .unwrap()
            .body
    };
    let cup = rod(&up([0.0; 3], Vec3::Z), 20.0, 40.0, &mut cx);
    let axis = Vec3::new(0.0, -fmath::sin(lean), fmath::cos(lean));
    let tool = rod(&up([0.0, 0.0, 5.0], axis), r, 60.0, &mut cx);
    let above = rod(&up([0.0, 0.0, 10.0], Vec3::Z), 30.0, 60.0, &mut cx);
    let tool = scx_boolean::boolean(
        &tool,
        &above,
        scx_boolean::BooleanOp::Intersect,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let body = scx_boolean::boolean(
        &cup,
        &tool,
        scx_boolean::BooleanOp::Subtract,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body;
    let floor = body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 10.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let joint = body
        .edges()
        .find(|e| {
            e.uses().any(|u| u.face().id() == floor)
                && e.uses()
                    .any(|u| matches!(u.face().surface(), Surface::Cylinder(_)))
        })
        .unwrap()
        .id();
    (body, joint, floor)
}

/// The controls of the bore's ruling clearance (t2 1221zzPO): an arc in the corner of a hole
/// whose axis leans off the floor's normal is not read by the rulings (the station's plane
/// does not hold the axis) and the arc on the bore is refused as unproved (`ArcOnSupport`), as
/// before #35311; so is one in a hole too narrow for its chord (legs 1 on the floor and 12 up a
/// bore of radius 5: the chord past the diameter 10). The upright hole, and the narrow one with
/// legs 1 and 3, build.
#[test]
fn a_bead_in_a_leaning_or_too_narrow_hole_is_not_read_by_the_rulings() {
    let concave = Crown::Concave(mm(0.2));
    let (body, edge, floor) = leaning_cup(15.0, 0.1);
    let err = run(&body, rod_joint(edge, floor, legs(3.0, 3.0)), concave).unwrap_err();
    assert!(
        matches!(
            err,
            BeadError::Unsupported(BeadUnsupported::ArcOnSupport { .. })
        ),
        "{err:?}"
    );
    let (body, edge, floor) = leaning_cup(15.0, 0.0);
    run(&body, rod_joint(edge, floor, legs(3.0, 3.0)), concave).unwrap();
    let (body, edge, floor) = leaning_cup(5.0, 0.0);
    let err = run(&body, rod_joint(edge, floor, legs(1.0, 12.0)), concave).unwrap_err();
    assert!(
        matches!(
            err,
            BeadError::Unsupported(BeadUnsupported::ArcOnSupport { .. })
        ),
        "{err:?}"
    );
    run(&body, rod_joint(edge, floor, legs(1.0, 3.0)), concave).unwrap();
}

/// A straight joint between a plane and a cylinder (t2 1221zzPO's mixed supports): a block's
/// profile runs along y = 0 to the origin and on round a quarter circle about (20, 0); the
/// joint is the upright edge at the origin, legs 2 along the plane and the cylinder. The plane's
/// side tries a whole stretch as one piece and the cylinder's does not; the sagitta's bound
/// and the toes' going on read both feet on one partition, so a concave and a convex crown
/// of 0.2 build, to the volumes scx built before the long piece (d1e62c4fcd).
#[test]
fn a_crowned_bead_between_a_plane_and_a_cylinder_builds() {
    let doc = Document::default();
    let outer = vec![
        line(p(-20.0, 0.0), p(0.0, 0.0)),
        Segment::Arc {
            centre: p(20.0, 0.0),
            start: p(0.0, 0.0),
            end: p(20.0, -20.0),
            sense: Sense::Forward,
        },
        line(p(20.0, -20.0), p(30.0, -20.0)),
        line(p(30.0, -20.0), p(30.0, 10.0)),
        line(p(30.0, 10.0), p(-20.0, 10.0)),
        line(p(-20.0, 10.0), p(-20.0, 0.0)),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(30.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = body
        .edges()
        .find(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|q| q.x.abs() < 1e-9 && q.y.abs() < 1e-9)
        })
        .unwrap();
    let plane = edge
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let edge = edge.id();
    for (crown, want) in [
        (Crown::Concave(mm(0.2)), 47.287_055_886),
        (Crown::Convex(mm(0.2)), 70.561_348_235),
    ] {
        let b = run(&body, rod_joint(edge, plane, legs(2.0, 2.0)), crown)
            .unwrap_or_else(|e| panic!("{crown:?}: {e:?}"));
        assert_solid(&b.done.body);
        close(volume(&b.done.body), want, 1e-8);
    }
}
