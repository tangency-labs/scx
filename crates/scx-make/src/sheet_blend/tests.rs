// Written for solidcorex. Apache-2.0.
//! Sheets between sheets against closed forms: flat strips, quarter cylinders and a torus
//! quarter whose areas, contacts and tangents are known exactly.

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::Cx;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, Size, SmoothOrder};
use scx_surface::{Cylinder, Definition, KeptSide, NetProof, Plane, Surface, SurfaceError};

use super::*;
use crate::{Bound, EndOrder, SectionFrame, block, face, sheet};

fn doc() -> Document {
    Document::default()
}

fn res() -> f64 {
    doc().resolution().zone().mm()
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn bx(u: [f64; 2], w: [f64; 2]) -> Bound {
    Bound::Box(Extent2d::from_intervals(
        Extent1d::new(u[0], u[1]).unwrap(),
        Extent1d::new(w[0], w[1]).unwrap(),
    ))
}

/// The plane sheet over `u x w` of the plane at `origin` with normal `z` and `x` axis `x`.
fn flat(origin: Point3, z: Vec3, x: Vec3, u: [f64; 2], w: [f64; 2]) -> Brep {
    let plane = Plane::new(Frame::new(origin, z, x).unwrap());
    face(
        &Surface::Plane(plane),
        &bx(u, w),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The edge of `body` whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn frames_across(
    body: &Brep,
    chain: &[EdgeId],
    toward: Vec3,
    stations: usize,
    min_in_plane: f64,
) -> Result<Vec<SectionFrame>, SheetBlendError> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    section_frames_across(
        body,
        chain,
        toward,
        stations,
        min_in_plane,
        &mut budget,
        &stop,
    )
}

fn area_of(body: &Brep) -> f64 {
    area(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `z = 0` over `x, y in [0, 20] x [0, 10]` and `x = 0` over `y, z in [0, 10] x [0, 20]`,
/// sharing the edge along `y` at the origin: interiors `+x` and `+z`, a right angle.
fn corner() -> (Brep, Brep) {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    // x along +z, so y = x-normal cross +z = -y: w in [-10, 0] is y in [0, 10].
    let b = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [0.0, 20.0],
        [-10.0, 0.0],
    );
    (a, b)
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

// ---- the round between two sheets ----

#[test]
fn a_right_corner_rounds_to_a_quarter_cylinder() {
    let (a, b) = corner();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Cylinder);
    close(f.setbacks[0].mm(), 5.0, 1e-12);
    // The quarter of a radius-5 cylinder 10 long.
    close(area_of(&f.made.body), 0.5 * PI * 5.0 * 10.0, 1e-8);
    let face = f.made.body.face(f.made.faces).unwrap();
    let Surface::Cylinder(c) = face.surface() else {
        panic!("not a cylinder");
    };
    close(c.radius().mm(), 5.0, 0.0);
    // Every vertex is a contact: on x = 5, z = 0 or on z = 5, x = 0.
    for vx in f.made.body.vertices() {
        let q = vx.point();
        let on_a = (q.x - 5.0).abs() < 1e-12 && q.z.abs() < 1e-12;
        let on_b = (q.z - 5.0).abs() < 1e-12 && q.x.abs() < 1e-12;
        assert!(on_a || on_b, "{q:?}");
    }
    // The contacts are the edge moved 5 along each interior, on the edge's parameter.
    for (c, want) in f.contacts.iter().zip([p(5.0, 5.0, 0.0), p(0.0, 5.0, 5.0)]) {
        let mid = c.curve.point(0.5 * (c.interval.min() + c.interval.max()));
        assert!(mid.distance(want) < 1e-12, "{mid:?}");
    }
    // Tangent to both sheets at the contacts: the normal there is the sheet's.
    for (uv, n) in [
        (c.from_step(Point2::new(0.0, 5.0)), v(0.0, 0.0, 1.0)),
        (c.from_step(Point2::new(FRAC_PI_2, 5.0)), v(1.0, 0.0, 0.0)),
    ] {
        let m = Vec3::from(
            Surface::Cylinder(*c)
                .normal(uv, [Approach::Above; 2])
                .unwrap(),
        );
        close(m.cross(n).length(), 0.0, 1e-12);
    }
}

#[test]
fn a_chord_gives_the_radius_through_the_angle() {
    let (a, b) = corner();
    let f = Fillet::between(
        &a,
        &b,
        Size::ChordWidth(Length::from_mm(5.0 * SQRT_2)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    close(f.radius.mm(), 5.0, 1e-12);
    assert_eq!(f.round, Round::Cylinder);
}

#[test]
fn an_open_corner_spans_pi_less_its_angle() {
    // `z = 0` and the plane at 120 degrees to it: interiors `+x` and `(cos 120, 0, sin 120)`.
    let (s, c) = (3f64.sqrt() / 2.0, -0.5);
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let n = v(s, 0.0, -c); // normal of the second plane, its x along the interior
    let b = flat(p(0.0, 0.0, 0.0), n, v(c, 0.0, s), [0.0, 20.0], [-10.0, 0.0]);
    let r = 4.0;
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(r)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let theta = 2.0 * PI / 3.0;
    close(
        f.setbacks[0].mm(),
        r / scx_num::fmath::tan(theta / 2.0),
        1e-12,
    );
    // Every corner of the round lies on a contact line.
    for q in f.made.body.vertices() {
        let on = f.contacts.iter().any(|c| {
            let (a, b) = (c.curve.point(0.0), c.curve.point(1.0));
            let (w, d) = (q.point() - a, b - a);
            w.cross(d).length() / d.length() < 1e-9
        });
        assert!(on, "{:?}", q.point());
    }
    close(area_of(&f.made.body), (PI - theta) * r * 10.0, 1e-8);
}

#[test]
fn fillet_sheets_cuts_both_sheets_back_to_the_contacts() {
    let (a, b) = corner();
    let done = with_cx(|cx| {
        fillet_sheets(
            &a,
            &b,
            Size::Constant(Length::from_mm(5.0)),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for s in &done.sheets {
        assert_eq!(s.faces().count(), 1);
        close(area_of(s), 15.0 * 10.0, 1e-8);
    }
    // No vertex of a cut sheet is on the old edge; the contact's ends are vertices.
    for (s, ends) in done.sheets.iter().zip([
        [p(5.0, 0.0, 0.0), p(5.0, 10.0, 0.0)],
        [p(0.0, 0.0, 5.0), p(0.0, 10.0, 5.0)],
    ]) {
        assert!(
            s.vertices()
                .all(|q| q.point().x.abs() > 1e-9 || q.point().z.abs() > 1e-9)
        );
        for e in ends {
            assert!(s.vertices().any(|q| q.point().distance(e) < 1e-12), "{e:?}");
        }
    }
}

/// The annulus `10 <= r <= 20` at `z = 0` and the tube `r = 10`, `0 <= z <= 10`, sharing
/// the circle `r = 10, z = 0`: interiors outward and up.
fn ring_and_tube() -> (Brep, Brep) {
    let d = doc();
    let o = Point2::new(0.0, 0.0);
    let ring = Region::new(
        vec![Segment::circle(o, 20.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 10.0, Sense::Reversed)]],
        d.resolution(),
    )
    .unwrap();
    let a = sheet(&[ring], &Frame::WORLD, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let (lo, hi) = (
        cyl.from_step(Point2::new(0.0, 0.0)),
        cyl.from_step(Point2::new(TAU, 10.0)),
    );
    let b = face(
        &Surface::Cylinder(cyl),
        &bx([lo.x, hi.x], [lo.y, hi.y]),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    (a, b)
}

#[test]
fn a_ring_on_a_tube_rounds_to_a_torus_quarter() {
    let d = doc();
    let (a, b) = ring_and_tube();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        Section::Circle,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    assert_eq!(f.round, Round::Torus);
    let (big, r) = (15.0, 5.0);
    // 2 pi r times the integral of (R + r cos v) over the quarter from v = pi to 3 pi / 2.
    let want = TAU * r * (big * FRAC_PI_2 - r);
    close(area_of(&f.made.body), want, 1e-7);
    // The contacts: the circles r = 15 at z = 0 and r = 10 at z = 5.
    let radius = |c: &Contact| match &c.curve {
        scx_curve::Curve::Circle(k) => (k.radius().mm(), k.frame().origin().z),
        _ => panic!("not a circle"),
    };
    let [ca, cb] = &f.contacts;
    let (ra, za) = radius(ca);
    let (rb, zb) = radius(cb);
    close(ra, 15.0, 1e-12);
    close(za, 0.0, 1e-12);
    close(rb, 10.0, 1e-12);
    close(zb, 5.0, 1e-12);
    // The tube's side is curved: cutting it back waits for the curve imprint.
    let e = with_cx(|cx| {
        fillet_sheets(
            &a,
            &b,
            Size::Constant(Length::from_mm(5.0)),
            Section::Circle,
            cx,
        )
    })
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Unsupported(SheetBlendUnsupported::CurvedImprint)
    );
}

#[test]
fn crossing_planes_round_the_quadrant_chosen() {
    // `z = 0` over `[-10, 10]^2` and `x = 0` over `y, z in [-10, 10]^2`, crossing on the y
    // axis. Keep `x > 0` of the first (front of the second, normal +x) and `z > 0` of the
    // second (front of the first, normal +z).
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [-10.0, 10.0],
        [-10.0, 10.0],
    );
    let b = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [-10.0, 10.0],
        [-10.0, 10.0],
    );
    let r = Length::from_mm(3.0);
    let done = with_cx(|cx| {
        fillet_crossing(
            &a,
            &b,
            [SheetSide::Front, SheetSide::Front],
            Size::Constant(r),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for part in &done.parts {
        close(area_of(part), 200.0, 1e-8);
    }
    for s in &done.fillet.sheets {
        close(area_of(s), 7.0 * 20.0, 1e-8);
    }
    close(
        area_of(&done.fillet.fillet.made.body),
        FRAC_PI_2 * 3.0 * 20.0,
        1e-8,
    );
    // The round sits in the quadrant kept.
    for q in done.fillet.fillet.made.body.vertices() {
        assert!(q.point().x >= -1e-12 && q.point().z >= -1e-12);
    }
    // The other side of the second: the round turns to x < 0.
    let back = with_cx(|cx| {
        fillet_crossing(
            &a,
            &b,
            [SheetSide::Back, SheetSide::Front],
            Size::Constant(r),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for q in back.fillet.fillet.made.body.vertices() {
        assert!(q.point().x <= 1e-12 && q.point().z >= -1e-12);
    }
}

#[test]
fn the_fillet_refusals_name_the_input() {
    let (a, b) = corner();
    let d = doc();
    let fillet = |a: &Brep, b: &Brep, s: (Size, Section)| {
        Fillet::between(a, b, s.0, s.1, &mut PlainCx::new().cx(&d)).unwrap_err()
    };
    let r5 = (Size::Constant(Length::from_mm(5.0)), Section::Circle);
    // Flat continuation: `z = 0` on both sides of the y axis.
    let left = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [-20.0, 0.0],
        [0.0, 10.0],
    );
    assert!(matches!(
        fillet(&a, &left, r5.clone()),
        SheetBlendError::Refused(SheetBlendRefusal::Angle { .. })
    ));
    // Apart.
    let far = flat(
        p(0.0, 0.0, 50.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [0.0, 20.0],
        [-10.0, 0.0],
    );
    assert_eq!(
        fillet(&a, &far, r5.clone()),
        SheetBlendError::Refused(SheetBlendRefusal::NoSharedEdge)
    );
    // Sizes.
    let zero = (Size::Constant(Length::from_mm(0.0)), Section::Circle);
    assert!(matches!(
        fillet(&a, &b, zero),
        SheetBlendError::Refused(SheetBlendRefusal::Size { .. })
    ));
    // A chord or conic section is not a round here.
    let chord = (Size::Constant(Length::from_mm(5.0)), Section::Chord);
    assert_eq!(
        fillet(&a, &b, chord),
        SheetBlendError::Unsupported(SheetBlendUnsupported::Section)
    );
    // A solid.
    let solid = block(
        &Frame::WORLD,
        [1.0, 1.0, 1.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    assert_eq!(
        fillet(&solid, &b, r5.clone()),
        SheetBlendError::Refused(SheetBlendRefusal::NotSheet { operand: 0 })
    );
    // A setback past the sheet.
    let short = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 3.0],
        [0.0, 10.0],
    );
    let e = with_cx(|cx| fillet_sheets(&short, &b, r5.0.clone(), r5.1, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            SheetBlendError::Refused(SheetBlendRefusal::Setback { .. })
                | SheetBlendError::Boolean(_)
        ),
        "{e:?}"
    );
    // Planes that never cross.
    let up = flat(
        p(0.0, 0.0, 5.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let e =
        with_cx(|cx| fillet_crossing(&a, &up, [SheetSide::Front; 2], r5.0, r5.1, cx)).unwrap_err();
    assert_eq!(e, SheetBlendError::Refused(SheetBlendRefusal::NoCrossing));
    assert_eq!(e.name(), "sheet_blend_no_crossing");
}

// ---- the blend between two sheet edges ----

/// `z = 0` over `[0, 10]^2` and `z = 5` over `x in [15, 25], y in [0, 10]`: the edges
/// `x = 10` and `x = 15` face each other across a 5 by 5 step.
fn step(turned: bool) -> (Brep, EdgeId, Brep, EdgeId) {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let b = if turned {
        // x = 40 - u, y = 10 - w: the same sheet, its edges the other way.
        flat(
            p(40.0, 10.0, 5.0),
            v(0.0, 0.0, 1.0),
            v(-1.0, 0.0, 0.0),
            [15.0, 25.0],
            [0.0, 10.0],
        )
    } else {
        flat(
            p(0.0, 0.0, 5.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
            [15.0, 25.0],
            [0.0, 10.0],
        )
    };
    let ea = edge_at(&a, p(10.0, 5.0, 0.0));
    let eb = edge_at(&b, p(15.0, 5.0, 5.0));
    (a, ea, b, eb)
}

fn blend(order: EndOrder, turned: bool) -> EdgeBlend {
    let (a, ea, b, eb) = step(turned);
    let side = |body, edge| BlendSide { body, edge, order };
    blend_edges(
        side(&a, ea),
        side(&b, eb),
        5,
        [0.0, 0.0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_position_blend_of_a_step_is_the_flat_strip() {
    let e = blend(EndOrder::G0, false);
    // The strip between the lines, in the plane x - z = 10, 10 long and 5 root 2 wide.
    close(area_of(&e.made.body), 10.0 * 5.0 * SQRT_2, 1e-7);
    for q in e.made.body.vertices() {
        close(q.point().x - q.point().z, 10.0, 1e-9);
    }
    for s in &e.seams {
        assert!(
            matches!(s.gap, SeamGap::Proved(l) if l.mm() <= res()),
            "{s:?}"
        );
        // The strip meets each sheet at 45 degrees.
        close(s.angle_at_stations, PI / 4.0, 1e-9);
    }
    assert_eq!(e.made.body.faces().count(), 1);
    assert_eq!(e.made.body.edges().count(), 4);
}

#[test]
fn a_tangent_blend_leaves_each_sheet_flat() {
    for turned in [false, true] {
        let e = blend(EndOrder::G1, turned);
        for s in &e.seams {
            close(s.angle_at_stations, 0.0, 1e-9);
            assert!(
                matches!(s.gap, SeamGap::Proved(l) if l.mm() <= res()),
                "{s:?}"
            );
        }
        // Not twisted: the corners at v = 0 are the near ends, one step apart.
        let surface = e.definition.rebuild().unwrap();
        let at = |u, w| Point3::from_array(surface.point([u, w], [Approach::Above; 2]).unwrap());
        close(at(0.0, 0.0).distance(at(1.0, 0.0)), 5.0 * SQRT_2, 1e-9);
        close(at(0.0, 1.0).distance(at(1.0, 1.0)), 5.0 * SQRT_2, 1e-9);
    }
}

#[test]
fn a_curvature_blend_holds_the_flat_sheets_too() {
    let e = blend(EndOrder::G2, false);
    for s in &e.seams {
        close(s.angle_at_stations, 0.0, 1e-9);
    }
}

#[test]
fn blend_edges_refuses_a_solid_edge_with_no_face_and_few_stations() {
    let (a, ea, b, eb) = step(false);
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G0,
    };
    let run = |n| {
        blend_edges(
            side(&a, ea),
            side(&b, eb),
            n,
            [0.0, 0.0],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_err()
    };
    assert!(matches!(
        run(1),
        SheetBlendError::Refused(SheetBlendRefusal::Stations { count: 1 })
    ));
}

// ---- the definition and the frames ----

fn two_lines() -> Vec<Vec<SectionFrame>> {
    let a = point_frames(&[p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)], v(1.0, 0.0, 0.0), 4).unwrap();
    let b = point_frames(&[p(5.0, 0.0, 3.0), p(5.0, 10.0, 3.0)], v(-1.0, 0.0, 0.0), 4).unwrap();
    vec![a, b]
}

#[test]
fn a_definition_rebuilds_and_recertifies_its_surface() {
    let (def, blended) =
        SectionBlendDefinition::new(two_lines(), [EndOrder::G1; 2], [0.0, 0.0]).unwrap();
    let own = def.rebuild().unwrap();
    assert_eq!(own, blended.surface);
    assert!(def.recertify(&blended.surface).unwrap());
    // Turned in its parameters it is still the definition's.
    assert!(
        def.recertify(&own.swapped().reversed(scx_nurbs_surface::ParamAxis::U))
            .unwrap()
    );
    // Moved, the definition with the motion is the moved surface's, and the old one is not.
    let m = Affine::translation(v(1.0, 2.0, 3.0));
    let moved = own.transformed(&m).unwrap();
    let def2 = def.transformed(m);
    assert_eq!(def2.motions().len(), 1);
    assert!(def2.recertify(&moved).unwrap());
    assert!(!def.recertify(&moved).unwrap());
    assert!(!def2.recertify(&own).unwrap());
}

#[test]
fn point_frames_are_even_along_the_polyline() {
    // An L of legs 3 and 1: four stations at arc lengths 0, 4/3, 8/3 and 4.
    let pts = [p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0), p(3.0, 1.0, 0.0)];
    let f = point_frames(&pts, v(0.0, 0.0, 1.0), 4).unwrap();
    let want = [
        p(0.0, 0.0, 0.0),
        p(4.0 / 3.0, 0.0, 0.0),
        p(8.0 / 3.0, 0.0, 0.0),
        p(3.0, 1.0, 0.0),
    ];
    for (s, w) in f.iter().zip(want) {
        assert!(s.p.distance(w) < 1e-12, "{:?} against {w:?}", s.p);
    }
    assert!(matches!(
        point_frames(&pts, v(0.0, 0.0, 1.0), 1),
        Err(SheetBlendError::Refused(SheetBlendRefusal::Stations {
            count: 1
        }))
    ));
    assert!(matches!(
        point_frames(&pts, v(f64::NAN, 0.0, 1.0), 4),
        Err(SheetBlendError::Refused(SheetBlendRefusal::NotFinite))
    ));
}

#[test]
fn open_sections_turn_end_to_nearer_end() {
    let d = doc();
    let s0 = [p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)];
    let same = [p(5.0, 0.0, 0.0), p(5.0, 10.0, 0.0)];
    let back = [p(5.0, 10.0, 0.0), p(5.0, 0.0, 0.0)];
    assert_eq!(
        open_section_turns(&[s0, same, back], &d).unwrap(),
        [false, false, true]
    );
    // A turned section is compared after its turn: back, then same again, turns again.
    assert_eq!(
        open_section_turns(&[s0, back, same], &d).unwrap(),
        [false, true, false]
    );
    let shut = [p(1.0, 1.0, 1.0), p(1.0, 1.0, 1.0)];
    assert_eq!(
        open_section_turns(&[s0, shut], &d).unwrap_err(),
        SheetBlendError::Unsupported(SheetBlendUnsupported::ClosedSection { section: 1 })
    );
}

#[test]
fn section_frames_outward_leave_square_to_the_edge() {
    let (a, ea, _, _) = step(false);
    let f = section_frames_outward(&a, &[ea], v(1.0, 0.0, 0.0), 3).unwrap();
    assert_eq!(f.len(), 3);
    for s in &f {
        let leave = s.leave;
        close(
            leave
                .normalized()
                .map_or(0.0, |l| Vec3::from(l).dot(v(1.0, 0.0, 0.0))),
            1.0,
            1e-12,
        );
        close(s.p.x, 10.0, 1e-12);
    }
    // In the plane, the frames ask for `leave` as given.
    let g = section_frames(&a, &[ea], v(1.0, 0.0, 0.0), 3, 0.5).unwrap();
    assert_eq!(g.len(), 3);
}

fn g2() -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    }
}

/// How fast the round leaves a sheet of the right corner (`z = 0` at `v = 0`,
/// `x = 0` at `v = 1`): the distances `h` and `h / 2` along `v` from its foot, as a ratio.
fn leave_ratio(s: &Surface, u: f64, from_start: bool, h: f64) -> f64 {
    let at = |d: f64| {
        let v = if from_start { d } else { 1.0 - d };
        let q = s.point(Point2::new(u, v));
        if from_start { q.z.abs() } else { q.x.abs() }
    };
    at(h) / at(0.5 * h)
}

#[test]
fn a_curvature_round_is_a_rolling_blend_of_contact_order_3() {
    let (a, b) = corner();
    let d = doc();
    let r = Length::from_mm(5.0);
    let f = Fillet::between(&a, &b, Size::Constant(r), g2(), &mut PlainCx::new().cx(&d)).unwrap();
    assert_eq!(f.round, Round::Rolling);
    assert_eq!(f.order, 3);
    close(f.radius.mm(), 5.0, 0.0);
    close(f.setbacks[0].mm(), 5.0, 1e-12);
    // The feet's series certify the span: the net is within a bound of the blend's surface.
    let NetProof::Certified { bound } = f.proof else {
        panic!("{:?}", f.proof);
    };
    assert!(bound > 0.0 && bound <= 1e-5, "{bound}");
    let face = f.made.body.face(f.made.faces).unwrap();
    let Surface::Procedural(p) = face.surface() else {
        panic!("not a procedural surface");
    };
    assert!(matches!(p.definition(), Definition::Blend(_)));
    let u = {
        let dom = p.net().domain();
        0.5 * (dom.x_interval().min() + dom.x_interval().max())
    };
    // The feet are the circle's contacts (5, y, 0) and (0, y, 5).
    let (q0, q1) = (
        face.surface().point(Point2::new(u, 0.0)),
        face.surface().point(Point2::new(u, 1.0)),
    );
    close(q0.x, 5.0, 1e-9);
    close(q0.z, 0.0, 1e-9);
    close(q1.x, 0.0, 1e-9);
    close(q1.z, 5.0, 1e-9);
    // Contact of order 3: the distance from each sheet falls at least as the cube of the
    // step (a circle's falls as the square, so halving the step divides it by 4). Between
    // two planes the cubic term vanishes too and it falls as the fourth power, as in the
    // pin's `two_planes_meet_the_section_at_order_n_plus_2`: halving divides it by 16.
    for from_start in [true, false] {
        let ratio = leave_ratio(face.surface(), u, from_start, 0.02);
        assert!((ratio - 16.0).abs() < 0.8, "{from_start}: {ratio}");
    }
    // The round stays in the corner's square.
    for i in 0..=10 {
        let q = face.surface().point(Point2::new(u, f64::from(i) / 10.0));
        assert!(
            q.x > -1e-9 && q.x < 5.0 + 1e-9 && q.z > -1e-9 && q.z < 5.0 + 1e-9,
            "{q:?}"
        );
    }
    // Along its edge, it is the same at every station.
    let (lo, hi) = (
        face.surface().point(Point2::new(u, 0.5)),
        face.surface().point(Point2::new(u + 3.0, 0.5)),
    );
    close(lo.x, hi.x, 1e-9);
    close(lo.z, hi.z, 1e-9);
    // The sheets cut back to the contacts as for a circular round.
    let done = with_cx(|cx| fillet_sheets(&a, &b, Size::Constant(r), g2(), cx)).unwrap();
    for s in &done.sheets {
        close(area_of(s), 15.0 * 10.0, 1e-8);
    }
    assert_eq!(done.fillet.round, Round::Rolling);
}

#[test]
fn a_chord_width_on_a_ring_is_the_same_torus() {
    // The ring and tube of `a_ring_on_a_tube_rounds_to_a_torus_quarter`, sized by the width
    // 5 sqrt 2 between the contacts (a right angle: radius 5) instead of by the radius.
    let (a, b) = ring_and_tube();
    let f = Fillet::between(
        &a,
        &b,
        Size::ChordWidth(Length::from_mm(5.0 * SQRT_2)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Torus);
    close(f.radius.mm(), 5.0, 1e-12);
}

#[test]
fn a_rolling_round_along_a_whole_circle_waits_for_the_seam() {
    let (a, b) = ring_and_tube();
    let e = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        g2(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Make(crate::MakeError::Unsupported(crate::Unsupported::NurbsFace))
    );
}

/// A chain along three faces of a block (the top-front edge, the front-right upright, the
/// bottom-right edge: no face bounds all three) takes each edge's own support face, where one
/// face bounding every edge was needed before.
#[test]
fn a_chain_along_several_faces_takes_a_support_face_for_each_edge() {
    let b = block(
        &Frame::WORLD,
        [10.0, 8.0, 6.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let chain = [
        edge_at(&b, p(5.0, 0.0, 6.0)),
        edge_at(&b, p(10.0, 0.0, 3.0)),
        edge_at(&b, p(10.0, 4.0, 0.0)),
    ];
    let leave = v(1.0, 1.0, 0.0);
    let frames = section_frames(&b, &chain, leave, 12, 0.5).unwrap();
    assert_eq!(frames.len(), 12);
    // The chain's ends and its corners.
    close(frames[0].p.x, 0.0, 1e-9);
    close(frames[0].p.z, 6.0, 1e-9);
    close(frames[11].p.y, 8.0, 1e-9);
    close(frames[11].p.z, 0.0, 1e-9);
    // On the top-front edge the top face holds all of `leave`; on every edge the frame's
    // direction lies in the face it was read from (a unit vector perpendicular to that face's
    // normal), and none runs along its edge.
    let first = Vec3::from(frames[0].leave.normalized().unwrap());
    close(
        first.dot(v(1.0, 1.0, 0.0).normalized().map(Vec3::from).unwrap()),
        1.0,
        1e-9,
    );
    for f in &frames {
        assert!(f.leave.length() > 0.5, "{:?}", f.leave);
    }
    // Every station of the same edge shares its support face: the leave direction is constant
    // along a straight edge of a plane face.
    let upright: Vec<_> = frames
        .iter()
        .filter(|f| (f.p.x - 10.0).abs() < 1e-9 && f.p.y.abs() < 1e-9 && f.p.z > 0.0 && f.p.z < 6.0)
        .collect();
    for w in upright.windows(2) {
        close(
            w[0].leave.dot(w[1].leave) / (w[0].leave.length() * w[1].leave.length()),
            1.0,
            1e-9,
        );
    }
    // A direction no face of an edge holds enough of is refused by name.
    let flat = section_frames(&b, &chain, v(1.0, 1.0, 1.0), 12, 0.9);
    assert!(matches!(
        flat,
        Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
    ));
}

/// `z = 0` over `x in [-20, 0], y in [0, 10]` and the cylinder of radius 10 about the line
/// `x = 10, z = 0` along `y`, over its quarter from the shared ruling `x = z = 0` up to
/// `(10, y, 10)`: it rises from the plane's edge, convex towards the plane (the
/// umbrella-scan-1 case).
fn plane_beside_cylinder() -> (Brep, Brep) {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [-20.0, 0.0],
        [0.0, 10.0],
    );
    let frame = Frame::new(p(10.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
    let (lo, hi) = (
        cyl.from_step(Point2::new(PI, 0.0)),
        cyl.from_step(Point2::new(1.5 * PI, 10.0)),
    );
    let b = face(
        &Surface::Cylinder(cyl),
        &bx([lo.x, hi.x], [lo.y, hi.y]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    (a, b)
}

/// PF2967: a plane beside a cylinder along its ruling rounds to the exact cylinder the ball
/// sweeps (the line class of 80 §16), where it was refused as a rolling ball. Truth: the
/// ball of radius 2 stands 2 above the plane and 12 from the cylinder's axis, so its centre
/// is `(10 - sqrt(140), y, 2)`; the round turns from straight down to the cylinder's axis,
/// `acos(1/6)` at radius 2, over the edge's 10 (the pin's `fillet_sheets`: 28.066964951504108).
#[test]
fn a_plane_beside_a_cylinder_rounds_to_the_exact_cylinder() {
    let (a, b) = plane_beside_cylinder();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(2.0)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Cylinder);
    assert_eq!(f.proof, NetProof::Certified { bound: 0.0 });
    let cx = 10.0 - 140f64.sqrt();
    let truth = 2.0 * 10.0 * scx_num::fmath::acos(1.0 / 6.0);
    close(area_of(&f.made.body), truth, 1e-9);
    let Surface::Cylinder(round) = f.made.body.faces().next().unwrap().surface().clone() else {
        panic!("a cylinder");
    };
    close(round.radius().mm(), 2.0, 1e-12);
    let o = round.frame().origin();
    close(o.x, cx, 1e-12);
    close(o.z, 2.0, 1e-12);
    // The contacts: the plane's straight below the centre, the cylinder's on the line from
    // its axis to the centre, 10 out.
    let mid = |c: &Contact| c.curve.point(0.5 * (c.interval.min() + c.interval.max()));
    let on_plane = mid(&f.contacts[0]);
    close(on_plane.x, cx, 1e-12);
    close(on_plane.z, 0.0, 1e-12);
    let on_cylinder = mid(&f.contacts[1]);
    let out = v(cx - 10.0, 0.0, 2.0) * (10.0 / 12.0);
    close(on_cylinder.x, 10.0 + out.x, 1e-12);
    close(on_cylinder.z, out.z, 1e-12);
    close(f.setbacks[0].mm(), -cx, 1e-12);
    close(
        f.setbacks[1].mm(),
        on_cylinder.distance(p(0.0, on_cylinder.y, 0.0)),
        1e-12,
    );
    // Each contact is on the round.
    for c in [on_plane, on_cylinder] {
        close(c.distance(p(cx, c.y, 2.0)), 2.0, 1e-12);
    }
    // Cut back: the plane loses the strip of the setback, the cylinder the turn `alpha` from
    // the shared ruling to the contact's (`cos alpha = sqrt(140) / 12`).
    let cut = with_cx(|cx| {
        fillet_sheets(
            &a,
            &b,
            Size::Constant(Length::from_mm(2.0)),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    close(area_of(&cut.fillet.made.body), truth, 1e-9);
    close(area_of(&cut.sheets[0]), (20.0 + cx) * 10.0, 1e-9);
    let alpha = scx_num::fmath::acos(140f64.sqrt() / 12.0);
    close(
        area_of(&cut.sheets[1]),
        10.0 * (FRAC_PI_2 - alpha) * 10.0,
        1e-9,
    );
    // A smooth section along a cylinder is the general rolling ball, not built here.
    let e = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(2.0)),
        g2(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Unsupported(SheetBlendUnsupported::RollingBall)
    );
}

/// The same with the sheets swapped, and with the cylinder curving back over the plane (its
/// axis `x = -10, z = 0`): the ball inside it, 8 from the axis, so its centre is
/// `(sqrt(60) - 10, y, 2)` and the round turns `acos(-1/4)`.
#[test]
fn a_plane_inside_a_cylinder_and_the_swapped_order_round_exactly() {
    let (a, b) = plane_beside_cylinder();
    let r2 = || (Size::Constant(Length::from_mm(2.0)), Section::Circle);
    let swapped = Fillet::between(&b, &a, r2().0, r2().1, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(swapped.round, Round::Cylinder);
    close(
        area_of(&swapped.made.body),
        2.0 * 10.0 * scx_num::fmath::acos(1.0 / 6.0),
        1e-9,
    );
    let frame = Frame::new(p(-10.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
    let (lo, hi) = (
        cyl.from_step(Point2::new(-FRAC_PI_2, 0.0)),
        cyl.from_step(Point2::new(0.0, 10.0)),
    );
    let inside = face(
        &Surface::Cylinder(cyl),
        &bx([lo.x, hi.x], [lo.y, hi.y]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let f = Fillet::between(&a, &inside, r2().0, r2().1, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(f.round, Round::Cylinder);
    close(
        area_of(&f.made.body),
        2.0 * 10.0 * scx_num::fmath::acos(-0.25),
        1e-9,
    );
    let Surface::Cylinder(round) = f.made.body.faces().next().unwrap().surface().clone() else {
        panic!("a cylinder");
    };
    close(round.frame().origin().x, 60f64.sqrt() - 10.0, 1e-12);
    close(round.frame().origin().z, 2.0, 1e-12);
}

/// The bilinear NURBS sheet `z = 0` over `x in [-10, 10], y in [0, 10]`.
fn nurbs_flat() -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [-10.0, 0.0, 0.0],
            [-10.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
    )
    .unwrap();
    let s = NurbsSurface::new(k(), k(), net, None).unwrap();
    crate::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// PF2967: a NURBS sheet proved planar crosses a plane as its plane does: the quarter
/// cylinder of radius 5 over the crossing's 10 (`pi/2 * 5 * 10`; the pin's `fillet_crossing`
/// on the same sheet from `ruled`: 78.53981633974483), where it was refused as a NURBS sheet.
#[test]
fn a_planar_nurbs_sheet_crossing_a_plane_rounds_as_its_plane() {
    let a = nurbs_flat();
    assert!(matches!(
        a.faces().next().unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let b = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [-10.0, 10.0],
        [-10.0, 0.0],
    );
    let r5 = Size::Constant(Length::from_mm(5.0));
    let x = with_cx(|cx| fillet_crossing(&a, &b, [SheetSide::Front; 2], r5, Section::Circle, cx))
        .unwrap();
    assert_eq!(x.fillet.fillet.round, Round::Cylinder);
    close(area_of(&x.fillet.fillet.made.body), FRAC_PI_2 * 50.0, 1e-9);
    // The NURBS part kept is the half in front of `x = 0`, cut back by the setback 5.
    close(area_of(&x.parts[0]), 100.0, 1e-9);
    close(area_of(&x.fillet.sheets[0]), 50.0, 1e-9);
}

/// PF2967: a planar NURBS sheet meeting a plane along its straight (degree-1 NURBS) side
/// rounds as the plane corner does (the pin's `fillet_sheets` on a spline flat corner:
/// 78.53981633974482); a NURBS sheet that is not planar is still refused by name.
#[test]
fn a_planar_nurbs_corner_rounds_and_a_curved_one_is_refused() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let a = nurbs_flat();
    // `x = -10` over `y, z in [0, 10]`, standing on the NURBS sheet's side `x = -10`.
    let b = flat(
        p(-10.0, 0.0, 0.0),
        v(-1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let r5 = Size::Constant(Length::from_mm(5.0));
    let f = Fillet::between(
        &a,
        &b,
        r5.clone(),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Cylinder);
    close(area_of(&f.made.body), FRAC_PI_2 * 50.0, 1e-9);
    let cut = with_cx(|cx| fillet_sheets(&a, &b, r5.clone(), Section::Circle, cx)).unwrap();
    close(area_of(&cut.sheets[0]), 150.0, 1e-9);
    close(area_of(&cut.sheets[1]), 50.0, 1e-9);
    // One corner lifted (a saddle): the net is not planar, its side `x = -10` still a line.
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [-10.0, 0.0, 0.0],
            [-10.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 3.0],
        ],
    )
    .unwrap();
    let s = NurbsSurface::new(k(), k(), net, None).unwrap();
    let bump = crate::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = Fillet::between(
        &bump,
        &b,
        r5.clone(),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Unsupported(SheetBlendUnsupported::NurbsSheet)
    );
    let cross = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [-10.0, 10.0],
        [-10.0, 0.0],
    );
    let e = with_cx(|cx| {
        fillet_crossing(
            &bump,
            &cross,
            [SheetSide::Front; 2],
            r5,
            Section::Circle,
            cx,
        )
    })
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Unsupported(SheetBlendUnsupported::NurbsSheet)
    );
}

/// A cylinder of radius 5, 10 high, and its upper rim in one closed edge.
fn cylinder_rim() -> (Brep, EdgeId) {
    let c = crate::cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let rim = c
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.min()).z - 10.0).abs() < 1e-9
                    && (curve.point(interval.max()).z - 10.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (c, rim)
}

/// A section held by position alone takes the stations `section_frames` reads, point for point,
/// leaves along the unit of `leave` and bends nowhere; along a sheet's own normal, where
/// `section_frames` has no face to leave in, the stations are still given (the pin's
/// `section_positions_take_the_frames_stations_and_read_no_face`, #23379).
#[test]
fn section_positions_take_the_frames_stations_and_read_no_face() {
    let (c, rim) = cylinder_rim();
    let down = v(0.0, 0.0, -1.0);
    let frames = section_frames(&c, &[rim], down, 9, 0.5).unwrap();
    let held = section_positions(&c, &[rim], v(0.0, 0.0, -5.0), 9).unwrap();
    assert_eq!(held.len(), 9);
    for (h, f) in held.iter().zip(&frames) {
        assert_eq!(h.p, f.p);
        assert_eq!(h.leave, down);
        assert_eq!((h.bend, h.bend_change), (Vec3::ZERO, Vec3::ZERO));
    }
    // A flat sheet's edge along y at x = 0, left along the sheet's normal.
    let sheet = flat(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X, [0.0, 4.0], [-1.0, 1.0]);
    let edge = edge_at(&sheet, p(0.0, 0.0, 0.0));
    assert!(section_frames(&sheet, &[edge], Vec3::Z, 5, 0.5).is_err());
    let held = section_positions(&sheet, &[edge], Vec3::Z, 5).unwrap();
    assert_eq!(held.len(), 5);
    let mut ys: Vec<f64> = held.iter().map(|h| h.p.y).collect();
    ys.sort_by(f64::total_cmp);
    for (i, (h, y)) in held.iter().zip(&ys).enumerate() {
        assert!(h.p.x.abs() < 1e-12 && h.p.z.abs() < 1e-12, "{:?}", h.p);
        #[allow(clippy::cast_precision_loss)] // a station count
        let want = -1.0 + 0.5 * i as f64;
        assert!((y - want).abs() < 1e-9, "{ys:?}");
        assert_eq!(h.leave, Vec3::Z);
        assert_eq!((h.bend, h.bend_change), (Vec3::ZERO, Vec3::ZERO));
    }
}

/// The refusals of a section held by position: its station count, a `leave` not finite or of
/// no length, a chain that is empty or does not join (the pin's
/// `malformed_position_queries_are_refused`, #23379).
#[test]
fn malformed_position_queries_are_refused() {
    let b = block(
        &Frame::WORLD,
        [20.0, 10.0, 5.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let top_front = edge_at(&b, p(10.0, 0.0, 5.0));
    let bottom_back = edge_at(&b, p(10.0, 10.0, 0.0));
    let refused = |r| SheetBlendError::Refused(r);
    assert_eq!(
        section_positions(&b, &[top_front], Vec3::Y, 1),
        Err(refused(SheetBlendRefusal::Stations { count: 1 }))
    );
    for bad in [
        v(f64::NAN, 0.0, 1.0),
        v(f64::INFINITY, 0.0, 0.0),
        Vec3::ZERO,
    ] {
        assert_eq!(
            section_positions(&b, &[top_front], bad, 5),
            Err(refused(SheetBlendRefusal::NotFinite))
        );
    }
    assert_eq!(
        section_positions(&b, &[], Vec3::Y, 5),
        Err(refused(SheetBlendRefusal::NoChain))
    );
    assert!(matches!(
        section_positions(&b, &[top_front, bottom_back], Vec3::Y, 5),
        Err(SheetBlendError::Refused(
            SheetBlendRefusal::NotChained { .. }
        ))
    ));
}

/// A bicubic sheet over `u, v in [0, 2]` with an inner knot at 1 in each, joined there in
/// tangent only: `x = 10 u - 5 v`, `y = 10 v`, flat for `u <= 1` and `v >= 1` and bent past
/// either. The face kept is the flat quarter `u in [0, 1], v in [1, 2]`.
fn flat_quarter_of_a_bent_sheet() -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    // the control values of the parameter itself, and of a bend past the knot
    let at = [0.0, 1.0 / 3.0, 2.0 / 3.0, 4.0 / 3.0, 5.0 / 3.0, 2.0];
    let bent = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    let mut points = Vec::new();
    for (u, zu) in at.iter().zip(bent) {
        for (v, zv) in at.iter().zip(bent.iter().rev()) {
            points.push([10.0 * u - 5.0 * v, 10.0 * v, zu + zv]);
        }
    }
    let s = NurbsSurface::new(k(), k(), Net::new(6, 6, points).unwrap(), None).unwrap();
    face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bx([0.0, 1.0], [1.0, 2.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A face trimmed at a knot its surface bends past is left as the face is, flat, and not as the
/// part cut away: also at the edge's end on the other knot, where straight back into the face
/// across a slanting edge is past that knot.
#[test]
fn frames_out_of_a_trimmed_face_read_the_face_s_own_side() {
    let a = flat_quarter_of_a_bent_sheet();
    let edge = edge_at(&a, p(2.5, 15.0, 0.0));
    let out = v(2.0, 1.0, 0.0);
    for f in [
        section_frames_outward(&a, &[edge], out, 5).unwrap(),
        section_frames(&a, &[edge], out, 5, 0.5).unwrap(),
    ] {
        assert_eq!(f.len(), 5);
        for s in &f {
            assert!(s.leave.dot(out) > 0.0);
            close(s.bend.length(), 0.0, 1e-12);
            close(s.bend_change.length(), 0.0, 1e-12);
        }
    }
}

/// Left over the face instead of out of it, the span the frame runs into is the face's own.
#[test]
fn frames_over_a_trimmed_face_read_the_face_too() {
    let a = flat_quarter_of_a_bent_sheet();
    let edge = edge_at(&a, p(2.5, 15.0, 0.0));
    let f = section_frames(&a, &[edge], v(-1.0, 0.0, 0.0), 5, 0.5).unwrap();
    for s in &f {
        close(s.bend.length(), 0.0, 1e-12);
    }
}

/// The curvature-continuous blend from the flat face to a flat face level with it is flat.
#[test]
fn a_g2_blend_from_a_trimmed_face_continues_the_face() {
    let a = flat_quarter_of_a_bent_sheet();
    let ea = edge_at(&a, p(2.5, 15.0, 0.0));
    // the same slanted edge 20 further along x
    let along = v(-5.0, 10.0, 0.0);
    let b = flat(
        p(25.0, 10.0, 0.0),
        v(0.0, 0.0, 1.0),
        along,
        [0.0, along.length()],
        [-10.0, 0.0],
    );
    let eb = edge_at(&b, p(22.5, 15.0, 0.0));
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G2,
    };
    let made = blend_edges(
        side(&a, ea),
        side(&b, eb),
        5,
        [0.0, 0.0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let body = &made.made.body;
    let s = body.faces().next().unwrap().surface();
    for i in 0..=8 {
        for k in 0..=8 {
            let uv = Point2::new(f64::from(i) / 8.0, f64::from(k) / 8.0);
            close(s.point(uv).z, 0.0, 1e-9);
        }
    }
}

/// The side an edge's own way picks does not hang on the scale of a parameter: with `v` stretched
/// ten thousand million times, a face that lies ahead in `u` from the edge's end is still read
/// there, flat, and not on the bent side behind.
#[test]
fn the_face_s_side_is_found_on_a_stretched_parameter() {
    use super::frames::frame_at;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = |s: f64| {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        KnotVector::new(3, knots.iter().map(|t| t * s).collect()).unwrap()
    };
    let at = [0.0, 1.0 / 3.0, 2.0 / 3.0, 4.0 / 3.0, 5.0 / 3.0, 2.0];
    let bent = [5.0, 5.0, 0.0, 0.0, 0.0, 0.0];
    let mut points = Vec::new();
    for (u, z) in at.iter().zip(bent) {
        for w in at {
            points.push([10.0 * u, 10.0 * w, z]);
        }
    }
    let net = || Net::new(6, 6, points.clone()).unwrap();
    for stretch in [1.0, 1e10] {
        let s = NurbsSurface::new(k(1.0), k(stretch), net(), None).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(s));
        // the start of an edge along (1, 1, 0), the face to its left
        let within = KeptSide::new([0.1, 0.1 * stretch], Some(1.0));
        let uv = Point2::new(1.0, 0.5 * stretch);
        let f = frame_at(&s, uv, s.point(uv), v(1.0, -1.0, 0.0), &within).unwrap();
        close(f.bend.length(), 0.0, 1e-12);
    }
}

/// Where a slanting edge crosses a knot, its face lies on both sides of it: a frame reads the
/// one it runs through, over the face or back over it from outside.
#[test]
fn a_frame_from_a_slanting_edge_reads_the_side_it_runs_through() {
    use super::frames::frame_at;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let at = [0.0, 1.0 / 3.0, 2.0 / 3.0, 4.0 / 3.0, 5.0 / 3.0, 2.0];
    // flat for u <= 1, bent past it
    let bent = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    let points = at
        .iter()
        .zip(bent)
        .flat_map(|(u, z)| at.map(|w| [10.0 * u, 10.0 * w, z]))
        .collect();
    let s = NurbsSurface::new(k(), k(), Net::new(6, 6, points).unwrap(), None).unwrap();
    let s = Surface::Nurbs(std::sync::Arc::new(s));
    // an edge along (1, 1, 0), the face to its left
    let within = KeptSide::new([0.1, 0.1], None);
    let uv = Point2::new(1.0, 0.5);
    for (leave, bends) in [
        (v(1.0, 2.0, 0.0), true),
        (v(-1.0, 1.0, 0.0), false),
        (v(1.0, -1.0, 0.0), false),
        (v(-1.0, -2.0, 0.0), true),
    ] {
        let f = frame_at(&s, uv, s.point(uv), leave, &within).unwrap();
        assert_eq!(f.bend.length() > 1e-3, bends, "{leave:?}: {:?}", f.bend);
    }
}

/// A face trimmed along a sharp fold of its surface is left as the face is, whichever way the
/// other side of the fold goes: here it doubles back, so that a direction into the face on one
/// side of the fold is one out of it on the other.
#[test]
fn frames_at_a_fold_are_the_kept_side_s() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let w = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [[1.0, -1.0], [0.0, 0.0], [1.0, 0.0]];
    let points = rows
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let s = NurbsSurface::new(u, w, Net::new(3, 2, points).unwrap(), None).unwrap();
    let a = face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bx([0.0, 1.0], [0.0, 1.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let edge = edge_at(&a, p(0.0, 0.5, 0.0));
    let into = v(1.0, 0.0, -1.0) * (1.0 / SQRT_2);
    let x = v(1.0, 0.0, 0.0);
    for (frames, want) in [
        (section_frames(&a, &[edge], x, 5, 0.5), into),
        (frames_across(&a, &[edge], x, 5, 0.5), into),
        (section_frames_outward(&a, &[edge], x, 5), -into),
    ] {
        for f in frames.unwrap() {
            close(f.leave.dot(want), 1.0, 1e-12);
            close(f.bend.length(), 0.0, 1e-12);
        }
    }
}

/// Also where the part cut away stands square to the way out of the face.
#[test]
fn frames_at_a_square_fold_leave_the_kept_side() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let w = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [[-1.0, 0.0], [0.0, 0.0], [0.0, 1.0]];
    let points = rows
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let s = NurbsSurface::new(u, w, Net::new(3, 2, points).unwrap(), None).unwrap();
    let a = face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bx([0.0, 1.0], [0.0, 1.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let edge = edge_at(&a, p(0.0, 0.5, 0.0));
    let x = v(1.0, 0.0, 0.0);
    for f in section_frames_outward(&a, &[edge], x, 5).unwrap() {
        close(f.leave.dot(x), 1.0, 1e-12);
        close(f.bend.length(), 0.0, 1e-12);
    }
}

/// The side a blend leaves its chain on is the one the given direction lies on over the chain's
/// length, not over its parameter: a quarter of a flat ellipse is mostly its long, slow side.
#[test]
fn a_chain_s_side_is_weighed_by_its_length() {
    let (o, e, n) = (
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(0.0, 1.0),
    );
    let rim = Segment::Ellipse {
        centre: o,
        major: e - o,
        ratio: 0.1,
        start: e,
        end: n,
        sense: Sense::Forward,
    };
    let sides = vec![
        rim,
        Segment::Line { start: n, end: o },
        Segment::Line { start: o, end: e },
    ];
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let plane = Plane::new(Frame::WORLD);
    let a = face(
        &Surface::Plane(plane),
        &Bound::Region(region),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let edge = edge_at(&a, p(10.0 / SQRT_2, 1.0 / SQRT_2, 0.0));
    for (toward, out) in [
        (v(1.0, -0.15, 0.0), -1.0),
        (v(1.0, -0.05, 0.0), 1.0),
        (v(-1.0, 0.15, 0.0), 1.0),
    ] {
        for f in frames_across(&a, &[edge], toward, 9, 0.5).unwrap() {
            let normal = v(f.p.x / 100.0, f.p.y, 0.0);
            assert!(out * f.leave.dot(normal) > 0.0, "{toward:?}: {f:?}");
        }
    }
}

/// A direction that lies only a little to one side of a straight edge still says which.
#[test]
fn a_straight_edge_is_left_on_the_side_barely_given() {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let edge = edge_at(&a, p(10.0, 5.0, 0.0));
    for x in [-1.0, 1.0] {
        let toward = v(0.0005 * x, 1.0, 0.0);
        for f in frames_across(&a, &[edge], toward, 5, 0.5).unwrap() {
            close(f.leave.dot(v(x, 0.0, 0.0)), 1.0, 1e-12);
        }
    }
}

/// A direction along a straight edge gives neither side, whatever its rounding says: the blend
/// goes out of the face.
#[test]
fn a_straight_edge_is_left_outward_along_itself() {
    for (z, along) in [
        (v(-1.0, -2.0, 3.0), v(1.0, 1.0, 1.0)),
        (v(3.0, -1.0, 0.7), v(0.1, 1.0, 1.0)),
        (v(0.3, 0.1, -0.4), v(1.0, 1.0, 1.0)),
    ] {
        let at = p(1000.1, -300.7, 70.3);
        let a = flat(at, z, along, [0.0, 10.0], [0.0, 10.0]);
        let x = along * (1.0 / along.length());
        let across = z.cross(along);
        let across = across * (1.0 / across.length());
        for (w, out) in [(0.0, -across), (10.0, across)] {
            let edge = edge_at(&a, at + x * 5.0 + across * w);
            for toward in [along, -along] {
                for f in frames_across(&a, &[edge], toward, 5, 0.5).unwrap() {
                    close(f.leave.dot(out), 1.0, 1e-9);
                }
            }
        }
    }
}

/// A chain's side also holds where one stretch of a rim's parameter turns past half way round:
/// five sixths of a ring, two thirds of it in the first few hundredths of its parameter.
#[test]
fn a_chain_s_side_holds_past_a_half_turn_in_little_parameter() {
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let mut knots = vec![0.0; 3];
    for k in [0.005, 0.01, 0.015, 0.038] {
        knots.extend([k, k]);
    }
    knots.extend([1.0; 3]);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..11_i32 {
        let angle = (f64::from(i) * 30.0 - 150.0).to_radians();
        // every other point is where the tangents of a sixth of the ring meet
        let w = if i % 2 == 0 { 1.0 } else { 0.75_f64.sqrt() };
        for radius in [5.0, 10.0] {
            let r = radius / w;
            points.push([r * fmath::cos(angle), r * fmath::sin(angle), 0.0]);
            weights.push(w);
        }
    }
    let s = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(11, 2, points).unwrap(),
        Some(Net::new(11, 2, weights).unwrap()),
    )
    .unwrap();
    let a = face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bx([0.0, 1.0], [0.0, 1.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let rim = a
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 1.0].iter().all(|k| {
                let t = interval.min() + k * (interval.max() - interval.min());
                (curve.point(t).distance(p(0.0, 0.0, 0.0)) - 10.0).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    for out in [1.0, -1.0] {
        let toward = v(out, 0.0, 0.0);
        for f in frames_across(&a, &[rim], toward, 9, 0.5).unwrap() {
            assert!(out * f.leave.dot(f.p - p(0.0, 0.0, 0.0)) > 0.0, "{f:?}");
        }
    }
}

/// Edges walked against their curves count towards a chain's side as those walked along them.
#[test]
fn a_chain_s_side_holds_over_edges_walked_backwards() {
    use super::frames::Walk;
    use super::uses::Uses;
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let sides = [
        (p(10.0, 5.0, 0.0), v(1.0, 0.0, 0.0)),
        (p(5.0, 10.0, 0.0), v(0.0, 1.0, 0.0)),
        (p(0.0, 5.0, 0.0), v(-1.0, 0.0, 0.0)),
        (p(5.0, 0.0, 0.0), v(0.0, -1.0, 0.0)),
    ];
    let f = a.faces().next().unwrap().id();
    for i in 0..4 {
        let ((p0, n0), (p1, n1)) = (sides[i], sides[(i + 1) % 4]);
        for chain in [[p0, p1], [p1, p0]] {
            let walk = Walk::new(&a, &chain.map(|q| edge_at(&a, q))).unwrap();
            let toward = n0 + n1;
            let out = |toward| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut uses = Uses::new(&a, &mut budget, &stop);
                walk.leaves_outward(&mut uses, [Some(f); 2], toward)
            };
            assert!(out(toward).unwrap());
            assert!(!out(-toward).unwrap());
        }
    }
}

/// The flat ring sheet between the radii 5 and 10 about z from the angle `from` through `turn`,
/// its arcs in `parts` edges, or the whole ring where `turn` is a whole turn: the sheet and its
/// rim of radius `r` in order.
fn rim(r: f64, from: f64, turn: f64, parts: usize) -> (Brep, Vec<EdgeId>) {
    let at = |r: f64, a: f64| Point2::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a));
    let o = Point2::new(0.0, 0.0);
    let cut = |i: usize| from + turn * f64::from(u32::try_from(i).unwrap()) / parts as f64;
    let arcs = |r: f64, back: bool| -> Vec<Segment> {
        (0..parts)
            .map(|i| {
                if back {
                    let i = parts - i;
                    Segment::arc(o, at(r, cut(i)), at(r, cut(i - 1)), Sense::Reversed)
                } else {
                    Segment::arc(o, at(r, cut(i)), at(r, cut(i + 1)), Sense::Forward)
                }
            })
            .collect()
    };
    let whole = turn >= TAU;
    let region = if whole {
        Region::new(arcs(10.0, false), vec![arcs(5.0, true)], doc().resolution())
    } else {
        let mut outer = arcs(10.0, false);
        outer.push(Segment::line(at(10.0, from + turn), at(5.0, from + turn)));
        outer.extend(arcs(5.0, true));
        outer.push(Segment::line(at(5.0, from), at(10.0, from)));
        Region::new(outer, vec![], doc().resolution())
    };
    let b = face(
        &Surface::Plane(Plane::new(Frame::WORLD)),
        &Bound::Region(region.unwrap()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let edges = (0..parts)
        .map(|i| {
            let m = at(r, 0.5 * (cut(i) + cut(i + 1)));
            edge_at(&b, p(m.x, m.y, 0.0))
        })
        .collect();
    (b, edges)
}

/// Whether the frames across `chain` all leave away from the axis (`true`) or all towards it.
fn away(b: &Brep, chain: &[EdgeId], toward: Vec3) -> bool {
    let f = frames_across(b, chain, toward, 65, 0.2).unwrap();
    let out: Vec<f64> = f
        .iter()
        .map(|f| f.leave.dot(f.p - Point3::new(0.0, 0.0, 0.0)) / f.p.to_vec().length())
        .collect();
    for o in &out {
        close(o.abs(), 1.0, 1e-9);
        assert!((o * out[0]) > 0.0, "the side flips: {out:?}");
    }
    out[0] > 0.0
}

/// A whole flat ring faces every way alike: the outer rim is left outward and the inner one into
/// the hole, whatever way is asked, wherever the chain starts, whichever way it runs and however
/// its edges are split.
#[test]
fn a_whole_rim_is_left_out_of_its_face_whatever_is_asked() {
    for parts in [2, 3, 7] {
        for from in [0.0, 0.4, 2.0] {
            for (r, want) in [(10.0, true), (5.0, false)] {
                let (b, ring) = rim(r, from, TAU, parts);
                for turn in 0..12 {
                    let a = f64::from(turn) * 0.55;
                    for z in [0.0, 1.0, -3.0] {
                        let toward = v(scx_num::fmath::cos(a), scx_num::fmath::sin(a), z);
                        for start in 0..parts {
                            let mut c = ring.clone();
                            c.rotate_left(start);
                            assert_eq!(away(&b, &c, toward), want, "{parts} {from} {r} {toward:?}");
                            c.reverse();
                            assert_eq!(away(&b, &c, toward), want, "reversed {toward:?}");
                        }
                    }
                }
            }
        }
    }
}

/// An open rim is left on one side all along it: the side the other sheet lies on for the rim as
/// a whole, and out of its face, as a whole ring is, once its gap is small.
#[test]
fn an_open_rim_is_left_on_one_side_past_a_half_and_nearly_a_whole_turn() {
    for degrees in [
        30.0_f64, 100.0, 179.0, 181.0, 200.0, 270.0, 300.0, 340.0, 359.0,
    ] {
        for parts in [1, 2, 5] {
            let turn = degrees.to_radians();
            for (r, out) in [(10.0, true), (5.0, false)] {
                let (b, chain) = rim(r, -0.5 * turn, turn, parts);
                let mut back = chain.clone();
                back.reverse();
                for c in [&chain, &back] {
                    let nearly = degrees > 330.0;
                    // towards the rim's middle, then over its gap
                    let ways = [v(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0)].map(|t| away(&b, c, t));
                    let want = if nearly { [out; 2] } else { [true, false] };
                    assert_eq!(ways, want, "{degrees} {parts} {r}");
                }
            }
        }
    }
}

/// A rim that lies wholly on one side of the way asked keeps that side, over its face too.
#[test]
fn a_rim_that_never_turns_away_is_left_the_way_it_is_asked() {
    for parts in [1, 3] {
        let (b, chain) = rim(10.0, -1.2, 2.4, parts);
        for a in [-0.3_f64, 0.0, 0.3] {
            let toward = v(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.5);
            assert!(away(&b, &chain, toward));
            assert!(!away(&b, &chain, -toward));
        }
    }
}

/// A whole ring below or above the other sheet is left out of its one face as from any other
/// side; an open rim there has no side it is left towards.
#[test]
fn a_whole_rim_is_left_out_of_its_face_straight_up_and_an_open_one_is_refused() {
    for z in [1.0, -1.0] {
        let up = v(0.0, 0.0, z);
        for parts in [2, 3] {
            for (r, want) in [(10.0, true), (5.0, false)] {
                let (b, ring) = rim(r, 0.4, TAU, parts);
                assert_eq!(away(&b, &ring, up), want, "{parts} {r} {z}");
            }
            let (b, open) = rim(10.0, 0.4, 5.0, parts);
            assert!(matches!(
                frames_across(&b, &open, up, 9, 0.2),
                Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
            ));
            // out along an edge and back is no way round
            assert!(matches!(
                frames_across(&b, &[open[0], open[0]], up, 9, 0.2),
                Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
            ));
        }
    }
}

/// A torus's outer equator closes on one face, which goes on past it on both sides: it bounds
/// nothing, so no side is its outside and square to its normal alone it is not left.
#[test]
fn a_seam_is_no_rim_of_its_one_face() {
    let mm = Length::from_mm;
    let b = with_cx(|cx| crate::torus(&Frame::WORLD, mm(10.0), mm(2.0), cx))
        .unwrap()
        .body;
    let flat = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        (0..8).all(|i| {
            let q = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
            q.z.abs() < 1e-9
        })
    };
    let equator: Vec<EdgeId> = b.edges().filter(flat).map(scx_brep::Edge::id).collect();
    assert_eq!(equator.len(), 1);
    for toward in [v(1.0, 0.0, 0.0), v(-1.0, 0.0, 0.0)] {
        assert!(matches!(
            frames_across(&b, &equator, toward, 9, 0.2),
            Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
        ));
    }
}

/// The least share of the way a face must keep is a number in `[0, 1]`, for a whole ring too.
#[test]
fn a_least_share_outside_its_range_is_refused() {
    let (b, ring) = rim(10.0, 0.4, TAU, 2);
    for least in [f64::NAN, f64::INFINITY, -0.1, 2.0] {
        let line = ChainLine::new(
            &b,
            &ring,
            true,
            v(0.0, 0.0, 1.0),
            Leave::Across,
            least,
            EndOrder::G1,
            doc().resolution(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(matches!(
            line.map(|_| ()),
            Err(SheetBlendError::Refused(SheetBlendRefusal::NotFinite))
        ));
    }
}

/// A closed rim whose curve runs at an uneven speed is a whole ring too: it is left out of its
/// face whatever way is asked.
#[test]
fn a_closed_rim_of_uneven_speed_is_left_out_of_its_face() {
    let at = |x, y| Point2::new(x, y);
    let outer = vec![
        Segment::cubic(
            at(-10.0, 0.0),
            at(-10.0, -1.0),
            at(-9.0, -10.0),
            at(10.0, -10.0),
        ),
        Segment::line(at(10.0, -10.0), at(10.0, 0.0)),
        Segment::line(at(10.0, 0.0), at(-10.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let b = face(
        &Surface::Plane(Plane::new(Frame::WORLD)),
        &Bound::Region(region),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let chain: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    for turn in 0..12 {
        let a = f64::from(turn) * 0.55;
        let toward = v(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0);
        for f in frames_across(&b, &chain, toward, 33, 0.2).unwrap() {
            let from_inside = f.p - p(3.0, -3.0, 0.0);
            assert!(f.leave.dot(from_inside) > 0.0, "{toward:?}: {f:?}");
        }
    }
}

/// A strip swept round z by arcs of `turns` degrees from `from` degrees, the spans of its
/// parameter ending at `ends`, and its outer or upper rim: from the radius 5 to 10 in the plane
/// `z = 0`, or, a `wall`, from `z = 0` to 5 on the cylinder of radius 10.
fn uneven_strip(from: f64, turns: &[f64], ends: &[f64], wall: bool) -> (Brep, EdgeId) {
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let mut knots = vec![0.0; 3];
    for &k in ends {
        knots.extend([k, k]);
    }
    knots.push(ends[ends.len() - 1]);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    let mut put = |degrees: f64, w: f64| {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        for (r, z) in if wall {
            [(10.0, 0.0), (10.0, 5.0)]
        } else {
            [(5.0, 0.0), (10.0, 0.0)]
        } {
            points.push([r / w * cos, r / w * sin, z]);
            weights.push(w);
        }
    };
    let mut at = from;
    put(at, 1.0);
    for turn in turns {
        // where the tangents at the arc's ends meet
        put(at + 0.5 * turn, fmath::cos((0.5 * turn).to_radians()));
        at += turn;
        put(at, 1.0);
    }
    let n = 2 * turns.len() + 1;
    let s = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, points).unwrap(),
        Some(Net::new(n, 2, weights).unwrap()),
    )
    .unwrap();
    let last = ends[ends.len() - 1];
    let b = face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bx([0.0, last], [0.0, 1.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let half = (from + 0.5 * turns[0]).to_radians();
    let on = p(
        10.0 * fmath::cos(half),
        10.0 * fmath::sin(half),
        if wall { 5.0 } else { 0.0 },
    );
    let rim = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => curve.point(0.5 * ends[0]).distance(on) < 1e-9,
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (b, rim)
}

/// Where the spans of a strip of six arcs end: evenly, and nearly all of the turn in the first or
/// the last hundredths, millionths or 1e-12 of the parameter.
fn uneven_ends() -> Vec<[f64; 6]> {
    let mut out = vec![[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]];
    for k in [1e-2, 1e-6, 1e-12] {
        out.push([k, 2.0 * k, 3.0 * k, 4.0 * k, 5.0 * k, 1.0]);
        out.push([
            1.0,
            1.0 + k,
            1.0 + 2.0 * k,
            1.0 + 3.0 * k,
            1.0 + 4.0 * k,
            1.0 + 5.0 * k,
        ]);
    }
    out
}

/// A flat rim that runs almost all round faces both ways alike however uneven its knots are: it
/// is left out of its face towards its gap too. One of 300 degrees keeps the side asked.
#[test]
fn a_nearly_whole_rim_of_uneven_knots_is_left_out_of_its_face() {
    for (turns, towards_gap) in [
        ([60.0, 60.0, 60.0, 60.0, 60.0, 59.0], true),
        ([60.0, 60.0, 60.0, 60.0, 60.0, 40.0], true),
        ([50.0; 6], false),
    ] {
        let whole: f64 = turns.iter().sum();
        for ends in uneven_ends() {
            let (b, rim) = uneven_strip(-0.5 * whole, &turns, &ends, false);
            assert!(away(&b, &[rim], v(1.0, 0.0, 0.0)), "{whole} {ends:?}");
            let gap = away(&b, &[rim], v(-1.0, 0.0, 0.0));
            assert_eq!(gap, towards_gap, "{whole} {ends:?}");
        }
    }
}

/// The upper rim of a wall round a cylinder is left up or down as asked, however uneven its
/// knots are: the wall's normal turns with the rim.
#[test]
fn a_wall_s_rim_of_uneven_knots_is_left_the_way_asked() {
    for turns in [[45.0; 6], [50.0, 50.0, 50.0, 50.0, 50.0, 20.0], [55.0; 6]] {
        for ends in uneven_ends() {
            let (b, rim) = uneven_strip(20.0, &turns, &ends, true);
            for way in [1.0, -1.0] {
                for f in frames_across(&b, &[rim], v(0.1, 0.0, way), 65, 0.2).unwrap() {
                    close(f.leave.z * way, 1.0, 1e-9);
                }
            }
        }
    }
}

/// Choosing the side is charged to the budget before the work is done, and stops when asked.
#[test]
fn choosing_a_chain_s_side_is_charged_and_stops() {
    let (b, rim) = uneven_strip(-170.0, &[340.0 / 6.0; 6], &uneven_ends()[3], true);
    let ask = |budget: &mut Budget, stop: &Stop| {
        section_frames_across(&b, &[rim], v(0.0, 0.0, 1.0), 9, 0.2, budget, stop)
    };
    let mut spent = Budget::unlimited();
    ask(&mut spent, &Stop::new()).unwrap();
    // 114 pieces told and the 60 left summed, ten knots, the face's four uses and two questions for
    // one; the rest is for the patches beside, which a box that ends on a knot, or on the end of
    // the net as all of this rim's do, reads by a rounding
    assert!((100..600).contains(&spent.used()), "{}", spent.used());
    for limit in [0, 6, spent.used() - 1] {
        assert!(matches!(
            ask(&mut Budget::new(limit), &Stop::new()),
            Err(SheetBlendError::Surface(SurfaceError::Exhausted(_)))
        ));
    }
    ask(&mut Budget::new(spent.used()), &Stop::new()).unwrap();
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        ask(&mut Budget::unlimited(), &stop),
        Err(SheetBlendError::Surface(SurfaceError::Stopped))
    ));
}

/// An edge of one spline curve with `inner` single knots inside, where nothing jumps.
fn smooth_spline_edge(inner: u32) -> (Brep, EdgeId) {
    spline_edge_between(inner, [0.0, 10.0])
}

/// The first edge, at the height `heights[0]`, of the wall of [`smooth_spline_edge`] from there to
/// `heights[1]`.
fn spline_edge_between(inner: u32, heights: [f64; 2]) -> (Brep, EdgeId) {
    let count = inner + 4;
    let mut knots = vec![0.0; 4];
    knots.extend((1..=inner).map(f64::from));
    knots.extend([f64::from(inner + 1); 4]);
    let net = heights
        .iter()
        .flat_map(|&z| {
            (0..count).map(move |k| {
                let x = 100.0 * f64::from(k) / f64::from(count - 1);
                [x, x * (100.0 - x) / 500.0, z]
            })
        })
        .collect();
    let wall = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(3, knots).unwrap(),
        Net::new(2, count as usize, net).unwrap(),
        None,
    )
    .unwrap();
    let wall = with_cx(|cx| crate::nurbs_sheet(wall, None, cx))
        .unwrap()
        .body;
    let edge = wall
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), 0.5 * (interval.min() + interval.max())]
                    .iter()
                    .all(|&t| (curve.point(t).z - heights[0]).abs() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (wall, edge)
}

/// Knots at which nothing can jump are looked over in blocks, each paid for and the stop asked
/// before it: four times the knots take four times the blocks, every shorter grant runs out, and
/// a stop set on the way ends the look at the next block.
#[test]
fn a_look_over_many_knots_is_paid_and_stopped_in_blocks() {
    for (inner, blocks) in [(63, 1), (64, 2), (320, 6), (1280, 21)] {
        let (b, edge) = smooth_spline_edge(inner);
        let line = spline_line(&b, edge);
        let look = |grant: u64, stop_at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut work = uses::Work::new(&mut budget, &stop);
            work.stop_at = stop_at;
            let found = line.jumps_paid(&mut work);
            (found, budget.used())
        };
        let (found, all) = look(u64::MAX, None);
        assert_eq!((found.unwrap().len(), all), (0, blocks), "{inner}");
        assert!(look(all, None).0.is_ok());
        for at in 0..all {
            let short = look(at, None).0.unwrap_err();
            assert!(
                matches!(short, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                "{inner}: {short}"
            );
            let (stopped, used) = look(u64::MAX, Some(at));
            let want = SheetBlendError::Surface(SurfaceError::Stopped);
            assert_eq!((stopped.unwrap_err(), used), (want, at), "{inner}");
        }
    }
}

/// An edge's arc length is read from knot to knot, the knots and the pieces past the first 16 paid
/// for in blocks before they are read: the grant that is used is enough, every shorter one runs
/// out, and a stop set on the way ends the walk at the next block.
#[test]
fn an_edge_of_many_knots_is_measured_in_paid_blocks() {
    let mut before = 0;
    for inner in [8, 80, 320, 1280] {
        let (b, edge) = smooth_spline_edge(inner);
        let walk = |grant: u64, stop_at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut work = uses::Work::new(&mut budget, &stop);
            work.stop_at = stop_at;
            let walked = frames::Walk::paid(&b, &[edge], &mut work).map(|w| w.length());
            (walked, budget.used())
        };
        let (length, all) = walk(u64::MAX, None);
        // one for the edge, and a unit for 16 pieces and for 64 knots past the first
        let knots = u64::from(inner);
        assert!(
            all > knots / 16 && all <= 3 + knots / 16 + knots / 64,
            "{inner}: {all}"
        );
        assert!(all > before, "{inner}: {all}");
        before = all;
        assert_eq!(walk(all, None).0, length);
        for at in 0..all {
            let short = walk(at, None).0.unwrap_err();
            assert!(
                matches!(short, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                "{inner}: {short}"
            );
            let (stopped, used) = walk(u64::MAX, Some(at));
            let want = SheetBlendError::Surface(SurfaceError::Stopped);
            assert_eq!((stopped.unwrap_err(), used), (want, at), "{inner}");
        }
    }
}

/// An open blend between edges of many knots measures each once and pays for it from its own
/// budget: every shorter grant on the way runs out and is told as that, a stop is told as a stop
/// before anything is paid, and neither ends as an angle that is no number.
#[test]
fn an_open_blend_pays_for_the_knots_of_its_edges() {
    let mut before = 0;
    for inner in [16, 320, 1280] {
        let (a, ea) = smooth_spline_edge(inner);
        let (b, eb) = spline_edge_between(inner, [-5.0, -15.0]);
        let ask = |grant: u64, stopped: bool| {
            let side = |body, edge| BlendSide {
                body,
                edge,
                order: EndOrder::G1,
            };
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            if stopped {
                stop.set();
            }
            let (doc, mut scratch, settings) = (doc(), Scratch::new(), Settings::default());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = edges::blend_edges_within(
                side(&a, ea),
                side(&b, eb),
                7,
                [0.0; 2],
                &mut cx,
                &mut budget,
            );
            (made, budget.used())
        };
        let (made, all) = ask(u64::MAX, false);
        let seams = made.unwrap().seams;
        // along a curved edge the blend's tangent is that of a cubic through seven stations
        assert!(
            seams.iter().all(|s| s.angle_at_stations < 0.02),
            "{seams:?}"
        );
        // both sides' pieces, 16 a unit
        assert!(all > before + u64::from(inner) / 16, "{inner}: {all}");
        before = all;
        assert!(ask(all, false).0.is_ok(), "{inner}");
        for grant in (0..all).step_by(5).chain([all - 1]) {
            let short = ask(grant, false).0.unwrap_err();
            assert!(
                matches!(short, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                "{inner} {grant}: {short}"
            );
        }
        let (stopped, used) = ask(u64::MAX, true);
        let want = SheetBlendError::Surface(SurfaceError::Stopped);
        assert_eq!((stopped.unwrap_err(), used), (want, 0), "{inner}");
    }
}

/// A closed edge with an open one is refused as that in either order, and where the open edge's
/// knots cannot be paid for, or the stop is set, as that.
#[test]
fn a_closed_edge_with_an_open_one_is_measured_within_the_grant() {
    let (open, edge) = smooth_spline_edge(320);
    let (ring, round) = cylinder_rim();
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G1,
    };
    let sides = [side(&ring, round), side(&open, edge)];
    for (section, pair) in [(0, [sides[0], sides[1]]), (1, [sides[1], sides[0]])] {
        let ask = |grant: u64, stopped: bool| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            if stopped {
                stop.set();
            }
            let (doc, mut scratch, settings) = (doc(), Scratch::new(), Settings::default());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let [from, to] = pair;
            let made = edges::blend_edges_within(from, to, 7, [0.0; 2], &mut cx, &mut budget);
            (made.unwrap_err(), budget.used())
        };
        let (e, all) = ask(u64::MAX, false);
        let want = SheetBlendUnsupported::ClosedSection { section };
        assert_eq!(e, SheetBlendError::Unsupported(want));
        assert!(all > 20, "{all}");
        assert_eq!(ask(all, false).0, e);
        for grant in 0..all {
            let short = ask(grant, false).0;
            assert!(
                matches!(short, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                "{grant}: {short}"
            );
        }
        let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
        assert_eq!(ask(u64::MAX, true), (stopped, 0));
    }
}

/// A straight edge 10 long with a double knot at 0.37 and its poles unevenly set is 10 long, and
/// halfway along it is 5 from either end; the sum over even pieces gave 10.0175.
#[test]
fn a_straight_edge_of_uneven_knots_has_its_length() {
    let net = (0..3)
        .flat_map(|i| [0.0, 1.0, 2.0, 6.0, 10.0].map(|y| [5.0 * f64::from(i), y, 0.0]))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.37, 0.37, 1.0, 1.0, 1.0];
    let sheet = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, knots).unwrap(),
        Net::new(3, 5, net).unwrap(),
        None,
    )
    .unwrap();
    let b = with_cx(|cx| crate::nurbs_sheet(sheet, None, cx))
        .unwrap()
        .body;
    let edge = edge_at(&b, p(10.0, 2.0 + 8.0 * 0.13 / 0.63, 0.0));
    let line = spline_line_left(&b, edge, Vec3::X);
    assert!((line.length() - 10.0).abs() < 1e-12, "{}", line.length());
    for along in [0.5, 3.0, 5.0, 9.0] {
        let p = line.exactly(along).unwrap().point();
        let from = line.start().unwrap().point();
        assert!(((p - from).length() - along).abs() < 1e-12, "{along}");
    }
}

/// A walk that is stopped on the way to its frames says so at the next thing it pays for.
#[test]
fn frames_that_leave_outward_stop_on_the_way() {
    let (b, edge) = smooth_spline_edge(320);
    let read = |grant: u64, stop_at: Option<u64>| {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let mut uses = uses::Uses::new(&b, &mut budget, &stop);
        uses.work.stop_at = stop_at;
        let made = frames::Walk::paid(&b, &[edge], &mut uses.work)
            .and_then(|w| w.outward(&mut uses, v(0.0, 0.0, -1.0), 7))
            .map(|o| o.frames.len());
        (made, budget.used())
    };
    let (made, all) = read(u64::MAX, None);
    assert_eq!(made.unwrap(), 7);
    let (mut last, mut stops) = (None, 0);
    for at in 0..all {
        let (stopped, used) = read(u64::MAX, Some(at));
        let want = SheetBlendError::Surface(SurfaceError::Stopped);
        assert_eq!(stopped.unwrap_err(), want, "{at}");
        assert!(used >= at && used < at + uses::READ, "{at}: {used}");
        stops += u32::from(last != Some(used));
        last = Some(used);
    }
    assert!(stops > 20, "{stops}");
}

fn spline_line(b: &Brep, edge: EdgeId) -> ChainLine<'_> {
    spline_line_left(b, edge, Vec3::Z)
}

fn spline_line_left(b: &Brep, edge: EdgeId, leave: Vec3) -> ChainLine<'_> {
    ChainLine::new(
        b,
        &[edge],
        false,
        leave,
        Leave::Across,
        0.2,
        EndOrder::G1,
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Stations and slopes are asked for at shares that rise from 0 to 1, and refused by name at any
/// others, both ways along the chain.
#[test]
fn shares_of_a_way_rise_from_0_to_1() {
    let (b, edge) = smooth_spline_edge(8);
    let line = spline_line(&b, edge);
    let (start, end) = (line.start().unwrap(), line.end().unwrap());
    for (from, to, back) in [(&start, &end, false), (&end, &start, true)] {
        let read = |shares: &[f64]| {
            let frames = line.frames_at(from, to, back, shares, [None; 2]);
            let slopes = line.slopes(from, to, back, shares);
            (frames.map(|f| f.len()), slopes.map(|s| s.len()))
        };
        assert_eq!(read(&[0.0, 1.0]), (Ok(2), Ok(2)));
        assert_eq!(read(&[0.0, 0.1, 0.7, 1.0]), (Ok(4), Ok(4)));
        for few in [&[][..], &[0.0], &[1.0]] {
            let count = few.len();
            let e = SheetBlendError::Refused(SheetBlendRefusal::Stations { count });
            assert_eq!(read(few), (Err(e.clone()), Err(e)), "{few:?}");
        }
        for wrong in [
            &[0.0, 0.7, 0.1, 1.0][..],
            &[0.0, 0.5, 0.5, 1.0],
            &[0.0, f64::NAN, 1.0],
            &[0.0, 1.5, 1.0],
            &[0.1, 1.0],
            &[0.0, 0.9],
            &[1.0, 0.0],
        ] {
            let e = SheetBlendError::Refused(SheetBlendRefusal::Shares);
            assert_eq!(read(wrong), (Err(e.clone()), Err(e)), "{wrong:?}");
        }
    }
}
