// Written for solidcorex. Apache-2.0.
//! The pin's ring-reach scenarios (#32501, `ops/offset/tests.rs`, row `PF4581`): a ring's
//! (torus's) faces moved where its tube meets a cylinder, sphere, cone or plane at an angle,
//! and the openings and refusals when a grown face crosses a non-neighbour.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let d = Document::default();
    scx_make::block(&up(at), size.map(mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn torus(at: [f64; 3], major: f64, minor: f64) -> Brep {
    let d = Document::default();
    scx_make::torus(&up(at), mm(major), mm(minor), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    let d = Document::default();
    scx_make::cylinder(&up(at), mm(r), mm(h), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn sphere(at: [f64; 3], r: f64) -> Brep {
    let d = Document::default();
    scx_make::sphere(&up(at), mm(r), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn cone(at: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    let d = Document::default();
    scx_make::cone(&up(at), [mm(r0), mm(r1)], mm(h), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// `b`'s faces on a torus of tube radius `minor`.
fn ring_faces(b: &Brep, minor: f64) -> Vec<FaceId> {
    let found: Vec<FaceId> = b
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - minor).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert!(!found.is_empty(), "no torus face of tube radius {minor}");
    found
}

/// `b`'s faces on a sphere.
fn ball_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect()
}

fn offset(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, scx_offset::OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
}

/// A ring R 10 about z through the origin joined to `core`, its tube of radius `minor`.
fn ringed(core: &Brep, minor: f64) -> Brep {
    op(core, &torus([0.0; 3], 10.0, minor), BooleanOp::Union)
}

/// #32501: a ring that stands out of a pin, a ball and a cone (its tube cut by each at an
/// angle, not tangent): the ring's faces moved by `d` build the part made again with the tube
/// `d` wider, a solid at that part's volume (independent: the Boolean of the wider ring).
#[test]
fn a_ring_on_a_pin_a_ball_and_a_cone_offsets_to_the_part_made_with_its_new_tube() {
    let cores: [(&str, Brep); 3] = [
        ("pin", cylinder([0.0, 0.0, -10.0], 10.0, 20.0)),
        ("ball", sphere([0.0; 3], 10.0)),
        ("cone", cone([0.0, 0.0, -10.0], 15.0, 5.0, 20.0)),
    ];
    let mut fails = Vec::new();
    for (name, core) in &cores {
        for d in [0.5, -0.5, 1.0] {
            let body = ringed(core, 3.0);
            match offset(&body, &ring_faces(&body, 3.0), d) {
                Err(e) => fails.push(format!("{name}, d {d}: {e:?}")),
                Ok(got) => {
                    let want = vol(&ringed(core, 3.0 + d));
                    let (v, c) = (vol(&got), class(&got));
                    if c != Class::Solid || rel(v, want) > 1e-8 {
                        fails.push(format!("{name}, d {d}: {c:?} {v:.12} against {want:.12}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #32501 (solidcraft#32412): a ring groove (8, 2) in a block, its centre circle `2.2/√2`
/// below the top and its tube 0.3 from a side wall that is not its neighbour. Grown by 0.5 the
/// tube breaks through the wall between its edges, opening an interior loop there.
/// Grown by 0.2 it stays 0.1 inside the wall and builds the groove of tube radius 2.2; the top
/// cuts that tube's section at 45° from its centre: three quarters of the disc and the
/// triangle under the chord, `r² (3π/4 + 1/2)`, about the axis at radius 8 (Pappus).
#[test]
fn a_ring_groove_grows_beside_a_wall_and_opens_it_at_breakthrough() {
    let b = op(
        &block([-22.5, -14.0, 0.0], [45.0, 28.0, 22.0]),
        &torus([0.0, 3.7, 22.0 - 2.2 * FRAC_1_SQRT_2], 8.0, 2.0),
        BooleanOp::Subtract,
    );
    let rings = ring_faces(&b, 2.0);
    let far = offset(&b, &rings, -0.5).unwrap();
    let checked = with_cx(|cx| scx_check::check(&far, cx, Scope::Full)).unwrap();
    assert!(checked.is_clean(), "{checked:?}");
    assert_eq!(checked.class, Class::Solid);
    // Compare with a fresh subtraction, independent of the healing and offset.
    let cut = op(
        &block([-22.5, -14.0, 0.0], [45.0, 28.0, 22.0]),
        &torus([0.0, 3.7, 22.0 - 2.2 * FRAC_1_SQRT_2], 8.0, 2.5),
        BooleanOp::Subtract,
    );
    let openings = |body: &Brep| {
        body.faces()
            .filter_map(|f| {
                let (p, n) = f.outward_flat()?;
                ((p.y - 14.).abs() < 1e-10 && (n - Vec3::Y).length() < 1e-10)
                    .then(|| f.loops().count())
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(openings(&b), [1]);
    assert_eq!(openings(&far), [2]);
    assert_eq!(openings(&cut), [2]);
    assert_eq!(far.faces().len(), cut.faces().len());
    // The opening may be one closed edge or two arcs. Splitting a
    // loop adds one vertex per extra edge without changing its topology.
    assert_eq!(
        far.edges().len() + cut.vertices().len(),
        cut.edges().len() + far.vertices().len()
    );
    let actual = vol(&far);
    assert!(rel(actual, vol(&cut)) < 1e-9);
    // Independent check. The top clips the tube at h = 2.2/sqrt(2).
    // For r = 2.5 the remaining section has area
    // r² (pi - acos(h/r)) + h sqrt(r² - h²). From the full swept
    // volume subtract the portion past y = 14, the integral of
    // 4 t acos(10.3/t) sqrt(r² - (t-8)²) from t = 10.3 to 10.5.
    // The top does not clip that portion. With t = 10.3 + 0.2 sin²(u)
    // Simpson sums at 2000 and 8000 intervals agree to 14 digits.
    let outside = 0.634_829_726_685_146;
    let section = 17.059_531_646_843_41;
    let expected = 45.0 * 28.0 * 22.0 - 2.0 * PI * 8.0 * section + outside;
    assert!(rel(actual, expected) < 1e-9, "{actual} against {expected}");
    assert_eq!(ring_faces(&far, 2.5).len(), ring_faces(&cut, 2.5).len());
    let got = offset(&b, &rings, -0.2).unwrap();
    assert_eq!(class(&got), Class::Solid);
    assert_eq!(openings(&got), [1]);
    let section = 2.2 * 2.2 * (0.75 * PI + 0.5);
    let want = 45.0 * 28.0 * 22.0 - 2.0 * PI * 8.0 * section;
    assert!(rel(vol(&got), want) < 1e-9, "{} against {want}", vol(&got));
}

/// A square ring (radii 6 and 10, 5 deep) with its outer wall 0.3 from a side of the block, all its
/// faces moved 0.5 into the material: radii 5.5 and 10.5, 5.5 deep, less the segment of the outer
/// disc past the side, whose area is `r² acos(h/r) - h sqrt(r² - h²)`. Also with a bore up the island, 0.5 clear of the grown ring.
#[test]
fn a_square_ring_grown_through_a_side_opens_it() {
    for bore in [0.0, 5.0] {
        let ring = op(
            &cylinder([0.0, 0.0, 17.0], 10.0, 6.0),
            &cylinder([0.0, 0.0, 16.0], 6.0, 8.0),
            BooleanOp::Subtract,
        );
        let mut b = op(
            &block([-30.0, -10.3, 0.0], [60.0, 40.0, 22.0]),
            &ring,
            BooleanOp::Subtract,
        );
        if bore > 0.0 {
            b = op(
                &b,
                &cylinder([0.0, 0.0, -1.0], bore, 30.0),
                BooleanOp::Subtract,
            );
        }
        let faces: Vec<FaceId> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Cylinder(c) => [6.0, 10.0].contains(&c.radius().mm()),
                _ => (f.bounding_box().unwrap().max().z - 17.0).abs() < 0.1,
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(faces.len(), 3);
        let got = offset(&b, &faces, -0.5).unwrap();
        assert_eq!(class(&got), Class::Solid);
        let (r, h) = (10.5_f64, 10.3_f64);
        let past = r * r * scx_num::fmath::acos(h / r) - h * (r * r - h * h).sqrt();
        let ring = PI * (r * r - 5.5 * 5.5) - past;
        let want = 60.0 * 40.0 * 22.0 - 5.5 * ring - PI * bore * bore * 22.0;
        assert!(rel(vol(&got), want) < 1e-9, "{} against {want}", vol(&got));
    }
}

/// #32501: a half ball on a block's top, with and without a ring groove elsewhere on the
/// block, moved 0.5 out: the half ball of radius 6.5, `2/3 π (6.5³ - 6³)` more.
#[test]
fn a_half_ball_with_no_ring_beside_it_moves_to_its_new_radius() {
    for groove in [false, true] {
        let mut b = op(
            &block([-20.0, -20.0, -10.0], [80.0, 40.0, 10.0]),
            &sphere([0.0; 3], 6.0),
            BooleanOp::Union,
        );
        if groove {
            b = op(&b, &torus([40.0, 0.0, 0.0], 8.0, 2.0), BooleanOp::Subtract);
        }
        let got =
            offset(&b, &ball_faces(&b), 0.5).unwrap_or_else(|e| panic!("groove {groove}: {e:?}"));
        assert_eq!(class(&got), Class::Solid, "groove {groove}");
        let grown = 2.0 / 3.0 * PI * (6.5 * 6.5 * 6.5 - 216.0);
        let moved = vol(&got) - vol(&b);
        assert!(
            rel(moved, grown) < 1e-8,
            "groove {groove}: {moved} for {grown}"
        );
    }
}

/// #32501 (solidcraft#32412): a ball on a block's top beside a ring groove about a hole. Grown
/// by 0.5 it would pass the groove's outer rim onto the part of the top it did not touch, a
/// face that is not its neighbour: refused.
#[test]
fn a_ball_beside_a_ring_groove_stays_refused_where_it_would_grow_onto_a_face_it_did_not_touch() {
    let grooved = op(
        &block([-20.0, -12.0, 0.0], [40.0, 24.0, 24.0]),
        &torus([3.0, -1.0, 23.0], 6.5, 2.5),
        BooleanOp::Subtract,
    );
    let drilled = op(
        &grooved,
        &cylinder([3.0, -1.0, -1.0], 3.0, 40.0),
        BooleanOp::Subtract,
    );
    let b = op(&drilled, &sphere([-2.0, -4.0, 26.0], 3.5), BooleanOp::Union);
    let made = offset(&b, &ball_faces(&b), 0.5);
    assert!(made.is_err(), "{made:?}");
}

/// A ring groove (4.5, 1) whose tube touches the top face along its crest circle: a cove at
/// the mouth of a hole of the ring's radius 4.5 (the tube's top circle is the hole's rim, the
/// top and the tube leave that edge on one side, a cusp). The pin refuses both moves
/// (#32501: which side of the circle the faces keep is not proved; docs/12).
fn cove() -> Brep {
    let drilled = op(
        &block([-17.5, -19.0, 0.0], [35.0, 38.0, 14.0]),
        &cylinder([-2.0, 7.0, 2.0], 4.5, 40.0),
        BooleanOp::Subtract,
    );
    op(
        &drilled,
        &torus([-2.0, 7.0, 13.0], 4.5, 1.0),
        BooleanOp::Subtract,
    )
}

/// The cove's tube grown by 0.5 (the face moved 0.5 into the material) crosses the top on
/// both sides of its crest circle, a change of topology: refused, as the pin refuses it.
#[test]
fn a_ring_that_touches_a_flat_face_grown_through_it_stays_refused() {
    let b = cove();
    let made = offset(&b, &ring_faces(&b, 1.0), -0.5);
    assert!(
        matches!(
            made,
            Err(scx_offset::OffsetError::Unsupported(
                scx_offset::OffsetUnsupported::TopologyChanges { .. }
            ))
        ),
        "{made:?}"
    );
}

/// The cove's tube shrunk by 0.3 (the face moved 0.3 away from the material, row PF4581):
/// its crest drops to z = 13.7 under the top, and the hole's wall returns between them, the
/// ring step's band (beyond the pin, which refuses: docs/12). Closed form: the block less the
/// hole (r 4.5, z 2 to 14) less the half of the tube r 0.7 outside the hole, Pappus,
/// `π² R r² + 4/3 π r³` (a half disc about the axis at its centroid `R + 4r/3π`).
#[test]
fn a_ring_that_touches_a_flat_face_shrunk_off_it_opens_the_hole_wall_between() {
    let b = cove();
    let got = offset(&b, &ring_faces(&b, 1.0), 0.3).unwrap();
    assert_eq!(class(&got), Class::Solid);
    let (major, minor) = (4.5_f64, 0.7_f64);
    let groove = PI * PI * major * minor * minor + 4.0 / 3.0 * PI * minor * minor * minor;
    let want = 35.0 * 38.0 * 14.0 - PI * 4.5 * 4.5 * 12.0 - groove;
    assert!(rel(vol(&got), want) < 1e-9, "{} against {want}", vol(&got));
    // the hole's wall below the tube, and the band above it: two faces on the hole's cylinder
    let walls = got
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 4.5).abs() < 1e-9),
        )
        .count();
    assert_eq!(walls, 2);
}

/// `core` with a ring R 30 about z through `centre` joined to it, its tube of radius `minor`.
fn ringed_at(core: &Brep, centre: [f64; 3], minor: f64) -> Brep {
    op(core, &torus(centre, 30.0, minor), BooleanOp::Union)
}

/// A ring R 30 about z, tube `minor`, through the edge of the block x <= `side`, z <= `top`.
fn ring_through_an_edge(minor: f64, side: f64, top: f64) -> Brep {
    let b = block([-50.0, -50.0, -20.0], [50.0 + side, 100.0, 20.0 + top]);
    ringed_at(&b, [0.0; 3], minor)
}

/// #32779: a ring through a block's edge meets two planes at each corner; two rings crossing
/// in a plate's top meet it at corners of a plane and two tori. Moved by `d`, each is the part
/// made with the tube `d` wider (independent: the Boolean of the wider ring).
#[test]
fn a_ring_offsets_with_its_corners_on_two_planes_and_on_a_plane_and_a_ring() {
    let mut fails = Vec::new();
    for (side, top, d) in [(3.0, 2.0), (0.0, 0.0), (3.0, 0.0)]
        .into_iter()
        .flat_map(|(side, top)| [0.5, -0.5, 2.0].map(|d| (side, top, d)))
    {
        let b = ring_through_an_edge(8.0, side, top);
        match offset(&b, &ring_faces(&b, 8.0), d) {
            Err(e) => fails.push(format!("edge {side} {top}, d {d}: {e:?}")),
            Ok(got) => {
                let want = vol(&ring_through_an_edge(8.0 + d, side, top));
                let (v, c) = (vol(&got), class(&got));
                if c != Class::Solid || rel(v, want) > 1e-8 {
                    fails.push(format!(
                        "edge {side} {top}, d {d}: {c:?} {v:.12} against {want:.12}"
                    ));
                }
            }
        }
    }
    let crossed = |first: f64, second: f64| {
        let plate = block([-60.0, -50.0, -12.0], [140.0, 100.0, 12.0]);
        ringed_at(
            &ringed_at(&plate, [0.0; 3], first),
            [20.0, 0.0, 1.0],
            second,
        )
    };
    for (first, second, d) in [(8.0, 6.0, 0.5), (8.0, 6.0, -0.5), (6.0, 8.0, 0.5)] {
        let b = crossed(first, second);
        match offset(&b, &ring_faces(&b, 8.0), d) {
            Err(e) => fails.push(format!("rings {first} {second}, d {d}: {e:?}")),
            Ok(got) => {
                let grown = |m: f64| if (m - 8.0).abs() < 1e-9 { m + d } else { m };
                let want = vol(&crossed(grown(first), grown(second)));
                let (v, c) = (vol(&got), class(&got));
                if c != Class::Solid || rel(v, want) > 1e-8 {
                    fails.push(format!(
                        "rings {first} {second}, d {d}: {c:?} {v:.12} against {want:.12}"
                    ));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #32778: a pipe elbow, the quarter of the ring R 30, r 8 over x >= 0, y >= 0; an end face
/// (in x = 0, or in y = 0 on the torus's seam) moved `d` out along the pipe is the ring's
/// part over x >= -d (or y >= -d).
#[test]
fn an_elbows_end_face_moves_along_the_pipe() {
    let elbow = |x: f64, y: f64| {
        op(
            &torus([0.0; 3], 30.0, 8.0),
            &block([-x, -y, -10.0], [40.0 + x, 40.0 + y, 20.0]),
            BooleanOp::Intersect,
        )
    };
    let end = |b: &Brep, on_seam: bool| -> FaceId {
        let found: Vec<FaceId> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(s) => {
                    let (o, n) = (s.frame().origin(), s.frame().z().as_vec());
                    if on_seam {
                        n.y.abs() > 1.0 - 1e-12 && o.y.abs() < 1e-9
                    } else {
                        n.x.abs() > 1.0 - 1e-12 && o.x.abs() < 1e-9
                    }
                }
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(found.len(), 1, "end faces on the seam {on_seam}");
        found[0]
    };
    let mut fails = Vec::new();
    for (on_seam, d) in [false, true]
        .into_iter()
        .flat_map(|s| [1.0, 4.0, -1.0, -4.0].map(|d| (s, d)))
    {
        let b = elbow(0.0, 0.0);
        match offset(&b, &[end(&b, on_seam)], d) {
            Err(e) => fails.push(format!("on the seam {on_seam}, d {d}: {e:?}")),
            Ok(got) => {
                let (x, y) = if on_seam { (0.0, d) } else { (d, 0.0) };
                let want = vol(&elbow(x, y));
                let (v, c) = (vol(&got), class(&got));
                if c != Class::Solid || rel(v, want) > 1e-8 {
                    fails.push(format!(
                        "on the seam {on_seam}, d {d}: {c:?} {v:.12} against {want:.12}"
                    ));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #32778: the elbow's end face (in x = 0, or in y = 0 on the torus's seam) turned `a` about
/// the ring's axis is the bend of a quarter turn and `a`, `π R r² (π/2 + a)` (Pappus).
#[test]
fn an_elbows_end_face_turns_about_the_bend() {
    use scx_local::{Motion, move_faces};
    let b = op(
        &torus([0.0; 3], 30.0, 8.0),
        &block([0.0, 0.0, -10.0], [40.0, 40.0, 20.0]),
        BooleanOp::Intersect,
    );
    let end = |on_seam: bool| -> FaceId {
        let found: Vec<FaceId> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(s) => {
                    let (o, n) = (s.frame().origin(), s.frame().z().as_vec());
                    if on_seam {
                        n.y.abs() > 1.0 - 1e-12 && o.y.abs() < 1e-9
                    } else {
                        n.x.abs() > 1.0 - 1e-12 && o.x.abs() < 1e-9
                    }
                }
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(found.len(), 1, "end faces on the seam {on_seam}");
        found[0]
    };
    let mut fails = Vec::new();
    for (on_seam, a) in [false, true]
        .into_iter()
        .flat_map(|s| [0.2_f64, 0.5, -0.2, -0.5].map(|a| (s, a)))
    {
        let by = Motion::Rotate {
            point: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
            angle: if on_seam { -a } else { a },
        };
        match with_cx(|cx| move_faces(&b, &[end(on_seam)], by, cx)) {
            Err(e) => fails.push(format!("on the seam {on_seam}, a {a}: {e:?}")),
            Ok(done) => {
                let got = &done.body;
                let want = PI * 30.0 * 64.0 * (PI / 2.0 + a);
                let (v, c) = (vol(got), class(got));
                if c != Class::Solid || rel(v, want) > 1e-8 {
                    fails.push(format!(
                        "on the seam {on_seam}, a {a}: {c:?} {v:.12} against {want:.12}"
                    ));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}
