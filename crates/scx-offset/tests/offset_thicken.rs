// Written for solidcorex. Apache-2.0.
//! `thicken` of curved and multi-face sheets (research 74 §91, row `CO11`): single faces on
//! cylinders, cones, spheres and tori, and brackets, a bent flange and an open box joined
//! at creases, each held to its closed-form volume (Pappus or a difference of solids), the
//! check (`Solid`) and equal record bytes on a second run; the refusals for a face
//! thickened past its curvature, a sheet in pieces and a Moebius-free orientation.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn thick(b: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    with_cx(|cx| thicken(b, how, Join::Extend, cx)).map(|d| d.body)
}

/// Holds a thicken to its volume, the check and a second run's bytes.
fn held(b: &Brep, how: Thicken, want: f64) -> Brep {
    let made = thick(b, how).unwrap_or_else(|e| panic!("{e:?}"));
    close(vol(&made), want);
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let again = thick(b, how).unwrap();
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    made
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn world() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&doc())).unwrap().body
}

/// The rectangle `w x h` in the plane of frame `f`, from its origin along x and y.
fn rect(f: Frame, w: f64, h: f64) -> Brep {
    let pts = [[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::sheet(&[region], &f, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn joined(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

fn toward(p: [f64; 3], t: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(p[0], p[1], p[2]),
        thickness: mm(t),
    }
}

fn cylinder(f: Frame, r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
}

// ---- single curved faces ----

#[test]
fn a_half_pipe_thickens_to_half_an_annulus_each_way() {
    let pipe = on_box(&cylinder(world(), 5.0), 0.0, 0.0, 5.0 * PI, 10.0);
    // In: radii 3..5; Out: radii 5..6; ten long.
    held(&pipe, Thicken::In(mm(2.0)), PI * (25.0 - 9.0) / 2.0 * 10.0);
    held(
        &pipe,
        Thicken::Out(mm(1.0)),
        PI * (36.0 - 25.0) / 2.0 * 10.0,
    );
    held(
        &pipe,
        Thicken::Both {
            out: mm(1.0),
            inside: mm(1.0),
        },
        PI * (36.0 - 16.0) / 2.0 * 10.0,
    );
}

#[test]
fn a_tube_thickens_to_an_annulus() {
    let tube = on_box(&cylinder(world(), 5.0), 0.0, 0.0, TAU * 5.0, 10.0);
    held(&tube, Thicken::Out(mm(1.0)), PI * (36.0 - 25.0) * 10.0);
}

#[test]
fn a_cone_frustum_thickens_by_pappus() {
    // Radius 6 at the base, slope 3/4 inward, four high: a slant of five. The section is a
    // 5 x 1 rectangle whose centroid is half a thickness out along the normal (0.8 radial)
    // from the mid radius 4.5.
    let c = Cone::new(world(), mm(6.0), -fmath::atan(0.75), Sense::Forward).unwrap();
    let cone = on_box(&Surface::Cone(c), 0.0, 0.0, 1.0, 4.0);
    held(&cone, Thicken::Out(mm(1.0)), TAU * (4.5 + 0.5 * 0.8) * 5.0);
}

#[test]
fn spheres_thicken_to_their_shells() {
    let s = || Surface::Sphere(Sphere::new(world(), mm(5.0), Sense::Forward).unwrap());
    // The whole sphere: a closed sheet, a solid with a void.
    let skin = on_box(&s(), 0.0, 0.0, 1.0, 1.0);
    held(
        &skin,
        Thicken::Out(mm(1.0)),
        4.0 / 3.0 * PI * (216.0 - 125.0),
    );
    // The upper half, both ways: radii 4..6.
    let half = on_box(&s(), 0.0, 0.5, 1.0, 1.0);
    held(
        &half,
        Thicken::Both {
            out: mm(1.0),
            inside: mm(1.0),
        },
        2.0 / 3.0 * PI * (216.0 - 64.0),
    );
    // In by its radius: the cap's offset collapses to the centre, so the layered thicken
    // refuses and the meridian section builds the half ball (BB5). Past its centre the
    // section crosses the axis: still refused as a collapse.
    held(&half, Thicken::In(mm(5.0)), 2.0 / 3.0 * PI * 125.0);
    assert!(matches!(
        thick(&half, Thicken::In(mm(6.0))),
        Err(OffsetError::Faces(_))
    ));
}

#[test]
fn a_spherical_cap_thickens_to_its_sector_shell() {
    // Radius 10 from latitude asin(0.6) to the pole: a polar angle with cosine 0.6.
    let sphere = Sphere::new(world(), mm(10.0), Sense::Forward).unwrap();
    let v0 = sphere.from_step(Point2::new(0.0, fmath::asin(0.6))).y;
    let cap = on_box(&Surface::Sphere(sphere), 0.0, v0, 1.0, 1.0);
    held(
        &cap,
        Thicken::Out(mm(2.0)),
        TAU / 3.0 * (1728.0 - 1000.0) * (1.0 - 0.6),
    );
}

#[test]
fn a_torus_half_thickens_by_pappus() {
    // The inner half of the torus (6, 2), thickened out to tube radius 3: half an annulus
    // whose centroid is 4(R^3 - r^3) / (3 pi (R^2 - r^2)) toward the axis.
    let t = Torus::new(world(), mm(6.0), mm(2.0), Sense::Forward).unwrap();
    let half = on_box(&Surface::Torus(t), 0.0, 0.25, 1.0, 0.75);
    let area = PI * (9.0 - 4.0) / 2.0;
    let centroid = 6.0 - 4.0 * (27.0 - 8.0) / (3.0 * PI * (9.0 - 4.0));
    held(&half, Thicken::Out(mm(1.0)), TAU * centroid * area);
}

// ---- several faces ----

/// The floor (10 x 8 in z = 0) and the wall (8 x 10 in x = 0), meeting at a right angle.
fn angle() -> Brep {
    joined(&[
        rect(world(), 10.0, 8.0),
        rect(frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 8.0, 10.0),
    ])
}

#[test]
fn an_angle_bracket_thickens_inside_and_outside_its_corner() {
    // Inside the corner: the floor 10 x 8 x 1 and the wall 1 x 8 x 9 above it.
    held(&angle(), toward([5.0, 4.0, 0.5], 1.0), 80.0 + 72.0);
    // Outside: the floor and the wall 1 x 8 x 11 down past it, the offsets met at x = -1.
    held(&angle(), toward([5.0, 4.0, -0.5], 1.0), 80.0 + 88.0);
}

#[test]
fn a_v_bracket_thickens_to_its_mitre() {
    // The wall rises at 60 degrees from the floor. Outside the corner the two 10 x 1 x 8 slabs
    // and, between their ends, the kite with two unit sides at right angles and 120 degrees
    // at the corner: area 2 (tan 60 / 2) = sqrt 3, eight long.
    let s3 = 3.0_f64.sqrt();
    let v = joined(&[
        rect(world(), 10.0, 8.0),
        rect(
            frame([0.0; 3], [-s3 / 2.0, 0.0, 0.5], [0.5, 0.0, s3 / 2.0]),
            10.0,
            8.0,
        ),
    ]);
    held(&v, toward([5.0, 4.0, -0.5], 1.0), 160.0 + 8.0 * s3);
}

#[test]
fn a_bent_flange_thickens_round_its_bend() {
    // The floor (x -10..0), a quarter cylinder of radius 2 about (0, ., 2) and the wall
    // (x = 2, z 2..12), thickened under the floor: two 80 slabs and a quarter annulus 2..3.
    let floor = rect(
        frame([-10.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        10.0,
        8.0,
    );
    let bend = on_box(
        &cylinder(
            frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            2.0,
        ),
        0.0,
        0.0,
        PI,
        8.0,
    );
    let wall = rect(
        frame([2.0, 0.0, 2.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        8.0,
        10.0,
    );
    let bent = joined(&[floor, bend, wall]);
    let made = held(
        &bent,
        toward([-5.0, 4.0, -0.5], 1.0),
        160.0 + PI * (9.0 - 4.0) / 4.0 * 8.0,
    );
    // Each flat end's three rim walls lie in one plane: one end face each (ruled 12-14,
    // "thicken rim walls, final"; the pin builds one wall per edge use, 14/28/16).
    assert_eq!(counts(&made), [10, 24, 16]);
    // Inside the bend by more than its radius: the bend collapses, the floor's and the wall's
    // offsets meet behind it (row `PF5727`): the two 3 wide strips less the unit square they
    // share, and the quarter disc of radius 2.
    let past = held(
        &bent,
        toward([-5.0, 4.0, 1.5], 3.0),
        8.0 * (60.0 - 1.0 + PI),
    );
    assert_eq!(counts(&past), [9, 21, 14]);
}

/// The open box: a 10 x 10 floor and four 10 x 10 walls.
fn open_box() -> Brep {
    let x = |o: f64| frame([o, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let y = |o: f64| frame([0.0, o, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    joined(&[
        rect(world(), 10.0, 10.0),
        rect(x(0.0), 10.0, 10.0),
        rect(x(10.0), 10.0, 10.0),
        rect(y(0.0), 10.0, 10.0),
        rect(y(10.0), 10.0, 10.0),
    ])
}

#[test]
fn an_open_box_thickens_in_and_out() {
    // Either way the four rim walls lie in the rim's plane: one ring lip face (ruled 12-14,
    // "thicken rim walls, final"), as the Forms open box (`open_box_thicken`).
    let inward = held(
        &open_box(),
        toward([0.5, 5.0, 5.0], 1.0),
        1000.0 - 8.0 * 8.0 * 9.0,
    );
    assert_eq!(counts(&inward), [11, 24, 16]);
    let outward = held(
        &open_box(),
        toward([-0.5, 5.0, 5.0], 1.0),
        12.0 * 12.0 * 11.0 - 1000.0,
    );
    assert_eq!(counts(&outward), [11, 24, 16]);
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// #788: the actual uncapped loft, including the matching and its seam.
mod circular_sections {
    use super::{frame, vol};
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeShape};
    use scx_check::{Class, Scope};
    use scx_curve::{Circle, Curve};
    use scx_make::PatchSide;
    use scx_make::loft::{Leave, Loft, LoftRules, Section, loft_sheet, loft_uncapped};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, UnitVec2};
    use scx_num::vector3d::Point3;
    use scx_offset::{Join, Thicken, thicken};
    use scx_planar::Segment;
    use scx_surface::Surface;

    fn circle(z: f64, radius: f64) -> Section {
        let frame = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Section::new(
            frame,
            vec![Segment::Circle {
                centre: Point2::new(0.0, 0.0),
                radius,
                seam: UnitVec2::X,
                sense: Sense::Forward,
            }],
        )
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        with_proofs(Proofs::Sample, f)
    }

    fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_budget(1 << 30).with_proofs(proofs);
        f(&mut Cx::new(
            &doc,
            &settings,
            &mut Scratch::new(),
            &Stop::new(),
            &NoTrace,
        ))
    }

    fn loft(sections: &[Section]) -> Brep {
        with_cx(|cx| loft_uncapped(sections, &Loft::new(LoftRules::as_saved()), cx))
            .unwrap()
            .body
    }

    /// All seven rows of #2453. The meridian is a rectangle of length
    /// `slant` whose centre moves radially by ±t h / (2 slant) (Pappus).
    #[test]
    fn both_circular_lofts_thicken_to_the_closed_form() {
        use core::f64::consts::{PI, TAU};

        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (r, s, h, t) in [
                (20.0, 8.0, 16.0, 2.0),
                (8.0, 20.0, 16.0, 2.0),
                (20.0, 19.99, 16.0, 2.0),
                (20.0, 8.0, 16.0, 0.1),
                (0.2, 0.08, 0.16, 0.02),
                (20000.0, 8000.0, 16000.0, 2000.0),
                (10.0, 10.0, 16.0, 2.0),
            ] {
                let sections = [circle(0.0, r), circle(h, s)];
                let sides = |section: &Section, radius| {
                    let c = Circle::new(section.frame, Length::from_mm(radius), Sense::Forward)
                        .unwrap();
                    vec![PatchSide::new(
                        Curve::Circle(c),
                        Extent1d::new(0.0, TAU).unwrap(),
                    )]
                };
                let rings = [sides(&sections[0], r), sides(&sections[1], s)];
                let uncapped = with_proofs(proofs, |cx| {
                    loft_uncapped(&sections, &Loft::new(LoftRules::as_saved()), cx)
                })
                .unwrap();
                let sheet = with_proofs(proofs, |cx| {
                    loft_sheet(&rings, 1, [Leave::default(); 2], cx)
                })
                .unwrap();
                let slant = scx_num::fmath::hypot(h, r - s);
                let d = Length::from_mm(t);
                for (route, wall) in [("uncapped", uncapped.body), ("sheet", sheet.body)] {
                    assert_eq!(wall.faces().len(), 1);
                    let surface = wall.faces().next().unwrap().surface();
                    if r == s {
                        assert!(matches!(surface, Surface::Nurbs(_)));
                    } else {
                        assert!(matches!(surface, Surface::Cone(_)));
                    }
                    for (how, sign) in [(Thicken::Out(d), 1.0), (Thicken::In(d), -1.0)] {
                        let what = format!("{route} {proofs:?} {r} to {s} over {h}, {how:?}");
                        let body = with_proofs(proofs, |cx| thicken(&wall, how, Join::Extend, cx))
                            .unwrap_or_else(|e| panic!("{what}: {e}"))
                            .body;
                        assert_eq!(body.faces().len(), 4, "{what}");
                        let report =
                            with_proofs(proofs, |cx| scx_check::check(&body, cx, Scope::Full))
                                .unwrap();
                        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                        let want = PI * t * ((r + s) * slant + sign * t * h);
                        let got = vol(&body);
                        assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
                    }
                }
            }
        }
    }

    fn check_shell(sheet: &Brep, k: f64, sign: f64, cylinder: bool) {
        let t = Length::from_mm(2.0 * k);
        let how = if sign > 0.0 {
            Thicken::Out(t)
        } else {
            Thicken::In(t)
        };
        let body = with_cx(|cx| thicken(sheet, how, Join::Extend, cx))
            .unwrap()
            .body;
        assert_eq!(body.faces().len(), 4);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        // Pappus: the meridian is a rectangle, 20 by 2 (cylinder 16 by 2).
        // Its centroid moves half the thickness along (4/5, 3/5).
        let coefficient = if cylinder {
            64.0 * (10.0 + sign)
        } else {
            80.0 * (14.0 + 0.8 * sign)
        };
        let want = core::f64::consts::PI * coefficient * k * k * k;
        let got = vol(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "k={k}, sign={sign}: {got} vs {want}"
        );
        if !cylinder {
            assert!(
                body.faces()
                    .all(|f| matches!(f.surface(), Surface::Cone(_)))
            );
            for (r, z) in [(20.0, 0.0), (8.0, 16.0)] {
                for s in [0.0, sign] {
                    let centre = Point3::new(0.0, 0.0, (z + 1.2 * s) * k);
                    let radius = (r + 1.6 * s) * k;
                    assert!(
                        body.edges().any(|e| matches!(e.shape(),
                            EdgeShape::Curve { curve: Curve::Circle(c), .. }
                            if (c.frame().origin() - centre).length() <= 1e-9 * k
                            && (c.radius().mm() - radius).abs() <= 1e-9 * k
                        )),
                        "missing rim at {centre:?}, radius {radius}"
                    );
                }
            }
        }
    }

    #[test]
    fn normal_thickness_at_three_scales() {
        for k in [0.01, 1.0, 1000.0] {
            for (a, b) in [(20.0, 8.0), (10.0, 10.0)] {
                let sheet = loft(&[circle(0.0, a * k), circle(16.0 * k, b * k)]);
                assert_eq!(sheet.faces().len(), 1);
                for sign in [-1.0, 1.0] {
                    check_shell(&sheet, k, sign, a == b);
                }
            }
        }
    }

    #[test]
    fn inward_offset_at_and_past_the_apex_is_refused() {
        use scx_offset::{OffsetError, OffsetFacesError, OffsetSurfaceError, Part};
        let sheet = loft(&[circle(0.0, 20.0), circle(16.0, 8.0)]);
        // The small rim reaches the axis at 8 / 0.8 = 10 mm.
        let at = Thicken::In(Length::from_mm(10.0));
        assert!(with_cx(|cx| thicken(&sheet, at, Join::Extend, cx)).is_err());
        let how = Thicken::In(Length::from_mm(10.1));
        assert!(matches!(
            with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)),
            Err(OffsetError::Faces(OffsetFacesError::Face {
                cause: OffsetSurfaceError::Collapses {
                    part: Part::Apex,
                    ..
                },
                ..
            }))
        ));
    }

    #[test]
    fn disabling_promotion_keeps_the_loft_net() {
        let sections = [circle(0.0, 20.0), circle(16.0, 8.0)];
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let mut scratch = Scratch::new();
        let doc = Document::default();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = loft_uncapped(&sections, &Loft::new(LoftRules::as_saved()), &mut cx).unwrap();
        assert_eq!(made.faces.walls.len(), 1);
        assert!(
            made.body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
        );
    }

    /// Two sections placed apart hold the numbers of their planes rounded each on its own: the pair is
    /// one cone wherever it stands, however its planes face, its circles run and their seams stand.
    #[test]
    fn a_turned_pair_far_from_the_origin_is_a_cone() {
        use scx_num::vector3d::Vec3;
        let n = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
        let x = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let lean = (n + x * 5e-16).normalized().unwrap().as_vec();
        for at in [[0.0; 3], [1234.5, -987.6, 543.21], [1.0e5, 2.0e5, -0.7e5]] {
            for turn in 0..8 {
                let is = |bit: i32| turn & bit != 0;
                let place = |z: f64, radius: f64, up: Vec3, flip: bool, angle: f64| {
                    let up = if flip { -up } else { up };
                    let o = Point3::from_array(at) + n * z;
                    let frame = frame(o.to_array(), up.to_array(), x.to_array());
                    let sense = if is(4) {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    };
                    let circle = Segment::Circle {
                        centre: Point2::new(0.0, 0.0),
                        radius,
                        seam: UnitVec2::from_angle(angle).unwrap(),
                        sense,
                    };
                    Section::new(frame, vec![circle])
                };
                let sheet = loft(&[
                    place(0.0, 20.0, n, is(1), 0.7),
                    place(16.0, 8.0, lean, is(2), -2.0),
                ]);
                assert!(cone(&sheet), "{at:?} {turn}");
                // The front is outward, whichever way the circles run.
                for (how, want) in [
                    (Thicken::Out(Length::from_mm(2.0)), 1184.0),
                    (Thicken::In(Length::from_mm(2.0)), 1056.0),
                ] {
                    let body = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
                        .unwrap()
                        .body;
                    let want = want * core::f64::consts::PI;
                    let got = vol(&body);
                    assert!((got - want).abs() <= 1e-9 * want, "{at:?} {turn}: {got}");
                }
            }
        }
    }

    /// Centres off one axis by more than their numbers across it are rounded by are another shape,
    /// though the resolution does not tell it from a cone: the wall is not moved onto one. How far up
    /// the axis the pair stands says nothing of that: 1e-9 across is no rounding at z = 2^20 either.
    /// Across x = 2e5 the numbers hold it to 4 roundings of 2e5 for each centre, 1.8e-10 in all.
    #[test]
    fn a_pair_drawn_off_axis_by_a_little_is_not_moved() {
        let pair = |at: [f64; 2], off: f64| {
            let place = |z: f64, x: f64, radius: f64| {
                let mut s = circle(z, radius);
                s.frame = frame(
                    [at[0] + x, 0.0, at[1] + z],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                );
                s
            };
            made(&[place(0.0, 0.0, 20.0), place(16.0, off, 8.0)])
        };
        let up = 1_048_576.0;
        for (at, inside, outside) in [
            ([0.0, 0.0], 0.0, 1e-13),
            ([0.0, up], 0.0, 1e-13),
            ([2.0e5, 0.0], 1e-10, 2.5e-10),
        ] {
            let (sheet, through) = pair(at, inside);
            assert!(cone(&sheet), "{at:?}");
            // Stated: at least the way between the centres, never more than a quarter of the zone.
            assert!(inside <= through && through <= 2.5e-6, "{at:?} {through}");
            for off in [outside, 1e-9, 1e-7, 1e-6, 1e-5] {
                assert!(!cone(&pair(at, off).0), "{at:?} {off}");
            }
            // The thicken's reader takes the net for a cone: the layer is a cone's, L = 20 long at the mean
            // radius 14, its normal 0.8 across the axis: 2 pi L (14 w + 0.8 w^2 / 2) by hand.
            let sheet = pair(at, 1e-9).0;
            for (how, w) in [
                (Thicken::Out(Length::from_mm(2.0)), 2.0),
                (Thicken::In(Length::from_mm(2.0)), -2.0_f64),
            ] {
                let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)).unwrap();
                let want = (40.0 * core::f64::consts::PI * (14.0 * w + 0.4 * w * w)).abs();
                let got = vol(&made.body);
                let found = with_cx(|cx| scx_check::check(&made.body, cx, Scope::Full).unwrap());
                assert!(
                    (got - want).abs() < 1e-8 * want,
                    "{at:?} {how:?}: {got} {want}"
                );
                assert!(
                    found.is_clean() && found.class == Class::Solid,
                    "{at:?}: {found:?}"
                );
            }
        }
    }

    /// A plane drawn far from its circle: its origin `l` away and the centre `l` back, along (3, 4) / 5.
    /// The products round before they cancel, so the circle drawn is not about the axis its summed
    /// centre is on, by up to 5e-7 at 1e10: the loft states at least that, not the rounding of the
    /// small numbers left. The displacement here is by whole numbers, apart from the loft's own.
    #[test]
    fn a_circle_drawn_far_from_its_origin_states_what_placing_it_lost() {
        // `x l + o` exactly: x is m / 2^53, and `l` and `o` are whole.
        let exact = |x: f64, l: f64, o: f64| {
            let two53 = 9_007_199_254_740_992.0;
            let m = (x * two53) as i128;
            assert_eq!((m as f64) / two53, x);
            assert_eq!((o as i128) as f64, o);
            let sum = m * (l as i128) + (o as i128) * (two53 as i128);
            sum as f64 / two53
        };
        let near = made(&[circle(0.0, 20.0), circle(16.0, 8.0)]);
        assert!(near.1 < 1e-12);
        let mut most = 0.0_f64;
        for l in [1e4, 1e6, 1e8, 1e10, 1e11] {
            let mut off = 0.0_f64;
            let far = [(0.0, 20.0), (16.0, 8.0)].map(|(z, radius)| {
                let o = [-0.6 * l, -0.8 * l, z];
                let f = frame(o, [0.0, 0.0, 1.0], [0.6, 0.8, 0.0]);
                let x = *f.x();
                off = off.max(scx_num::fmath::hypot(
                    exact(x.x, l, o[0].round()),
                    exact(x.y, l, o[1].round()),
                ));
                assert_eq!([o[0].round(), o[1].round()], [o[0], o[1]]);
                let mut s = circle(z, radius);
                s.frame = f;
                if let [Segment::Circle { centre, .. }] = s.segments.as_mut_slice() {
                    *centre = Point2::new(l, 0.0);
                }
                s
            });
            let (sheet, through) = made(&far);
            // Past a quarter of the zone the circles keep their net.
            assert_eq!(cone(&sheet), off <= 2.5e-6, "{l}: {off} {through}");
            if !cone(&sheet) {
                continue;
            }
            assert!(
                off <= through && through <= off + 1e-12,
                "{l}: {off} {through}"
            );
            assert!(through <= 2.5e-6);
            most = most.max(off);
            // The rims and the thickened body are the near one's.
            for e in sheet.edges() {
                if let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } = e.shape()
                {
                    let o = c.frame().origin();
                    assert!(scx_num::fmath::hypot(o.x, o.y) <= off + 1e-12, "{l} {o:?}");
                }
            }
            let how = Thicken::Out(Length::from_mm(2.0));
            let volume = |b: &Brep| {
                vol(&with_cx(|cx| thicken(b, how, Join::Extend, cx))
                    .unwrap()
                    .body)
            };
            assert!((volume(&sheet) - volume(&near.0)).abs() <= 1e-6, "{l}");
        }
        assert!(most > 4.9e-7, "{most}");
    }

    /// A normal leaning by `t` = 2^-i makes the frame's second axis 1 + t^2 long, stored as 1: at `y`
    /// along it the circle drawn is `y t^2` beyond its summed centre. That is a part of the zone at
    /// a large `y`, also where the square of `t^2` is under the smallest double (from i = 269).
    #[test]
    fn a_second_axis_rounded_by_very_little_is_stated_at_a_great_length() {
        let two = |k: i32| scx_num::fmath::powi(2.0, k);
        let pair = |i: i32, y: f64| {
            let t = two(-i);
            made(&[(0.0, 20.0), (16.0, 8.0)].map(|(z, radius)| {
                let mut s = circle(z, radius);
                s.frame = frame([t * z, -y, z], [t, 0.0, 1.0], [1.0, 0.0, -t]);
                if let [Segment::Circle { centre, .. }] = s.segments.as_mut_slice() {
                    *centre = Point2::new(0.0, y);
                }
                s
            }))
        };
        for i in [200, 267, 268, 269, 270, 300] {
            // 2^-16 off, past a quarter of the zone: the circles keep their net.
            let (sheet, through) = pair(i, two(2 * i - 16));
            assert!(!cone(&sheet), "{i}: {through}");
            // 2^-20 off: a cone, which states it.
            let (sheet, through) = pair(i, two(2 * i - 20));
            assert!(cone(&sheet), "{i}: {through}");
            let off = two(-20);
            assert!(
                off <= through && through <= off + 1e-12,
                "{i}: {off} {through}"
            );
        }
    }

    /// The sheet and the distance stated of it.
    fn made(sections: &[Section]) -> (Brep, f64) {
        let made =
            with_cx(|cx| loft_uncapped(sections, &Loft::new(LoftRules::as_saved()), cx)).unwrap();
        (made.body, made.faces.certificate.through)
    }

    /// Between circles of 2e-5 and 640 only 1.6e-5 apart, a cone's small rim is 5e-13 up its axis
    /// from the tip, where a face on a cone closes on it: the ring would be a disc. The skin's net
    /// keeps both rims. With 160 for 640 the rim is far enough from the tip, and the sheet a cone.
    #[test]
    fn a_small_rim_is_not_lost_on_a_flat_cone() {
        for (small, wide, h, is_cone) in [
            (2e-5, 640.000_016_637_691_4, 1.6e-5, false),
            (1e-4, 19_999.999_976_620_064, 1e-4, false),
            (2e-5, 160.000_019_808_608_98, 1.6e-5, true),
        ] {
            for radii in [[small, wide], [wide, small]] {
                let (sheet, through) = made(&[circle(0.0, radii[0]), circle(h, radii[1])]);
                assert_eq!(cone(&sheet), is_cone, "{radii:?}");
                assert!(through <= 2.5e-6, "{radii:?} {through}");
                let mut rims = Vec::new();
                for e in sheet.edges() {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        panic!("{radii:?}: an edge is collapsed");
                    };
                    if e.start().id() == e.end().id() {
                        for k in 0..8 {
                            let t = interval.min() + interval.length() * f64::from(k) / 8.0;
                            let p = curve.point(t);
                            rims.push((p.z > h / 2.0, scx_num::fmath::hypot(p.x, p.y)));
                        }
                    }
                }
                assert_eq!(rims.len(), 16, "{radii:?}");
                for (high, r) in rims {
                    let want = radii[usize::from(high)];
                    assert!(
                        (r - want).abs() <= 1e-12 * wide,
                        "{radii:?}: {r} for {want}"
                    );
                }
            }
        }
    }

    /// Radii a little over the resolution apart make a cone whose rim walls are all but flat: the
    /// wall that opens the way the normals do is taken, not its mirror image, which is as near to
    /// them as the resolution tells.
    #[test]
    fn nearly_equal_circles_thicken() {
        for h in [0.5, 16.0, 400.0] {
            for d in [1.1e-5, 2e-5, 5e-5, 7e-5, 1e-4, 1e-3] {
                // So long and so near a cylinder it is left to the net, as before the cone.
                if h / d > 1e7 {
                    continue;
                }
                for d in [d, -d] {
                    let sheet = loft(&[circle(0.0, 10.0), circle(h, 10.0 + d)]);
                    assert!(cone(&sheet), "{h} {d}");
                    let slant = scx_num::fmath::hypot(h, d);
                    for sign in [1.0, -1.0] {
                        let t = Length::from_mm(0.5);
                        let how = if sign > 0.0 {
                            Thicken::Out(t)
                        } else {
                            Thicken::In(t)
                        };
                        let done = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx));
                        let body = done
                            .unwrap_or_else(|e| panic!("{h} {d} {sign}: {e:?}"))
                            .body;
                        assert_eq!(body.faces().len(), 4);
                        // Pappus: the slant by 0.5, its middle 0.25 along the normal.
                        let middle = 10.0 + d / 2.0 + sign * 0.25 * h / slant;
                        let want = core::f64::consts::PI * slant * middle;
                        let got = vol(&body);
                        assert!(
                            (got - want).abs() <= 1e-9 * want,
                            "{h} {d} {sign}: {got} {want}"
                        );
                    }
                }
            }
        }
    }

    /// Far out along the axis the rounding of a height, by the slope of so flat a rim wall, is more
    /// than its radius may be off. Such a pair keeps its net, whose thickening builds or is refused
    /// as before the cone, and is no defect; a wider step there is a cone and builds.
    #[test]
    fn a_pair_too_near_a_cylinder_for_its_place_keeps_its_net() {
        use scx_num::error::ErrorKind;
        let at = |z: f64, radius: f64| {
            let n = scx_num::vector3d::Vec3::new(0.3, -0.5, 0.8)
                .normalized()
                .unwrap();
            let o = Point3::new(1.0e5, 2.0e5, -0.7e5) + n * z;
            let mut s = circle(z, radius);
            s.frame = frame(o.to_array(), n.to_array(), [1.0, 0.6, 0.0]);
            s
        };
        for sign in [1.0, -1.0] {
            for d in [1.1e-5, 5e-5, 1e-4] {
                let sheet = loft(&[at(0.0, 10.0), at(400.0, 10.0 + sign * d)]);
                assert!(!cone(&sheet), "{d}");
                for how in [Thicken::Out, Thicken::In] {
                    let how = how(Length::from_mm(0.5));
                    if let Err(e) = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)) {
                        assert_eq!(e.kind(), ErrorKind::Unsupported, "{d} {e:?}");
                    }
                }
            }
            let sheet = loft(&[at(0.0, 10.0), at(16.0, 10.0 + sign * 1.1e-3)]);
            assert!(cone(&sheet));
            let how = Thicken::Out(Length::from_mm(0.5));
            assert!(with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)).is_ok());
        }
    }

    fn cone(sheet: &Brep) -> bool {
        sheet
            .faces()
            .all(|f| matches!(f.surface(), Surface::Cone(_)))
    }

    #[test]
    fn no_frustum_for_eccentric_tilted_or_bowed_lofts() {
        let mut shifted = circle(16.0, 8.0);
        shifted.frame = frame([0.001, 0.0, 16.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let mut tilted = circle(16.0, 8.0);
        tilted.frame = frame([0.0, 0.0, 16.0], [0.0, 0.01, 1.0], [1.0, 0.0, 0.0]);
        for sheet in [
            loft(&[circle(0.0, 20.0), tilted]),
            loft(&[circle(0.0, 20.0), shifted]),
            loft(&[circle(0.0, 20.0), circle(8.0, 15.0), circle(16.0, 8.0)]),
        ] {
            assert!(
                sheet
                    .faces()
                    .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
            );
        }
    }
}
