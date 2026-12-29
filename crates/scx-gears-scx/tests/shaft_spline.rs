// Written for solidcorex. Apache-2.0.
//! `shaft_spline` and `spline_body` (`FE4`) judged against closed forms: a cut removes
//! `length * (pi r^2 - area of the outline)` and a body is `length * area`, the area being the
//! planar layer's own (exact lines and arcs), never a number read from another kernel.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_gears::{
    Canonical, Fit, PIN_DEDENDUM, Place, Seat, Spline, SplineCause, Unbuilt, pin_record,
    shaft_spline, spline_body,
};
use scx_gears_scx::Scx;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::seat::{RoundFace, seat_frame};
use scx_teeth::section::outline_loop;
use scx_teeth::shaft_spline::StraightNumbers;
use scx_teeth::shaft_spline::{
    InvoluteNumbers, SplineForm, SplineMake, SplineMaster, SplineNumbers, plan,
};
use scx_teeth::straight::{StraightFit, TipCorner};

const R: f64 = 10.0;
const H: f64 = 30.0;

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn shaft() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &f,
        Length::from_mm(R),
        Length::from_mm(H),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn bore_at(b: &Brep) -> Brep {
    b.clone()
}

fn numbers(major: Option<f64>, length: f64) -> SplineNumbers {
    SplineNumbers {
        form: SplineForm::Straight(StraightNumbers {
            major_diameter: major,
            minor_diameter: 16.0,
            tooth_width: 3.0,
            root_round: 0.0,
            tip: TipCorner::Plain,
            fit: StraightFit {
                side_clearance: 0.05,
                major_clearance: 0.1,
                minor_clearance: 0.1,
                hub_root_round: 0.0,
                hub_tip_round: 0.0,
            },
        }),
        teeth: 6,
        length,
        make: SplineMake::Shaft,
        master: SplineMaster::None,
        cutter_diameter: None,
        end_chamfer: None,
        entry_chamfer: None,
    }
}

fn seat(radius: f64) -> Seat {
    let face = RoundFace::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), radius, 0.0, H).unwrap();
    let frame = seat_frame(&face, Point3::new(radius, 0.0, H), None).unwrap();
    Seat { face, frame }
}

/// The area of an outline of the plan, by the planar layer.
fn area(n: &SplineNumbers, hub: bool) -> f64 {
    let doc = doc();
    let p = plan(n, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let o = if hub { &p.hub } else { &p.shaft };
    let l = outline_loop(
        o,
        0.0,
        doc.resolution().approx().mm(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Region::new(l.segments, vec![], doc.resolution())
        .unwrap()
        .area()
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

#[test]
fn a_cut_removes_the_spaces_of_the_outline() {
    let n = numbers(Some(2.0 * R), 12.0);
    let (f, fit) =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap();
    assert_eq!(fit, Fit::Exact);
    near(
        volume(f.body.body()),
        PI * R * R * H - 12.0 * (PI * R * R - area(&n, false)),
        "volume",
    );
    // The same twice.
    let (g, _) =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap();
    assert!(f.body.body().same_content(g.body.body()));
}

#[test]
fn a_size_left_out_is_the_shafts_own_and_is_said() {
    let n = numbers(None, 12.0);
    let (f, fit) =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap();
    assert_eq!(
        fit,
        Fit::Adjusted {
            asked: None,
            used: R
        }
    );
    let used = numbers(Some(2.0 * R), 12.0);
    near(
        volume(f.body.body()),
        PI * R * R * H - 12.0 * (PI * R * R - area(&used, false)),
        "volume",
    );
}

/// A spline smaller or larger than the shaft (PF3227): the shaft is turned down or built up
/// to the spline's major diameter first, so the body is a shaft of that radius cut as one of
/// its own size.
#[test]
fn another_size_than_the_shafts_turns_or_builds_the_shaft_to_it() {
    for major in [17.0, 22.0] {
        let n = numbers(Some(major), 12.0);
        let (f, fit) = run(|cx| {
            shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx)
        })
        .unwrap();
        assert_eq!(fit, Fit::Exact);
        let r = major / 2.0;
        near(
            volume(f.body.body()),
            PI * R * R * (H - 12.0) + area(&n, false) * 12.0 + PI * (r * r - R * R) * (H - 12.0),
            &format!("{major}"),
        );
    }
}

#[test]
fn teeth_longer_than_the_face_are_refused() {
    let n = numbers(Some(2.0 * R), H + 1.0);
    let e =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap_err();
    assert_eq!(e.name(), "too_long");
}

#[test]
fn what_is_not_built_is_named() {
    let mut n = numbers(Some(2.0 * R), 12.0);
    n.master = SplineMaster::ToothOut { angle: 0.0 };
    let e =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap_err();
    assert!(matches!(
        e,
        scx_gears::FeatureError::Op {
            cause: SplineCause::Unbuilt(Unbuilt::Master),
            ..
        }
    ));
}

fn involute(teeth: u32, make: SplineMake) -> SplineNumbers {
    SplineNumbers {
        form: SplineForm::Involute(InvoluteNumbers {
            module: Some(1.0),
            side_clearance: 0.06,
            tip_clearance: 0.2,
            ..Default::default()
        }),
        teeth,
        make,
        ..numbers(None, 12.0)
    }
}

/// Involute teeth (research 72 MK18's exact NURBS walls): the bodies are the outlines
/// extruded, the same twice; a cut into a part is refused by name until the subtraction
/// certifies the flank walls against the round face.
#[test]
fn involute_bodies_are_the_outlines_extruded_and_a_cut_is_named() {
    let n = involute(19, SplineMake::Both { hub_diameter: 40.0 });
    let b = run(|cx| spline_body::<Scx>(&Spline { numbers: n }, cx)).unwrap();
    let again = run(|cx| spline_body::<Scx>(&Spline { numbers: n }, cx)).unwrap();
    let (shaft_body, hub_body) = (b.shaft.unwrap(), b.hub.unwrap());
    near(
        volume(shaft_body.body.body()),
        12.0 * area(&n, false),
        "shaft",
    );
    near(
        volume(hub_body.body.body()),
        12.0 * (PI * 400.0 - area(&n, true)),
        "hub",
    );
    assert!(
        shaft_body
            .body
            .body()
            .same_content(again.shaft.unwrap().body.body())
    );
    assert!(
        hub_body
            .body
            .body()
            .same_content(again.hub.unwrap().body.body())
    );
    let n = involute(19, SplineMake::Shaft);
    let e =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap_err();
    assert_eq!(e.name(), "involute_walls");
}

#[test]
fn a_bad_number_names_itself() {
    let mut n = numbers(Some(2.0 * R), 12.0);
    n.teeth = 1;
    let e =
        run(|cx| shaft_spline::<Scx>(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap_err();
    let scx_gears::FeatureError::Op {
        cause: SplineCause::Plan(p),
        ..
    } = e
    else {
        panic!()
    };
    assert!(p.change().is_some());
}

#[test]
fn bodies_are_the_outlines_extruded() {
    let mut n = numbers(Some(2.0 * R), 12.0);
    n.make = SplineMake::Both { hub_diameter: 40.0 };
    let b = run(|cx| spline_body::<Scx>(&Spline { numbers: n }, cx)).unwrap();
    near(
        volume(b.shaft.unwrap().body.body()),
        12.0 * area(&n, false),
        "shaft",
    );
    near(
        volume(b.hub.unwrap().body.body()),
        12.0 * (PI * 400.0 - area(&n, true)),
        "hub",
    );
}

#[test]
fn a_hub_is_cut_into_a_bore() {
    let n = numbers(Some(2.0 * R), 12.0);
    let p = plan(&n, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let tips = p.made.hub_minor_diameter / 2.0;
    // A block with a round bore of the tips' radius.
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ring = scx_make::cylinder(
        &f,
        Length::from_mm(15.0),
        Length::from_mm(H),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let bore = scx_make::cylinder(
        &f,
        Length::from_mm(tips),
        Length::from_mm(H + 2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let ring = run(|cx| {
        scx_boolean::boolean(&ring, &bore_at(&bore), scx_boolean::BooleanOp::Subtract, cx)
            .map(|d| d.body)
    })
    .unwrap();
    let ring_volume = PI * (225.0 - tips * tips) * H;
    near(volume(&ring), ring_volume, "ring");
    let face = RoundFace::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), tips, 0.0, H).unwrap();
    let frame = seat_frame(&face, Point3::new(tips, 0.0, H), None).unwrap();
    let (cut, fit) = run(|cx| {
        shaft_spline::<Scx>(
            &ring,
            &Spline { numbers: n },
            Place::Bore(Seat { face, frame }),
            cx,
        )
    })
    .unwrap();
    assert_eq!(fit, Fit::Exact);
    near(
        volume(cut.body.body()),
        ring_volume - 12.0 * (area(&n, true) - PI * tips * tips),
        "bore cut",
    );
}

fn cylinder_at(f: &Frame, r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        f,
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    run(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx).map(|d| d.body))
        .unwrap()
}

/// `body` drilled through by a set screw's hole of radius 1.5 at height `h`, across the axis
/// along y for even `k`, along x for odd.
fn drill(body: &Brep, k: usize, h: f64) -> Brep {
    let (along, x) = if k.is_multiple_of(2) {
        (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
    } else {
        (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
    };
    let at = Point3::new(0.0, 0.0, h) - along * 40.0;
    subtract(
        body,
        &cylinder_at(&Frame::new(at, along, x).unwrap(), 1.5, 80.0),
    )
}

/// A round block of radius 15 and height `H` with a bore of `bore` along its axis, drilled
/// at each height of `holes` ([`drill`]).
fn hub_ring(bore: f64, holes: &[f64]) -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut body = subtract(&cylinder_at(&f, 15.0, H), &cylinder_at(&f, bore, H + 2.0));
    for (k, &h) in holes.iter().enumerate() {
        body = drill(&body, k, h);
    }
    body
}

/// Row PF3251, the pin's `cut_bore` (SolidCraft `what_opens_in_a_bore_stays_open_when_the_spline_narrows_it`):
/// a bore wider than the tips of the hub's teeth is filled in to them before the opening is cut.
/// A whole band (nothing opens in it) gets a sleeve over the teeth: the cut is the bore's of
/// the tips' radius, past the teeth the bore keeps its own size. A bore a set screw's hole
/// opens in is moved in instead, so the hole stays open: drilled before the spline or after
/// it, the same solid, with the teeth stopping short of the far end (the bore cut back to its
/// own size past them) and running the whole bore.
#[test]
fn a_bore_wider_than_the_hub_s_tips_is_filled_to_them() {
    let p = plan(
        &numbers(Some(2.0 * R), 12.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let tips = p.made.hub_minor_diameter / 2.0;
    let wide = tips + 1.0;
    let cut = |body: &Brep, length: f64| {
        let n = numbers(Some(2.0 * R), length);
        let (done, fit) = run(|cx| {
            shaft_spline::<Scx>(body, &Spline { numbers: n }, Place::Bore(seat(wide)), cx)
        })
        .unwrap_or_else(|e| panic!("{length}: {e}"));
        assert_eq!(fit, Fit::Exact);
        done.body.body().clone()
    };
    // A whole band: the sleeve, then the tips' cut; past the teeth the wide bore.
    let n = numbers(Some(2.0 * R), 12.0);
    let opening = area(&n, true) - PI * tips * tips;
    let filled = PI * (225.0 - wide * wide) * H + 12.0 * PI * (wide * wide - tips * tips);
    near(
        volume(&cut(&hub_ring(wide, &[]), 12.0)),
        filled - 12.0 * opening,
        "sleeve",
    );
    // Something opens in the bore: moved, the hole kept.
    for (length, holes) in [(12.0, &[H - 6.0, 10.0][..]), (H, &[H - 6.0][..])] {
        let before = cut(&hub_ring(wide, holes), length);
        let mut drilled_after = cut(&hub_ring(wide, &[]), length);
        for (k, &h) in holes.iter().enumerate() {
            drilled_after = drill(&drilled_after, k, h);
        }
        near(
            volume(&before),
            volume(&drilled_after),
            &format!("{length}: drilled before and after"),
        );
    }
}

#[test]
fn an_omitted_dedendum_is_the_standards_and_the_pins_is_written_in() {
    let inv = SplineNumbers {
        form: SplineForm::Involute(InvoluteNumbers {
            module: Some(1.0),
            ..Default::default()
        }),
        ..numbers(None, 5.0)
    };
    let SplineForm::Involute(i) = pin_record(inv).form else {
        panic!()
    };
    assert_eq!(i.dedendum, Some(PIN_DEDENDUM));
    // Straight numbers and a given dedendum are untouched.
    assert_eq!(
        pin_record(numbers(Some(20.0), 5.0)),
        numbers(Some(20.0), 5.0)
    );
    let given = SplineNumbers {
        form: SplineForm::Involute(InvoluteNumbers {
            module: Some(1.0),
            dedendum: Some(0.9),
            ..Default::default()
        }),
        ..numbers(None, 5.0)
    };
    assert_eq!(pin_record(given), given);
}

#[test]
fn the_record_round_trips_and_is_canonical() {
    let cases = [
        Spline {
            numbers: numbers(Some(20.0), 5.0),
        },
        Spline {
            numbers: SplineNumbers {
                form: SplineForm::Involute(InvoluteNumbers {
                    module: Some(1.5),
                    dedendum: Some(0.85),
                    side_clearance: 0.1,
                    ..Default::default()
                }),
                make: SplineMake::Both { hub_diameter: 50.0 },
                master: SplineMaster::WideTooth { angle: 45.0 },
                cutter_diameter: Some(80.0),
                end_chamfer: Some(scx_teeth::shaft_spline::Chamfer {
                    size: 1.0,
                    shape: scx_teeth::shaft_spline::ChamferShape::Angle(30.0),
                }),
                ..numbers(None, 7.0)
            },
        },
    ];
    for s in cases.into_iter().chain(every_variant()) {
        let c = Canonical::of(&s).unwrap();
        let back: Spline = Canonical::decode(c.bytes()).unwrap();
        assert_eq!(back, s);
        assert_eq!(Canonical::of(&back).unwrap(), c);
    }
}

/// Records that between them hold every form, corner, chamfer, make and master, and every
/// number that may be left out both given and left out; no two numbers of one are the same.
fn every_variant() -> Vec<Spline> {
    use scx_teeth::shaft_spline::{Chamfer, ChamferShape, SerrationNumbers};
    let fit = StraightFit {
        side_clearance: 0.01,
        major_clearance: 0.02,
        minor_clearance: 0.03,
        hub_root_round: 0.04,
        hub_tip_round: 0.05,
    };
    let chamfer = |size: f64, shape: ChamferShape| Some(Chamfer { size, shape });
    let base = SplineNumbers {
        teeth: 17,
        length: 23.0,
        ..numbers(None, 7.0)
    };
    let serration = SerrationNumbers {
        major_diameter: Some(31.0),
        minor_diameter: 29.0,
        flank_angle: Some(61.0),
        root_round: 0.11,
        tip: TipCorner::Round { radius: 0.13 },
        fit,
    };
    let involute = InvoluteNumbers {
        module: Some(1.25),
        pressure_angle: Some(37.5),
        addendum: Some(0.51),
        dedendum: Some(0.71),
        root_fillet: Some(0.31),
        profile_shift: Some(0.17),
        thinning: Some(0.019),
        hub_addendum: Some(0.53),
        hub_root_round: Some(0.23),
        form_clearance: Some(0.09),
        side_clearance: 0.07,
        tip_clearance: 0.08,
    };
    let straight = StraightNumbers {
        major_diameter: Some(33.0),
        minor_diameter: 27.0,
        tooth_width: 6.0,
        root_round: 0.21,
        tip: TipCorner::Chamfer { size: 0.37 },
        fit,
    };
    [
        SplineNumbers {
            form: SplineForm::Serration(serration),
            make: SplineMake::Hub { diameter: 41.0 },
            master: SplineMaster::ToothOut { angle: 7.5 },
            cutter_diameter: Some(83.0),
            end_chamfer: chamfer(0.9, ChamferShape::Equal),
            entry_chamfer: chamfer(0.7, ChamferShape::Across(0.6)),
            ..base
        },
        SplineNumbers {
            form: SplineForm::Serration(SerrationNumbers {
                major_diameter: None,
                flank_angle: None,
                tip: TipCorner::Plain,
                ..serration
            }),
            make: SplineMake::Shaft,
            master: SplineMaster::None,
            ..base
        },
        SplineNumbers {
            form: SplineForm::Involute(involute),
            make: SplineMake::Both { hub_diameter: 47.0 },
            master: SplineMaster::WideTooth { angle: 11.0 },
            end_chamfer: chamfer(0.8, ChamferShape::Angle(35.0)),
            ..base
        },
        SplineNumbers {
            form: SplineForm::Involute(InvoluteNumbers {
                module: None,
                pressure_angle: None,
                addendum: None,
                dedendum: None,
                root_fillet: None,
                profile_shift: None,
                thinning: None,
                hub_addendum: None,
                hub_root_round: None,
                form_clearance: None,
                ..involute
            }),
            ..base
        },
        SplineNumbers {
            form: SplineForm::Straight(straight),
            entry_chamfer: chamfer(0.65, ChamferShape::Angle(55.0)),
            ..base
        },
        SplineNumbers {
            form: SplineForm::Straight(StraightNumbers {
                major_diameter: None,
                ..straight
            }),
            ..base
        },
    ]
    .map(|numbers| Spline { numbers })
    .to_vec()
}

/// Bytes that decode are the bytes their parameters encode to: every byte of each record
/// after its header changed in a few ways, those of the numbers left out among them, is
/// another spline's record or none.
#[test]
fn no_two_records_name_one_spline() {
    let mut refused = 0;
    for s in every_variant() {
        let c = Canonical::of(&s).unwrap();
        for i in 6..c.bytes().len() {
            for flip in [0x01, 0x40, 0x80, 0xff] {
                let mut other = c.bytes().to_vec();
                other[i] ^= flip;
                match Canonical::decode::<Spline>(&other) {
                    Ok(back) => {
                        let again = Canonical::of(&back).unwrap();
                        assert_eq!(again.bytes(), other, "byte {i} by {flip:#x} of {s:?}");
                    }
                    Err(_) => refused += 1,
                }
            }
        }
    }
    assert!(refused > 0);
}
