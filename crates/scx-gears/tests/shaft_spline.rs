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
        run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap();
    assert_eq!(fit, Fit::Exact);
    near(
        volume(f.body.body()),
        PI * R * R * H - 12.0 * (PI * R * R - area(&n, false)),
        "volume",
    );
    // The same twice.
    let (g, _) =
        run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
            .unwrap();
    assert!(f.body.body().same_content(g.body.body()));
}

#[test]
fn a_size_left_out_is_the_shafts_own_and_is_said() {
    let n = numbers(None, 12.0);
    let (f, fit) =
        run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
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
        let (f, fit) =
            run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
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
    let e = run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
        .unwrap_err();
    assert_eq!(e.name(), "too_long");
}

#[test]
fn what_is_not_built_is_named() {
    let mut n = numbers(Some(2.0 * R), 12.0);
    n.master = SplineMaster::ToothOut { angle: 0.0 };
    let e = run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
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
    let b = run(|cx| spline_body(&Spline { numbers: n }, cx)).unwrap();
    let again = run(|cx| spline_body(&Spline { numbers: n }, cx)).unwrap();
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
    let e = run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
        .unwrap_err();
    assert_eq!(e.name(), "involute_walls");
}

#[test]
fn a_bad_number_names_itself() {
    let mut n = numbers(Some(2.0 * R), 12.0);
    n.teeth = 1;
    let e = run(|cx| shaft_spline(&shaft(), &Spline { numbers: n }, Place::Shaft(seat(R)), cx))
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
    let b = run(|cx| spline_body(&Spline { numbers: n }, cx)).unwrap();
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
fn a_hub_is_cut_into_a_bore_and_a_wide_bore_is_refused() {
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
        shaft_spline(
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
    let wide = seat(tips + 1.0);
    let hub_body = shaft();
    let e = run(|cx| shaft_spline(&hub_body, &Spline { numbers: n }, Place::Bore(wide), cx))
        .unwrap_err();
    assert_eq!(e.name(), "bore_too_wide");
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
    for s in cases {
        let c = Canonical::of(&s).unwrap();
        let back: Spline = Canonical::decode(c.bytes()).unwrap();
        assert_eq!(back, s);
        assert_eq!(Canonical::of(&back).unwrap(), c);
    }
}
