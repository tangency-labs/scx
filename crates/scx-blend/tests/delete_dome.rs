// Written for solidcorex. Apache-2.0.
//! The dome or the tip on a pin deleted (row `PF14092`): the pin ends flat where it met the dome, or
//! runs on to a point where it narrows. Every volume is a plate's, a cylinder's and cones' by hand.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::delete_faces_past_later_round as delete;
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const PLATE: f64 = 6000.0;
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(x: f64, y: f64, z: f64, up: Vec3, along: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), up, along).unwrap()
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

fn join(a: &Brep, b: &Brep) -> Brep {
    both(a, b, BooleanOp::Union)
}

/// 40 by 30 by 5, its corner at the origin.
fn plate() -> Brep {
    let f = at(0.0, 0.0, 0.0, UP, X);
    run(Proofs::Prove, |cx| {
        scx_make::block(&f, [40.0, 30.0, 5.0].map(mm), cx)
    })
    .unwrap()
    .body
}

fn rod(f: &Frame, r: f64, h: f64) -> Brep {
    run(Proofs::Prove, |cx| scx_make::cylinder(f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn ball(x: f64, y: f64, z: f64, r: f64, axis: Vec3, along: Vec3) -> Brep {
    let f = at(x, y, z, axis, along);
    run(Proofs::Prove, |cx| scx_make::sphere(&f, mm(r), cx))
        .unwrap()
        .body
}

/// The plate and the pin of radius 5 on it up to z 15, its seam toward `along`.
fn pin(along: Vec3) -> Brep {
    join(&plate(), &rod(&at(20.0, 15.0, 5.0, UP, along), 5.0, 10.0))
}

/// `(radius, height)` turned about the pin's axis and joined to the plate.
fn turned(outline: &[[f64; 2]]) -> Brep {
    let n = outline.len();
    let p = |i: usize| Point2::new(outline[i % n][0], outline[i % n][1]);
    let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let f = at(20.0, 15.0, 0.0, X.cross(UP), X);
    let made = run(Proofs::Prove, |cx| {
        scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
    });
    join(&plate(), &made.unwrap().body)
}

fn on(b: &Brep, kind: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| kind(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn balls(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Sphere(_)))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `gone` deleted in both modes: `want` mm3 and `faces` faces, every check clean.
fn holds(b: &Brep, gone: &[FaceId], want: f64, faces: usize, why: &str) {
    for mode in MODES {
        let made = run(mode, |cx| delete(b, gone, cx))
            .unwrap_or_else(|e| panic!("{why}, {mode:?}: {e:?}"))
            .body;
        let v = vol(&made);
        assert!((v - want).abs() < 1e-8 * want, "{why}: {v} against {want}");
        assert_eq!(made.faces().len(), faces, "{why}");
        let report = run(mode, |cx| scx_check::check(&made, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{why}, {mode:?}: {report:?}");
        assert_eq!(report.class, Class::Solid, "{why}");
    }
}

fn refused(b: &Brep, gone: &[FaceId], why: &str) {
    for mode in MODES {
        let e = run(mode, |cx| delete(b, gone, cx)).map(|d| vol(&d.body));
        assert!(
            matches!(
                e,
                Err(LocalError::Refused(LocalRefusal::Delete(
                    DeleteRefusal::GapDoesNotClose { .. }
                )))
            ),
            "{why}, {mode:?}: {e:?}"
        );
    }
}

/// The pin's rim under a ball of radius `r` about the middle of the pin's top: z 15 up to the pin's
/// own radius, and lower where a wider ball comes down over the pin.
fn rim(r: f64) -> f64 {
    15.0 - (r * r - 25.0).max(0.0).sqrt()
}

/// Flatter than the pin, a half ball, and balls wider than the pin, the seams of ball and pin turned.
#[test]
fn a_pin_ends_flat_where_its_ball_met_it() {
    for r in [4.0, 4.9, 5.0, 5.1, 6.0, 8.0] {
        for (axis, along, seam) in [
            (UP, X, X),
            (UP, X, Vec3::new(0.818, 0.575, 0.0)),
            (X, UP, X),
            (UP.cross(X), X, UP.cross(X)),
        ] {
            let b = join(&pin(seam), &ball(20.0, 15.0, 15.0, r, axis, along));
            let want = PLATE + 25.0 * PI * (rim(r) - 5.0);
            let why = format!("ball {r} about {axis:?}, pin's seam {seam:?}");
            holds(&b, &balls(&b), want, 8, &why);
        }
    }
}

/// A rod along X with a ball at its end, its seam at the places a seam is often found, small, big and far
/// out.
#[test]
fn the_size_the_place_and_the_seam_change_nothing() {
    for (scale, out) in [(1.0, 0.0), (0.01, 0.0), (1000.0, 0.0), (1.0, 1e4)] {
        for turn in [0.0, 0.613_1, 1.226, 1.9] {
            let along = Vec3::new(0.0, f64::cos(turn), f64::sin(turn));
            let stock = rod(&at(out, out, out, X, along), 5.0 * scale, 10.0 * scale);
            for r in [5.0, 6.0] {
                let round = ball(out + 10.0 * scale, out, out, r * scale, UP, X);
                let b = join(&stock, &round);
                let long = 10.0 - (r * r - 25.0_f64).sqrt();
                let why = format!("scale {scale} out {out} turn {turn} ball {r}");
                let want = 25.0 * PI * long * scale.powi(3);
                holds(&b, &balls(&b), want, 3, &why);
            }
        }
    }
}

/// A square post whose tip is a pyramid: its four upright walls never meet over the gap.
#[test]
fn a_pyramid_on_a_post_is_cut_off() {
    let house = |side: Vec3, along: Vec3| {
        let p = Point2::new;
        let o = [
            p(-4.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 10.0),
            p(0.0, 13.0),
            p(-4.0, 10.0),
        ];
        let sides = (0..5)
            .map(|i| Segment::line(o[i], o[(i + 1) % 5]))
            .collect();
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let start = Point3::ORIGIN - along * 4.0;
        let f = Frame::new(start, along, side).unwrap();
        run(Proofs::Prove, |cx| {
            scx_make::extrude(&region, &f, scx_make::Span::new(mm(0.0), mm(8.0)), cx)
        })
        .unwrap()
        .body
    };
    // the frame's second axis is up in both
    let b = both(
        &house(X, X.cross(UP)),
        &house(UP.cross(X), X),
        BooleanOp::Intersect,
    );
    let slant = on(
        &b,
        |s| matches!(s, Surface::Plane(p) if (p.frame().z().z.abs() - 0.8).abs() < 1e-9),
    );
    assert_eq!(slant.len(), 4);
    holds(&b, &slant, 640.0, 6, "a pyramid");
}

/// A hole down through the dome and the pin has a rim of its own that lies in no plane.
#[test]
fn a_dome_with_a_hole_through_it_stays_refused() {
    let whole = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    let drill = rod(&at(21.0, 15.0, -1.0, UP, X), 1.0, 30.0);
    let b = both(&whole, &drill, BooleanOp::Subtract);
    for mode in MODES {
        let e = run(mode, |cx| delete(&b, &balls(&b), cx)).unwrap_err();
        assert!(!e.spent(), "{mode:?}: {e:?}");
    }
}

/// A flat cap of a wide ball whose middle lies down in the pin.
#[test]
fn a_shallow_dome_is_cut_off_at_its_rim() {
    for r in [7.0, 13.0, 50.0_f64] {
        let low = 15.0 - (r * r - 25.0).sqrt();
        let long = rod(&at(20.0, 15.0, 5.0, UP, X), 5.0, 60.0);
        let round = ball(20.0, 15.0, low, r, UP, X);
        let domed = both(&long, &round, BooleanOp::Intersect);
        // a low ball would take the foot of the pin too, so its foot is joined again
        let b = join(&pin(X), &domed);
        holds(&b, &balls(&b), PLATE + 250.0 * PI, 8, &format!("dome {r}"));
    }
}

/// A pin that widens up to its dome ends flat there; one that narrows runs on to its point.
#[test]
fn a_cone_below_ends_flat_or_runs_on_to_its_point() {
    let cone = |low: f64, high: f64, h: f64| PI * h / 3.0 * (low * low + low * high + high * high);
    let under = |top: f64| {
        let b = turned(&[[0.0, 2.0], [5.0, 2.0], [5.0, 5.0], [top, 15.0], [0.0, 15.0]]);
        join(&b, &ball(20.0, 15.0, 15.0, top, UP, X))
    };
    let wide = under(7.0);
    // the ball is wider than the cone for a way down: 49 - d^2 = (7 - 0.2 d)^2
    let d = 2.8 / 1.04;
    let want = PLATE + cone(5.0, 7.0 - 0.2 * d, 10.0 - d);
    holds(&wide, &balls(&wide), want, 8, "a cone that widens");
    let narrow = under(3.0);
    // from radius 5 at z 5 by 0.2 a millimetre: the point is at z 30
    let want = PLATE + cone(5.0, 0.0, 25.0);
    holds(&narrow, &balls(&narrow), want, 7, "a cone that narrows");
}

/// A neck between the pin and its ball, and a pointed tip, whose face is a cone.
#[test]
fn a_neck_and_a_pointed_tip_end_flat() {
    let neck = join(
        &join(&pin(X), &rod(&at(20.0, 15.0, 5.0, UP, X), 2.0, 15.0)),
        &ball(20.0, 15.0, 20.0, 4.0, UP, X),
    );
    let low = 20.0 - 12.0_f64.sqrt();
    let want = PLATE + 250.0 * PI + 4.0 * PI * (low - 15.0);
    holds(&neck, &balls(&neck), want, 10, "a neck");
    let tip = turned(&[[0.0, 2.0], [5.0, 2.0], [5.0, 15.0], [0.0, 19.0]]);
    let cone = on(&tip, |s| matches!(s, Surface::Cone(_)));
    holds(&tip, &cone, PLATE + 250.0 * PI, 8, "a tip");
}

/// A round between the pin and its dome stays, and the flat takes the dome's place on it. The round
/// of radius 2 starts at z 15, and the dome touches it where it leans 45 degrees.
#[test]
fn a_round_between_stays_under_the_flat() {
    // centre of the round's tube 3 from the axis; at 45 degrees its edge is 3 + sqrt 2 out
    let s = core::f64::consts::SQRT_2;
    let out = 3.0 + s;
    let p = Point2::new;
    let dome = out * s;
    let middle = 15.0 + s - out;
    let arc = |o: Point2, a: Point2, b: Point2| Segment::arc(o, a, b, Sense::Forward);
    let joint = p(out, 15.0 + s);
    let sides = vec![
        Segment::line(p(0.0, 2.0), p(5.0, 2.0)),
        Segment::line(p(5.0, 2.0), p(5.0, 15.0)),
        arc(p(3.0, 15.0), p(5.0, 15.0), joint),
        arc(p(0.0, middle), joint, p(0.0, middle + dome)),
        Segment::line(p(0.0, middle + dome), p(0.0, 2.0)),
    ];
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let f = at(20.0, 15.0, 0.0, X.cross(UP), X);
    let made = run(Proofs::Prove, |cx| {
        scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
    });
    let b = join(&plate(), &made.unwrap().body);
    // discs of radius 3 + sqrt(4 - h^2) for h from 0 to sqrt 2
    let band = 9.0 * s + 6.0 * (s * s / 2.0 + 2.0 * PI / 4.0) + 4.0 * s - s.powi(3) / 3.0;
    holds(&b, &balls(&b), PLATE + 250.0 * PI + PI * band, 9, "a round");
}

/// Pins with a dome each, both picked at once, and a rod with a dome at both ends.
#[test]
fn two_domes_are_cut_off_together() {
    let mut b = plate();
    for x in [9.0, 31.0] {
        b = join(&b, &rod(&at(x, 15.0, 5.0, UP, X), 5.0, 10.0));
        b = join(&b, &ball(x, 15.0, 15.0, 5.0, UP, X));
    }
    holds(&b, &balls(&b), PLATE + 500.0 * PI, 10, "two pins");
    let mut rounded = rod(&at(0.0, 0.0, 0.0, UP, X), 5.0, 10.0);
    for z in [0.0, 10.0] {
        rounded = join(&rounded, &ball(0.0, 0.0, z, 5.0, UP, X));
    }
    holds(&rounded, &balls(&rounded), 250.0 * PI, 3, "a capsule");
}

/// A spline copy of the dome, of the pin's wall and of both gives the same body.
#[test]
fn spline_copies_end_flat_too() {
    let b = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    let dome = balls(&b);
    let wall = on(&b, |s| matches!(s, Surface::Cylinder(_)));
    for nets in [dome.clone(), wall.clone(), [dome.clone(), wall].concat()] {
        let twin = nurbs_twin_of(&b, &nets).unwrap().body;
        let gone: Vec<FaceId> = twin
            .faces()
            .zip(b.faces())
            .filter(|(_, f)| dome.contains(&f.id()))
            .map(|(t, _)| t.id())
            .collect();
        holds(&twin, &gone, PLATE + 250.0 * PI, 8, &format!("{nets:?}"));
    }
}

/// The flat top of a pin would come back as it was, and the round end of a blind hole would be
/// filled: both stay refused.
#[test]
fn a_flat_top_and_the_round_end_of_a_hole_stay_refused() {
    let plain = pin(X);
    let top = on(
        &plain,
        |s| matches!(s, Surface::Plane(p) if (p.frame().origin().z - 15.0).abs() < 1e-9),
    );
    assert_eq!(top.len(), 1);
    refused(&plain, &top, "a flat top");
    let f = at(20.0, 15.0, 0.0, UP, X);
    let thick = run(Proofs::Prove, |cx| {
        scx_make::cylinder(&f, mm(20.0), mm(30.0), cx)
    });
    let drill = join(
        &rod(&at(20.0, 15.0, 15.0, UP, X), 5.0, 20.0),
        &ball(20.0, 15.0, 15.0, 5.0, UP, X),
    );
    let holed = both(&thick.unwrap().body, &drill, BooleanOp::Subtract);
    refused(&holed, &balls(&holed), "the round end of a hole");
}

/// On no budget and with the stop set, each comes out as itself.
#[test]
fn a_spent_budget_and_a_stop_are_no_refusal() {
    let b = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    let gone = balls(&b);
    let refused = || {
        LocalError::from(DeleteRefusal::GapDoesNotClose {
            faces: gone.clone(),
            why: scx_local::NoClosure::NotEnclosed,
        })
    };
    let d = Document::default();
    let on = |limit: u64, stop: &Stop| {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, stop, &NoTrace);
        scx_local::delete_cut_flat(&b, &gone, refused(), (0, 0), &mut cx).map(|_| ())
    };
    let free = Stop::new();
    let (mut short, mut enough) = (0, 1);
    while on(enough, &free).is_err() {
        assert!(on(enough, &free).unwrap_err().spent(), "{enough}");
        (short, enough) = (enough, 2 * enough);
    }
    while enough - short > 1 {
        let mid = short.midpoint(enough);
        match on(mid, &free) {
            Ok(()) => enough = mid,
            Err(e) => {
                assert!(e.spent(), "{mid}: {e:?}");
                short = mid;
            }
        }
    }
    assert!(on(short, &free).unwrap_err().spent());
    let set = Stop::new();
    set.set();
    assert_eq!(on(u64::MAX, &set), Err(LocalError::Stopped));
}

/// The pin under a ball of radius 5, less `tool`.
fn domed_less(tool: &Brep) -> Brep {
    let whole = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    both(&whole, tool, BooleanOp::Subtract)
}

/// The sphere faces of radius `r`.
fn balls_of(b: &Brep, r: f64) -> Vec<FaceId> {
    on(
        b,
        |s| matches!(s, Surface::Sphere(s) if (s.radius().mm() - r).abs() < 1e-9),
    )
}

/// A bore of radius 1 from below the plate to the round end whose pole is at z `h + 1`, at `x`.
fn round_bore(x: f64, h: f64) -> Brep {
    join(
        &rod(&at(x, 15.0, -1.0, UP, X), 1.0, h + 1.0),
        &ball(x, 15.0, h, 1.0, UP, X),
    )
}

/// The round end of a bore from below, just under the flat and up through it: the resolution between
/// them is enough, less is refused, and so is a flat that the round end touches or crosses.
#[test]
fn a_bore_from_below_keeps_the_resolution_from_the_flat() {
    for x in [20.0, 22.5] {
        for h in [12.0, 13.999_98, 13.999_99] {
            let b = domed_less(&round_bore(x, h));
            let want = PLATE + 250.0 * PI - PI * (h + 2.0 / 3.0);
            holds(
                &b,
                &balls_of(&b, 5.0),
                want,
                10,
                &format!("bore at {x} to {h}"),
            );
        }
        for h in [13.999_995, 14.0, 14.000_005, 14.000_01, 14.000_02, 14.5] {
            let b = domed_less(&round_bore(x, h));
            let why = format!("bore at {x} to {h}");
            refused(&b, &balls_of(&b, 5.0), &why);
        }
    }
}

/// Spline copies of every face of that part are told the same, on both sides of the resolution.
#[test]
fn spline_copies_keep_the_resolution_from_the_flat_too() {
    for h in [13.999_98, 14.000_005] {
        let b = domed_less(&round_bore(20.0, h));
        let dome = balls_of(&b, 5.0);
        let twin = nurbs_twin_of(&b, &on(&b, |_| true)).unwrap().body;
        let gone: Vec<FaceId> = (twin.faces().zip(b.faces()))
            .filter(|(_, f)| dome.contains(&f.id()))
            .map(|(t, _)| t.id())
            .collect();
        if h < 14.0 {
            let want = PLATE + 250.0 * PI - PI * (h + 2.0 / 3.0);
            holds(&twin, &gone, want, 10, "a copy clear of the flat");
        } else {
            for mode in MODES {
                let e = run(mode, |cx| delete(&twin, &gone, cx)).unwrap_err();
                assert!(!e.spent(), "{mode:?}: {e:?}");
            }
        }
    }
}

/// Both round ends picked: the bore's is a hollow, which a flat would fill.
#[test]
fn a_dome_and_the_round_end_of_a_bore_under_it_stay_refused() {
    for h in [13.999_98, 14.0, 14.000_005, 14.000_01] {
        let b = domed_less(&round_bore(20.0, h));
        let (dome, end) = (balls_of(&b, 5.0), balls_of(&b, 1.0));
        refused(&b, &[dome.clone(), end.clone()].concat(), "dome, then end");
        refused(&b, &[end, dome].concat(), "end, then dome");
    }
}

/// A void of its own under the flat stays where it is clear of it; one that crosses the flat, and one
/// that lies in what is cut off, are refused.
#[test]
fn a_void_clears_the_flat_or_the_dome_stays() {
    for z in [10.0, 13.999_98] {
        let b = domed_less(&ball(20.0, 15.0, z, 1.0, UP, X));
        let want = PLATE + 250.0 * PI - 4.0 * PI / 3.0;
        holds(&b, &balls_of(&b, 5.0), want, 9, &format!("a void at {z}"));
    }
    for z in [14.000_005, 15.0, 16.000_02, 17.0] {
        let b = domed_less(&ball(20.0, 15.0, z, 1.0, UP, X));
        refused(&b, &balls_of(&b, 5.0), &format!("a void at {z}"));
    }
}

/// What stands beside the pin is no hindrance: another pin as high, close by on the slant, and a tube
/// round the pin.
#[test]
fn what_stands_beside_the_pin_stays() {
    let domed = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    let cut = PLATE + 250.0 * PI;
    for turn in [0.613_1, 1.2] {
        for gap in [2e-5, 1e-3, 1.0] {
            let out = 7.0 + gap;
            let (x, y) = (20.0 + out * f64::cos(turn), 15.0 + out * f64::sin(turn));
            let b = join(&domed, &rod(&at(x, y, 5.0, UP, X), 2.0, 10.0));
            let why = format!("a pin {gap} beside, turned {turn}");
            holds(&b, &balls(&b), cut + 40.0 * PI, 10, &why);
        }
    }
    let tube = both(
        &rod(&at(20.0, 15.0, 5.0, UP, X), 10.0, 20.0),
        &rod(&at(20.0, 15.0, 4.0, UP, X), 8.0, 22.0),
        BooleanOp::Subtract,
    );
    let b = join(&domed, &tube);
    let wall = PI * 20.0 * (100.0 - 64.0);
    // the plate's top in two pieces, the tube's two walls and its top
    holds(&b, &balls(&b), cut + wall, 12, "a tube round");
}

/// One grant for the refused deletion and the cut: the report holds the work of both, which is what the
/// scratch was charged, that grant builds and one unit less runs out.
#[test]
fn both_attempts_are_on_one_grant() {
    let d = Document::default();
    let mut two = plate();
    for x in [9.0, 31.0] {
        two = join(&two, &rod(&at(x, 15.0, 5.0, UP, X), 5.0, 10.0));
        two = join(&two, &ball(x, 15.0, 15.0, 5.0, UP, X));
    }
    let one = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    for b in [one, two, on_a_ring(-0.5, UP, X)] {
        let gone = balls(&b);
        let on = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let made = delete(&b, &gone, &mut cx).map(|d| d.report.work);
            (made, scratch.charged())
        };
        let (work, charged) = on(u64::MAX);
        let work = work.unwrap();
        assert_eq!(work, charged);
        assert_eq!(on(work).0, Ok(work));
        // every place that pays, one after the other
        for short in 0..work {
            let e = on(short).0.unwrap_err();
            assert!(e.spent(), "{short} of {work}: {e:?}");
        }
    }
}

/// A stem of radius 3 whose top widens by a quarter of a ring, tube 2 about radius 5 at z 15, and a
/// ball on it that meets the ring `past` its highest circle, outward. It stands along `up`, which is
/// square to `along`.
fn on_a_ring(past: f64, up: Vec3, along: Vec3) -> Brep {
    let p = Point2::new;
    let (out, h) = (5.0 + past, 15.0 + (4.0 - past * past).sqrt());
    let (low, joint) = (p(0.0, h - out), p(out, h));
    let top = p(0.0, h - out + out * core::f64::consts::SQRT_2);
    let sides = vec![
        Segment::line(p(0.0, 2.0), p(3.0, 2.0)),
        Segment::line(p(3.0, 2.0), p(3.0, 15.0)),
        Segment::arc(p(5.0, 15.0), p(3.0, 15.0), joint, Sense::Reversed),
        Segment::arc(low, joint, top, Sense::Forward),
        Segment::line(top, p(0.0, 2.0)),
    ];
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let f = at(0.0, 0.0, 0.0, along.cross(up), along);
    run(Proofs::Prove, |cx| {
        scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
    })
    .unwrap()
    .body
}

/// `b` with the faces `nets` as splines, and where `gone` is in it.
fn copied(b: &Brep, nets: &[FaceId], gone: &[FaceId]) -> (Brep, Vec<FaceId>) {
    let twin = nurbs_twin_of(b, nets).unwrap().body;
    let gone = (twin.faces().zip(b.faces()))
        .filter(|(_, f)| gone.contains(&f.id()))
        .map(|(t, _)| t.id())
        .collect();
    (twin, gone)
}

/// A ring that ends before its highest circle, or on it, stays under the flat. One that goes over it
/// comes up through the flat on a second circle, `2 past` inside the rim, and the ball stays. A spline
/// copy of the ring is told the same, and so is one of every face.
#[test]
fn a_ring_that_goes_over_its_top_is_not_cut_off() {
    let slant = (Vec3::new(0.48, 0.64, 0.6), Vec3::new(0.8, -0.6, 0.0));
    let all = |b: &Brep| on(b, |_| true);
    let ring = |b: &Brep| on(b, |s| matches!(s, Surface::Torus(_)));
    for past in [-0.5_f64, -0.01, -0.002, -0.001, -1e-5, 0.0] {
        let h = (4.0 - past * past).sqrt();
        // discs of radius 5 - sqrt(4 - z^2) for z from 0 to h
        let under = h * past.abs() / 2.0 + 2.0 * (h / 2.0).asin();
        let want = PI * (9.0 * 13.0 + 29.0 * h - 10.0 * under - h.powi(3) / 3.0);
        for (up, along) in [(UP, X), (X, UP), slant] {
            let b = on_a_ring(past, up, along);
            let why = format!("a ring {past} past its top along {up:?}");
            holds(&b, &balls(&b), want, 4, &why);
        }
        let b = on_a_ring(past, UP, X);
        let (twin, gone) = copied(&b, &ring(&b), &balls(&b));
        holds(
            &twin,
            &gone,
            want,
            4,
            &format!("{past}, a copy of the ring"),
        );
        if past == -0.001 {
            let (twin, gone) = copied(&b, &all(&b), &balls(&b));
            holds(&twin, &gone, want, 4, "a copy of every face");
        }
    }
    for past in [1e-5, 0.001, 0.002, 0.004, 0.5] {
        for (up, along) in [(UP, X), (X, UP), slant] {
            let b = on_a_ring(past, up, along);
            let why = format!("a ring {past} past its top along {up:?}");
            refused(&b, &balls(&b), &why);
        }
        let b = on_a_ring(past, UP, X);
        let (twin, gone) = copied(&b, &ring(&b), &balls(&b));
        let (every, off) = copied(&b, &all(&b), &balls(&b));
        for mode in MODES {
            assert!(run(mode, |cx| delete(&twin, &gone, cx)).is_err(), "{past}");
            if past == 0.002 {
                let e = run(mode, |cx| delete(&every, &off, cx)).map(|d| vol(&d.body));
                assert!(e.is_err(), "{past}, {mode:?}: {e:?}");
            }
        }
    }
}

/// Two pins exactly the resolution apart are joined along a line, and the other pin's wall has a corner
/// of the rim. It lies past it, as high as the flat, and stays.
#[test]
fn a_pin_that_touches_the_pin_stays() {
    for turn in [0.0, 1.2_f64] {
        let out = 7.0 + 1e-5_f64;
        let (x, y) = (20.0 + out * f64::cos(turn), 15.0 + out * f64::sin(turn));
        let domed = join(&pin(X), &ball(20.0, 15.0, 15.0, 5.0, UP, X));
        let b = join(&domed, &rod(&at(x, y, 5.0, UP, X), 2.0, 10.0));
        let made = run(Proofs::Sample, |cx| delete(&b, &balls(&b), cx)).unwrap();
        let want = PLATE + 290.0 * PI;
        assert!((vol(&made.body) - want).abs() < 1e-8 * want, "{turn}");
    }
}

/// Exactly the resolution stays between the flat and a bore under it. What is thinner goes, by however
/// little more than the rounding of its coordinates.
#[test]
fn a_hair_less_than_the_resolution_is_refused() {
    for gap in [9.98e-6, 9.991e-6, 9.995e-6, 9.999e-6, 9.999_99e-6] {
        let b = domed_less(&round_bore(20.0, 14.0 - gap));
        refused(&b, &balls_of(&b, 5.0), &format!("a bore {gap} under"));
    }
}

/// `b` moved by `by`.
fn moved(b: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A gap is what it is wherever the part stands: a place far out along the flat gives nothing off, and one
/// far out along the gap half the spacing of the doubles for each of the two heights, 1.9e-9 in all at
/// 9e6.
#[test]
fn a_part_far_out_keeps_the_same_resolution() {
    let to = |x: f64, y: f64, z: f64| Affine::translation(Vec3::new(x, y, z));
    let slant = Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, -0.5), 0.7);
    let places = [
        to(1e5, 0.0, 0.0),
        to(1e6, 0.0, 0.0),
        to(9e6, 0.0, 0.0),
        to(-9e6, 0.0, 0.0),
        to(0.0, 9e6, 0.0),
        to(0.0, 0.0, 1e5),
        to(0.0, 0.0, 9e6),
        to(0.0, 0.0, -9e6),
        to(0.0, 0.0, 16_777_200.0),
        slant.unwrap(),
    ];
    for gap in [
        8e-6, 9e-6, 9.9e-6, 9.99e-6, 9.994e-6, 9.995e-6, 9.997e-6, 9.999e-6, 1e-5,
    ] {
        let home = domed_less(&round_bore(20.0, 14.0 - gap));
        for (i, by) in places.iter().enumerate() {
            // closer to the resolution than the spacing out there
            if (6..9).contains(&i) && gap == 9.999e-6 {
                continue;
            }
            let b = moved(&home, by);
            let why = format!("a gap of {gap} at place {i}");
            if gap < 1e-5 {
                refused(&b, &balls_of(&b, 5.0), &why);
                continue;
            }
            for mode in MODES {
                let made = run(mode, |cx| delete(&b, &balls_of(&b, 5.0), cx))
                    .unwrap_or_else(|e| panic!("{why}, {mode:?}: {e:?}"))
                    .body;
                assert_eq!(made.faces().len(), 10, "{why}");
                let report = run(mode, |cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                assert!(report.is_clean(), "{why}, {mode:?}: {report:?}");
            }
        }
    }
}

/// A dome on the bottom of a hole, as wide as the hole: the wall rises from the flat and stays over it,
/// a spline copy of it too.
#[test]
fn a_dome_on_the_bottom_of_a_hole_is_cut_off() {
    let f = at(20.0, 15.0, 0.0, UP, X);
    let thick = rod(&f, 20.0, 30.0);
    let drill = rod(&at(20.0, 15.0, 15.0, UP, X), 5.0, 20.0);
    let holed = both(&thick, &drill, BooleanOp::Subtract);
    let b = join(&holed, &ball(20.0, 15.0, 15.0, 5.0, UP, X));
    let want = PI * (400.0 * 30.0 - 25.0 * 15.0);
    holds(&b, &balls(&b), want, 5, "a dome in a hole");
    let (twin, gone) = copied(&b, &on(&b, |_| true), &balls(&b));
    holds(&twin, &gone, want, 5, "a dome in a hole, a copy");
}
