// Written for solidcorex. Apache-2.0.
//! A sheet of revolution thickened toward a bend's centre by its radius or more
//! (brep-bench row `BB5`: `thicken/cup-past-its-bend`, `narrow-cup-thickened-twice-its-bend`,
//! `pan-thickened-three-times-its-bend`). The bend's offset turns inside out; the floor
//! moved up and the wall moved in meet in a concave edge instead, and the bend fills the
//! quarter disc behind it. Each is held to its closed-form volume and area, the check
//! (`Solid`) and equal record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Surface, Torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The cup: the floor disc of radius `c` in z = 0, the quarter torus of tube radius `r`
/// about the circle of radius `c` at z = r, and the cylinder of radius `c + r` up to `top`.
fn cup(c: f64, r: f64, top: f64) -> Brep {
    let d = Document::default();
    let disc = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), c, Sense::Forward)],
        vec![],
        d.resolution(),
    )
    .unwrap();
    let floor = scx_make::sheet(&[disc], &at(0.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let t = Torus::new(at(r), mm(c), mm(r), Sense::Forward).unwrap();
    let bend = on_box(&Surface::Torus(t), 0.0, 0.75, 1.0, 1.0);
    let w = Cylinder::new(at(r), mm(c + r), Sense::Forward).unwrap();
    let wall = on_box(&Surface::Cylinder(w), 0.0, 0.0, TAU * (c + r), top - r);
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The cup thickened `t >= r` inward: the floor's slab, the wall's, less the ring they
/// share, and the bend's quarter disc turned (Pappus); the area of the floor, bend and
/// wall, the moved floor and wall, and the rim.
fn truth(c: f64, r: f64, top: f64, t: f64) -> (f64, f64) {
    let big = c + r;
    let w = big - t;
    let v = PI * c * c * t + PI * (big * big - w * w) * (top - r) - PI * (c * c - w * w) * (t - r)
        + PI * PI * r * r / 2.0 * (c + 4.0 * r / (3.0 * PI));
    let a = PI * c * c
        + PI * PI * r * (c + 2.0 * r / PI)
        + 2.0 * PI * big * (top - r)
        + PI * w * w
        + 2.0 * PI * w * (top - t)
        + PI * (big * big - w * w);
    (v, a)
}

fn held(c: f64, r: f64, top: f64, t: f64) {
    let sheet = cup(c, r, top);
    let how = Thicken::Toward {
        point: Point3::new(c + r - 0.5, 0.0, top - 1.0),
        thickness: mm(t),
    };
    let run = || {
        with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{e:?}"))
            .body
    };
    let made = run();
    let (v, a) = truth(c, r, top, t);
    let mut scratch = Scratch::new();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    close(
        volume(&made, acc(), &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
        v,
    );
    close(
        area(&made, acc(), &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
        a,
    );
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

#[test]
fn a_cup_thickened_past_its_bend_meets_in_a_concave_edge() {
    // brep-bench: volume 903.1013080004373, area 700.99218061949393.
    let (v, a) = truth(4.0, 2.0, 10.0, 3.0);
    close(v, 903.101_308_000_437_3);
    close(a, 700.992_180_619_493_9);
    held(4.0, 2.0, 10.0, 3.0);
}

#[test]
fn a_narrow_cup_thickened_twice_its_bend() {
    held(3.0, 2.0, 10.0, 4.0);
}

#[test]
fn a_pan_thickened_three_times_its_bend() {
    held(5.0, 1.0, 8.0, 3.0);
}

#[test]
fn a_cup_thickened_by_less_than_its_bend_keeps_its_layers() {
    // Below the bend's radius the layered thicken builds it; the same volume by Pappus:
    // the floor's slab, the wall's, and the bend's quarter annulus.
    let (c, r, top, t) = (4.0, 2.0, 10.0, 1.0);
    let sheet = cup(c, r, top);
    let how = Thicken::Toward {
        point: Point3::new(c + r - 0.5, 0.0, top - 1.0),
        thickness: mm(t),
    };
    let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap()
        .body;
    let big = c + r;
    let ring = (r * r - (r - t) * (r - t)) * PI / 4.0;
    let inner = r - t;
    let centroid =
        c + 4.0 * (r * r * r - inner * inner * inner) / (3.0 * PI * (r * r - inner * inner));
    let v = PI * c * c * t
        + PI * (big * big - (big - t) * (big - t)) * (top - r)
        + TAU * centroid * ring;
    let mut scratch = Scratch::new();
    close(
        volume(
            &made,
            acc(),
            &mut scratch,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value,
        v,
    );
}

/// The volume, after the Full check (`Solid`, no findings), of `made`.
fn clean_volume(made: &Brep) -> f64 {
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    volume(
        made,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `thicken` of `sheet` by `how` with the default document and [`Join::Extend`].
fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, scx_offset::OffsetError> {
    with_cx(|cx| thicken(sheet, how, Join::Extend, cx)).map(|d| d.body)
}

/// A refusal where an edge of the offset would be no edge (its ends meet).
fn topology_changes(made: Result<Brep, scx_offset::OffsetError>, what: &str) {
    let e = made.map(|_| ()).unwrap_err();
    assert!(
        format!("{e:?}").contains("TopologyChanges"),
        "{what}: {e:?}"
    );
}

/// A refusal under the collapse's name.
fn collapses(made: Result<Brep, scx_offset::OffsetError>, what: &str) {
    let e = made.map(|_| ()).unwrap_err();
    assert!(format!("{e:?}").contains("Collapses"), "{what}: {e:?}");
}

/// Row `PF5878` (t2 1220zzJD): a lone sector of a cylinder of radius 2, `u` long on its
/// radius (an angle of `u / 2`), 8 high, thickened toward its axis by nearly its radius. The
/// sector's material is `4 θ (4 - (2 - t)^2)` for its angle θ. Where its inner rim's ends
/// come within the zone (the 45 degree sector at 1.999989, 8.42e-6 apart; the quarter turn
/// at 1.999993, 9.8995e-6), the face shrinks away with no neighbour to mate across, and the
/// meridian route must not turn its meridian a whole turn (it gave the whole tube, 8 times
/// the 45 degree sector's volume, Full clean): the sheet has free meridian edges, so it is
/// no whole turn, and the collapse stays the refusal. Short of that the sector is built.
/// Every success is held to the sector's volume.
#[test]
fn a_cylinder_sector_thickened_to_nearly_its_axis_keeps_its_angle() {
    let c = Surface::Cylinder(Cylinder::new(at(0.0), mm(2.0), Sense::Forward).unwrap());
    for (u, t, builds) in [
        (PI / 2.0, 1.999_985, true),
        (PI / 2.0, 1.999_989, false),
        (PI, 1.999_993, false),
    ] {
        let sheet = on_box(&c, 0.0, 0.0, u, 8.0);
        let made = thick(&sheet, Thicken::In(mm(t)));
        let what = format!("u {u}, by {t}");
        if !builds {
            collapses(made, &what);
            continue;
        }
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let theta = u / 2.0;
        let truth = 4.0 * theta * (4.0 - (2.0 - t) * (2.0 - t));
        close(clean_volume(&made), truth);
        assert_eq!(made.faces().count(), 6, "{what}");
    }
}

/// The whole-turn control for [`a_cylinder_sector_thickened_to_nearly_its_axis_keeps_its_angle`]:
/// the whole cylinder (its seam shared, no free meridian edge) thickened toward its axis by
/// its radius is the solid cylinder, `32 π`, by the meridian route (3 faces); so it is by
/// 1.999997, its rims' circles 6e-6 across, proved within the zone (the hole 3e-6 about the
/// axis is under the resolution); by 1.99999 the layers are kept (the tube, 4 faces). Each
/// is held to the tube's `8 π (4 - (2 - t)^2)`.
#[test]
fn a_whole_cylinder_thickened_by_its_radius_fills_to_its_axis() {
    let c = Surface::Cylinder(Cylinder::new(at(0.0), mm(2.0), Sense::Forward).unwrap());
    let sheet = on_box(&c, 0.0, 0.0, TAU * 2.0, 8.0);
    for (t, faces) in [(2.0, 3), (1.999_997, 3), (1.999_99, 4)] {
        let made = thick(&sheet, Thicken::In(mm(t))).unwrap_or_else(|e| panic!("by {t}: {e:?}"));
        close(
            clean_volume(&made),
            8.0 * PI * (4.0 - (2.0 - t) * (2.0 - t)),
        );
        assert_eq!(made.faces().count(), faces, "by {t}");
    }
}

/// Row `PF5878` (t2 1220zzJD): a NURBS sphere patch (the world sphere of radius 2 as its net
/// over the unit square, the patch over [0, 0.25] x [0.25, 0.75]) is read as its sphere and
/// thickened inward by nearly its radius. Where every rim's ends come within the zone
/// (1.9999901: the patch's widest rim spans under 9.953e-6), the shrunk sphere's rims are
/// no edges and a sphere is not mated across: refused as a change of topology (an edge's ends
/// meet; it built a solid with degenerate edges and coincident vertices). Short of that it is
/// built, Full clean.
#[test]
fn a_sphere_net_thickened_to_nearly_its_centre_refuses_its_vanishing_rims() {
    let sphere = scx_surface::Sphere::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap();
    let net = sphere
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let sheet = on_box(
        &Surface::Nurbs(std::sync::Arc::new(net)),
        0.0,
        0.25,
        0.25,
        0.75,
    );
    let made = thick(&sheet, Thicken::In(mm(1.999_989_99))).unwrap();
    assert!(clean_volume(&made) > 0.0);
    topology_changes(thick(&sheet, Thicken::In(mm(1.999_990_1))), "by 1.9999901");
}

/// Row `PF5878` (t2 1220zzJD): the cup thickened toward its wall by nearly its bend's radius.
/// The bend's tube shrinks to `2 - t`; its seam (a quarter of the tube's circle) has its ends
/// `sqrt 2 (2 - t)` apart, within the zone from 1.99999293. Short of that the layers are
/// kept and the cup is built Full clean (its volume as the layered closed form of
/// [`a_cup_thickened_by_less_than_its_bend_keeps_its_layers`]); past it the tube's seam is no
/// edge and a tube is not mated across: refused as a change of topology (it built seven faces
/// with a degenerate edge, or refused while finishing). It is not sent to the meridian route,
/// which reads a collapse only: there the seam's corner is merged within the zone, and the
/// solid built is Full clean but 7.0e-4 over the closed form (698.8967299 for 698.8960262).
/// The tube is deleted only once it is gone (by exactly the radius); a positive tube left
/// below `aim / 10` is refused the same way.
#[test]
fn a_cup_thickened_to_nearly_its_bends_radius_refuses_its_vanishing_seam() {
    let (c, r, top) = (4.0, 2.0, 10.0);
    let sheet = cup(c, r, top);
    let how = |t: f64| Thicken::Toward {
        point: Point3::new(5.5, 0.0, 9.0),
        thickness: mm(t),
    };
    let truth = |t: f64| {
        let big = c + r;
        let inner = r - t;
        let ring = (r * r - inner * inner) * PI / 4.0;
        let centroid =
            c + 4.0 * (r * r * r - inner * inner * inner) / (3.0 * PI * (r * r - inner * inner));
        PI * c * c * t
            + PI * (big * big - (big - t) * (big - t)) * (top - r)
            + TAU * centroid * ring
    };
    let t = 1.999_992_8;
    let made = thick(&sheet, how(t)).unwrap();
    close(clean_volume(&made), truth(t));
    // Either side of `aim / 10` (5e-7) of tube left: still a positive tube, its seam no edge,
    // refused. Deleting it as a collapse moved the wall in by half the residual along its
    // whole length (t2 1220zzKA: by 1.99999951, 698.897711626837, 7.05e-8 over).
    for t in [
        1.999_993,
        1.999_994,
        1.999_999_49,
        1.999_999_51,
        1.999_999_7,
    ] {
        topology_changes(thick(&sheet, how(t)), &format!("by {t}"));
    }
    // By exactly the radius the tube is gone: the meridian route's closed form (t2 1220zzKA:
    // 698.8977855171008 against 698.8977855171007).
    let made = thick(&sheet, how(2.0)).unwrap();
    close(clean_volume(&made), truth(2.0));
}

/// The least budget limit within which `thicken` of `sheet` by `how` builds (a bisection: a
/// smaller limit runs out, as `Exhausted`, never as a face's refusal).
fn least_budget(sheet: &Brep, how: Thicken) -> u64 {
    let builds = |limit: u64| {
        let d = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_budget(limit),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        match thicken(sheet, how, Join::Extend, &mut cx) {
            Ok(_) => true,
            Err(e) if format!("{e:?}").contains("Exhausted") => false,
            Err(e) => panic!("at {limit}: {e:?}"),
        }
    };
    let (mut lo, mut hi) = (0_u64, 1_u64);
    while !builds(hi) {
        lo = hi;
        hi *= 2;
    }
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if builds(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

/// Row `PF5878` (t2 1220zzJD): the cup thickened past its bend is built by the meridian
/// route, whose planar union and revolve draw on the operation's one budget: the least limit
/// it builds within is the work it charges a caller metering across it, the union's
/// included. (t2 measured 43704 for both with the union's 33 more units on a budget of its
/// own, so a limit of 43704 built 43737 units of work. Five more since PF10246: the search for
/// the nearest face pays for the faces' boxes and leaves out the far faces.
/// Nine more since PF9496: one for each use of an edge, 1 + 4 + 4, as the sheet's faces are walked.
/// One more since PF11450: the first face is read for an inside the sheet records.
/// Five more since PF12151: one for each edge, two seams and three circles, as the creases between
/// flat faces on nets are looked for.
/// Since PF12895 seven more are charged, one for the corners' slots and six for edges at them, as the bends
/// of two walls of different heights are looked for. They are in the report, so beside the union's.)
#[test]
fn a_cup_thickened_past_its_bend_draws_on_one_budget() {
    let sheet = cup(4.0, 2.0, 10.0);
    let how = Thicken::Toward {
        point: Point3::new(5.5, 0.0, 9.0),
        thickness: mm(3.0),
    };
    let mut outer = Budget::unlimited();
    let made = with_cx(|cx| {
        cx.metered(&mut outer, |inner| {
            thicken(&sheet, how, Join::Extend, inner)
        })
    })
    .unwrap();
    // the union's, and what looking for uneven bends was charged
    let union = made.report.work;
    assert!(union > 0);
    let least = least_budget(&sheet, how);
    assert_eq!(least, outer.used());
    assert_eq!(least, 43_724 + union, "union {union}");
}
