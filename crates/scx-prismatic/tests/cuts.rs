// Written for solidcorex. Apache-2.0.
//! The cutting features (`FE6a`: `hole`, `pocket`, `extrude_cut`) judged against closed-form
//! volumes. Every expected number is a formula of the sizes given (a prism, a cylinder or a
//! frustum), never a number read from another kernel. Each result also passes the contract
//! (it is a `Featured`), leaves its input unchanged and is the same twice.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::NoItems;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{
    Canonical, CutCause, Depth, Extent, ExtrudeCut, FeatureError, Featured, Hole, Order, Pocket,
    Quantity, Shape, Stage, extrude_cut, hole, pocket,
};
use scx_testkit::bodies::made::{block, cylinder};

type Out = Result<Featured<NoItems>, FeatureError<CutCause>>;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The block 40 x 30 x 20 with its low corner at the origin: top face at z = 20.
fn slab() -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 20.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;

/// The datum frame on the slab's top face at (x, y), the axis pointing down into it.
fn down(x: f64, y: f64) -> Frame {
    frame([x, y, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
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
    assert!(m.error.volume <= 1e-9 * m.volume.abs());
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The result of a cut, run twice: the same bodies, the input untouched.
fn twice(body: &Brep, f: impl Fn(&Brep, &mut Cx<'_>) -> Out) -> Out {
    let before = body.clone();
    let a = run(|cx| f(body, cx));
    let b = run(|cx| f(body, cx));
    assert!(body.same_content(&before), "input unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(a.body.body().same_content(b.body.body()), "same twice");
            assert_eq!(a.changes, b.changes);
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

fn drilled(body: &Brep, h: &Hole) -> Brep {
    twice(body, |b, cx| hole(b, h, cx))
        .unwrap()
        .body
        .body()
        .clone()
}

fn simple(d: f64, depth: Depth) -> Hole {
    Hole {
        at: down(20.0, 15.0),
        shape: Shape::Simple { diameter: d },
        depth,
    }
}

#[test]
fn a_simple_hole_removes_a_cylinder() {
    let (r, d) = (3.0, 12.0);
    let b = drilled(&slab(), &simple(2.0 * r, Depth::Blind(d)));
    near(volume(&b), SLAB - PI * r * r * d, "blind");
    let b = drilled(&slab(), &simple(2.0 * r, Depth::Through));
    near(volume(&b), SLAB - PI * r * r * 20.0, "through");
}

#[test]
fn a_counterbore_is_two_cylinders() {
    let (r, rb, cb, d) = (2.0, 5.0, 4.0, 14.0);
    let h = Hole {
        at: down(12.0, 9.0),
        shape: Shape::Counterbore {
            diameter: 2.0 * r,
            bore_diameter: 2.0 * rb,
            bore_depth: cb,
        },
        depth: Depth::Blind(d),
    };
    let want = PI * (rb * rb * cb + r * r * (d - cb));
    near(volume(&drilled(&slab(), &h)), SLAB - want, "blind");
    let h = Hole {
        depth: Depth::Through,
        ..h
    };
    let want = PI * (rb * rb * cb + r * r * (20.0 - cb));
    near(volume(&drilled(&slab(), &h)), SLAB - want, "through");
}

#[test]
fn a_countersink_is_a_frustum_over_a_cylinder() {
    let (r, rc, angle, d) = (2.0, 5.0, 90.0_f64.to_radians(), 12.0);
    let h = Hole {
        at: down(28.0, 20.0),
        shape: Shape::Countersink {
            diameter: 2.0 * r,
            sink_diameter: 2.0 * rc,
            angle,
        },
        depth: Depth::Blind(d),
    };
    // The cone narrows from rc to r over (rc - r) / tan(half angle): 3 for a right angle.
    let cone = (rc - r) / fmath::tan(0.5 * angle);
    let frustum = PI / 3.0 * cone * (rc * rc + rc * r + r * r);
    let want = frustum + PI * r * r * (d - cone);
    near(volume(&drilled(&slab(), &h)), SLAB - want, "blind");
    let h = Hole {
        shape: Shape::Countersink {
            diameter: 2.0 * r,
            sink_diameter: 2.0 * rc,
            angle: 60.0_f64.to_radians(),
        },
        depth: Depth::Through,
        ..h
    };
    let cone = (rc - r) / fmath::tan(30.0_f64.to_radians());
    let frustum = PI / 3.0 * cone * (rc * rc + rc * r + r * r);
    let want = frustum + PI * r * r * (20.0 - cone);
    near(
        volume(&drilled(&slab(), &h)),
        SLAB - want,
        "through, 60 degrees",
    );
}

#[test]
fn a_slanted_hole_removes_an_oblique_cylinder() {
    // An axis tilted 30 degrees from the top face's normal: the cylinder between two
    // parallel planes 20 apart has the axis length 20 / cos(30) and the right section.
    let tilt = 30.0_f64.to_radians();
    let at = frame(
        [20.0, 15.0, 20.0],
        [fmath::sin(tilt), 0.0, -fmath::cos(tilt)],
        [fmath::cos(tilt), 0.0, fmath::sin(tilt)],
    );
    let r = 2.5;
    let h = Hole {
        at,
        shape: Shape::Simple { diameter: 2.0 * r },
        depth: Depth::Through,
    };
    near(
        volume(&drilled(&slab(), &h)),
        SLAB - PI * r * r * 20.0 / fmath::cos(tilt),
        "slanted",
    );
}

#[test]
fn a_hole_along_a_cylinders_axis_leaves_a_tube() {
    let (rr, hh, r) = (10.0, 25.0, 4.0);
    let can = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(rr),
        Length::from_mm(hh),
        &doc(),
    )
    .unwrap()
    .body;
    let h = Hole {
        at: frame([0.0, 0.0, hh], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        shape: Shape::Simple { diameter: 2.0 * r },
        depth: Depth::Through,
    };
    near(
        volume(&drilled(&can, &h)),
        PI * (rr * rr - r * r) * hh,
        "tube",
    );
}

#[test]
fn hostile_holes_are_refused_with_their_cause() {
    let body = slab();
    let cause = |h: Hole| twice(&body, |b, cx| hole(b, &h, cx)).expect_err("refused");
    for (d, what) in [(0.0, "zero"), (-1.0, "negative"), (f64::NAN, "nan")] {
        let e = cause(simple(d, Depth::Through));
        assert_eq!(e.kind(), ErrorKind::Refused, "{what}");
        assert!(matches!(
            e,
            FeatureError::Op {
                cause: CutCause::Size {
                    what: Quantity::Diameter,
                    ..
                },
                ..
            }
        ));
    }
    let e = cause(simple(2.0, Depth::Blind(f64::INFINITY)));
    assert!(matches!(
        e,
        FeatureError::Op {
            cause: CutCause::Size {
                what: Quantity::Depth,
                ..
            },
            ..
        }
    ));
    let bore = |dia, bd, depth| Hole {
        at: down(20.0, 15.0),
        shape: Shape::Counterbore {
            diameter: 4.0,
            bore_diameter: dia,
            bore_depth: bd,
        },
        depth,
    };
    for (h, order) in [
        (bore(4.0, 3.0, Depth::Blind(9.0)), Order::NotWider),
        (bore(3.0, 3.0, Depth::Blind(9.0)), Order::NotWider),
        (bore(8.0, 9.0, Depth::Blind(9.0)), Order::NotShallower),
        (bore(8.0, 10.0, Depth::Blind(9.0)), Order::NotShallower),
    ] {
        let e = cause(h);
        assert!(
            matches!(e, FeatureError::Op { cause: CutCause::Order(o), .. } if o == order),
            "{e}"
        );
    }
    let sink = |angle, depth| Hole {
        at: down(20.0, 15.0),
        shape: Shape::Countersink {
            diameter: 4.0,
            sink_diameter: 8.0,
            angle,
        },
        depth,
    };
    for angle in [0.0, PI, -1.0, f64::NAN] {
        let e = cause(sink(angle, Depth::Through));
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: CutCause::Size {
                        what: Quantity::SinkAngle,
                        ..
                    },
                    ..
                }
            ),
            "{angle}"
        );
    }
    // The cone is 2 deep for a right angle: a blind depth of 2 does not clear it.
    let e = cause(sink(PI / 2.0, Depth::Blind(2.0)));
    assert!(matches!(
        e,
        FeatureError::Op {
            cause: CutCause::Order(Order::NotShallower),
            ..
        }
    ));
    // A hole beside the body removes nothing: refused, not returned unchanged.
    let e = cause(Hole {
        at: frame([100.0, 15.0, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        ..simple(4.0, Depth::Through)
    });
    assert!(matches!(
        e,
        FeatureError::Op {
            step,
            cause: CutCause::Misses,
        } if step.stage == Stage::Boolean
    ));
}

#[test]
fn hole_parameters_round_trip_and_key_the_memo() {
    let hs = [
        simple(4.0, Depth::Through),
        simple(4.0, Depth::Blind(7.0)),
        Hole {
            shape: Shape::Counterbore {
                diameter: 4.0,
                bore_diameter: 7.0,
                bore_depth: 2.0,
            },
            ..simple(4.0, Depth::Through)
        },
        Hole {
            shape: Shape::Countersink {
                diameter: 4.0,
                sink_diameter: 7.0,
                angle: 1.5,
            },
            ..simple(4.0, Depth::Through)
        },
    ];
    let mut keys = Vec::new();
    for h in &hs {
        let c = Canonical::of(h).unwrap();
        assert_eq!(&Canonical::decode::<Hole>(c.bytes()).unwrap(), h);
        keys.push(c);
    }
    for i in 0..keys.len() {
        for j in 0..i {
            assert_ne!(keys[i], keys[j]);
        }
    }
}

fn rect(w: f64, h: f64) -> Region {
    let p = Point2::new;
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// A `w` x `h` frame region with an `iw` x `ih` island left standing.
fn frame_region(w: f64, h: f64, iw: f64, ih: f64) -> Region {
    let p = Point2::new;
    let ring = |a: f64, b: f64| {
        let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    Region::new(
        ring(0.5 * w, 0.5 * h),
        vec![ring(0.5 * iw, 0.5 * ih)],
        doc().resolution(),
    )
    .unwrap()
}

fn disc(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            r,
            scx_num::frame::Sense::Forward,
        )],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn pocketed(body: &Brep, p: &Pocket<'_>) -> Out {
    twice(body, |b, cx| pocket(b, p, cx))
}

#[test]
fn a_pocket_removes_its_profile_times_its_depth() {
    let body = slab();
    let r = rect(10.0, 6.0);
    let p = Pocket {
        profile: &r,
        plane: down(20.0, 15.0),
        depth: 5.0,
    };
    let out = pocketed(&body, &p).unwrap();
    near(
        volume(out.body.body()),
        SLAB - 10.0 * 6.0 * 5.0,
        "rectangle",
    );
    // A round pocket is the blind hole of the same size, by another route.
    let d = disc(3.0);
    let round = pocketed(
        &body,
        &Pocket {
            profile: &d,
            plane: down(20.0, 15.0),
            depth: 12.0,
        },
    )
    .unwrap();
    let hole = drilled(&body, &simple(6.0, Depth::Blind(12.0)));
    near(volume(round.body.body()), volume(&hole), "round");
    near(volume(&hole), SLAB - PI * 9.0 * 12.0, "round closed form");
}

#[test]
fn a_pocket_leaves_its_islands_standing() {
    let f = frame_region(20.0, 16.0, 6.0, 6.0);
    let out = pocketed(
        &slab(),
        &Pocket {
            profile: &f,
            plane: down(20.0, 15.0),
            depth: 4.0,
        },
    )
    .unwrap();
    near(
        volume(out.body.body()),
        SLAB - (20.0 * 16.0 - 36.0) * 4.0,
        "island",
    );
}

#[test]
fn a_pocket_in_the_wrong_place_or_size_is_refused() {
    let body = slab();
    let r = rect(10.0, 6.0);
    let bad = |plane, depth| {
        pocketed(
            &body,
            &Pocket {
                profile: &r,
                plane,
                depth,
            },
        )
        .expect_err("refused")
    };
    assert!(matches!(
        bad(down(20.0, 15.0), 0.0),
        FeatureError::Op {
            cause: CutCause::Size {
                what: Quantity::Depth,
                ..
            },
            ..
        }
    ));
    // On the top face but facing out: the tool lies above the body.
    let up = frame([20.0, 15.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    assert!(matches!(
        bad(up, 5.0),
        FeatureError::Op {
            cause: CutCause::Misses,
            ..
        }
    ));
    // A profile built at another resolution than the document's is the tool's refusal.
    let other = Region::new(
        (0..4)
            .map(|i| {
                let c = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
                let (a, b) = (c[i], c[(i + 1) % 4]);
                Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
            })
            .collect(),
        Vec::new(),
        scx_num::units::Resolution::new(Length::from_mm(1e-3)).unwrap(),
    )
    .unwrap();
    let e = pocketed(
        &body,
        &Pocket {
            profile: &other,
            plane: down(20.0, 15.0),
            depth: 3.0,
        },
    )
    .expect_err("refused");
    assert!(matches!(
        e,
        FeatureError::Op {
            step,
            cause: CutCause::Make(_),
        } if step.stage == Stage::Make
    ));
}

/// The plane on the slab's `x = 0` end at the middle of its height, facing in, whose profile
/// coordinates are (y, z).
fn end_plane() -> Frame {
    frame([0.0, 15.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

#[test]
fn an_extruded_cut_runs_as_far_as_its_extent_says() {
    let body = slab();
    let r = rect(10.0, 6.0);
    let area = 60.0;
    let cut = |extent| {
        let c = ExtrudeCut {
            profile: &r,
            plane: end_plane(),
            extent,
        };
        twice(&body, |b, cx| extrude_cut(b, &c, cx))
    };
    let vol = |extent| volume(cut(extent).unwrap().body.body());
    near(vol(Extent::Blind(12.0)), SLAB - area * 12.0, "blind");
    // Half of a symmetric cut lies outside the body and removes nothing.
    near(
        vol(Extent::Symmetric(24.0)),
        SLAB - area * 12.0,
        "symmetric",
    );
    near(
        vol(Extent::Both {
            forward: 8.0,
            backward: 100.0,
        }),
        SLAB - area * 8.0,
        "both",
    );
    near(vol(Extent::Through), SLAB - area * 40.0, "through");
    near(vol(Extent::ThroughBoth), SLAB - area * 40.0, "through both");
}

#[test]
fn a_cut_across_the_whole_body_leaves_two_solids() {
    let r = rect(80.0, 80.0);
    let plane = frame([15.0, 15.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let out = twice(&slab(), |b, cx| {
        extrude_cut(
            b,
            &ExtrudeCut {
                profile: &r,
                plane,
                extent: Extent::Blind(10.0),
            },
            cx,
        )
    })
    .unwrap();
    near(
        volume(out.body.body()),
        SLAB - 10.0 * 30.0 * 20.0,
        "two slabs",
    );
}

#[test]
fn an_extruded_cut_that_misses_or_has_no_size_is_refused() {
    let body = slab();
    let r = rect(10.0, 6.0);
    let go = |plane, extent| {
        twice(&body, |b, cx| {
            extrude_cut(
                b,
                &ExtrudeCut {
                    profile: &r,
                    plane,
                    extent,
                },
                cx,
            )
        })
        .expect_err("refused")
    };
    for extent in [
        Extent::Blind(0.0),
        Extent::Symmetric(f64::NAN),
        Extent::Both {
            forward: 3.0,
            backward: -1.0,
        },
    ] {
        let e = go(end_plane(), extent);
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: CutCause::Size {
                        what: Quantity::Extent,
                        ..
                    },
                    ..
                }
            ),
            "{extent:?}"
        );
    }
    // Starting past the far end, running on: nothing of the body is in the way.
    let beyond = frame([50.0, 15.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    assert!(matches!(
        go(beyond, Extent::Blind(10.0)),
        FeatureError::Op {
            cause: CutCause::Misses,
            ..
        }
    ));
}
