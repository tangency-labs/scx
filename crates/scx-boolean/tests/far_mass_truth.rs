// Written for solidcorex. Apache-2.0.
//! What a mass states holds against the closed forms, wherever the body and the point it is
//! taken about lie (PF10174): a box, a ball and a tube in three frames, the volume, the first
//! and the second moments, each within its own stated error.
//!
//! A volume is a flux about a point. The faces of a body `d` out meet to the rounding of their
//! coordinates, `eps d`, and along an edge of length `L` up to `eps d L h` passes between them
//! for a point `h` away. A face far out states that beside its integral's own error, which is as
//! small there as at the origin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, Sym3, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A body, its volume, its middle in its frame, and its second moments about its middle along
/// the frame's axes.
struct Known {
    name: &'static str,
    body: Brep,
    volume: f64,
    middle: [f64; 3],
    second: [f64; 3],
}

fn known(f: &Frame) -> [Known; 3] {
    let doc = Document::default();
    let (a, b, c) = (0.5, 0.25, 0.75);
    let r = 0.375;
    let (outer, inner, h) = (0.5, 0.375, 1.0);
    let rod = made::cylinder(f, mm(outer), mm(h), &doc).unwrap().body;
    let below = Frame::new(f.origin() + *f.z() * -0.5, *f.z(), *f.x()).unwrap();
    let bore = made::cylinder(&below, mm(inner), mm(2.0), &doc).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let tube = boolean(&rod, &bore.body, BooleanOp::Subtract, &mut cx).unwrap();
    let v = PI * (outer * outer - inner * inner) * h;
    let across = v * ((outer * outer + inner * inner) / 4.0);
    let ball = 4.0 / 3.0 * PI * r * r * r;
    [
        Known {
            name: "box",
            body: made::block(f, [mm(a), mm(b), mm(c)], &doc).unwrap().body,
            volume: a * b * c,
            middle: [a / 2.0, b / 2.0, c / 2.0],
            second: [a * a, b * b, c * c].map(|s| a * b * c * s / 12.0),
        },
        Known {
            name: "ball",
            body: made::sphere(f, mm(r), &doc).unwrap().body,
            volume: ball,
            middle: [0.0; 3],
            second: [ball * r * r / 5.0; 3],
        },
        Known {
            name: "tube",
            body: tube.body,
            volume: v,
            middle: [0.0, 0.0, h / 2.0],
            second: [across, across, v * h * h / 12.0],
        },
    ]
}

fn list(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn entries(s: &Sym3) -> [f64; 6] {
    [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy]
}

/// The largest miss over what is stated, the closed form's own rounding at `size` allowed.
fn over(got: &[f64], stated: &[f64], truth: &[f64], size: f64) -> f64 {
    let each = got.iter().zip(stated).zip(truth);
    each.map(|((g, e), t)| (g - t).abs() / (e + 16.0 * f64::EPSILON * size))
        .fold(0.0, f64::max)
}

/// `b`, its frame's origin at `origin` and axes `on`, measured at `acc` about `about` (its own
/// middle for `None`): how far the volume, the first and the second moments miss, each over
/// what it states.
fn misses(
    b: &Known,
    (origin, on): (Point3, [Vec3; 3]),
    about: Option<Point3>,
    acc: f64,
) -> [f64; 3] {
    let spec = MassSpec::new(RelAccuracy::new(acc).unwrap());
    let spec = about.map_or(spec, |p| spec.with_about(p));
    let (mut scratch, mut budget) = (Scratch::new(), Budget::new(20_000_000));
    let m = mass(&b.body, &spec, &mut scratch, &mut budget, &Stop::new()).unwrap();
    let [mx, my, mz] = b.middle;
    let from = (origin - m.about) + (on[0] * mx + on[1] * my + on[2] * mz);
    let (v, at) = (b.volume, list(from));
    let second = |i: usize, j: usize| {
        let own = on.iter().zip(b.second);
        let own: f64 = own.map(|(a, s)| s * list(*a)[i] * list(*a)[j]).sum();
        own + v * at[i] * at[j]
    };
    let truth = [(0, 0), (1, 1), (2, 2), (1, 2), (2, 0), (0, 1)].map(|(i, j)| second(i, j));
    let (e, reach) = (&m.error, 1.0 + from.length());
    [
        over(&[m.volume], &[e.volume], &[v], v),
        over(
            &list(m.first),
            &list(e.first),
            &at.map(|c| v * c),
            v * reach,
        ),
        over(
            &entries(&m.second),
            &entries(&e.second),
            &truth,
            v * reach * reach,
        ),
    ]
}

#[test]
fn a_mass_holds_what_it_states_about_near_and_far_points() {
    let axes = [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([-0.3, 0.7, 0.2], [1.0, 1.0, 0.0]),
        ([0.3947, -0.0714, 0.9160], [0.9, 0.2, -0.38]),
    ]
    .map(|(z, x)| (Vec3::new(z[0], z[1], z[2]), Vec3::new(x[0], x[1], x[2])));
    let mut bad = Vec::new();
    for (k, (z, x)) in axes.into_iter().enumerate() {
        for d in [0.0, 137.25, 8123.5, 1e6, 536_870_912.0] {
            let far = Point3::new(d, -0.65 * d, 0.86 * d);
            let there = Frame::new(far, z, x).unwrap();
            let here = Frame::new(Point3::ORIGIN, z, x).unwrap();
            let on = [*here.x(), *here.y(), *here.z()];
            for (way, frame, about) in [
                ("far about its middle", &there, None),
                // the box's corner, the ball's middle, the foot of the tube's axis
                ("far about its frame", &there, Some(far)),
                ("far about the origin", &there, Some(Point3::ORIGIN)),
                ("here about a far point", &here, Some(far)),
            ] {
                for b in known(frame) {
                    for acc in [1e-6, 1e-9, 1e-13] {
                        let miss = misses(&b, (frame.origin(), on), about, acc);
                        if miss.iter().any(|w| *w > 1.0) {
                            bad.push(format!(
                                "{}, frame {k}, {d:e}, {way}, {acc:e}: {miss:.2?}",
                                b.name
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of 540 miss by more than they state (volume, first, second moments over it):\n{}",
        bad.len(),
        bad.join("\n")
    );
}

/// Issue 825's two bodies, 20 to 30 m wide, at home, moved, turned and both: a cone less a
/// coaxial cylinder `G` narrower than its base, which leaves a ring of 5e-5 mm^3, and a ball less
/// a box whose face stands `G` off its middle. What they state holds in every pose; the accuracy
/// asked is met only where the coordinates' rounding lets it.
#[test]
fn a_sliver_ring_and_a_notched_ball_hold_what_they_state_when_moved() {
    const G: f64 = 2e-5;
    let doc = Document::default();
    let up = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let less = |a: &Brep, b: &Brep| {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
    };
    let (r, base, h) = (1e4, 3e4, 4e4);
    let narrow = base - G;
    // The width as the cylinder's radius is stored.
    let g = base - narrow;
    let cone = made::cone(&up(0.0, 0.0, 0.0), [mm(base), mm(0.0)], mm(h), &doc).unwrap();
    let rod = made::cylinder(&up(0.0, 0.0, -0.25 * h), mm(narrow), mm(1.5 * h), &doc).unwrap();
    let ball = made::sphere(&up(0.0, 0.0, 0.0), mm(r), &doc).unwrap();
    let sides = [mm(2.0 * r), mm(2.0 * r - G), mm(4.0 * r)];
    let cut = made::block(&up(0.0, G, -2.0 * r), sides, &doc).unwrap();
    let bodies = [
        (
            "ring",
            less(&cone.body, &rod.body),
            PI * h * g * g * (3.0 * base - 2.0 * g) / (3.0 * base),
        ),
        (
            "notched ball",
            less(&ball.body, &cut.body),
            PI * r * r * r + PI * r * r / 2.0 * G,
        ),
    ];
    let turn = (
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.224, 0.168, 0.96),
        Vec3::new(0.768, -0.576, 0.28),
    );
    let out = Point3::new(1e5, -2e5, 5e4);
    let still = (Vec3::X, Vec3::Y, Vec3::Z);
    let mut bad = Vec::new();
    for (name, body, exact) in bodies {
        for (pose, (x, y, z), to) in [
            ("home", still, Point3::ORIGIN),
            ("moved", still, out),
            ("turned", turn, Point3::ORIGIN),
            ("turned and moved", turn, out),
        ] {
            let mut draft = body.edit();
            draft
                .transform(&Affine::from_axes(x, y, z, to), &doc)
                .unwrap();
            let (copy, _) = draft.finish(&doc).unwrap();
            let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
            let (mut scratch, mut budget) = (Scratch::new(), Budget::new(100_000_000));
            let m = mass(&copy, &spec, &mut scratch, &mut budget, &Stop::new()).unwrap();
            let off = (m.volume - exact).abs();
            if off > m.error.volume + 16.0 * f64::EPSILON * exact {
                bad.push(format!(
                    "{name}, {pose}: {:e} is {off:e} off {exact:e}, stated {:e}",
                    m.volume, m.error.volume
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
