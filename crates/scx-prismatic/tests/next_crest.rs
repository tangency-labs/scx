// Written for solidcorex. Apache-2.0.
//! `prism_to_next` onto a round's crest (row PF7480): a boss run at a rounded wall up to the
//! line where the round stands square to it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided, check};
use scx_make::{Turn, revolve, torus};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_prismatic::{FeatureError, MixedStart, Next, PrismEnds, UpToCause, prism_to_next};
use scx_testkit::bodies::made::{block, cylinder};

type Out = Result<Next, FeatureError<UpToCause>>;

fn run<T>(proofs: Proofs, f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Where the whole case stands: its origin and its three axes.
#[derive(Clone, Copy)]
struct Place([Vec3; 4]);

const HOME: Place = Place([
    Vec3::new(0.0, 0.0, 0.0),
    Vec3::new(1.0, 0.0, 0.0),
    Vec3::new(0.0, 1.0, 0.0),
    Vec3::new(0.0, 0.0, 1.0),
]);

/// Moved off the origin and turned about a slanted axis.
fn away() -> Place {
    let f = Frame::new(
        Point3::new(31.7, -12.3, 8.9),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.7, 0.1),
    )
    .unwrap();
    Place([
        f.origin().to_vec(),
        f.x().as_vec(),
        f.y().as_vec(),
        f.z().as_vec(),
    ])
}

impl Place {
    fn way(&self, v: [f64; 3]) -> Vec3 {
        self.0[1] * v[0] + self.0[2] * v[1] + self.0[3] * v[2]
    }

    fn frame(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let o = self.0[0] + self.way(o);
        Frame::new(Point3::new(o.x, o.y, o.z), self.way(z), self.way(x)).unwrap()
    }

    /// The drum: a cylinder of radius 20 and height 20, its top edge rounded 6, hollowed to a
    /// wall of 3 from below, drawn as its section turned about its axis from `seam` radians.
    fn drum(&self, seam: f64) -> Brep {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let l = Segment::line;
        let arc = |from, to, sense| Segment::arc(p(14.0, 14.0), from, to, sense);
        let outer = vec![
            l(p(17.0, 0.0), p(20.0, 0.0)),
            l(p(20.0, 0.0), p(20.0, 14.0)),
            arc(p(20.0, 14.0), p(14.0, 20.0), Sense::Forward),
            l(p(14.0, 20.0), p(0.0, 20.0)),
            l(p(0.0, 20.0), p(0.0, 17.0)),
            l(p(0.0, 17.0), p(14.0, 17.0)),
            arc(p(14.0, 17.0), p(17.0, 14.0), Sense::Reversed),
            l(p(17.0, 14.0), p(17.0, 0.0)),
        ];
        let (s, c) = fmath::sin_cos(seam);
        let plane = self.frame([0.0; 3], [s, -c, 0.0], [c, s, 0.0]);
        run(Proofs::Prove, |cx| {
            let r = Region::new(outer.clone(), Vec::new(), cx.doc.resolution()).unwrap();
            revolve(&r, &plane, Turn::Full, cx).unwrap().body
        })
    }

    /// A round boss of radius 6 about `(-30, 0, height)`, run `length` along +x.
    fn boss(&self, height: f64, length: f64) -> Brep {
        cylinder(
            &self.frame([-30.0, 0.0, height], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            Length::from_mm(6.0),
            Length::from_mm(length),
            &Document::default(),
        )
        .unwrap()
        .body
    }

    fn block(&self, o: [f64; 3], size: [f64; 3]) -> Brep {
        let f = self.frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        block(&f, size.map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    fn next(&self, proofs: Proofs, prism: &Brep, bodies: &[&Brep]) -> Out {
        run(proofs, |cx| {
            let along = self.way([1.0, 0.0, 0.0]);
            let ends = PrismEnds::square(prism, along, cx)?;
            prism_to_next(prism, &ends, along, bodies, MixedStart::Refuse, cx)
        })
    }
}

/// The boss's volume from its start at x = -30 to the drum's side, at a height up to 14:
/// over the disc of radius 6, `30 - sqrt(r(z)^2 - y^2)` with `r` the drum's radius at that
/// height (20 on the wall, `14 + sqrt(36 - (z - 14)^2)` on the round). Closed form across,
/// Simpson's rule up the disc on each side of the round's foot.
fn truth(height: f64) -> f64 {
    let strip = |a: f64| {
        let (h, up) = (6.0 * fmath::cos(a), height - 14.0 + 6.0 * fmath::sin(a));
        let r = if up <= 0.0 {
            20.0
        } else {
            14.0 + (36.0 - up * up).max(0.0).sqrt()
        };
        (60.0 * h - h * (r * r - h * h).sqrt() - r * r * fmath::asin(h / r)) * h
    };
    let foot = fmath::asin((14.0 - height) / 6.0);
    let simpson = |a: f64, b: f64| {
        let n = 4000;
        let step = (b - a) / f64::from(n);
        let weigh = |i: i32| match i {
            _ if i == 0 || i == n => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let sum: f64 = (0..=n)
            .map(|i| weigh(i) * strip(a + step * f64::from(i)))
            .sum();
        sum * step / 3.0
    };
    simpson(-FRAC_PI_2, foot) + simpson(foot, FRAC_PI_2)
}

/// The kept boss is a clean solid of volume `want` that ends on body 0.
#[track_caller]
fn stops(out: Out, want: f64, at: &str) {
    let undecided = built(out, want, at);
    assert!(undecided.is_empty(), "{at}: {undecided:?}");
}

/// [`stops`], but the Full check may leave the one pair of faces that touch at the crest
/// undecided (row PF7658, the check's). With its top exactly at the crest the boss's wall and the
/// round are tangent at the one point where their two crossings meet, a vertex the cut made. The
/// check does not decide the pair beside it where the case is turned, nor on nets with the seam
/// away from the crest. No defect is found, and the volume is exact.
#[track_caller]
fn stops_with_the_touch_open(out: Out, want: f64, at: &str) {
    let undecided = built(out, want, at);
    let pair = |u: &Undecided| {
        matches!(
            u,
            Undecided::FacesCross { .. } | Undecided::SsiRefused { .. }
        )
    };
    assert!(
        undecided.len() <= 1 && undecided.iter().all(pair),
        "{at}: {undecided:?}"
    );
}

/// The kept boss is a solid of volume `want` that ends on body 0 and in which the Full check
/// finds nothing wrong; what the check leaves undecided.
#[track_caller]
fn built(out: Out, want: f64, at: &str) -> Vec<Undecided> {
    let n = out.unwrap_or_else(|e| panic!("{at}: {e}"));
    assert_eq!((n.hit.as_slice(), n.inside), (&[0][..], false), "{at}");
    let b = n.kept.body.body();
    let found = run(Proofs::Prove, |cx| check(b, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{at}: {found:?}");
    let v = volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{at}: {v} against {want}");
    found.undecided
}

#[track_caller]
fn refused(out: Out, at: &str) -> UpToCause {
    match out.map(|n| n.hit) {
        Err(FeatureError::Op { cause, .. }) => cause,
        other => panic!("{at}: {other:?}"),
    }
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The report's boss: its top line meets the round at its crest, where the round stands
/// exactly square to the boss's way. It ends there, 1208.407120 mm3, at home and moved and
/// turned, with the drum's seam away from it, beside it and under it; so does one lower by
/// 1e-6 or 1e-3 mm.
#[test]
fn a_boss_up_to_a_rounds_crest_ends_on_it() {
    assert!((truth(14.0) - 1_208.407_120_147).abs() < 1e-8);
    let ask = |place: &Place, seam: f64, below: f64, proofs| {
        let boss = place.boss(14.0 - below, 40.0);
        place.next(proofs, &boss, &[&place.drum(seam)])
    };
    for seam in [0.0, 0.7, PI - 0.1, PI] {
        let at = format!("home, seam {seam}");
        stops(ask(&HOME, seam, 0.0, Proofs::Prove), truth(14.0), &at);
    }
    stops(ask(&HOME, 0.7, 0.0, Proofs::Sample), truth(14.0), "sampled");
    for proofs in MODES {
        let at = format!("away, {proofs:?}");
        stops_with_the_touch_open(ask(&away(), 0.0, 0.0, proofs), truth(14.0), &at);
    }
    for (name, place) in [("home", HOME), ("away", away())] {
        for below in [1e-6, 1e-3] {
            let at = format!("{name}, {below} lower");
            let out = ask(&place, 0.0, below, Proofs::Prove);
            stops(out, truth(14.0 - below), &at);
        }
    }
}

/// A boss higher than the crest runs on over the drum's top: refused, 1e-4 mm higher and 2 mm
/// higher, and with a wall behind the drum to catch it, where the drum is named.
#[test]
fn a_boss_above_the_crest_is_refused() {
    for (name, place) in [("home", HOME), ("away", away())] {
        let drum = place.drum(0.0);
        let wall = place.block([25.0, -15.0, 0.0], [5.0, 30.0, 30.0]);
        for proofs in MODES {
            for above in [1e-4, 1e-3, 2.0] {
                let at = format!("{name}, {above} higher, {proofs:?}");
                let out = place.next(proofs, &place.boss(14.0 + above, 40.0), &[&drum]);
                let cause = refused(out, &at);
                assert!(
                    matches!(cause, UpToCause::PartlyClear { .. }),
                    "{at}: {cause:?}"
                );
            }
            let at = format!("{name}, a wall behind, {proofs:?}");
            let out = place.next(proofs, &place.boss(16.0, 60.0), &[&drum, &wall]);
            let cause = refused(out, &at);
            assert!(
                matches!(cause, UpToCause::RunsOnPast { body: 0, .. }),
                "{at}: {cause:?}"
            );
        }
    }
}

/// The pin's box onto a ring torus's near side (`a_prism_to_next_stops_on_a_ring_torus_and_its_tangent_crest`):
/// the integral over `[-4, 4] x [0.5, 5.5]` of `30 - sqrt((20 + sqrt(36 - z^2))^2 - y^2)`.
#[test]
fn a_box_up_to_a_ring_torus_ends_on_its_near_side() {
    for place in [HOME, away()] {
        let axis = place.frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let mm = Length::from_mm;
        let ring = run(Proofs::Prove, |cx| {
            torus(&axis, mm(20.0), mm(6.0), cx).unwrap().body
        });
        let column = place.block([-30.0, -4.0, 0.5], [30.0, 8.0, 5.0]);
        for proofs in MODES {
            stops(
                place.next(proofs, &column, &[&ring]),
                208.535_821_195,
                "torus",
            );
        }
    }
}

/// The drum held as nets, as an imported body holds it, stops the boss at the round's crest and a
/// little below it as the drum of cylinders and a torus does (the pin builds these too), at home
/// and moved and turned, and with the boss a net itself.
#[test]
fn a_drum_of_nets_stops_a_boss_at_its_crest() {
    let net = |place: &Place, seam: f64| nurbs_twin(&place.drum(seam), &[]).unwrap().body;
    let (home, turned) = (net(&HOME, 0.0), net(&away(), 0.0));
    let twin = nurbs_twin(&HOME.boss(14.0, 40.0), &[]).unwrap().body;
    for proofs in MODES {
        let at = format!("{proofs:?}");
        stops(
            HOME.next(proofs, &HOME.boss(14.0, 40.0), &[&home]),
            truth(14.0),
            &at,
        );
        stops(HOME.next(proofs, &twin, &[&home]), truth(14.0), &at);
        stops_with_the_touch_open(
            away().next(proofs, &away().boss(14.0, 40.0), &[&turned]),
            truth(14.0),
            &at,
        );
    }
    stops_with_the_touch_open(
        HOME.next(Proofs::Prove, &HOME.boss(14.0, 40.0), &[&net(&HOME, 0.7)]),
        truth(14.0),
        "seam 0.7",
    );
    for (place, body) in [(HOME, &home), (away(), &turned)] {
        let below = 1e-4;
        let out = place.next(Proofs::Prove, &place.boss(14.0 - below, 40.0), &[body]);
        stops(out, truth(14.0 - below), "1e-4 lower");
    }
}

/// The drum of nets, with a boss 1e-3 or 2 mm above its crest, is refused as the drum itself is.
#[test]
fn a_boss_above_a_net_crest_is_refused() {
    let net = nurbs_twin(&HOME.drum(0.0), &[]).unwrap().body;
    for proofs in MODES {
        for above in [1e-3, 2.0] {
            let out = HOME.next(proofs, &HOME.boss(14.0 + above, 40.0), &[&net]);
            refused(out, &format!("{above} higher, {proofs:?}"));
        }
    }
}
