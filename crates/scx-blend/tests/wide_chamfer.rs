// Written for solidcorex. Apache-2.0.
//! A chamfer wider than the round strip beside its edge (row `PF11621`): a shaft with two flats, the
//! edge of one of them chamfered by a distance along the flat and one round the shaft (ruling D59).
//! Past the strip the bevel is still the one asked, and cuts through the second flat, as a chamfer
//! wider than a plate cuts through the plate's far side. Volumes are the section's area, in closed
//! form, times the length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{NotHonoured, WarningKind};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::sc::{arc, block, extrude_in, frame, line, mm, revolve_in, vol, with_cx};

/// A shaft of radius `r` about its frame's z between two flats at `x = a` and `x = b < a`.
#[derive(Clone, Copy, Debug)]
struct Shaft {
    r: f64,
    a: f64,
    b: f64,
    long: f64,
}

const SHAFTS: [Shaft; 5] = [
    Shaft {
        r: 15.0,
        a: 6.0,
        b: -3.0,
        long: 25.0,
    },
    Shaft {
        r: 20.0,
        a: 9.0,
        b: -2.0,
        long: 25.0,
    },
    Shaft {
        r: 12.0,
        a: 2.0,
        b: -5.0,
        long: 25.0,
    },
    // both flats on one side of the axis, and both on the other
    Shaft {
        r: 15.0,
        a: 6.0,
        b: 2.0,
        long: 25.0,
    },
    Shaft {
        r: 15.0,
        a: -3.0,
        b: -9.0,
        long: 25.0,
    },
];

impl Shaft {
    fn up(self, x: f64) -> f64 {
        (self.r * self.r - x * x).sqrt()
    }

    fn angle(self, x: f64) -> f64 {
        fmath::acos(x / self.r)
    }

    /// The width of the round strip between the flats.
    fn strip(self) -> f64 {
        self.r * (self.angle(self.b) - self.angle(self.a))
    }

    fn body(self, at: &Frame) -> Brep {
        let (a, b, r) = (self.a, self.b, self.r);
        let (ta, tb) = (self.angle(a), self.angle(b));
        extrude_in(
            at,
            vec![
                line([a, -self.up(a)], [a, self.up(a)]),
                arc([0.0; 2], r, ta, tb - ta),
                line([b, self.up(b)], [b, -self.up(b)]),
                arc([0.0; 2], r, -tb, tb - ta),
            ],
            Vec::new(),
            0.0,
            self.long,
        )
    }

    /// The bevel's feet, `d` down the flat at `a` and `s` round the shaft.
    fn feet(self, d: f64, s: f64) -> [[f64; 2]; 2] {
        let t = self.angle(self.a) + s / self.r;
        [
            [self.a, self.up(self.a) - d],
            [self.r * fmath::cos(t), self.r * fmath::sin(t)],
        ]
    }

    /// What is left below the line through the feet: under the circle outside the bevel, under the
    /// line within it, down to the lower strip.
    fn left(self, d: f64, s: f64) -> f64 {
        let [p, q] = self.feet(d, s);
        let under = |x: f64| 0.5 * (x * self.up(x) + self.r * self.r * fmath::asin(x / self.r));
        let from = self.b.max(q[0]);
        let there = p[1] + (q[1] - p[1]) * (from - p[0]) / (q[0] - p[0]);
        let whole = 2.0 * (under(self.a) - under(self.b));
        let bevel = under(self.a) - under(from) - 0.5 * (p[1] + there) * (self.a - from);
        (whole - bevel) * self.long
    }

    /// The angle of the bevel to the flat at its foot there.
    fn slope(self, d: f64, s: f64) -> f64 {
        let [p, q] = self.feet(d, s);
        fmath::atan2(p[0] - q[0], q[1] - p[1])
    }
}

/// The edge through `edge`, its face through `first`, and its other face.
fn picked(b: &Brep, edge: Point3, first: Point3) -> (EdgeId, FaceId, FaceId) {
    let near = |faces: &[FaceId], edges: &[EdgeId], p| {
        scx_bodyq::closest_to_point(
            b,
            faces,
            edges,
            p,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap()
        .unwrap()
        .distance
        .mm()
    };
    let e = b
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| near(&[], &[e], edge) < 1e-9)
        .unwrap();
    let faces = b.edge_faces(e);
    let of = |want: bool| {
        *faces
            .iter()
            .find(|f| (near(&[**f], &[], first) < 1e-9) == want)
            .unwrap()
    };
    (e, of(true), of(false))
}

/// The edge at the top of the flat at `a`, that flat and the round strip.
fn at_flat(b: &Brep, s: Shaft, at: &Frame) -> (EdgeId, FaceId, FaceId) {
    let on = |y: f64| at.to_world(Point3::new(s.a, y, 0.5 * s.long));
    picked(b, on(s.up(s.a)), on(0.0))
}

/// `b` chamfered, or its refusal; built, it is one sound solid at the size asked.
fn chamfered(b: &Brep, e: EdgeId, size: Chamfer) -> Result<f64, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    let made = with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))?;
    let other = made.done.report.warnings.iter().find(|w| {
        matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: NotHonoured::ChamferOnStraightSection { .. }
            }
        )
    });
    assert!(
        other.is_none(),
        "{size:?}: built at another size: {other:?}"
    );
    let report = with_cx(|cx| scx_check::check(&made.done.body, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{size:?}: {report:.300?}"
    );
    Ok(vol(&made.done.body))
}

fn upright() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Every shaft, 1.8 and 5 down the flat, from a third of the strip to well past it: the bevel asked,
/// whichever face the first distance is on. By the angle that gives the same line too.
#[test]
fn a_chamfer_past_the_round_strip_cuts_through_the_second_flat() {
    let leaning = frame([31.0, -17.0, 9.0], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]);
    let mut wrong = Vec::new();
    for shaft in SHAFTS {
        for at in [upright(), leaning] {
            let b = shaft.body(&at);
            let (e, flat, round) = at_flat(&b, shaft, &at);
            for d in [1.8, 5.0] {
                for part in [0.3, 0.95, 0.999, 1.001, 1.02, 1.1, 1.4, 1.7] {
                    let s = part * shaft.strip();
                    let want = shaft.left(d, s);
                    let sizes = [
                        Chamfer::Distances {
                            first: mm(d),
                            second: mm(s),
                            along: flat,
                        },
                        Chamfer::Distances {
                            first: mm(s),
                            second: mm(d),
                            along: round,
                        },
                        Chamfer::DistanceAngle {
                            distance: mm(d),
                            angle: shaft.slope(d, s),
                            along: flat,
                        },
                    ];
                    for size in sizes {
                        let got = chamfered(&b, e, size);
                        // past the strip an angle steeper than the shaft's tangent at the edge
                        // is refused
                        let angled = matches!(size, Chamfer::DistanceAngle { .. });
                        if angled && part > 1.0 && shaft.slope(d, s) >= shaft.angle(shaft.a) {
                            let why = format!("{:?}", got.unwrap_err());
                            assert!(
                                why.contains("AngleTooLarge") || why.contains("why: Section"),
                                "{shaft:?} {d} x {part}: {why}"
                            );
                            continue;
                        }
                        if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want) {
                            wrong.push(format!("{shaft:?} {d} x {part}: {got:.200?}, not {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}

/// The sizes first seen: 1.8 by 9.377 on the shaft of 15 left 5324.041 mm3, and 0.001 of the strip past
/// it 5385.147, where a hair short of it 6303.966 is left and right.
#[test]
fn nothing_jumps_where_the_chamfer_passes_the_strip() {
    let shaft = SHAFTS[0];
    let at = upright();
    let b = shaft.body(&at);
    let (e, flat, _) = at_flat(&b, shaft, &at);
    let left = |part: f64| {
        let second = mm(part * shaft.strip());
        chamfered(
            &b,
            e,
            Chamfer::Distances {
                first: mm(1.8),
                second,
                along: flat,
            },
        )
        .unwrap()
    };
    let (short, past) = (left(0.999), left(1.001));
    assert!((short - 6_303.965_972_842).abs() < 1e-6, "{short}");
    assert!((past - 6_302.933_718_906).abs() < 1e-6, "{past}");
    assert!((left(1.02) - shaft.left(1.8, 1.02 * shaft.strip())).abs() < 1e-6);
}

/// An angle a full turn on has the sine and cosine of the one that passes, and is another angle: refused
/// on either side of the strip, on nets, and on a block, where no route measures a curve.
#[test]
fn an_angle_a_full_turn_on_is_refused() {
    let shaft = SHAFTS[0];
    let at = upright();
    let plain = shaft.body(&at);
    let nets = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    let refused = |b: &Brep, e, along, angle: f64| {
        for angle in [
            angle + 2.0 * PI,
            angle + 4.0 * PI,
            angle + PI,
            angle - 2.0 * PI,
            PI,
        ] {
            let distance = mm(5.0);
            let size = Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            };
            let why = chamfered(b, e, size).unwrap_err();
            assert!(
                format!("{why:?}").contains("AngleOutOfRange"),
                "{angle}: {why:?}"
            );
        }
    };
    for b in [&plain, &nets] {
        let (e, flat, _) = at_flat(b, shaft, &at);
        for part in [0.999, 1.001, 1.0037] {
            let s = part * shaft.strip();
            let angle = shaft.slope(5.0, s);
            let size = Chamfer::DistanceAngle {
                distance: mm(5.0),
                angle,
                along: flat,
            };
            let (got, want) = (chamfered(b, e, size).unwrap(), shaft.left(5.0, s));
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{part}: {got}, not {want}"
            );
            refused(b, e, flat, angle);
        }
    }
    // past a block's far side, and well inside it
    for wide in [4.0, 30.0] {
        let b = block([0.0; 3], [wide, 30.0, 30.0]);
        let (e, side, _) = picked(
            &b,
            Point3::new(0.0, 15.0, 30.0),
            Point3::new(0.0, 15.0, 5.0),
        );
        let size = Chamfer::DistanceAngle {
            distance: mm(5.0),
            angle: 0.9,
            along: side,
        };
        chamfered(&b, e, size).unwrap();
        refused(&b, e, side, 0.9);
    }
}

/// The same on the shaft's exact nets, where the section is read and not given.
#[test]
fn a_chamfer_past_a_strip_on_nets_is_the_one_asked() {
    let shaft = SHAFTS[0];
    let at = upright();
    let b = scx_bodyq::nurbs_twin(&shaft.body(&at), &[]).unwrap().body;
    let (e, flat, _) = at_flat(&b, shaft, &at);
    for part in [0.95, 1.001, 1.1, 1.4] {
        let s = part * shaft.strip();
        let want = shaft.left(1.8, s);
        let size = Chamfer::Distances {
            first: mm(1.8),
            second: mm(s),
            along: flat,
        };
        let got = chamfered(&b, e, size).unwrap();
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{part}: {got}, not {want}"
        );
    }
}

/// The same past a band of a ball: a pin of radius 6 whose shoulder is a ball's of radius 9 about its
/// axis, 2 up, cut flat at 10. The rim there chamfered further round the band than it is wide leaves
/// a cone that ends on the pin's wall.
#[test]
fn a_chamfer_past_a_band_of_a_ball_ends_on_the_wall_below() {
    let (ball, mid, pin, top) = (9.0_f64, 2.0, 6.0, 10.0);
    let rim = (ball * ball - (top - mid) * (top - mid)).sqrt();
    let foot = mid + (ball * ball - pin * pin).sqrt();
    let (from, to) = (fmath::atan2(foot - mid, pin), fmath::atan2(top - mid, rim));
    // the pin's axis is its sketch's y
    for at in [
        upright(),
        frame([31.0, -17.0, 9.0], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
    ] {
        let b = revolve_in(
            &at,
            vec![
                line([0.0; 2], [pin, 0.0]),
                line([pin, 0.0], [pin, foot]),
                arc([0.0, mid], ball, from, to - from),
                line([rim, top], [0.0, top]),
                line([0.0, top], [0.0; 2]),
            ],
        );
        let on = |r: f64| at.to_world(Point3::new(0.6 * r, top, 0.8 * r));
        let (e, flat, _) = picked(&b, on(rim), on(0.5 * rim));
        for d in [0.4, 1.2] {
            for part in [1.1, 1.3] {
                let s = part * ball * (to - from);
                let t = to - s / ball;
                let q = [ball * fmath::cos(t), mid + ball * fmath::sin(t)];
                let inner = rim - d;
                let z = top + (q[1] - top) * (pin - inner) / (q[0] - inner);
                let cone = (top - z) * (pin * pin + pin * inner + inner * inner) / 3.0;
                let want = PI * (pin * pin * z + cone);
                let size = Chamfer::Distances {
                    first: mm(d),
                    second: mm(s),
                    along: flat,
                };
                let got = chamfered(&b, e, size).unwrap();
                assert!(
                    (got - want).abs() <= 1e-6 * want,
                    "{d} x {part}: {got}, not {want}"
                );
            }
        }
    }
}

/// A distance round the shaft of more than half its circle has no foot: refused, never built at
/// another size.
#[test]
fn a_distance_past_half_the_circle_is_refused() {
    let shaft = SHAFTS[0];
    let at = upright();
    let b = shaft.body(&at);
    let (e, flat, _) = at_flat(&b, shaft, &at);
    let second = mm(1.01 * PI * shaft.r);
    let size = Chamfer::Distances {
        first: mm(1.8),
        second,
        along: flat,
    };
    let refused = chamfered(&b, e, size).unwrap_err();
    assert!(
        matches!(refused, InsertError::TooLarge { edge, .. } if edge == e),
        "{refused:?}"
    );
}
