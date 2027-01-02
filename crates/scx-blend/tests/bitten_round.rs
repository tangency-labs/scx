// Written for solidcorex. Apache-2.0.
//! The round of a bowed front edge that reaches past a flat strip onto a sloping roof, with a bite
//! taken out of the part first (row PF13998, issue #4726).
//!
//! The part is `-2 <= x <= 2`, `bow x^2 / 4 <= y <= 2`, `-2 <= z <= 0`, under the roof
//! `z = -slope (y - strip)`. A ball of radius 1 along the front edge touches the front and the roof,
//! not the strip. A bite that lies in what the round takes changes nothing, so a round after
//! the bite is the round before it.
//!
//! Volumes are integrals worked out here without the kernel ([`Part::rounded`]).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, RollWhy, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, hypot, sin};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    Where, classify, cut, cylinder, extrude_xy, frame, line, mm, p2, sound, union, vol,
};

#[derive(Debug, Clone, Copy)]
struct Part {
    slope: f64,
    bow: f64,
    strip: f64,
}

const PART: Part = Part {
    slope: 0.25,
    bow: 0.01,
    strip: 0.96,
};

impl Part {
    fn body(&self) -> Brep {
        let h = self.bow;
        let outer = vec![
            Segment::Cubic {
                start: p2(-2.0, h),
                c1: p2(-2.0 / 3.0, -h / 3.0),
                c2: p2(2.0 / 3.0, -h / 3.0),
                end: p2(2.0, h),
            },
            line([2.0, h], [2.0, 2.0]),
            line([2.0, 2.0], [-2.0, 2.0]),
            line([-2.0, 2.0], [-2.0, h]),
        ];
        let prism = extrude_xy(outer, vec![], -2.0, 0.0);
        let n = hypot(1.0, self.slope);
        let (up, back) = ([0.0, self.slope / n, 1.0 / n], [1.0 / n, -self.slope / n]);
        let at = [-10.0, self.strip - 10.0 * back[0], -10.0 * back[1]];
        let over = crate::sc::with_cx(|cx| {
            let size = [20.0, 20.0, 10.0].map(mm);
            scx_make::block(&frame(at, up, [1.0, 0.0, 0.0]), size, cx)
                .unwrap()
                .body
        });
        cut(&prism, &over)
    }

    /// Where the ball of radius 1 whose foot on the front is at `s` touches nearest `x`, the share
    /// `t` of the way from the front to the roof: `(y, z)`.
    fn at(&self, x: f64, t: f64) -> [f64; 2] {
        let h = hypot(1.0, self.slope);
        let roof = [0.0, self.slope / h, 1.0 / h];
        let mut s = x;
        loop {
            let a = self.bow * s / 2.0;
            let l = hypot(1.0, a);
            let front = [a / l, -1.0 / l, 0.0];
            let w = acos(front[1] * roof[1]);
            let (p, q) = (sin((1.0 - t) * w) / sin(w), sin(t * w) / sin(w));
            let [nx, ny, nz] = {
                let ([a0, a1, a2], [b0, b1, b2]) = (front, roof);
                [p * a0 + q * b0, p * a1 + q * b1, p * a2 + q * b2]
            };
            let next = x + a / l - nx;
            if (next - s).abs() < 1e-13 {
                let y = self.bow * s * s / 4.0 + 1.0 / l;
                return [y + ny, nz - self.slope * (y - self.strip) - h];
            }
            s = next;
        }
    }

    /// The volume of the part with its front edge rounded by 1, tangent to the roof.
    fn rounded(&self) -> f64 {
        const ARC: u32 = 200;
        const LONG: u32 = 20;
        let section = |x: f64| {
            let p: Vec<[f64; 2]> = (0..=ARC)
                .map(|i| self.at(x, f64::from(i) / f64::from(ARC)))
                .collect();
            let sum = |m: usize| -> f64 {
                let ends: Vec<[f64; 2]> = p.iter().copied().step_by(m).collect();
                let over = ends.iter().zip(ends.iter().skip(1));
                over.map(|(a, b)| (0.5 * (a[1] + b[1]) + 2.0) * (b[0] - a[0]))
                    .sum()
            };
            let under = |y: f64| 2.0 * y - self.slope * (y - self.strip) * (y - self.strip) / 2.0;
            (4.0 * sum(1) - sum(2)) / 3.0 + under(2.0) - under(p.last().unwrap()[0])
        };
        let step = 4.0 / f64::from(LONG);
        let weighed = (0..=LONG).map(|i| {
            let w = match i {
                0 | LONG => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * section(-2.0 + f64::from(i) * step)
        });
        weighed.sum::<f64>() * step / 3.0
    }
}

/// `b` less the ball of radius `r` about `at`, its axis along `axis`.
fn bite(b: &Brep, at: [f64; 3], r: f64, axis: [[f64; 3]; 2]) -> Brep {
    let f = frame(at, axis[0], axis[1]);
    let ball = crate::sc::with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body);
    cut(b, &ball)
}

const ALONG_Y: [[f64; 3]; 2] = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]];
const UP: [[f64; 3]; 2] = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0]];
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The issue's ball at `x`.
fn bitten(b: &Brep, x: f64) -> Brep {
    bite(b, [x, 0.6, 3.75_f64.sqrt()], 2.0, ALONG_Y)
}

/// The upper front edge, the one that comes by the origin. Its middle is not there on a bent strip.
fn front(b: &Brep) -> EdgeId {
    let found = b.edges().find(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        (0..=64).any(|i| {
            let p = curve.point(interval.min() + f64::from(i) / 64.0 * interval.length());
            p.x.abs() < 0.1 && p.y.abs() < 1e-3 && p.z.abs() < 1e-3
        })
    });
    found.unwrap().id()
}

fn round(b: &Brep, proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let ask = BlendAsk {
        edges: vec![front(b)],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], cx).map(|made| made.done.body)
}

/// The round of `b` is the tangent one of `part`: its volume, a clean check, no bite left, and the
/// round reaches the roof where the ball touches it.
fn tangent(what: &str, part: &Part, b: &Brep) {
    for proofs in BOTH {
        let got = round(b, proofs).unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"));
        sound(what, &got);
        let (v, want) = (vol(&got), part.rounded());
        assert!(
            (v - want).abs() < 1e-5,
            "{what} {proofs:?}: {v}, not {want}"
        );
        assert_eq!(got.faces().count(), 7, "{what} {proofs:?}");
        for x in [-1.5, 0.0, 1.5] {
            // just off the round, a tenth of its arc before the roof, and just in
            let [y, z] = part.at(x, 0.9);
            assert_eq!(
                classify(&got, [x, y, z + 1e-4]),
                Where::Outside,
                "{what} {x}"
            );
            assert_eq!(
                classify(&got, [x, y, z - 1e-4]),
                Where::Inside,
                "{what} {x}"
            );
        }
    }
}

#[test]
fn a_ball_bitten_out_before_the_round_changes_nothing() {
    tangent("no bite", &PART, &PART.body());
    for x in [0.499_983_999, -0.499_983_999, 1.0, 1.9] {
        tangent(&format!("ball at {x}"), &PART, &bitten(&PART.body(), x));
    }
}

/// Other roofs, bows and strips.
#[test]
fn other_roofs_bows_and_strips_round_the_same_after_the_bite() {
    let parts = [
        Part { slope: 0.1, ..PART },
        Part { slope: 0.5, ..PART },
        Part { slope: 0.9, ..PART },
        Part { bow: 0.005, ..PART },
        Part { strip: 0.6, ..PART },
    ];
    for part in parts {
        let b = bite(&part.body(), [0.3, 0.45, 0.0], 0.1, UP);
        tangent(&format!("pit {part:?}"), &part, &b);
    }
    for part in &parts[1..] {
        tangent(&format!("ball {part:?}"), part, &bitten(&part.body(), 0.5));
        tangent(
            &format!("mirror {part:?}"),
            part,
            &bitten(&part.body(), -0.5),
        );
    }
}

/// A pit inside the strip, one across the crease, a drilled one, two bites, and a ball with its
/// seam in another place.
#[test]
fn other_bites_change_nothing_either() {
    let b = PART.body();
    let pit = |b: &Brep, x: f64, y: f64| bite(b, [x, y, 0.0], 0.1, UP);
    let drilled = |x: f64, y: f64| {
        let tool = cylinder([x, y, -0.03], [0.0, 0.0, 1.0], 0.05, 1.0);
        cut(&b, &tool)
    };
    let cases = [
        ("pit", pit(&b, 0.3, 0.5)),
        ("pit at the middle", pit(&b, 0.0, 0.5)),
        ("drilled", drilled(0.0, 0.5)),
        ("two pits", pit(&pit(&b, 0.3, 0.5), -0.7, 0.4)),
        ("ball and pit", pit(&bitten(&b, 0.5), -0.7, 0.4)),
        ("seam up", bite(&b, [0.5, 0.6, 3.75_f64.sqrt()], 2.0, UP)),
    ];
    for (what, b) in &cases {
        tangent(what, &PART, b);
    }
}

/// A bite the round does not take whole is not built: the round after it would end on the roof in
/// a sharp edge, and is refused by name.
#[test]
fn a_bite_past_the_round_is_refused() {
    let b = PART.body();
    for (what, at, r) in [
        ("across the contact", [0.3, 1.25, 0.0], 0.1),
        ("on the crease", [0.3, 0.96, 0.0], 0.1),
        ("on the crease at the middle", [0.0, 0.96, 0.0], 0.05),
    ] {
        refused(what, &bite(&b, at, r, UP));
    }
}

/// The round of `b` is refused by name, in both modes: it would end on the roof in a sharp edge.
fn refused(what: &str, b: &Brep) {
    for proofs in BOTH {
        let got = round(b, proofs).map(|b| vol(&b));
        let named = matches!(
            got,
            Err(InsertError::Unrolled {
                why: RollWhy::CreaseAhead { .. },
                ..
            })
        );
        assert!(named, "{what} {proofs:?}: {got:?}");
    }
}

/// The same part with every face a net is not built either: no round is cut off on nets.
fn nets_refused(b: &Brep) {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    for proofs in BOTH {
        let got = round(&twin, proofs).map(|b| vol(&b));
        assert!(got.is_err(), "on nets {proofs:?}: {got:?}");
    }
}

/// A drill of radius 0.1 about `(x, y)`, `h` deep: the part is 2 thick.
fn drill(x: f64, y: f64, h: f64) -> Brep {
    cylinder([x, y, -h], [0.0, 0.0, 1.0], 0.1, h + 0.1)
}

/// A drill too deep to go with the strip, blind or through: not built, and not left sharp.
#[test]
fn a_deep_drill_in_the_strip_is_refused() {
    let b = PART.body();
    for h in [1.0, 1.9, 1.999, 2.1, 3.0] {
        for (x, y) in [
            (0.3, 0.5),
            (-0.3, 0.5),
            (0.0, 0.5),
            (0.3, 0.96),
            (0.0, 0.96),
        ] {
            refused(&format!("({x}, {y}) {h} deep"), &cut(&b, &drill(x, y, h)));
        }
    }
    // beside a pit that would go with the strip, and out through the front
    let pit = bite(&b, [-0.5, 0.5, 0.0], 0.1, UP);
    refused("beside a pit", &cut(&pit, &drill(0.3, 0.5, 2.1)));
    let lean = cylinder([0.3, -0.3, -1.6], [0.0, 0.45, 0.893], 0.1, 2.5);
    refused("out through the front", &cut(&b, &lean));
    let through = cut(&b, &drill(0.3, 0.5, 2.1));
    nets_refused(&through);
}

/// A groove along the whole strip parts it from the crease: the round would end on the roof in a
/// sharp edge just the same. One the round does not reach stays.
#[test]
fn a_groove_along_the_strip_is_refused() {
    let b = PART.body();
    let groove = |y: [f64; 2], h: f64| {
        let tool = crate::sc::with_cx(|cx| {
            let at = frame([-3.0, y[0], -h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let size = [6.0, y[1] - y[0], h + 1.0].map(mm);
            scx_make::block(&at, size, cx).unwrap().body
        });
        cut(&b, &tool)
    };
    for h in [0.05, 0.1, 1.0, 1.9] {
        refused(&format!("groove {h} deep"), &groove([0.3, 0.5], h));
    }
    nets_refused(&groove([0.3, 0.5], 0.1));
    let round_one = cylinder([-3.0, 0.5, 0.0], [1.0, 0.0, 0.0], 0.1, 6.0);
    refused("a round groove", &cut(&b, &round_one));
    let past = groove([1.5, 1.7], 1.0);
    for proofs in BOTH {
        let got = round(&past, proofs).unwrap();
        sound("past the round", &got);
        let want = PART.rounded() - (vol(&b) - vol(&past));
        assert!((vol(&got) - want).abs() < 1e-5, "{proofs:?}: {}", vol(&got));
    }
}

/// `b` less a groove `h` deep from one end to the other, `y[0]..y[1]` at the middle, its sides turned
/// by `slant` in y for 1 in x.
fn slot(b: &Brep, y: [f64; 2], slant: f64, h: f64) -> Brep {
    let at = |x: f64, y: f64| [x, y + slant * x];
    let round = [at(-3.0, y[0]), at(3.0, y[0]), at(3.0, y[1]), at(-3.0, y[1])];
    let next = round.iter().cycle().skip(1);
    let outer = round.iter().zip(next).map(|(a, b)| line(*a, *b)).collect();
    cut(b, &extrude_xy(outer, vec![], -h, 0.5))
}

/// `b` mirrored in x, its surfaces reversed.
fn mirrored(b: &Brep) -> Brep {
    let over = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    crate::sc::b5::moved(b, &over)
}

/// Review 1447H: a groove at a slant takes the crease away at the middle, and the strip still meets
/// the roof beside it, so the round would end there in a sharp edge. So does one that takes the
/// crease from the one end past the middle, and one in the roof that leaves a sliver of it.
#[test]
fn a_crease_taken_away_in_one_place_is_still_rolled_over() {
    let b = PART.body();
    for h in [0.015, 0.05] {
        for (y, slant) in [
            ([0.85, 0.97], 0.04),
            ([0.81, 0.99], 0.13),
            ([0.85, 0.95], 0.04),
        ] {
            for slant in [slant, -slant] {
                let what = format!("{y:?} {slant} {h} deep");
                let b = slot(&b, y, slant, h);
                refused(&what, &b);
                refused(&format!("{what}, reversed"), &mirrored(&b));
            }
        }
        refused("a sliver of roof", &slot(&b, [0.97, 1.07], 0.0, h));
    }
    for x in [0.5, 1.9] {
        let tool = crate::sc::with_cx(|cx| {
            let at = frame([-3.0, 0.85, -0.05], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let size = [x + 3.0, 0.25, 1.0].map(mm);
            scx_make::block(&at, size, cx).unwrap().body
        });
        refused(&format!("crease off up to {x}"), &cut(&b, &tool));
    }
}

/// Where the groove takes the whole crease the strip meets no roof, and the round ends where a flat
/// strip's would. Nor is a steep roof rolled over, with a countersink in its crease or not: its
/// flank is no roof.
#[test]
fn a_round_with_no_crease_to_roll_over_is_built() {
    let wide = slot(&PART.body(), [0.3, 1.1], 0.0, 0.05);
    let steep = Part { slope: 2.0, ..PART }.body();
    let sink = crate::sc::with_cx(|cx| {
        let at = frame([0.3, 0.9, -0.1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        // flanks at 60 degrees to the axis
        let radii = [mm(0.05), mm(0.05 + 0.2 * 3.0_f64.sqrt())];
        scx_make::cone(&at, radii, mm(0.2), cx).unwrap().body
    });
    for proofs in BOTH {
        for (what, b) in [("wide", &wide), ("reversed", &mirrored(&wide))] {
            let got = round(b, proofs).unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"));
            sound(what, &got);
            // recorded: main gives the same
            assert!((vol(&got) - 14.522_734_914).abs() < 1e-6, "{}", vol(&got));
        }
        let want = vol(&cut(&round(&steep, proofs).unwrap(), &sink));
        let got = round(&cut(&steep, &sink), proofs).unwrap();
        sound("countersunk", &got);
        assert!((vol(&got) - want).abs() < 1e-5, "{}, not {want}", vol(&got));
    }
}

/// A strip bent about x, falling 0.0925 up to a roof of 1 in 2: the ball on the front and the roof
/// clears it, with a pit in it too, and with a groove or a drill the round is not built.
#[test]
fn a_bent_strip_is_passed_or_refused() {
    let part = Part {
        slope: 0.5,
        strip: 0.776,
        ..PART
    };
    let bar = cylinder([-5.0, 0.0, -5.0], [1.0, 0.0, 0.0], 5.0, 10.0);
    let b = crate::sc::with_cx(|cx| {
        scx_boolean::boolean(&part.body(), &bar, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    for b in [b.clone(), mirrored(&b)] {
        tangent("bent", &part, &b);
        tangent("bent, a pit", &part, &bite(&b, [0.3, 0.5, 0.0], 0.1, UP));
        for proofs in BOTH {
            for (y, slant, h) in [([0.3, 0.5], 0.0, 0.2), ([0.81, 0.99], 0.13, 0.15)] {
                let got = round(&slot(&b, y, slant, h), proofs).map(|b| vol(&b));
                assert!(got.is_err(), "{y:?} {proofs:?}: {got:?}");
            }
            let got = round(&cut(&b, &drill(0.3, 0.5, 3.0)), proofs).map(|b| vol(&b));
            assert!(got.is_err(), "drill {proofs:?}: {got:?}");
        }
    }
}

/// A post on the strip is no bite: nobody asked for it to go.
#[test]
fn a_post_on_the_strip_is_not_taken_with_it() {
    let b = PART.body();
    let post = cylinder([0.3, 0.5, -0.5], [0.0, 0.0, 1.0], 0.1, 0.6);
    let b = union(&b, &post);
    for proofs in BOTH {
        let got = round(&b, proofs);
        assert!(got.is_err(), "{:?}", got.map(|b| vol(&b)));
    }
}

/// The crease bitten away at the middle of the edge, by a pit the round takes whole.
#[test]
fn a_crease_bitten_away_at_the_middle_is_still_passed() {
    let part = Part { strip: 0.6, ..PART };
    for x in [0.0, 0.03, -0.03] {
        let b = bite(&part.body(), [x, 0.6, 0.0], 0.1, UP);
        tangent(&format!("pit on the crease at {x}"), &part, &b);
    }
}

/// The same part with every face a net.
#[test]
fn nets_round_the_same() {
    let b = bitten(&PART.body(), 0.5);
    let pit = bite(&PART.body(), [0.3, 0.5, 0.0], 0.1, UP);
    for (what, b) in [("ball", b), ("pit", pit)] {
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        tangent(&format!("{what} on nets"), &PART, &twin);
    }
}

/// A deeper bow than the strip's removal takes was cut off sharp at the roof without any bite.
#[test]
fn a_deep_bow_is_refused_and_not_cut_off_sharp() {
    for bow in [0.1, 0.5] {
        let b = Part { bow, ..PART }.body();
        for proofs in BOTH {
            let got = round(&b, proofs).map(|b| vol(&b));
            assert!(got.is_err(), "{bow}: {got:?}");
        }
    }
}
