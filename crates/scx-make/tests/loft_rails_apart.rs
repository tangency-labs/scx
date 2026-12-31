// Written for solidcorex. Apache-2.0.
//! Two guide rails that pass each other round a loft's sections (#3659, `PF12938`): refused by
//! name, with both fits, on solids and on sheets. Beside them the lofts that must stay: rails that
//! end on their own side, that cross at one point, that pass on the loft's own walls, or that
//! really run the long way round. Volumes and areas are by hand: a prism is its outline's times
//! its height, and rails that lie on a cylinder guide the cylinder.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Outcome, PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    CurveSection, Loft, LoftError, LoftRefusal, LoftRules, Section, SpaceEnds, loft_rails,
    loft_rails_space,
};
use scx_make::{MakeError, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

const HIGH: f64 = 30.0;
const FITS: [RailFit; 2] = [RailFit::Scale, RailFit::Stretch];

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of side 16 about the axis at heights 0 and 30.
fn squares() -> [Section; 2] {
    let p = [(-8.0, -8.0), (8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)].map(|(x, y)| Point2::new(x, y));
    [0.0, HIGH].map(|z| {
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(level(z), sides.collect())
    })
}

/// The circle of radius 8 about the axis at heights 0 and 30.
fn circles() -> [Section; 2] {
    let round = || Segment::circle(Point2::new(0.0, 0.0), 8.0, Sense::Forward);
    [0.0, HIGH].map(|z| Section::new(level(z), vec![round()]))
}

fn polyline(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let last = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=last).map(|i| i as f64));
    knots.push(last as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The straight rail from `a` on the lower section to `b` on the upper.
fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<3> {
    polyline(vec![[a[0], a[1], 0.0], [b[0], b[1], HIGH]])
}

/// The rail whose `x, y` at `f` of the height is `at(f)`, in `n` chords.
fn along(n: u32, at: impl Fn(f64) -> [f64; 2]) -> NurbsCurve<3> {
    let point = |i: u32| {
        let f = f64::from(i) / f64::from(n);
        let [x, y] = at(f);
        [x, y, HIGH * f]
    };
    polyline((0..=n).map(point).collect())
}

/// The helix on the cylinder of radius 8 from `from` degrees by `by`.
fn helix(from: f64, by: f64) -> NurbsCurve<3> {
    along(360, |f| {
        let t = (from + by * f).to_radians();
        [8.0 * fmath::cos(t), 8.0 * fmath::sin(t)]
    })
}

/// The loft's body and what it owes.
fn built(
    sections: &[Section],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
) -> Result<(Brep, Vec<Owed>), LoftError> {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let made = loft_rails(
        sections,
        &Loft::new(LoftRules::as_saved()),
        rails,
        fit,
        tolerance,
        &mut PlainCx::new().cx(&doc),
    );
    match made {
        Ok(m) => {
            let sampled = |w: &Warning| match w.kind {
                WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            };
            let owed = m.warnings().iter().filter_map(sampled).collect();
            Ok((m.body, owed))
        }
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("{other:?}"),
    }
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    mass(body, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

fn full_clean(body: &Brep, what: &str) {
    let doc = Document::with_resolution(Resolution::default());
    let full = scx_check::Scope::Full;
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), full).unwrap();
    assert!(report.is_clean(), "{what}: {report:?}");
}

/// Both orders of two rails.
fn orders(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> [[NurbsCurve<3>; 2]; 2] {
    [[a.clone(), b.clone()], [b.clone(), a.clone()]]
}

/// #3659's three lofts. The first rail's place on the outline goes from 0 to `1 + (y + 8) / 16`
/// sides and passes the second's, 1, at the inverse of that. To (8, 8) the rail runs up the
/// diagonal, as near the one way round as the other.
#[test]
fn rails_that_pass_each_other_are_refused_with_both_fits() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    for fit in FITS {
        for y in [-7.9, -4.0, 0.0, 7.9] {
            let passing = line([-8.0, -8.0], [8.0, y]);
            for rails in orders(&passing, &fixed) {
                let e = built(&squares(), &rails, fit).unwrap_err();
                let LoftError::Refused(LoftRefusal::RailsMeetApart {
                    span: 0,
                    at,
                    rails: [0, 1],
                }) = e
                else {
                    panic!("{y}: {e:?}")
                };
                let want = 1.0 / (1.0 + (y + 8.0) / 16.0);
                assert!((at - want).abs() < 1e-9, "{y}: {at}");
                assert!(e.to_string().contains("add a section between"), "{e}");
            }
        }
        // the same seen in a mirror is the same answer
        // (nor is a millionth beside the diagonal, to either side, another)
        for (from, to, corner) in [
            ([-8.0, -8.0], [8.0, 8.0], [8.0, -8.0]),
            ([-8.0, -8.0], [8.0, 8.0 - 1e-6], [8.0, -8.0]),
            ([-8.0, -8.0], [8.0 - 1e-6, 8.0], [8.0, -8.0]),
            ([8.0, -8.0], [-8.0, 8.0], [-8.0, -8.0]),
        ] {
            for rails in orders(&line(from, to), &line(corner, corner)) {
                let e = built(&squares(), &rails, fit).unwrap_err();
                assert_eq!(e.name(), "loft_turn_undecided", "{to:?}: {e:?}");
            }
        }
    }
}

/// The corners of a rectangle about the axis, from the lower left.
fn corners(x: f64, y: f64) -> [[f64; 2]; 4] {
    [[-x, -y], [x, -y], [x, y], [-x, y]]
}

/// The outline through `p`, begun at its corner `first`, at height `z`; its sides lines, or the
/// same lines as cubics.
fn ring(p: &[[f64; 2]; 4], first: usize, z: f64, cubic: bool) -> Section {
    let side = |i: usize| {
        let [a, b] = [i, i + 1].map(|k| {
            let [x, y] = p[(first + k) % 4];
            Point2::new(x, y)
        });
        if cubic {
            let third = (b - a) * (1.0 / 3.0);
            Segment::Cubic {
                start: a,
                c1: a + third,
                c2: b - third,
                end: b,
            }
        } else {
            Segment::line(a, b)
        }
    };
    Section::new(level(z), (0..4).map(side).collect())
}

/// The straight rail `line` gives, as a cubic.
fn cubic_line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<3> {
    let at = |t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, HIGH * t];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let points = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(at).to_vec();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// `e` says that two of the rails pass each other, `want` of the way up.
fn pass_at(e: &LoftError, want: f64, what: &str) {
    let LoftError::Refused(LoftRefusal::RailsMeetApart { span: 0, at, .. }) = e else {
        panic!("{what}: {e:?}")
    };
    assert!((at - want).abs() < 1e-9, "{what}: {at} for {want}");
}

/// Both rails move towards each other: the first by one and a half sides, the second back along
/// the bottom to `x`, by `(8 - x) / 16`. They guide one point at `16 / (32 - x)` of the height, at
/// `x = -4` 5.03 apart, and neither went round the back, however little the two would slide along
/// each other if one had. The answer is the same whichever way the rails run and are listed,
/// wherever the outlines begin, in a mirror, and for lines written as cubics.
#[test]
fn rails_that_both_move_past_each_other_are_refused() {
    let square = corners(8.0, 8.0);
    let (a, b) = ([-8.0, -8.0], [8.0, -8.0]);
    for fit in FITS {
        for x in [8.0, 0.016, 0.0, -0.016, -4.0, -7.9] {
            for rails in orders(&line(a, [8.0, 0.0]), &line(b, [x, -8.0])) {
                let e = built(&squares(), &rails, fit).unwrap_err();
                pass_at(&e, 16.0 / (32.0 - x), &format!("{x}"));
            }
        }
    }
    let up = [line(a, [8.0, 0.0]), line(b, [-4.0, -8.0])];
    let want = 4.0 / 9.0;
    for (low, high) in [(1, 1), (2, 2), (3, 3), (0, 1), (0, 2), (0, 3)] {
        for cubic in [false, true] {
            let sections = [
                ring(&square, low, 0.0, cubic),
                ring(&square, high, HIGH, cubic),
            ];
            let e = built(&sections, &up, RailFit::Scale).unwrap_err();
            pass_at(&e, want, &format!("begun at {low}, {high}, {cubic}"));
        }
    }
    let down = up.each_ref().map(NurbsCurve::reversed);
    for (k, rails) in [
        [down[0].clone(), up[1].clone()],
        [up[0].clone(), down[1].clone()],
        down,
        [cubic_line(a, [8.0, 0.0]), cubic_line(b, [-4.0, -8.0])],
    ]
    .iter()
    .enumerate()
    {
        let e = built(&squares(), rails, RailFit::Scale).unwrap_err();
        pass_at(&e, want, &format!("rails {k}"));
    }
    let mirrored = [
        line([8.0, -8.0], [-8.0, 0.0]),
        line([-8.0, -8.0], [4.0, -8.0]),
    ];
    let e = built(&squares(), &mirrored, RailFit::Scale).unwrap_err();
    pass_at(&e, want, "mirrored");
    // (160 by 16: the first by one and a half sides again, the second by three eighths of one)
    let long = corners(80.0, 8.0);
    let sections = [0.0, HIGH].map(|z| ring(&long, 0, z, false));
    let rails = [
        line([-80.0, -8.0], [80.0, 0.0]),
        line([80.0, -8.0], [20.0, -8.0]),
    ];
    let e = built(&sections, &rails, RailFit::Scale).unwrap_err();
    pass_at(&e, 1.0 / 1.875, "160 by 16");
}

/// Three rails, only two of which pass: named in every order of them, with both fits. Of three that
/// keep apart, one round the far sides, the prism stays.
#[test]
fn of_three_rails_every_two_are_asked() {
    let six = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    let over = line([-8.0, 6.0], [8.0, 7.5]);
    for fit in FITS {
        for y in [0.0, 4.0, 6.0, 7.0] {
            let three = [line([-8.0, -8.0], [8.0, y]), fixed.clone(), over.clone()];
            for order in six {
                let e = built(&squares(), &order.map(|i| three[i].clone()), fit).unwrap_err();
                let what = format!("{y} {order:?}");
                pass_at(&e, 1.0 / (1.0 + (y + 8.0) / 16.0), &what);
                let LoftError::Refused(LoftRefusal::RailsMeetApart { rails, .. }) = e else {
                    unreachable!()
                };
                let mut named = rails.map(|r| order[r]);
                named.sort_unstable();
                assert_eq!(named, [0, 1], "{what}");
            }
        }
        let three = [
            round_the_square(-2.5),
            fixed.clone(),
            line([8.0, -4.0], [8.0, -4.0]),
        ];
        for order in six {
            let rails = order.map(|i| three[i].clone());
            let (body, owed) = built(&squares(), &rails, fit).unwrap();
            full_clean(&body, "three rails");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < 1e-3 * 7680.0, "{order:?}: {v}");
            assert!(owed.contains(&Owed::RailWayRound), "{owed:?}");
        }
    }
}

/// What asking the rails costs is charged before it is done: rails of four times the chords cost at
/// most about four times as much, the charge is grant enough, one unit less is not, and neither
/// that nor a stop is taken for a refusal of the rails.
#[test]
fn asking_the_rails_is_paid_for() {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let cost = |n: u32| {
        let rails = [
            along(n, |f| [-8.0 + 16.0 * f, -8.0 + 8.0 * f]),
            along(n, |f| [8.0 - 12.0 * f, -8.0]),
        ];
        let ask = |mut plain: PlainCx, stop: &Stop| {
            let cx = &mut plain.cx_stopping(&doc, stop);
            let fit = RailFit::Scale;
            let e = loft_rails(
                &squares(),
                &Loft::new(LoftRules::as_saved()),
                &rails,
                fit,
                tolerance,
                cx,
            )
            .unwrap_err();
            (e.kind(), plain.charged())
        };
        let (kind, all) = ask(PlainCx::with_budget(1 << 40), &Stop::new());
        assert_eq!(kind, ErrorKind::Refused);
        for (grant, want) in [
            (all, ErrorKind::Refused),
            (all - 1, ErrorKind::Exhausted),
            (all / 2, ErrorKind::Exhausted),
        ] {
            assert_eq!(ask(PlainCx::with_budget(grant), &Stop::new()).0, want);
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(PlainCx::new(), &stop).0, ErrorKind::Cancelled);
        all as f64
    };
    let (some, many) = (cost(500), cost(2000));
    assert!(many < 4.5 * some, "{some} {many}");
}

/// A rail 135 degrees back round the cylinder that goes once more round it within a twenty-fifth
/// of the height, between two of seventeen even places: 225 degrees on in all, past a rail that
/// stays. The whole turn is seen, so the rail is guided on by 225; it runs too far ahead of that
/// even pace to be followed, and the loft says so. Guided back the 135 it would pass the other.
#[test]
fn a_whole_turn_within_a_short_stretch_is_seen() {
    let rail = along(800, |f| {
        let whirl = 360.0 * ((f - 0.51) / 0.04).clamp(0.0, 1.0);
        let t = (whirl - 135.0 * f).to_radians();
        [8.0 * fmath::cos(t), 8.0 * fmath::sin(t)]
    });
    for rails in orders(&rail, &helix(270.0, 0.0)) {
        let e = built(&circles(), &rails, RailFit::Scale).unwrap_err();
        assert_eq!(e.name(), "loft_rail_past_station_cap", "{e:?}");
    }
}

/// Short of the other's corner, along one side or a hair apart: the prism, 16 x 16 x 30.
#[test]
fn rails_on_their_own_sides_keep_the_prism() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    let start = [-8.0, -8.0];
    let pairs = [
        (line(start, [0.0, -8.0]), fixed.clone()),
        (line(start, [7.99, -8.0]), fixed),
        (line(start, [0.0, -8.0]), line([-7.99, -8.0], [0.01, -8.0])),
    ];
    for fit in FITS {
        for (k, (a, b)) in pairs.iter().enumerate() {
            for rails in orders(a, b) {
                let (body, _) = built(&squares(), &rails, fit).unwrap();
                let v = volume(&body);
                assert!((v - 7680.0).abs() < 1e-6 * 7680.0, "{k}: {v}");
            }
        }
    }
}

/// Rails that cross where both guide one point: straight along one side, and both bowed out alike,
/// which slides every section sideways as it is. The second bowed alone by 1 passes the first
/// 0.96 away and is refused; bowed by 0.0005, half the tolerance, it is still one point.
#[test]
fn rails_that_cross_at_one_point_keep_the_loft() {
    let bowed = |x0: f64, x1: f64, out: f64| {
        along(64, move |f| {
            [x0 + (x1 - x0) * f, -8.0 - 4.0 * out * f * (1.0 - f)]
        })
    };
    for (a, b, within) in [
        (bowed(-8.0, 8.0, 0.0), bowed(0.0, -4.0, 0.0), 1e-6),
        (bowed(-8.0, 8.0, 0.0), bowed(0.0, -4.0, 5e-4), 1e-3),
        (bowed(-8.0, 8.0, 2.0), bowed(0.0, -4.0, 2.0), 1e-3),
    ] {
        for rails in orders(&a, &b) {
            let (body, _) = built(&squares(), &rails, RailFit::Scale).unwrap();
            full_clean(&body, "crossing");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < within * 7680.0, "{v}");
        }
    }
    for fit in FITS {
        for rails in orders(&bowed(-8.0, 8.0, 0.0), &bowed(0.0, -4.0, 1.0)) {
            let e = built(&squares(), &rails, fit).unwrap_err();
            assert_eq!(e.name(), "loft_rails_meet_apart", "{e:?}");
        }
    }
}

/// Two rails on the walls themselves, the first over by the square of the height. They pass each
/// other at 0.4 of the way up by the outline's pace, 5.44 and 1.6 from the middle of the side; but
/// the prism runs along both already, so it is the loft.
#[test]
fn rails_that_pass_unevenly_on_the_walls_keep_the_prism() {
    let a = along(64, |f| [-8.0 + 16.0 * f * f, -8.0]);
    for fit in FITS {
        for rails in orders(&a, &line([0.0, -8.0], [-4.0, -8.0])) {
            let (body, _) = built(&squares(), &rails, fit).unwrap();
            full_clean(&body, "unevenly on the walls");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < 1e-6 * 7680.0, "{v}");
        }
    }
}

/// `curve`'s points taken as the ends of cubic pieces.
fn as_cubics(curve: &NurbsCurve<3>) -> NurbsCurve<3> {
    let p = curve.points();
    let (mut knots, mut points) = (vec![0.0; 4], vec![p[0]]);
    for (i, w) in p.windows(2).enumerate() {
        let at = |t: f64| [0, 1, 2].map(|k| w[0][k] + (w[1][k] - w[0][k]) * t);
        points.extend([at(1.0 / 3.0), at(2.0 / 3.0), w[1]]);
        knots.extend([(i + 1) as f64; 3]);
    }
    knots.push((p.len() - 1) as f64);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// How far the walls of `body` stand off the axis at least and at most, read on a grid.
fn off_the_axis(body: &Brep) -> [f64; 2] {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for face in body.faces() {
        let Surface::Nurbs(wall) = face.surface() else {
            continue;
        };
        let d = wall.domain();
        for i in 0..=40 {
            for j in 0..=40 {
                let at = |lo: f64, hi: f64, k: u32| lo + (hi - lo) * f64::from(k) / 40.0;
                let uv = [at(d.x_min(), d.x_max(), i), at(d.y_min(), d.y_max(), j)];
                let p = wall.point(uv, [Approach::Above; 2]).unwrap();
                let off = fmath::hypot(p[0], p[1]);
                (least, most) = (least.min(off), most.max(off));
            }
        }
    }
    [least, most]
}

/// A helix that crosses a rail straight up the same cylinder, once or on its second round: the
/// cylinder runs along both, so it is the loft, wherever round it they begin (a quarter of the
/// circle or none, the places a drilled hole's seam stands at), the other way round, and with the
/// chords written as cubics. By the volume alone a wall 1.7 out and one 0.2 in were 6 per cent off.
#[test]
fn a_helix_across_a_straight_rail_leaves_the_cylinder() {
    let cylinder = core::f64::consts::PI * 64.0 * HIGH;
    let seams = [0.6131_f64, 1.226, 1.9].map(f64::to_degrees);
    for (by, stays) in [(135.0, 90.0), (585.0, 270.0)] {
        let mut pairs = Vec::new();
        for turn in [0.0, 30.0, 45.0, 90.0, 180.0].into_iter().chain(seams) {
            pairs.push((helix(turn, by), helix(turn + stays, 0.0)));
        }
        pairs.push((helix(0.0, -by), helix(-stays, 0.0)));
        pairs.push((as_cubics(&helix(0.0, by)), as_cubics(&helix(stays, 0.0))));
        for (i, (a, b)) in pairs.iter().enumerate() {
            let each = orders(a, b)
                .into_iter()
                .flat_map(|r| FITS.map(|fit| (fit, r.clone())));
            for (fit, rails) in each {
                let what = format!("{by} past {stays}, {i}, {fit:?}");
                let (body, _) = built(&circles(), &rails, fit).unwrap();
                full_clean(&body, &what);
                let v = volume(&body);
                assert!((v - cylinder).abs() < 1e-4 * cylinder, "{what}: {v}");
                let [least, most] = off_the_axis(&body);
                assert!(least > 7.999 && most < 8.001, "{what}: {least} {most}");
            }
        }
    }
}

/// Off the walls the loft has without rails, a crossing keeps its loft where the stations beside it
/// are known without it. Rails on walls that swell by a fifth, evenly about their middle, size the
/// loft by that: the prism's 7680 times the mean of (1 + 0.8 f (1 - f))^2. A helix swollen so past
/// a rail that swells too crosses it as well, but runs at another pace than the points of the circle
/// it guides, and beside the crossing the loft would be as large as the two happen to draw apart.
#[test]
fn rails_that_cross_off_the_walls_do_not_size_the_loft() {
    // the cubic x = (a + (b - a) f) s, y = -8 s, z = 30 f with s = 1 + 0.8 f (1 - f)
    let on_wall = |a: f64, b: f64| {
        let m = b - a;
        let power = [
            [a, -8.0, 0.0],
            [m + 0.8 * a, -6.4, HIGH],
            [0.8 * (m - a), 6.4, 0.0],
            [-0.8 * m, 0.0, 0.0],
        ];
        let sum = |w: [f64; 4]| [0, 1, 2].map(|k| (0..4).map(|i| w[i] * power[i][k]).sum::<f64>());
        let points = vec![
            sum([1.0, 0.0, 0.0, 0.0]),
            sum([1.0, 1.0 / 3.0, 0.0, 0.0]),
            sum([1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0]),
            sum([1.0; 4]),
        ];
        let knots = [[0.0; 4], [1.0; 4]].concat();
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    };
    // the mean of (1 + 0.8 f (1 - f))^2: 1 + 1.6 / 6 + 0.64 / 30
    let swollen = 7680.0 * (1.0 + 1.6 / 6.0 + 0.64 / 30.0);
    for rails in orders(&on_wall(-8.0, 8.0), &on_wall(0.0, -4.0)) {
        let (body, _) = built(&squares(), &rails, RailFit::Scale).unwrap();
        full_clean(&body, "swollen walls");
        let v = volume(&body);
        assert!((v - swollen).abs() < 1e-3 * swollen, "{v}");
    }
    let round = |from: f64, by: f64| {
        along(360, move |f| {
            let (r, t) = (8.0 + 6.4 * f * (1.0 - f), (from + by * f).to_radians());
            [r * fmath::cos(t), r * fmath::sin(t)]
        })
    };
    for fit in FITS {
        for rails in orders(&round(0.0, 135.0), &round(90.0, 0.0)) {
            let e = built(&circles(), &rails, fit).unwrap_err();
            let LoftError::Refused(LoftRefusal::CrossingUnsized { span, at, .. }) = e else {
                panic!("{e:?}");
            };
            assert_eq!(span, 0);
            assert!((at - 2.0 / 3.0).abs() < 1e-3, "{at}");
        }
    }
}

/// Two rails that move out alike and cross half way out keep the square they carry: 7680. Where one of them runs
/// ahead for a short stretch beside the crossing, a fiftieth of the height, nothing says whether the
/// square is to grow there: it did, by a tenth and to 7718.07, between the places it was read at. Wherever the
/// stretch lies, the loft is refused.
#[test]
fn a_rail_that_runs_ahead_beside_a_crossing_does_not_size_the_loft() {
    let out = |f: f64| -8.0 - 8.0 * f * (1.0 - f);
    let ahead = |by: f64, at: f64, short: f64| {
        along(160, move |f| {
            let way = short * (f - at);
            let bump = (1.0 - way * way).max(0.0);
            [-8.0 + 16.0 * f + by * bump, out(f)]
        })
    };
    let other = along(160, |f| [-4.0 * f, out(f)]);
    for rails in orders(&ahead(0.0, 0.5, 1.0), &other) {
        let (body, _) = built(&squares(), &rails, RailFit::Scale).unwrap();
        full_clean(&body, "carried out");
        assert!((volume(&body) - 7680.0).abs() < 1e-3 * 7680.0);
    }
    for (by, at, short) in [
        (0.03, 0.4375, 50.0),
        (0.08, 0.4375, 50.0),
        (-0.05, 0.4375, 50.0),
        (0.2, 0.4375, 50.0),
        (0.03, 0.43125, 64.0),
        (0.08, 0.36, 50.0),
        (0.08, 0.475, 50.0),
    ] {
        for rails in orders(&ahead(by, at, short), &other) {
            let made = built(&squares(), &rails, RailFit::Scale).map(|(body, _)| volume(&body));
            let named = matches!(
                made,
                Err(LoftError::Refused(LoftRefusal::CrossingUnsized { span: 0, at, .. }))
                    if (at - 0.4).abs() < 1e-6
            );
            assert!(named, "{by} at {at}: {made:?}");
        }
    }
}

/// A loft of squares of side 16 that is `high`, and how it stands.
#[derive(Clone, Copy, Debug)]
enum Stands {
    /// Straight up.
    Upright,
    /// Its upper section tipped by so many degrees about the line through its middle along `y`.
    Leaning(f64),
    /// A third section half way up, so far aside along `x`.
    Bent(f64),
}

impl Stands {
    /// The point of the loft's wall `y = -8` that is `x` along it, at `f` of the way up.
    fn wall(self, high: f64, x: f64, f: f64) -> [f64; 3] {
        match self {
            Self::Upright => [x, -8.0, high * f],
            Self::Leaning(by) => {
                let (sin, cos) = (fmath::sin(by.to_radians()), fmath::cos(by.to_radians()));
                [x * (1.0 - f + f * cos), -8.0, (high + x * sin) * f]
            }
            Self::Bent(by) => [x + by * 4.0 * f * (1.0 - f), -8.0, high * f],
        }
    }

    fn sections(self, high: f64) -> Vec<Section> {
        let tip = match self {
            Self::Leaning(by) => by.to_radians(),
            _ => 0.0,
        };
        let square = |x: f64, z: f64, tip: f64| {
            let (sin, cos) = (fmath::sin(tip), fmath::cos(tip));
            let (normal, along) = (Vec3::new(-sin, 0.0, cos), Vec3::new(cos, 0.0, sin));
            let p = corners(8.0, 8.0).map(|[x, y]| Point2::new(x, y));
            let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
            let place = Frame::new(Point3::new(x, 0.0, z), normal, along).unwrap();
            Section::new(place, sides.collect())
        };
        let mut all = vec![square(0.0, 0.0, 0.0), square(0.0, high, tip)];
        if let Self::Bent(by) = self {
            all.insert(1, square(by, 0.5 * high, 0.0));
        }
        all
    }

    /// How far off that wall both rails are, on each section not at all.
    fn out(self, f: f64) -> f64 {
        match self {
            Self::Bent(_) => f * (1.0 - f) * (1.0 - 2.0 * f) * (1.0 - 2.0 * f),
            _ => 0.04 * f * (1.0 - f),
        }
    }

    /// Two rails that move out from that wall alike and cross at 0.4 of the way up; one
    /// runs ahead along the wall by `by` for a short stretch about `at`.
    fn rails(self, high: f64, by: f64, at: f64) -> [NurbsCurve<3>; 2] {
        let rail = |x: &dyn Fn(f64) -> f64| {
            let point = |i: u32| {
                let f = f64::from(i) / 64.0;
                let [x, y, z] = self.wall(high, x(f), f);
                [x, y - self.out(f), z]
            };
            polyline((0..=64).map(point).collect())
        };
        let ahead = |f: f64| {
            let way = 50.0 * (f - at);
            let bump = (1.0 - way * way).max(0.0);
            -8.0 + 16.0 * f + by * bump * bump
        };
        [rail(&ahead), rail(&|f| -4.0 * f)]
    }

    /// By hand. Each station is moved along `y`, in its own plane, or along `x` at its own height: the
    /// loft is 16 times the four corners its walls `y = -8` have, or 256 times its height.
    fn volume(self, high: f64) -> f64 {
        let area = |a: [f64; 3], b: [f64; 3]| 0.5 * (a[0] * b[2] - b[0] * a[2]);
        match self {
            Self::Leaning(_) => {
                let at = |x: f64, f: f64| self.wall(high, x, f);
                let p = [at(-8.0, 0.0), at(8.0, 0.0), at(8.0, 1.0), at(-8.0, 1.0)];
                16.0 * (0..4).map(|i| area(p[i], p[(i + 1) % 4])).sum::<f64>()
            }
            _ => 256.0 * high,
        }
    }
}

/// On a loft much wider than it is high a rail leans far over: a stretch that runs ahead lies close to the
/// straight way between two places read, and is far from where that way meets the plane of its own station.
/// It is that which sizes the loft: 358.58 for 358.4 it was, 1.4 high, with a clean check. The loft is
/// refused however high it is, upright, leaning and bent; without the stretch it keeps its volume.
#[test]
fn a_rail_that_runs_ahead_on_a_shallow_loft_does_not_size_it() {
    for stands in [Stands::Upright, Stands::Leaning(4.0), Stands::Bent(2.0)] {
        for high in [1.4, 5.0, 30.0] {
            let sections = stands.sections(high);
            let [ahead, other] = stands.rails(high, 0.0, 0.5);
            for rails in orders(&ahead, &other) {
                let what = format!("{stands:?}, {high} high");
                let (body, owed) = built(&sections, &rails, RailFit::Scale).unwrap();
                full_clean(&body, &what);
                let (v, want) = (volume(&body), stands.volume(high));
                assert!((v - want).abs() < 1e-4 * want, "{what}: {v} for {want}");
                // (what a bent loft's stations turn about is chosen by samples)
                let bent = matches!(stands, Stands::Bent(_)).then_some(Owed::StationAxis);
                assert_eq!(owed, Vec::from_iter(bent), "{what}");
            }
            for (by, at) in [
                (0.009, 0.4375),
                (-0.009, 0.4375),
                (0.009, 0.36),
                (0.03, 0.47),
            ] {
                let [ahead, other] = stands.rails(high, by, at);
                for rails in orders(&ahead, &other) {
                    let made = built(&sections, &rails, RailFit::Scale);
                    let made = made.map(|(body, _)| volume(&body));
                    let named = matches!(
                        made,
                        Err(LoftError::Refused(LoftRefusal::CrossingUnsized { .. }))
                    );
                    assert!(named, "{stands:?}, {high} high, {by} at {at}: {made:?}");
                }
            }
        }
    }
}

/// The readings beside a crossing walk both rails, and those walks are paid for: four times the
/// chords cost more and not over five times as much, and every shorter grant ends as exhausted, not as a
/// refusal of the rails. The faces are written in a step with a budget of its own, which reads each wall
/// for a unit, so a grant buys the loft from all the work less those units on.
#[test]
fn the_readings_beside_a_crossing_are_paid_for() {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let cost = |n: u32| {
        let out = |f: f64| -8.0 - 8.0 * f * (1.0 - f);
        let rails = [
            along(n, |f| [-8.0 + 16.0 * f, out(f)]),
            along(n, |f| [-4.0 * f, out(f)]),
        ];
        let ask = |grant: u64| {
            let mut plain = PlainCx::with_budget(grant);
            let cx = &mut plain.cx(&doc);
            let fit = RailFit::Scale;
            let made = loft_rails(
                &squares(),
                &Loft::new(LoftRules::as_saved()),
                &rails,
                fit,
                tolerance,
                cx,
            );
            let made = made
                .map(|m| m.body.faces().count() as u64 - 2)
                .map_err(|e| e.kind());
            (made, plain.charged())
        };
        let (made, all) = ask(1 << 40);
        let walls = made.unwrap();
        for part in 1..=24 {
            assert_eq!(
                ask(all / 25 * part).0,
                Err(ErrorKind::Exhausted),
                "{part} of 25"
            );
        }
        assert_eq!(ask(all - walls - 1).0, Err(ErrorKind::Exhausted));
        assert_eq!(ask(all - walls).0, Ok(walls));
        all as f64
    };
    let (some, many) = (cost(160), cost(640));
    assert!(many > 1.5 * some && many < 5.0 * some, "{some} {many}");
}

/// The rail on the prism that runs `by` sides round it from the first corner at an even pace.
fn round_the_square(by: f64) -> NurbsCurve<3> {
    let corners = corners(8.0, 8.0);
    along(600, move |f| {
        let u = (by * f).rem_euclid(4.0);
        let (a, b) = (corners[u as usize % 4], corners[(u as usize + 1) % 4]);
        [0, 1].map(|i| a[i] + (b[i] - a[i]) * u.fract())
    })
}

/// A rail that lies on the prism and runs round it at an even pace, past the three corners that the
/// other does not keep to: its shorter way would pass the other. The prism stays, and the longer
/// way is owed.
#[test]
fn a_rail_that_really_runs_round_the_far_sides_is_followed() {
    let round = round_the_square(-2.5);
    for fit in FITS {
        for rails in orders(&round, &line([8.0, -8.0], [8.0, -8.0])) {
            let (body, owed) = built(&squares(), &rails, fit).unwrap();
            full_clean(&body, "round the far sides");
            let v = volume(&body);
            assert!((v - 7680.0).abs() < 1e-3 * 7680.0, "{v}");
            assert!(owed.contains(&Owed::RailWayRound), "{owed:?}");
        }
    }
}

/// Helices on a cylinder, whose own way round is the answer: a quarter, about half round (one a
/// little more, one a little less), and three quarters round past a rail that stays, on the far
/// side of it, wherever round the cylinder they begin (the loft begins its circles by the rails).
/// Each is the cylinder but for the circle's own pace between its quarters, and only where a rail
/// goes more than half round is that owed. Straight rails that pass are refused
/// wherever they begin.
#[test]
fn a_rail_that_really_runs_the_long_way_round_is_followed() {
    let cylinder = core::f64::consts::PI * 64.0 * HIGH;
    for turn in [0.0, 30.0, 35.13, 108.86] {
        for (a, b, longer) in [
            ((0.0, 90.0), (180.0, 90.0), false),
            ((0.0, 175.0), (180.0, 185.0), true),
            ((0.0, 225.0), (270.0, 0.0), true),
            ((0.0, 225.0), (300.0, 20.0), true),
        ] {
            for rails in orders(&helix(turn + a.0, a.1), &helix(turn + b.0, b.1)) {
                let what = format!("{turn}: {a:?} {b:?}");
                let (body, owed) = built(&circles(), &rails, RailFit::Scale).unwrap();
                full_clean(&body, &what);
                let v = volume(&body);
                assert!((v - cylinder).abs() < 1.5e-2 * cylinder, "{what}: {v}");
                assert_eq!(
                    owed.contains(&Owed::RailWayRound),
                    longer,
                    "{what}: {owed:?}"
                );
            }
        }
        let at = |degrees: f64| {
            let t = (turn + degrees).to_radians();
            [8.0 * fmath::cos(t), 8.0 * fmath::sin(t)]
        };
        // (the second pair 180 degrees apart below and 215 above: on the short ways round, by 150 on
        // and 175 back, they pass 2.1 apart)
        for (a, b) in [((0.0, 100.0), (90.0, 90.0)), ((0.0, 150.0), (180.0, 365.0))] {
            for rails in orders(&line(at(a.0), at(a.1)), &line(at(b.0), at(b.1))) {
                let e = built(&circles(), &rails, RailFit::Scale).unwrap_err();
                assert_eq!(e.name(), "loft_rails_meet_apart", "{turn}: {b:?}: {e:?}");
            }
        }
    }
}

/// Three sides of the square of side 16 at height `z`, open where the fourth would be.
fn three_sides(z: f64) -> CurveSection {
    CurveSection {
        curve: polyline(vec![
            [-8.0, 8.0, z],
            [-8.0, -8.0, z],
            [8.0, -8.0, z],
            [8.0, 8.0, z],
        ]),
        plane: Some((Point3::new(0.0, 0.0, z), Vec3::Z.normalized().unwrap())),
    }
}

/// The sheet through open sections along `rails`.
fn sheet(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
) -> Result<Brep, LoftError> {
    let doc = Document::with_resolution(Resolution::default());
    let tolerance = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let ends = SpaceEnds::Open;
    let mut plain = PlainCx::new();
    match loft_rails_space(sections, rails, fit, tolerance, ends, &mut plain.cx(&doc)) {
        Ok(m) => Ok(m.body),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("{other:?}"),
    }
}

/// Open sections, three sides of the square: a sheet is asked as a solid is.
#[test]
fn rails_that_pass_along_a_sheet_are_refused() {
    let fixed = line([8.0, -8.0], [8.0, -8.0]);
    for fit in FITS {
        for rails in orders(&line([-8.0, -8.0], [8.0, 0.0]), &fixed) {
            let e = sheet(&[0.0, HIGH].map(three_sides), &rails, fit).unwrap_err();
            assert_eq!(e.name(), "loft_rails_meet_apart", "{e:?}");
        }
        for (a, b) in [
            (line([-8.0, -8.0], [0.0, -8.0]), fixed.clone()),
            (
                line([-8.0, -8.0], [8.0, -8.0]),
                line([0.0, -8.0], [-4.0, -8.0]),
            ),
        ] {
            for rails in orders(&a, &b) {
                let made = sheet(&[0.0, HIGH].map(three_sides), &rails, fit).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let accuracy = RelAccuracy::new(1e-9).unwrap();
                let area = scx_mass::area(&made, accuracy, &mut Scratch::new(), &mut budget, &stop);
                assert!((area.unwrap().value - 1440.0).abs() < 1e-3);
            }
        }
    }
}

/// Three sections, the rails on their own sides between two of them and passing between the other
/// two: the refusal says between which, for a solid and for a sheet, with both fits.
#[test]
fn the_refusal_says_between_which_two_sections_the_rails_pass() {
    let levels = [0.0, HIGH, 2.0 * HIGH];
    let square = squares()[0].clone();
    let solids = levels.map(|z| Section::new(level(z), square.segments.clone()));
    let sheets = levels.map(three_sides);
    let up = |[a, b, c]: [[f64; 2]; 3]| {
        polyline(vec![
            [a[0], a[1], levels[0]],
            [b[0], b[1], levels[1]],
            [c[0], c[1], levels[2]],
        ])
    };
    let fixed = up([[8.0, -8.0]; 3]);
    let (start, half, past) = ([-8.0, -8.0], [0.0, -8.0], [8.0, 0.0]);
    for (passing, span) in [(up([start, past, past]), 0), (up([start, half, past]), 1)] {
        for fit in FITS {
            for rails in orders(&passing, &fixed) {
                let solid = built(&solids, &rails, fit).unwrap_err();
                let sheet = sheet(&sheets, &rails, fit).unwrap_err();
                for e in [solid, sheet] {
                    assert!(
                        matches!(
                            e,
                            LoftError::Refused(LoftRefusal::RailsMeetApart { span: s, .. })
                                if s == span
                        ),
                        "{span}: {e:?}"
                    );
                }
            }
        }
    }
}
