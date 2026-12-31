// Written for solidcorex. Apache-2.0.
//! PF11682: a pocket's floor raised and joined where the pocket's round wall leans by less than
//! the resolution over its depth. The post raised from the floor stands upright, so the two walls
//! are one within the resolution over the pocket's depth and part beyond it only higher up, where
//! the pocket's wall has ended. The join is one closed solid with no film beside the post.
//!
//! The truth is the outline's area times the heights: a leaning cylinder's level cuts all have
//! the same area to the square of the lean. The film closed between the walls is no wider than
//! the resolution, so it is worth no more than the outline's length times the depth times that.
//! PF11914 is the same shape: a blind hole that leans and an upright boss joined from its floor.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Removal, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, cone, cylinder, extrude, sphere, torus,
};

/// A square plate and the round pocket in the middle of it, in mm.
#[derive(Clone, Copy, Debug)]
struct Sizes {
    side: f64,
    high: f64,
    deep: f64,
    r: f64,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, what: &str) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = scx_check::check(&made.body, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    made.body
}

impl Sizes {
    fn slab(self, from: f64, high: f64) -> Brep {
        let on = Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap();
        block(
            &on,
            [self.side, self.side, high].map(mm),
            &Document::default(),
        )
        .unwrap()
        .body
    }

    /// A cylinder of the pocket's radius whose axis passes the middle of its floor, leaning by
    /// `lean` along `way`, from `below` under the floor.
    fn rod(self, lean: f64, way: Vec3, below: f64, high: f64) -> Brep {
        let mid = 0.5 * self.side;
        let floor = Point3::new(mid, mid, self.high - self.deep);
        let z = Vec3::Z + way * lean;
        let on = Frame::new(floor - z * below, z, way - Vec3::Z * lean).unwrap();
        cylinder(&on, mm(self.r), mm(high), &Document::default())
            .unwrap()
            .body
    }
}

/// A plate of 20, one 200 across with a shallow pocket and one of 0.6, whose walls are one within
/// 1e-6 only ([`scx_num::tol::zone_for_size`]); leaning along, square to and aslant of the plate.
/// What the join leaves out is said by its record: the crescent the leaning wall takes from the
/// plate beside the post, `r * lean * deep^2`.
#[test]
fn a_floor_raised_between_walls_that_lean_by_a_hair_joins_as_one_solid() {
    let sizes = |side, high, deep, r| Sizes {
        side,
        high,
        deep,
        r,
    };
    for (s, leans) in [
        (sizes(20.0, 6.0, 1.0, 3.0), [0.0, 1e-6, 5e-6, 9e-6]),
        (sizes(200.0, 10.0, 0.5, 30.0), [0.0, 1e-6, 1e-5, 1.9e-5]),
        (sizes(0.6, 0.2, 0.05, 0.1), [0.0, 1e-6, 1e-5, 1.9e-5]),
    ] {
        for lean in leans {
            for way in [Vec3::X, Vec3::Y, Vec3::X * -0.8 + Vec3::Y * -0.6] {
                raised(s, lean, way);
            }
        }
    }
}

fn raised(s: Sizes, lean: f64, way: Vec3) {
    let area = PI * s.r * s.r;
    let film = 2.0 * PI * s.r * s.deep * Document::default().resolution().zone().mm();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{s:?}, {proofs:?}, lean {lean:e} along {way:?}");
        let tool = run(
            &s.rod(lean, way, s.deep, 4.0 * s.deep),
            &s.slab(s.high - s.deep, 2.0 * s.deep),
            BooleanOp::Intersect,
            proofs,
            &what,
        );
        let plate = run(
            &s.slab(0.0, s.high),
            &tool,
            BooleanOp::Subtract,
            proofs,
            &what,
        );
        for up in [2.0 * s.deep, 5.0 * s.deep] {
            let post = s.rod(0.0, way, 0.0, up);
            for (a, b) in [(&plate, &post), (&post, &plate)] {
                let what = format!("{what}, raised {up}");
                let made = run(a, b, BooleanOp::Union, proofs, &what);
                assert_eq!(made.lumps().count(), 1, "{what}: lumps");
                assert_eq!(made.faces().count(), 8, "{what}: faces");
                let volume = scx_mass::volume(
                    &made,
                    scx_mass::RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let want = s.side * s.side * s.high + area * (up - s.deep);
                assert!((volume - want).abs() <= film, "{what}: {volume} for {want}");
                let said: f64 = made.removed().iter().map(|x| x.bound).sum();
                assert!(
                    said >= s.r * lean * s.deep * s.deep,
                    "{what}: {said:e} said to be left out"
                );
            }
        }
    }
}

/// PF12137: a pin through a plate 1.5 thick, flush below and 100 long, leaning 1e-7 or 1e-6 in a hole
/// 2e-6 wider or narrower than it. The walls stand within 3.5e-6 of each other wherever both are, so the
/// pin fills the hole: one solid, a plain pin's length less the plate, whichever comes first. The join
/// was refused (`NonManifold`) where the pin is the narrower one and comes in one of the two orders, the
/// pin standing in a gap all round that no edge closes.
#[test]
fn a_pin_that_leans_by_a_hair_in_a_hole_a_hair_wider_joins_in_either_order() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    let volume = |b: &Brep| {
        let good = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let v = scx_mass::volume(b, good, &mut scratch, &mut budget, &Stop::new());
        v.unwrap().value
    };
    let long = 100.0;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let hole = s.rod(0.0, Vec3::X, 1.0, 3.5);
        let plate = run(
            &s.slab(0.0, 1.5),
            &hole,
            BooleanOp::Subtract,
            proofs,
            "plate",
        );
        for lean in [1e-7, 1e-6] {
            for wider in [-2e-6, 2e-6] {
                let pin = Sizes {
                    r: s.r + wider,
                    ..s
                };
                let post = pin.rod(lean, Vec3::X, 0.0, long);
                for (a, b) in [(&plate, &post), (&post, &plate)] {
                    let what = format!("{proofs:?}, lean {lean:e}, {wider:e} wider");
                    let made = run(a, b, BooleanOp::Union, proofs, &what);
                    assert_eq!(made.lumps().count(), 1, "{what}: lumps");
                    assert_eq!(made.faces().count(), 8, "{what}: faces");
                    let want = s.side * s.side * 1.5 + PI * pin.r * pin.r * (long - 1.5);
                    let film = 2.0 * PI * s.r * 1.5 * (wider.abs() + lean * 1.5) * 1.01;
                    let got = volume(&made);
                    assert!((got - want).abs() <= film, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// PF12137: a pin cut from the plate whose hole it fills, or the plate from the pin, where the walls lean
/// by a hair and stay within the resolution. What the exact cut would take between them is thinner than
/// that and stays, and the result says so with a bound no less than what the volume is off by. The pin is
/// wider all round (the gap is a ring, `pi (R^2 - r^2)` by the thickness), or wider on one side by the
/// height only.
#[test]
fn a_cut_that_leaves_a_hair_between_leaning_walls_says_so() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    let zone = Document::default().resolution().zone().mm();
    let volume = |b: &Brep| {
        let good = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let v = scx_mass::volume(b, good, &mut scratch, &mut budget, &Stop::new());
        v.unwrap().value
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let hole = s.rod(0.0, Vec3::X, 1.0, 3.5);
        let plate = run(
            &s.slab(0.0, 1.5),
            &hole,
            BooleanOp::Subtract,
            proofs,
            "plate",
        );
        for (lean, wider) in [(1e-6, 2e-6), (1e-7, 2e-6), (4e-6, 1e-6), (4e-6, -1e-6)] {
            for way in [Vec3::X, Vec3::X * -1.0, Vec3::Y] {
                let pin = Sizes {
                    r: s.r + wider,
                    ..s
                };
                let post = pin.rod(lean, way, 50.0, 100.0);
                let ring = PI * (pin.r * pin.r - s.r * s.r) * 1.5;
                // What of the pin is outside the hole, at height `z`: `lean z cos t + wider` where
                // that is over nothing, by the round.
                let steps = 400_u32;
                let mut outside = 0.0;
                for i in 0..steps {
                    let z = 1.5 * (f64::from(i) + 0.5) / f64::from(steps);
                    for k in 0..steps {
                        let t = 2.0 * PI * (f64::from(k) + 0.5) / f64::from(steps);
                        outside += (lean * z * scx_num::fmath::cos(t) + wider).max(0.0);
                    }
                }
                outside *= 2.0 * PI * s.r * 1.5 / f64::from(steps * steps);
                if wider > 1.5 * lean {
                    assert!(
                        (outside - ring).abs() <= 1e-3 * ring,
                        "{outside} for {ring}"
                    );
                }
                for (a, b, want) in [
                    (&plate, &post, volume(&plate) - outside),
                    (&post, &plate, volume(&post) - outside),
                ] {
                    let what = format!("{proofs:?}, lean {lean:e} along {way:?}, {wider:e} wider");
                    let made = run(a, b, BooleanOp::Subtract, proofs, &what);
                    let off = (volume(&made) - want).abs();
                    let said: f64 = made.removed().iter().map(|x| x.bound).sum();
                    // (the volumes themselves are read to 1e-12 of 1300)
                    assert!(off <= said + 1e-8, "{what}: {off:e} off, {said:e} said");
                    let most = 2.0 * PI * s.r * 1.5 * zone;
                    assert!(off <= most, "{what}: {off:e} off");
                    // (the bound counts the room it leaves beside the walls, three times as much in all)
                    assert!(said <= 4.0 * most, "{what}: {said:e} said for {most:e}");
                    assert!(
                        made.removed().iter().all(|x| x.owed.is_none()),
                        "{what}: {:?}",
                        made.removed()
                    );
                }
            }
        }
    }
}

/// A plate `side` across and `high` thick, its foot at `home`, with a round hole of `r` through its
/// middle, and a pin whose axis passes the middle of the foot leaning by `lean` along y, thinner than the
/// hole by `f` times what it leans over the plate. It starts `below` under the foot and is `long`.
fn pinned(home: f64, s: Sizes, [lean, f, below, long]: [f64; 4], proofs: Proofs) -> [Brep; 2] {
    let mid = Point3::new(0.5 * s.side, 0.5 * s.side, home);
    let rod = |z: Vec3, r: f64| {
        let on = Frame::new(mid - z * below, z, Vec3::X).unwrap();
        cylinder(&on, mm(r), mm(long), &Document::default())
            .unwrap()
            .body
    };
    let hole = rod(Vec3::Z, s.r);
    let plate = run(
        &s.slab(home, s.high),
        &hole,
        BooleanOp::Subtract,
        proofs,
        "plate",
    );
    let lean = Vec3::new(0.0, lean, 1.0);
    [plate, rod(lean, s.r - f * lean.y * s.high)]
}

/// PF12137 (review 1398Q): the pin reaches past the hole on one side near the top of the plate only, in
/// the last thousandth of its height at `f` 0.9995, and the cut leaves that. The result says so wherever
/// along its axis the part stands: with the plate at 2^27 the same reach is as real as at home. A pin that
/// stays clear of the hole all the way (`f` 1.005) leaves nothing and has no record.
#[test]
fn a_hair_past_the_hole_at_one_end_alone_is_said_wherever_the_part_stands() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    // What of the pin stands past the hole, `(lean z cos t - by)` where that is over nothing, summed by
    // the height: `2 (sin a - a cos a)` of the turn at `cos a = by / (lean z)`.
    let past = |s: Sizes, lean: f64, f: f64| {
        let steps = 4000_u32;
        let one = |i: u32| {
            let z = s.high * (f64::from(i) + 0.5) / f64::from(steps);
            let cos = f * s.high / z;
            if cos >= 1.0 {
                return 0.0;
            }
            let a = scx_num::fmath::acos(cos);
            2.0 * s.r * lean * z * (scx_num::fmath::sin(a) - a * cos)
        };
        (0..steps).map(one).sum::<f64>() * s.high / f64::from(steps)
    };
    let far = 134_217_728.0;
    let wide = Sizes {
        side: 240.0,
        high: 1500.0,
        deep: 1500.0,
        r: 100.0,
    };
    let mut cases = Vec::new();
    for home in [0.0, far] {
        for lean in [2e-6, 3e-6] {
            for f in [0.1, 0.6, 0.9, 0.997, 0.9995, 1.005] {
                cases.push((home, s, [lean, f, 50.0, 100.0]));
            }
        }
        cases.push((home, wide, [2e-9, 0.6, 100.0, 1800.0]));
    }
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for &(home, s, ask) in &cases {
            let [lean, f, ..] = ask;
            let [plate, pin] = pinned(home, s, ask, proofs);
            for (a, b) in [(&plate, &pin), (&pin, &plate)] {
                let what = format!("{proofs:?}, at {home}, r {}, lean {lean:e}, {f}", s.r);
                let made = run(a, b, BooleanOp::Subtract, proofs, &what);
                let said: f64 = made.removed().iter().map(|x| x.bound).sum();
                if f > 1.0 {
                    assert!(made.removed().is_empty(), "{what}: {:?}", made.removed());
                    continue;
                }
                assert!(!made.removed().is_empty(), "{what}: nothing said");
                let off = past(s, lean, f);
                assert!(said >= off, "{what}: {said:e} said for {off:e}");
                // Joined, the gap beside the pin is filled, with a proved bound in either order.
                let joined = run(a, b, BooleanOp::Union, proofs, &what);
                assert!(!joined.removed().is_empty(), "{what}: nothing said");
                let owed = joined.removed().iter().any(|x| x.owed.is_some());
                assert!(!owed, "{what}: {:?}", joined.removed());
            }
        }
    }
}

/// PF12137 (review 1398Q): a gap, a ring and a neck thinner than the resolution are said 2^27 out along
/// the way they do not depend on, or by their own coordinates' last places there, as they are at home.
#[test]
fn a_hair_closed_far_out_is_said_as_at_home() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    // 2^-21, whole at 2^27.
    let hair = 1.0 / 2_097_152.0;
    for home in [0.0, 134_217_728.0] {
        let above = s.slab(home + s.high + hair, s.high);
        let rod = |x: f64, r: f64, high: f64| {
            let on = Frame::new(Point3::new(x, 6.0, home), Vec3::Z, Vec3::X).unwrap();
            cylinder(&on, mm(r), mm(high), &Document::default())
                .unwrap()
                .body
        };
        let proofs = Proofs::Sample;
        let plate = run(
            &s.slab(home, s.high),
            &rod(6.0, s.r, 1.5),
            BooleanOp::Subtract,
            proofs,
            "plate",
        );
        let pairs = [
            ("a gap", s.slab(home, s.high), above),
            ("a ring", plate, rod(6.0, s.r - hair, 1.5)),
            ("a neck", rod(0.0, 2.0, 1.5), rod(4.0 - hair, 2.0, 1.5)),
        ];
        for (name, one, two) in &pairs {
            for (a, b) in [(one, two), (two, one)] {
                let what = format!("{name} at {home}");
                let made = run(a, b, BooleanOp::Union, proofs, &what);
                assert!(!made.removed().is_empty(), "{what}: nothing said");
            }
        }
    }
}

/// PF12137 (review 1398Q): a ball, a ring and a cone cut from a block, and the same cut again 3e-6 to
/// the side. What the second would take is a crescent thinner than the resolution, beside the way it is
/// moved only: at the seam, opposite it and at the ends' own corners there the walls do not part. It
/// stays, and the result says so.
#[test]
fn a_tool_moved_by_a_hair_leaves_a_crescent_that_is_said() {
    let doc = Document::default();
    let on = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let block = block(&on(-20.0, -20.0, -10.0), [40.0, 40.0, 10.0].map(mm), &doc);
    let block = block.unwrap().body;
    let tools = |y: f64| {
        let at = on(0.0, y, 0.0);
        [
            ("a ball", sphere(&at, mm(5.0), &doc).unwrap().body),
            ("a ring", torus(&at, mm(10.0), mm(3.0), &doc).unwrap().body),
            (
                "a cone",
                cone(&on(0.0, y, -5.0), [3.0, 9.0].map(mm), mm(8.0), &doc)
                    .unwrap()
                    .body,
            ),
        ]
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for ((name, tool), (_, moved)) in tools(0.0).iter().zip(&tools(3e-6)) {
            let what = format!("{proofs:?}, {name}");
            let once = run(&block, tool, BooleanOp::Subtract, proofs, &what);
            let twice = run(&once, moved, BooleanOp::Subtract, proofs, &what);
            assert_eq!(once.faces().count(), twice.faces().count(), "{what}: faces");
            assert!(!twice.removed().is_empty(), "{what}: nothing said");
        }
    }
}

/// PF12137 (review 1401Y): a plate with a land of radius 2 that reaches into a wider hole over a part of
/// a turn, and a pin leaning 1e-6 toward a place .3 of a radian off one of the land's ends. The pin comes
/// past the land there, nowhere else, and near the plate's top only, or stays clear by a thousandth of
/// that. A quarter arc's parameter is not the angle: read as one, the first says nothing where the land
/// is long, and the second names a hair that is not there where it is short.
#[test]
fn a_hair_at_the_end_of_a_partial_wall_is_said_and_no_other() {
    let doc = Document::default();
    let (low, high, r, lean) = (3.0, 4.0, 2.0, 1e-6);
    let at = |r: f64, a: f64| {
        let (s, c) = scx_num::fmath::sin_cos(a);
        Point2::new(r * c, r * s)
    };
    let o = Point2::new(0.0, 0.0);
    let plate = |land: [f64; 2]| {
        let square = [[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]];
        let square = square.map(|[x, y]| Point2::new(x, y));
        let outer = (0..4).map(|i| Segment::line(square[i], square[(i + 1) % 4]));
        let [from, to] = land;
        let hole = vec![
            Segment::arc(o, at(3.0, to), at(3.0, from), Sense::Forward),
            Segment::line(at(3.0, from), at(r, from)),
            Segment::arc(o, at(r, from), at(r, to), Sense::Forward),
            Segment::line(at(r, to), at(3.0, to)),
        ];
        let region = Region::new(outer.collect(), vec![hole], doc.resolution()).unwrap();
        extrude(&region, &Frame::WORLD, Span::new(mm(low), mm(high)), &doc)
            .unwrap()
            .body
    };
    for long in [0.5, 1.2] {
        let land = [0.4, 0.4 + long];
        let plate = plate(land);
        for toward in [land[0] - 0.3, land[1] + 0.3] {
            for f in [0.999, 1.001] {
                let d = at(lean, toward);
                let on = Frame::new(Point3::ORIGIN, Vec3::new(d.x, d.y, 1.0), Vec3::X).unwrap();
                let thin = f * lean * high * scx_num::fmath::cos(0.3);
                let pin = cylinder(&on, mm(r - thin), mm(9.0), &doc).unwrap().body;
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    for (a, b) in [(&plate, &pin), (&pin, &plate)] {
                        let what = format!("{proofs:?}, {long} long, toward {toward}, {f}");
                        let made = run(a, b, BooleanOp::Subtract, proofs, &what);
                        assert_eq!(made.removed().is_empty(), f > 1.0, "{what}");
                    }
                }
            }
        }
    }
}

/// What a cut and a join of a pocket and a tool a hair off it leave out, either way round.
fn left_out(pocket: &Brep, tool: &Brep, said: [usize; 2], what: &str) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (a, b) in [(pocket, tool), (tool, pocket)] {
            for (op, said) in [BooleanOp::Subtract, BooleanOp::Union]
                .into_iter()
                .zip(said)
            {
                let what = format!("{proofs:?}, {op:?}, {what}");
                let made = run(a, b, op, proofs, &what);
                let hows: Vec<Removal> = made.removed().iter().map(|x| x.how).collect();
                assert_eq!(hows, vec![Removal::Closed; said], "{what}");
            }
        }
    }
}

/// PF12137 (review 1403C): a ball's, a ring's and a cone's pocket in a block, and a tool a hair off it.
/// One that is the same or stands past the pocket's wall all round leaves nothing beside a join. One that
/// stands clear inside leaves a gap there, closed, and nothing beside a cut. One that crosses the wall
/// leaves something beside both. So for a cone on the pocket's own foot circle, which stands past it or
/// clear of it by its top alone.
#[test]
fn a_ball_a_ring_or_a_cone_a_hair_off_its_pocket_is_said_by_the_side_it_stands_on() {
    let doc = Document::default();
    let on = |y: f64, z: f64| Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
    let corner = Frame::new(Point3::new(-20.0, -20.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let whole = block(&corner, [40.0, 40.0, 10.0].map(mm), &doc)
        .unwrap()
        .body;
    let cone = |y: f64, r: [f64; 2]| {
        let made = cone(&on(y, -5.0), r.map(mm), mm(8.0), &doc);
        made.unwrap().body
    };
    let tools = |y: f64, dr: f64| {
        let ring = torus(&on(y, 0.0), mm(10.0), mm(3.0 + dr), &doc);
        [
            sphere(&on(y, 0.0), mm(5.0 + dr), &doc).unwrap().body,
            ring.unwrap().body,
            cone(y, [3.0 + dr, 9.0 + dr]),
        ]
    };
    let names = ["a ball", "a ring", "a cone"];
    for (i, (name, tool)) in names.iter().zip(&tools(0.0, 0.0)).enumerate() {
        let pocket = run(&whole, tool, BooleanOp::Subtract, Proofs::Prove, name);
        for (y, dr, said) in [
            (0.0, 0.0, [0, 0]),
            (2e-6, 3e-6, [0, 0]),
            (2e-6, -3e-6, [0, 1]),
            (3e-6, -1e-6, [1, 1]),
        ] {
            let what = format!("{name}, {y:e} aside, {dr:e} wider");
            left_out(&pocket, &tools(y, dr)[i], said, &what);
        }
    }
    let tool = cone(0.0, [3.0, 9.0]);
    let pocket = run(&whole, &tool, BooleanOp::Subtract, Proofs::Prove, "a cone");
    for (dr, join) in [(3e-6, 0), (-3e-6, 1)] {
        let what = format!("a cone on one foot, {dr:e} wider at its top");
        left_out(&pocket, &cone(0.0, [3.0, 9.0 + dr]), [0, join], &what);
    }
}

/// PF12137 (review 1403C): a slim cone through a plate, its frame 1e9 below, and the same leaning by 1e-15.
/// That is 1e-6 at the plate, as real as a move: what crosses, stands clear or stands past is said as at
/// home.
#[test]
fn a_cone_whose_frame_is_far_off_is_said_by_the_side_it_stands_on() {
    let doc = Document::default();
    let (far, high) = (1e9, 1e9 + 4.0);
    let tool = |lean: f64, r: f64| {
        let on = Point3::new(0.0, 0.0, -far);
        let on = Frame::new(on, Vec3::new(lean, 0.0, 1.0), Vec3::X).unwrap();
        let made = cone(&on, [r, r + 10.0 * (high / far)].map(mm), mm(high), &doc);
        made.unwrap().body
    };
    let corner = Frame::new(Point3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plate = block(&corner, [40.0, 40.0, 2.0].map(mm), &doc)
        .unwrap()
        .body;
    let straight = tool(0.0, 2.0);
    let plate = run(
        &plate,
        &straight,
        BooleanOp::Subtract,
        Proofs::Prove,
        "plate",
    );
    for (lean, dr, said) in [
        (0.0, 0.0, [0, 0]),
        (1e-15, 0.0, [1, 1]),
        (1e-15, 2e-6, [0, 0]),
        (1e-15, -2e-6, [0, 1]),
    ] {
        let what = format!("leaning {lean:e}, {dr:e} wider");
        left_out(&plate, &tool(lean, 2.0 + dr), said, &what);
    }
}

/// PF12137 (review 1403S): a rod of 12 through a plate, its frame 1e9 below, put back leaning by a last
/// place or a few. At the plate that is up to 2e-6 aside, and cut or joined it leaves something out. The
/// same rod leaves nothing.
#[test]
fn a_rod_whose_frame_is_far_off_is_said_by_the_side_it_stands_on() {
    let doc = Document::default();
    let far = 1e9;
    let tool = |lean: f64| {
        let on = Point3::new(0.0, 0.0, -far);
        let on = Frame::new(on, Vec3::new(lean, 0.0, 1.0), Vec3::X).unwrap();
        cylinder(&on, mm(12.0), mm(far + 4.0), &doc).unwrap().body
    };
    let corner = Frame::new(Point3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let plate = block(&corner, [40.0, 40.0, 2.0].map(mm), &doc)
        .unwrap()
        .body;
    let straight = tool(0.0);
    let plate = run(
        &plate,
        &straight,
        BooleanOp::Subtract,
        Proofs::Prove,
        "plate",
    );
    for (lean, said) in [
        (0.0, [0, 0]),
        (5e-16, [1, 1]),
        (1e-15, [1, 1]),
        (1.7e-15, [1, 1]),
        (2e-15, [1, 1]),
    ] {
        left_out(
            &plate,
            &tool(lean),
            said,
            &format!("a rod leaning {lean:e}"),
        );
    }
}
