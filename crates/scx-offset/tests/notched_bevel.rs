// Written for solidcorex. Apache-2.0.
//! The end of a block moved in past a notch that cuts through the end and the bevel over it (PF11454).
//!
//! The notch's roof ends on the bevel, so it is no face beside the end. The strip over the notch stayed as
//! a lip, and with the end level with the notch's floor the bevel ran on through the block. Right is
//! a plain cut, and past the floor the floor standing on its own footprint, said with
//! `LeftStanding` (ruling D129). The volumes here are an integral over sections, no Boolean.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId, Origin};
use scx_local::{LocalError, LocalRefusal, MoveRefusal, Moved};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, PastEnd, direct};

/// Half the block's side: it stands about the origin, the end that moves at `x = HALF`.
const HALF: f64 = 10.0;

/// The block's bevels, each by how far it goes back along x and down the end, and its notches.
#[derive(Clone, Copy)]
struct Part {
    top: [f64; 2],
    low: [f64; 2],
    /// Both upright edges of the end.
    side: [f64; 2],
    notch: [Option<Notch>; 2],
}

/// A box cut in from the end down to `floor`, over ranges of y and z; its roof goes up by `rise` for
/// each mm out of the floor.
#[derive(Clone, Copy)]
struct Notch {
    floor: f64,
    rise: f64,
    y: [f64; 2],
    z: [f64; 2],
}

const NOTCH: Notch = Notch {
    floor: 8.5,
    rise: 0.0,
    y: [5.0, 12.0],
    z: [7.0, 9.5],
};

const fn part(top: [f64; 2]) -> Part {
    Part {
        top,
        low: [0.0; 2],
        side: [0.0; 2],
        notch: [Some(NOTCH), None],
    }
}

/// How high the block goes at `x` under a bevel.
fn height(x: f64, [back, down]: [f64; 2]) -> f64 {
    if back > 0.0 && x > HALF - back {
        HALF - (x - HALF + back) * down / back
    } else {
        HALF
    }
}

impl Part {
    /// The section at `x` of the block with its end at `end`. Past the end there are the notches' floors
    /// on their own footprints, and what is over a notch as wide as the block: an end of its own.
    fn section(&self, x: f64, end: f64) -> f64 {
        let half = height(x, self.side);
        let (lo, hi) = (-height(x, self.low), height(x, self.top));
        let (mut open, mut left) = (0.0, 0.0);
        for n in self.notch.iter().flatten() {
            let wide = (n.y[1].min(half) - n.y[0].max(-half)).max(0.0);
            let roof = n.z[1] + n.rise * (x - n.floor);
            // The floor's own footprint goes no higher than the floor.
            let hi = hi.min(height(x.max(n.floor), self.top));
            let area = wide * (roof.min(hi) - n.z[0].max(lo)).max(0.0);
            if x > n.floor {
                open += area;
            } else {
                left += area;
            }
            if n.y[0] < -HALF && n.y[1] > HALF {
                left += wide * (hi - roof).max(0.0);
            }
        }
        if x < end {
            2.0 * half * (hi - lo) - open
        } else {
            left
        }
    }

    /// The volume with the end moved in to `end`: the sections go by a square at most between the places
    /// where anything begins, so Gauss's rule of two points sums them exactly.
    fn volume(&self, end: f64) -> f64 {
        let mut at = vec![-HALF, HALF, end];
        at.extend([self.top, self.low, self.side].map(|b| HALF - b[0]));
        for n in self.notch.iter().flatten() {
            at.push(n.floor);
            // Where a bevel comes to the notch's floor or side, and to its roof.
            for ([back, down], to, rise) in [
                (self.top, n.z[0], 0.0),
                (self.top, n.z[1] - n.rise * n.floor, n.rise),
                (self.low, -n.z[0], 0.0),
                (self.low, -n.z[1], 0.0),
                (self.side, n.y[0].abs(), 0.0),
                (self.side, n.y[1].abs(), 0.0),
            ] {
                if back > 0.0 {
                    let slope = down / back;
                    at.push((HALF + slope * (HALF - back) - to) / (slope + rise));
                }
            }
        }
        at.retain(|x| (-HALF..=HALF).contains(x));
        at.sort_by(f64::total_cmp);
        at.windows(2)
            .map(|w| {
                let &[from, to] = w else { return 0.0 };
                let (long, mid) = (to - from, 0.5 * (from + to));
                let off = long / 12.0_f64.sqrt();
                0.5 * long * (self.section(mid - off, end) + self.section(mid + off, end))
            })
            .sum()
    }

    fn build(&self, cx: &mut Cx<'_>) -> Brep {
        let mut b = block([-HALF; 3], [2.0 * HALF; 3], cx);
        for ([back, down], way) in [
            (self.top, Vec3::Z),
            (self.low, -Vec3::Z),
            (self.side, Vec3::Y),
            (self.side, -Vec3::Y),
        ] {
            if back > 0.0 {
                let on = Point3::new(HALF, 0.0, 0.0) + way * (HALF - down);
                b = less(&b, &beyond(on, Vec3::X * down + way * back, cx), cx);
            }
        }
        for n in self.notch.iter().flatten() {
            let up = 20.0 * n.rise.max(0.0);
            let size = [20.0, n.y[1] - n.y[0], n.z[1] - n.z[0] + up];
            let mut tool = block([n.floor, n.y[0], n.z[0]], size, cx);
            if n.rise != 0.0 {
                let roof = Point3::new(n.floor, 0.0, n.z[1]);
                tool = less(&tool, &beyond(roof, Vec3::new(-n.rise, 0.0, 1.0), cx), cx);
            }
            b = less(&b, &tool, cx);
        }
        b
    }
}

/// A block of 100 on the plane through `on` with the normal `n`, on the side it looks to.
fn beyond(on: Point3, n: Vec3, cx: &mut Cx<'_>) -> Brep {
    let n = n * (1.0 / n.length());
    let x = n.cross(if n.y.abs() < 0.5 { Vec3::Y } else { Vec3::Z });
    let x = x * (1.0 / x.length());
    let at = Frame::new(on - x * 50.0 - n.cross(x) * 50.0, n, x).unwrap();
    scx_make::block(&at, [mm(100.0); 3], cx).unwrap().body
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn on<R>(set: &Settings, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    f(&mut Cx::new(&doc, set, &mut scratch, stop, &NoTrace))
}

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    on(&Settings::new().with_proofs(proofs), &Stop::new(), f)
}

fn block([x, y, z]: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&at, size.map(mm), cx).unwrap().body
}

fn less(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
}

/// The faces with the outward normal `n`.
fn facing(b: &Brep, n: Vec3) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.outward_flat()
                .is_some_and(|(_, m)| (m - n).length() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The end: the face looking along x at `HALF`.
fn end(b: &Brep) -> FaceId {
    let at = |f: &FaceId| b.face(*f).unwrap().outward_flat().unwrap().0.x;
    let found = facing(b, Vec3::X);
    *found.iter().find(|f| (at(f) - HALF).abs() < 1e-9).unwrap()
}

/// Every way to ask for the move of a flat face in.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    Offset,
    Direct,
    Shift,
    Replace,
    Plain,
}

const WAYS: [Way; 5] = [
    Way::Offset,
    Way::Direct,
    Way::Shift,
    Way::Replace,
    Way::Plain,
];

fn moved(way: Way, b: &Brep, depth: f64, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
    moved_past(PastEnd::Stop, way, b, depth, cx)
}

/// [`moved`], with the choice past an end.
fn moved_past(
    past: PastEnd,
    way: Way,
    b: &Brep,
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    use scx_local::Motion;
    let f = end(b);
    let back = Vec3::X * -depth;
    match way {
        Way::Offset => scx_offset::offset_faces_with(b, &[(f, mm(-depth))], Join::Extend, past, cx)
            .map(Done::kind),
        Way::Direct => direct::move_faces_with(b, &[f], Motion::Offset(mm(-depth)), past, cx),
        Way::Shift => direct::move_faces_with(b, &[f], Motion::Translate(back), past, cx),
        Way::Replace => {
            let to = b.face(f).unwrap().surface();
            let to = to.transformed(&Affine::translation(back)).unwrap().0;
            direct::replace_faces_with(b, &[(f, to)], past, cx)
        }
        Way::Plain => scx_local::move_faces_with(b, &[f], Motion::Offset(mm(-depth)), past, cx)
            .map_err(OffsetError::Local),
    }
}

/// The volume of `b`, a solid without a finding.
fn clean(b: &Brep, of: &str, cx: &mut Cx<'_>) -> f64 {
    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(full.is_clean(), "{of}: {:?}", full.list);
    let exact = scx_mass::RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, exact, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The plain move's refusals past a floor: over a notch as wide as the block the strip has no floor, and what
/// it names is the gap that does not close.
fn passes_end(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Local(LocalError::Refused(
            LocalRefusal::Move(MoveRefusal::PassesEnd { .. }) | LocalRefusal::Replace(_)
        ))
    )
}

/// The end of `part` moved in by `depth`, every way and in both modes: `posts` floors stand and are
/// said, no other face is. `hair` is what the volume may be off by where a skin under the
/// resolution goes.
fn goes(name: &str, part: &Part, depth: f64, posts: usize, hair: f64) {
    goes_past((PastEnd::Stop, 0.0, 0), name, part, (depth, posts), hair);
}

/// [`goes`], with the choice past an end and what more stays by it, in so many pieces, each of them said.
fn goes_past(
    (past, stays, stops): (PastEnd, f64, usize),
    name: &str,
    part: &Part,
    (depth, posts): (f64, usize),
    hair: f64,
) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            let b = part.build(cx);
            assert!((clean(&b, name, cx) - part.volume(HALF)).abs() < 1e-7);
            for way in WAYS {
                let of = format!("{name}, {depth} in, {past:?}, {way:?}, {proofs:?}");
                let made = moved_past(past, way, &b, depth, cx);
                let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}"));
                let want = part.volume(HALF - depth) + stays;
                let got = clean(&made.body, &of, cx);
                assert!((got - want).abs() < 1e-7 + hair, "{of}: {got} for {want}");
                let said = made
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::LeftStanding { .. }))
                    .count();
                assert_eq!(said, posts, "{of}: {:?}", made.report.warnings);
                let warnings = made.report.warnings.iter();
                let ends = warnings.filter(|w| matches!(w.kind, WarningKind::StoppedAtEnd { .. }));
                assert_eq!(ends.count(), stops, "{of}");
            }
        });
    }
}

/// Bevels as deep as they are tall, taller and flatter: short of the roof, past it, at the bevel's
/// end, short of the floor and past it. At 3 with the first one the row's own body: 6818.75.
#[test]
fn an_end_moved_in_past_a_notch_in_its_bevel_is_a_plain_cut_and_the_post() {
    for bevel in [[1.0, 1.0], [1.0, 3.0], [3.0, 1.0]] {
        let p = part(bevel);
        for depth in [0.3, 0.75, 0.9, 1.0, 1.25, 1.49] {
            goes(&format!("{bevel:?}"), &p, depth, 0, 0.0);
        }
        for depth in [1.51, 2.0, 2.99, 3.0, 4.5] {
            goes(&format!("{bevel:?}"), &p, depth, 1, 0.0);
        }
    }
    assert!((part([1.0, 1.0]).volume(7.0) - 6818.75).abs() < 1e-9);
}

/// Level with the notch's floor the bevel ran on through the block, 3152 mm3 too much. A step in
/// the floor thinner than the resolution goes, on either side; one thicker stays (D190).
#[test]
fn a_step_under_the_resolution_at_the_notchs_floor_goes_and_a_thicker_one_stays() {
    for bevel in [[1.0, 1.0], [1.0, 3.0]] {
        let p = part(bevel);
        for off in [-5e-6, -1e-7, 0.0, 1e-7, 5e-6] {
            goes("level", &p, 1.5 + off, 0, 400.0 * 1e-5);
        }
        goes("short", &p, 1.5 - 1.2e-5, 0, 0.0);
        goes("past", &p, 1.5 + 1.2e-5, 1, 0.0);
        // From the resolution on it stays, rounding allowed for: about the origin a ten millionth over it.
        let deep = Notch {
            floor: 0.0,
            ..NOTCH
        };
        let p = Part {
            notch: [Some(deep), None],
            ..p
        };
        goes("the resolution, short", &p, HALF - 1.000_000_1e-5, 0, 0.0);
        goes("the resolution, past", &p, HALF + 1.000_000_1e-5, 1, 0.0);
    }
}

/// One notch over a part of the end's width or all of it, two of unlike depth in one bevel, a roof that
/// goes up or down on its way in, bevels at the end's foot and all round it, and one notch down through both
/// bevels: each a plain cut with its floor left standing. Over a notch through both sides
/// stands an end of its own, which was not picked and stays.
#[test]
fn it_is_so_for_other_notches_and_other_bevels() {
    let one = part([1.0, 1.0]);
    let cut = |p: Part, first: Notch, second: Option<Notch>| Part {
        notch: [Some(first), second],
        ..p
    };
    let round = Part {
        low: [1.0, 1.0],
        side: [1.0, 1.0],
        ..one
    };
    let middle = Notch {
        y: [-3.0, 4.0],
        ..NOTCH
    };
    let above = Notch {
        floor: 8.0,
        y: [-3.0, 2.0],
        z: [6.0, 12.0],
        ..NOTCH
    };
    let tilted = |rise, roof| Notch {
        rise,
        z: [7.0, roof],
        ..NOTCH
    };
    let shallow = Notch {
        floor: 7.0,
        y: [-12.0, -6.0],
        z: [6.0, 9.2],
        ..NOTCH
    };
    let low = Part {
        low: [1.0, 1.0],
        ..one
    };
    let foot = Notch {
        z: [-9.5, -7.0],
        ..NOTCH
    };
    let tall = Notch {
        z: [-9.5, 9.5],
        ..NOTCH
    };
    let uneven = Part {
        low: [2.0, 1.0],
        ..one
    };
    let across = Notch {
        y: [-12.0, 12.0],
        ..NOTCH
    };
    for (name, p) in [
        ("middle", cut(one, middle, None)),
        ("open above", cut(part([3.0, 1.0]), above, None)),
        ("two notches", cut(one, NOTCH, Some(shallow))),
        ("a bevel at the foot", cut(low, foot, None)),
        ("both bevels", cut(low, NOTCH, Some(foot))),
        ("one notch through both", cut(uneven, tall, None)),
        ("through", cut(one, across, None)),
    ] {
        for depth in [0.75, 1.2, 2.3, 3.7] {
            let floors = p.notch.iter().flatten();
            let posts = floors.filter(|n| HALF - depth < n.floor).count();
            if name == "one notch through both" {
                // The end stops on the plane of the notch's side beside it, y = 5, which ends at the notch's roof and floor.
                // From x 9.5 back the steep bevel is over that roof, up to 0.5 at x 9, and from x 9 back the flat one is
                // under the floor, down to 0.5 at x 8. What is between stays before the moved end, 5 wide. A saved feature
                // keeps the plain cut.
                let end = HALF - depth;
                let square = |x: f64| x * x;
                let over = 0.5 * square((9.5 - end).min(0.5)) + 0.5 * (9.0 - end).max(0.0);
                let under = 0.25 * square((9.0 - end).clamp(0.0, 1.0)) + 0.5 * (8.0 - end).max(0.0);
                let stays = 5.0 * (over + under);
                // Where the notch's floor is left standing before the end, that names both pieces.
                let stops = [over, under].iter().filter(|a| **a > 0.0).count();
                let stops = if posts > 0 { 0 } else { stops };
                goes_past((PastEnd::Stop, stays, stops), name, &p, (depth, posts), 0.0);
                goes_past((PastEnd::AsBefore, 0.0, 0), name, &p, (depth, posts), 0.0);
                continue;
            }
            goes(name, &p, depth, posts, 0.0);
        }
    }
    // With bevels on every side the other ones close too, and past them the move is refused, but for the plain
    // one, which goes past them as with no notch. With the notch in two of them the offset and the
    // replacement build it before that.
    let all = cut(round, middle, None);
    goes("bevels all round", &all, 0.75, 0, 0.0);
    let two = cut(round, NOTCH, None);
    with(Proofs::Prove, |cx| {
        for (p, depth) in [(&all, 2.3), (&two, 0.75)] {
            let b = p.build(cx);
            for way in WAYS {
                let made = moved(way, &b, depth, cx);
                let plain = depth > 1.0 && way == Way::Plain;
                if plain || depth < 1.0 && matches!(way, Way::Offset | Way::Replace) {
                    let got = clean(&made.unwrap().body, "all round", cx);
                    let want = p.volume(HALF - depth);
                    if plain {
                        let bare = Part {
                            notch: [None; 2],
                            ..*p
                        };
                        let b = bare.build(cx);
                        let made = moved(way, &b, depth, cx).unwrap();
                        let got = clean(&made.body, "no notch", cx);
                        assert!((got - bare.volume(HALF - depth)).abs() < 1e-7, "{got}");
                    }
                    assert!(
                        (got - want).abs() < 1e-7,
                        "{depth} {way:?}: {got} for {want}"
                    );
                } else {
                    assert!(made.is_err(), "{depth} {way:?}");
                }
            }
        }
    });
    // A roof that goes down on its way in, up to the floor and past it.
    let down = cut(one, tilted(-0.1, 9.7), None);
    for depth in [0.75, 1.2] {
        goes("a roof that goes down", &down, depth, 0, 0.0);
    }
    goes("a roof that goes down", &down, 2.3, 1, 0.0);
    // A roof that goes up looks to the end as the bevel does. That is the direct move's to build, and
    // it refuses. So does the offset, which left a strip, and level with the floor 3,152 mm³ too much.
    let up = cut(one, tilted(0.1, 9.3), None);
    with(Proofs::Prove, |cx| {
        let b = up.build(cx);
        for way in WAYS {
            for depth in [0.75, 1.2, 1.5, 2.2] {
                let e = moved(way, &b, depth, cx).map(|d| d.report.warnings);
                let kind = e.unwrap_err().kind();
                assert!(
                    matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
                    "{way:?}, {depth} in: {kind:?}"
                );
            }
        }
    });
}

/// An opening inside the bevel does not reach the end, and leaves no post (ruling D129).
#[test]
fn a_window_in_the_bevel_is_left_to_the_plain_move() {
    let window = Notch {
        floor: 6.0,
        rise: 0.0,
        y: [1.0, 4.0],
        z: [9.3, 9.6],
    };
    let p = Part {
        notch: [Some(window), None],
        ..part([1.0, 1.0])
    };
    goes("window", &p, 2.0, 0, 0.0);
}

/// A round goes along with its end, so a notch in it is nothing this route takes: moved short of the
/// floor, and refused by name past it.
#[test]
fn a_round_over_the_notch_goes_with_the_end_or_the_move_is_refused() {
    use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
    use scx_surface::blend::Section;
    with(Proofs::Prove, |cx| {
        let b = block([-HALF; 3], [2.0 * HALF; 3], cx);
        let on = |p: Point3| p.x > 9.9 && p.z > 9.9;
        let e = b
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let b = blend_with(&b, &[ask], &BlendOptions::default(), cx).unwrap();
        let tool = block([8.5, 5.0, 7.0], [20.0, 7.0, 2.5], cx);
        let b = less(&b.done.body, &tool, cx);
        // Off the edge goes 1 - pi / 4 of a square, but for what of it was over the notch.
        let pi = core::f64::consts::PI;
        let over = 0.5 * (1.0 - 0.75_f64.sqrt()) - (pi / 12.0 - 0.1875_f64.sqrt() / 2.0);
        for way in [Way::Offset, Way::Direct, Way::Shift, Way::Replace] {
            let made = moved(way, &b, 0.75, cx).unwrap();
            let want = 400.0 * 19.25 - 12.5 * 0.75 - 20.0 * (1.0 - pi / 4.0) + 5.0 * over;
            let got = clean(&made.body, "round", cx);
            assert!((got - want).abs() < 1e-7, "{way:?}: {got} for {want}");
            assert!(moved(way, &b, 3.0, cx).is_err(), "{way:?}");
        }
        assert!(moved(Way::Plain, &b, 0.75, cx).is_err());
        assert!(moved(Way::Plain, &b, 3.0, cx).is_err());
    });
}

/// The result is an edit of the body given: the end and the bevel are the faces they were, and
/// nothing is new that the body did not have.
#[test]
fn the_end_and_the_bevel_keep_their_history() {
    let slant = Vec3::new(1.0, 0.0, 1.0) * 0.5_f64.sqrt();
    let p = part([1.0, 1.0]);
    with(Proofs::Prove, |cx| {
        let b = p.build(cx);
        let bevel = facing(&b, slant);
        assert_eq!(bevel.len(), 1);
        for way in WAYS {
            for (depth, left) in [(0.75, true), (1.2, false)] {
                let made = moved(way, &b, depth, cx).unwrap();
                let faces = &made.changes.faces;
                let of = format!("{way:?} {depth}");
                let ends: Vec<FaceId> = facing(&made.body, Vec3::X)
                    .into_iter()
                    .filter(|f| {
                        let at = made.body.face(*f).unwrap().outward_flat().unwrap().0;
                        (at.x - (HALF - depth)).abs() < 1e-9
                    })
                    .collect();
                let mut kept = faces.kept(end(&b));
                kept.sort_unstable();
                assert!(!ends.is_empty() && kept == ends, "{of}: {kept:?} {ends:?}");
                let mut kept = faces.kept(bevel[0]);
                kept.sort_unstable();
                assert_eq!(kept, facing(&made.body, slant), "{of}");
                assert_eq!(kept.is_empty(), !left, "{of}");
                for (f, from) in &faces.created {
                    assert!(from.iter().all(|o| *o != Origin::Free), "{of}: {f:?}");
                }
            }
        }
    });
}

/// The bevel's edges to the top and to the end are the edges they were, as they are with no notch in
/// the bevel, and an edge is new without an origin only where two faces meet that did not meet there before.
#[test]
fn the_bevels_edges_keep_their_history() {
    let slant = Vec3::new(1.0, 0.0, 1.0) * 0.5_f64.sqrt();
    let plain = Part {
        notch: [None; 2],
        ..part([1.0, 1.0])
    };
    with(Proofs::Prove, |cx| {
        for (name, p) in [("no notch", plain), ("notch", part([1.0, 1.0]))] {
            let b = p.build(cx);
            let bevel = facing(&b, slant)[0];
            let mut long = Vec::new();
            for other in [facing(&b, Vec3::Z)[0], end(&b)] {
                long.extend(
                    b.edges()
                        .filter(|e| {
                            let of: Vec<FaceId> = e.fins().map(|x| x.face).collect();
                            of.contains(&bevel) && of.contains(&other)
                        })
                        .map(scx_brep::Edge::id),
                );
            }
            assert_eq!(long.len(), 2, "{name}");
            for way in WAYS {
                let made = moved(way, &b, 0.75, cx).unwrap();
                let edges = &made.changes.edges;
                for &e in &long {
                    assert!(!edges.kept(e).is_empty(), "{name} {way:?}: {e:?}");
                }
                // A new edge without one has no edge of the body on its line between the same faces.
                let was = |f: FaceId| -> Vec<FaceId> {
                    let kept = |g: &FaceId| made.changes.faces.kept(*g).contains(&f);
                    b.faces().map(scx_brep::Face::id).filter(kept).collect()
                };
                for (e, from) in &edges.created {
                    if from.iter().all(|o| *o != Origin::Free) {
                        continue;
                    }
                    let new = made.body.edge(*e).unwrap();
                    let of: Vec<Vec<FaceId>> = new.fins().map(|x| was(x.face)).collect();
                    let way = new.end().point() - new.start().point();
                    let met = b.edges().any(|e| {
                        let has = |fs: &Vec<FaceId>| e.fins().any(|x| fs.contains(&x.face));
                        let at = [e.start(), e.end()]
                            .map(|v| (v.point() - new.start().point()).dot(way) / way.dot(way));
                        let along = at[0].min(at[1]) < 1.0 && at[0].max(at[1]) > 0.0;
                        along && of.iter().all(has)
                    });
                    assert!(!met, "{name} {way:?}: {e:?} between {of:?}");
                }
            }
        }
    });
}

/// The steps share the caller's budget and stop: a halt is a halt, and no refusal.
#[test]
fn a_halt_in_any_step_is_the_moves_own() {
    let b = with(Proofs::Prove, |cx| part([1.0, 1.0]).build(cx));
    // Beside a leaning notch the walls of both are deleted instead of the corner filled.
    let two = with(Proofs::Prove, |cx| {
        let side = beyond(Point3::new(8.5, -5.0, 0.0), Vec3::new(0.05, -1.0, 0.0), cx);
        let leaning = less(&block([8.5, -9.0, 7.0], [20.0, 9.0, 2.5], cx), &side, cx);
        less(&b, &leaning, cx)
    });
    let each = |b, depth| WAYS.map(|way| (b, way, depth));
    let all = [each(&b, 0.75), each(&b, 3.0), each(&two, 1.2)];
    for (b, way, depth) in all.into_iter().flatten() {
        let work = with(Proofs::Prove, |cx| {
            moved(way, b, depth, cx).unwrap().report.work
        });
        assert!(work > 0, "{way:?}");
        for share in 0..24 {
            let set = Settings::new().with_budget(work * share / 24);
            let e = on(&set, &Stop::new(), |cx| moved(way, b, depth, cx));
            let e = e.map(|d| d.report.work).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{way:?} {share}: {e:?}");
        }
        let stop = Stop::new();
        stop.set();
        let e = on(&Settings::new(), &stop, |cx| moved(way, b, depth, cx));
        let e = e.map(|d| d.report.work).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{way:?}: {e:?}");
    }
}

/// The faces `picks` of `b` each moved out by its distance, by the face offset and by the replacement of
/// their planes.
fn together(
    way: Way,
    b: &Brep,
    picks: &[(FaceId, f64)],
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    if way == Way::Plain {
        let ids: Vec<_> = picks.iter().map(|p| p.0).collect();
        let by = picks.first().unwrap().1;
        assert!(picks.iter().all(|p| p.1 == by), "one distance");
        let by = scx_local::Motion::Offset(mm(by));
        return scx_local::move_faces(b, &ids, by, cx).map_err(OffsetError::Local);
    }
    if way == Way::Offset {
        let asks: Vec<_> = picks.iter().map(|&(f, d)| (f, mm(d))).collect();
        return scx_offset::offset_faces(b, &asks, Join::Extend, cx).map(Done::kind);
    }
    let to = |&(f, d): &(FaceId, f64)| {
        let face = b.face(f).unwrap();
        let by = Affine::translation(face.outward_flat().unwrap().1 * d);
        (f, face.surface().transformed(&by).unwrap().0)
    };
    direct::replace_faces(b, &picks.iter().map(to).collect::<Vec<_>>(), cx)
}

/// How far `b` goes along x.
fn long(b: &Brep) -> [f64; 2] {
    let x = |f| scx_bodyq::face_range_along(f, Vec3::X).unwrap();
    [
        b.faces().map(|f| x(f).lo).fold(f64::INFINITY, f64::min),
        b.faces().map(|f| x(f).hi).fold(f64::NEG_INFINITY, f64::max),
    ]
}

/// A notch in the middle of the end.
const MIDDLE: Notch = Notch {
    y: [-2.5, 2.5],
    ..NOTCH
};

/// However far the end goes past the notch, and wherever the other end comes to, the post is what stood between
/// the end's new place and the notch's back wall, and nothing comes out behind the block (#1381B).
#[test]
fn a_post_goes_no_further_than_the_end() {
    for (notch, ends) in [
        (
            MIDDLE,
            &[(3.0, 0.0), (11.0, 0.0), (6.0, 6.0), (7.0, 7.0), (8.0, 8.0)][..],
        ),
        (NOTCH, &[(11.0, 0.0), (8.0, 8.0), (17.0, 1.0)][..]),
    ] {
        let p = Part {
            notch: [Some(notch), None],
            ..part([1.0, 1.0])
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            with(proofs, |cx| {
                let b = p.build(cx);
                let back = facing(&b, -Vec3::X)[0];
                for &(far, other) in ends {
                    let mut picks = vec![(end(&b), -far)];
                    if other > 0.0 {
                        picks.push((back, -other));
                    }
                    let want = 400.0 * (20.0 - far - other) + 12.5 * (far - 1.5);
                    for turn in 0..picks.len() {
                        picks.rotate_left(turn);
                        for way in [Way::Offset, Way::Replace] {
                            let of = format!("{way:?} {picks:?} {proofs:?}");
                            let made = together(way, &b, &picks, cx)
                                .unwrap_or_else(|e| panic!("{of}: {e:?}"));
                            let got = clean(&made.body, &of, cx);
                            assert!((got - want).abs() < 1e-7, "{of}: {got} for {want}");
                            let [lo, hi] = long(&made.body);
                            assert!((lo + 10.0 - other).abs() < 1e-9, "{of}: from {lo}");
                            assert!((hi - 8.5).abs() < 1e-9, "{of}: to {hi}");
                        }
                    }
                }
            });
        }
    }
}

/// A side or the top moved in along with the end takes its share of the post too, in either order.
#[test]
fn another_pick_sweeps_over_the_post_as_well() {
    // the notch, the other pick, how far it goes, and the volume with the end 3 in
    for (notch, n, by, want) in [
        (NOTCH, Vec3::Y, 1.0, 17.0 * 19.0 * 20.0 + 4.0 * 2.5 * 1.5),
        (NOTCH, Vec3::Y, 6.0, 17.0 * 14.0 * 20.0),
        (NOTCH, Vec3::Z, 1.0, 17.0 * 20.0 * 19.0 + 5.0 * 2.0 * 1.5),
        (MIDDLE, Vec3::Y, 1.0, 17.0 * 19.0 * 20.0 + 5.0 * 2.5 * 1.5),
        (MIDDLE, Vec3::Z, 1.0, 17.0 * 20.0 * 19.0 + 5.0 * 2.0 * 1.5),
        (MIDDLE, Vec3::Z, 4.0, 17.0 * 20.0 * 16.0),
    ] {
        for bevel in [[1.0, 1.0], [3.0, 1.0], [1.0, 3.0]] {
            let p = Part {
                notch: [Some(notch), None],
                ..part(bevel)
            };
            with(Proofs::Prove, |cx| {
                let b = p.build(cx);
                let side = facing(&b, n)[0];
                for way in [Way::Offset, Way::Replace] {
                    let mut picks = [(end(&b), -3.0), (side, -by)];
                    for _ in 0..2 {
                        picks.reverse();
                        let of = format!("{way:?} {bevel:?}, {n:?} {by} in, {picks:?}");
                        let made = together(way, &b, &picks, cx);
                        let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}"));
                        let got = clean(&made.body, &of, cx);
                        assert!((got - want).abs() < 1e-7, "{of}: {got} for {want}");
                    }
                }
            });
        }
    }
}

/// What the body has not got under the notch's back wall the post has not either: a bore across it. A pocket
/// from behind that leaves nothing to stand on is refused by name, one that leaves half is not.
#[test]
fn a_post_has_the_holes_of_the_body() {
    let p = Part {
        notch: [Some(MIDDLE), None],
        ..part([1.0, 1.0])
    };
    let ways = [Way::Offset, Way::Direct, Way::Shift, Way::Replace];
    with(Proofs::Prove, |cx| {
        let whole = p.build(cx);
        // from 7 to 8 behind the wall at 8.5, half way up
        let at = Frame::new(Point3::new(7.5, -20.0, 8.25), Vec3::Y, Vec3::X).unwrap();
        let bore = scx_make::cylinder(&at, mm(0.5), mm(40.0), cx).unwrap().body;
        let b = less(&whole, &bore, cx);
        let want = 6400.0 + 5.0 * 2.5 * 2.5 - 5.0 * 0.25 * std::f64::consts::PI;
        for way in ways {
            let made = moved(way, &b, 4.0, cx).unwrap_or_else(|e| panic!("{way:?}: {e:?}"));
            let got = clean(&made.body, "bored", cx);
            assert!((got - want).abs() < 1e-6, "{way:?}: {got} for {want}");
        }
        // up to 5 from behind
        let b = less(&whole, &block([-20.0, -4.0, 6.0], [25.0, 8.0, 3.8], cx), cx);
        for way in ways {
            let e = moved(way, &b, 6.0, cx).map(|d| d.report.warnings);
            assert!(passes_end(&e.unwrap_err()), "{way:?}");
        }
        let b = less(&whole, &block([-20.0, 0.0, 7.0], [25.0, 2.5, 2.5], cx), cx);
        let want = 5600.0 - 14.0 * 6.25 + 4.5 * 12.5 - 6.25;
        for way in ways {
            let made = moved(way, &b, 6.0, cx).unwrap_or_else(|e| panic!("{way:?}: {e:?}"));
            let got = clean(&made.body, "half", cx);
            assert!((got - want).abs() < 1e-7, "{way:?}: {got} for {want}");
        }
    });
}

/// A notch's back wall out of square to the end's way has no flat foot for a post: refused by name, however
/// little it leans, as long as the resolution can tell.
#[test]
fn a_slanted_back_wall_is_refused() {
    with(Proofs::Prove, |cx| {
        for lean in [2e-5, 1e-3, 0.1] {
            let whole = Part {
                notch: [None, None],
                ..part([1.0, 1.0])
            }
            .build(cx);
            let tool = block([7.0, -2.5, 7.0], [20.0, 5.0, 2.5], cx);
            let wall = beyond(Point3::new(8.5, 0.0, 0.0), Vec3::new(-1.0, lean, 0.0), cx);
            let b = less(&whole, &less(&tool, &wall, cx), cx);
            for way in [Way::Offset, Way::Direct, Way::Shift, Way::Replace] {
                let e = moved(way, &b, 3.0, cx).map(|d| d.report.warnings);
                assert!(passes_end(&e.unwrap_err()), "{lean} {way:?}");
            }
        }
    });
}

/// A notch with a wall that leans across the way of the end is left to the plain route: the filled corner would
/// not follow the wall, and bodies were lost that the plain route has right. Short of the roof's edge every
/// way is right; past it the ways that read the notch refuse by name.
#[test]
fn a_notch_with_a_leaning_side_is_left_to_the_plain_move() {
    with(Proofs::Prove, |cx| {
        for lean in [-0.3, 0.05] {
            for (on, n) in [
                (Point3::new(8.5, -2.5, 0.0), Vec3::new(lean, -1.0, 0.0)),
                (Point3::new(8.5, 0.0, 7.0), Vec3::new(lean, 0.0, -1.0)),
            ] {
                let whole = Part {
                    notch: [None, None],
                    ..part([1.0, 1.0])
                }
                .build(cx);
                let tool = block([8.5, -6.0, 4.0], [20.0, 8.5, 5.5], cx);
                let b = less(&whole, &less(&tool, &beyond(on, n, cx), cx), cx);
                for depth in [0.3, 1.2, 3.0] {
                    let found = scx_local::without_notched_bevels(
                        &b,
                        &[(end(&b), -depth)],
                        false,
                        |_, _| Ok(true),
                        cx,
                    );
                    let none = matches!(found, Ok(scx_local::Notched::No));
                    assert!(none, "{n:?}, {depth} in: {found:?}");
                }
                let gone = beyond(Point3::new(HALF - 0.3, 0.0, 0.0), Vec3::X, cx);
                let want = clean(&less(&b, &gone, cx), "cut", cx);
                for way in WAYS {
                    let got = clean(&moved(way, &b, 0.3, cx).unwrap().body, "short", cx);
                    assert!((got - want).abs() < 1e-7, "{n:?} {way:?}: {got} for {want}");
                    if way != Way::Offset {
                        let e = moved(way, &b, 1.2, cx).map(|d| d.report.warnings);
                        assert!(passes_end(&e.unwrap_err()), "{n:?} {way:?}");
                    }
                }
            }
        }
    });
}

/// A straight notch and one with a leaning side, in one bevel of the end or in two, leave no lip: all their walls
/// are deleted, the end moved, and the notches cut again. The leaning one alone is left to the plain route, which
/// refuses it here (row PF12144).
#[test]
fn a_straight_notch_beside_a_leaning_one_leaves_no_lip() {
    with(Proofs::Prove, |cx| {
        for lean in [-0.3, 0.0, 0.05] {
            let whole = Part {
                low: [1.0, 1.0],
                notch: [None, None],
                ..part([1.0, 1.0])
            }
            .build(cx);
            // from y = -5 on the back wall to 0
            let tool = block([8.5, -9.0, 7.0], [20.0, 9.0, 2.5], cx);
            let side = beyond(Point3::new(8.5, -5.0, 0.0), Vec3::new(lean, -1.0, 0.0), cx);
            let leaning = less(&whole, &less(&tool, &side, cx), cx);
            let same = block([8.5, 4.0, 7.0], [20.0, 4.0, 2.5], cx);
            let other = block([8.5, 4.0, -9.5], [20.0, 4.0, 2.5], cx);
            for (name, b) in [
                ("alone", leaning.clone()),
                ("same", less(&leaning, &same, cx)),
                ("other", less(&leaning, &other, cx)),
            ] {
                let gone = beyond(Point3::new(HALF - 1.2, 0.0, 0.0), Vec3::X, cx);
                let want = clean(&less(&b, &gone, cx), "cut", cx);
                let made = moved(Way::Offset, &b, 1.2, cx);
                if name == "alone" && lean != 0.0 {
                    let kind = made.unwrap_err().kind();
                    assert_eq!(kind, ErrorKind::Unsupported, "{lean}");
                    continue;
                }
                let made = made.unwrap();
                let got = clean(&made.body, name, cx);
                let over = got - want;
                assert!(over.abs() < 1e-6, "{lean} {name}: {over}");
            }
        }
    });
}

/// Beside a straight notch: a window in the bevel over it, which goes whole with the end as a pocket in any
/// face that is not the end does, and a notch whose leaning roof comes out over the bevel's far edge.
#[test]
fn a_window_and_a_notch_out_at_the_top_go_with_the_straight_one() {
    with(Proofs::Prove, |cx| {
        let whole = |bevel, cx: &mut Cx<'_>| {
            Part {
                notch: [None, None],
                ..part(bevel)
            }
            .build(cx)
        };
        let under = whole([3.0, 3.0], cx);
        let under = less(&under, &block([7.7, -2.0, 5.0], [9.0, 3.0, 3.0], cx), cx);
        let window = less(&under, &block([6.3, -2.0, 8.7], [9.0, 3.0, 0.9], cx), cx);
        let roof = beyond(Point3::new(7.0, 0.0, 9.6), Vec3::new(-0.3, 0.0, 1.0), cx);
        let rising = less(&block([7.0, -8.0, 5.0], [9.0, 3.0, 9.0], cx), &roof, cx);
        let out = less(&whole([1.0, 1.0], cx), &rising, cx);
        let out = less(&out, &block([8.5, 4.0, 7.0], [9.0, 4.0, 2.5], cx), cx);
        for (name, b, depth, posts) in [
            ("window", &window, 4.5, 9.0 * 2.2),
            ("out at the top", &out, 2.0, 10.0 * 0.5),
        ] {
            let gone = beyond(Point3::new(HALF - depth, 0.0, 0.0), Vec3::X, cx);
            let want = clean(&less(b, &gone, cx), "cut", cx) + posts;
            for way in [Way::Offset, Way::Replace] {
                let made = moved(way, b, depth, cx).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                let over = clean(&made.body, name, cx) - want;
                assert!(over.abs() < 1e-6, "{name} {way:?}: {over}");
            }
        }
    });
}

/// Whether a support is parallel to the end all over is read on the body's box, and that is paid for: at least by
/// each use, edge and vertex.
#[test]
fn a_support_pays_for_the_box_it_is_judged_on() {
    let b = with(Proofs::Prove, |cx| part([1.0, 1.0]).build(cx));
    let work = |way| {
        with(Proofs::Prove, |cx| {
            moved(way, &b, 0.75, cx).unwrap().report.work
        })
    };
    let uses: usize = b.faces().map(|f| f.uses().count()).sum();
    let least = uses + b.edges().len() + b.vertices().len();
    let (replace, direct) = (work(Way::Replace), work(Way::Direct));
    // the move alone looks for rounds in an S beside the end: the pick, and each use of it twice (#3771); and for
    // a short wall on nets there: the pick and each use once more (#3892)
    let look = 2 + 3 * b.face(end(&b)).unwrap().uses().count();
    // The rest both do with the end as the filled bevel leaves it, of 8 edges. The move alone reads what closes on the
    // way (row PF3485): each edge for a net beside it, the pick and its place among the moved, the pick and its edges
    // again, the 64 edges of the faces beside it, and 48 of the faces across those.
    let edges = 8;
    let closes = edges + 2 + (1 + edges) + 64 + 48;
    // It reads the walls for one passed whole (row PF11257): the pick and its edges, and each wall up to its first
    // edge that is not.
    let passed = (1 + edges) + edges;
    // And it looks round the rim for a shelf to sweep over.
    let shelf = 16;
    // The support alone is asked whether it passes the far end of an edge: the pick, and at each corner the three
    // edges with their two faces each.
    let ends = 1 + edges * (1 + 3 * (1 + 2));
    // What is left between the two is the box.
    let in_box = replace + look as u64 + closes + passed + shelf - ends - direct;
    assert_eq!(in_box, 164, "{replace} {direct} {look}");
    assert!(in_box >= least as u64, "{least}");
}

/// All that lies under the plane `z = p[0] x + p[1] y + p[2]`, as a big block.
fn under(p: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let down = Vec3::new(p[0], p[1], -1.0);
    let at = Frame::new(Point3::new(0.0, 0.0, p[2]), down, Vec3::X).unwrap();
    let corner = at.origin() - (at.x().as_vec() + at.y().as_vec()) * 150.0;
    let at = Frame::new(corner, down, Vec3::X).unwrap();
    let size = [mm(300.0), mm(300.0), mm(150.0)];
    scx_make::block(&at, size, cx).unwrap().body
}

/// A column under a roof of four slanting planes, two of which meet in a valley: no notch is cut into it,
/// however the planes lean. Taken for bevels they lost bodies that the plain route has right.
#[test]
fn the_planes_of_a_roof_are_no_bevels() {
    with(Proofs::Prove, |cx| {
        let mut seed = 7_u32;
        let mut next = || {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            f64::from((seed >> 16) % 221) / 100.0 - 1.1
        };
        let mut asked = 0;
        for roof in 0..40 {
            let p: [[f64; 3]; 4] = core::array::from_fn(|_| [next(), next(), next()]);
            let all = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
            let [a, b, c, d] = p.map(|p| under(p, cx));
            let valley = all(&a, &b, BooleanOp::Union, cx);
            let mut column = block([-10.0, -10.0, -40.0], [20.0, 20.0, 90.0], cx);
            for h in [valley, c, d] {
                column = all(&column, &h, BooleanOp::Intersect, cx);
            }
            for p in p {
                let n = Vec3::new(-p[0], -p[1], 1.0);
                for f in facing(&column, n / n.length()) {
                    for depth in [0.1, 0.4, 1.0, 2.5] {
                        let found = scx_local::without_notched_bevels(
                            &column,
                            &[(f, -depth)],
                            false,
                            |_, _| Ok(true),
                            cx,
                        );
                        let none = matches!(found, Ok(scx_local::Notched::No));
                        assert!(none, "roof {roof}, {p:?} in by {depth}: {found:?}");
                        asked += 1;
                    }
                }
            }
        }
        assert!(asked > 400, "{asked}");
    });
}

/// The tool of [`NOTCH`] down to `floor`, cut out of a large block by planes that are held from 50 away: the same
/// walls, rounded in another way.
fn from_afar(floor: f64, cx: &mut Cx<'_>) -> Brep {
    let mut tool = block([-60.0; 3], [120.0; 3], cx);
    for (on, n) in [
        (Point3::new(floor, 0.0, 0.0), -Vec3::X),
        (Point3::new(0.0, NOTCH.y[0], 0.0), -Vec3::Y),
        (Point3::new(0.0, NOTCH.y[1], 0.0), Vec3::Y),
        (Point3::new(0.0, 0.0, NOTCH.z[0]), -Vec3::Z),
        (Point3::new(0.0, 0.0, NOTCH.z[1]), Vec3::Z),
    ] {
        tool = less(&tool, &beyond(on, n, cx), cx);
    }
    tool
}

/// The end and the top moved in together, the top level with the bottom of the notch or a hair to either side of
/// it, the end short of the notch's back wall and past it. Past the bottom nothing of the bevel or the notch is
/// left, and the body is the box between the new faces. The box goes as deep as it was asked to,
/// at exactly the resolution on both sides as well. A notch or a post left exactly that high is
/// refused (PF10945).
#[test]
fn a_top_moved_in_to_the_notchs_bottom_goes_as_far_as_it_was_asked() {
    let past: [f64; 13] = [
        -1e-3,
        -1.2e-5,
        -1.01e-5,
        -1.000_000_1e-5,
        -1e-5,
        -0.999_999_9e-5,
        0.0,
        0.999_999_9e-5,
        1e-5,
        1.000_000_1e-5,
        1.01e-5,
        1.2e-5,
        1e-3,
    ];
    let mut off = Vec::new();
    let bodies = [5.5, 8.5]
        .into_iter()
        .flat_map(|f| [2.8, 3.0, 3.2].map(|b| [(f, b, false), (f, b, true)]));
    for (floor, back, far) in bodies.flatten() {
        let p = Part {
            notch: [Some(Notch { floor, ..NOTCH }), None],
            ..part([back, 1.0])
        };
        with(Proofs::Prove, |cx| {
            let b = if far {
                let bare = Part {
                    notch: [None, None],
                    ..p
                };
                less(&bare.build(cx), &from_afar(floor, cx), cx)
            } else {
                p.build(cx)
            };
            let up = facing(&b, Vec3::Z);
            let high = |f: &&FaceId| b.face(**f).unwrap().outward_flat().unwrap().0.z > 9.0;
            let top = *up.iter().find(high).unwrap();
            for past in past {
                let (depth, side) = (3.0 + past, 17.0 - past);
                // Over the bottom of the notch, 5 wide: open from its back wall to the end, or the post
                // on the back wall.
                let layer = 5.0 * (floor + 3.0 + past - HALF) * (-past).max(0.0);
                let want = 20.0 * side * side + layer;
                // Up to the resolution the layer over the notch may go, and no more.
                let exact = past == -1e-5;
                let hair = if past.abs() < 1e-5 { layer.abs() } else { 0.0 };
                let refused = exact;
                for way in [Way::Offset, Way::Replace, Way::Plain] {
                    let mut picks = [(end(&b), -depth), (top, -depth)];
                    for _ in 0..2 {
                        picks.reverse();
                        let of =
                            format!("{way:?}, wall {floor}, {back} back, {past:e} past, far {far}");
                        match together(way, &b, &picks, cx) {
                            Err(e) if refused && passes_end(&e) => {}
                            Ok(_) if refused => off.push(format!("{of}: built")),
                            Ok(made) => {
                                let got = clean(&made.body, &of, cx) - want;
                                if got.abs() > 1e-7 + hair {
                                    off.push(format!("{of}: {got:.2e} off"));
                                }
                            }
                            Err(e) => off.push(format!("{of}: {:?}", e.kind())),
                        }
                    }
                }
            }
        });
    }
    assert!(off.is_empty(), "{} off: {off:#?}", off.len());
}

/// `b` moved by `by`.
fn shifted(b: &Brep, by: Vec3) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&Affine::translation(by), &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The same far from the origin: how high the layer over the notch's bottom is does not hang on where the body
/// stands. From a hundredth over the resolution on a notch keeps its depth and a post its height, exactly
/// the resolution is refused, and below the bottom the top goes where it was asked to. What is stored
/// at 2^24 is 4e-9 apart: the heights are read there, the volumes about the origin again.
#[test]
fn a_layer_over_the_notch_is_as_high_wherever_the_body_stands() {
    let mut off = Vec::new();
    for (floor, up) in [5.5, 8.5]
        .into_iter()
        .flat_map(|f| [0, 20, 24].map(|n| (f, if n == 0 { 0.0 } else { f64::from(1 << n) })))
    {
        let p = Part {
            notch: [Some(Notch { floor, ..NOTCH }), None],
            ..part([3.0, 1.0])
        };
        with(Proofs::Prove, |cx| {
            let b = shifted(&p.build(cx), Vec3::Z * up);
            let high = |f: &FaceId| b.face(*f).unwrap().outward_flat().unwrap().0.z - up > 9.0;
            let top = facing(&b, Vec3::Z).into_iter().find(high).unwrap();
            for zones in [
                -1.1, -1.05, -1.01, -1.0, -0.99, 0.0, 0.99, 1.0, 1.01, 1.05, 1.08, 1.1, 2.0,
            ] {
                let h = zones * 1e-5;
                let side = 17.0 + h;
                let layer = 5.0 * (floor - 7.0 - h) * h.max(0.0);
                let want = 20.0 * side * side + layer;
                let hair = if zones == 0.99 { layer.abs() } else { 0.0 };
                for way in [Way::Offset, Way::Replace, Way::Plain] {
                    let mut picks = [(end(&b), h - 3.0), (top, h - 3.0)];
                    for _ in 0..2 {
                        picks.reverse();
                        let of = format!("{way:?}, wall {floor}, up {up:e}, {zones} zones");
                        match together(way, &b, &picks, cx) {
                            Err(e) if zones == 1.0 && passes_end(&e) => {}
                            Ok(_) if zones == 1.0 => off.push(format!("{of}: built")),
                            Ok(made) => {
                                let back = shifted(&made.body, Vec3::Z * -up);
                                let got = clean(&back, &of, cx) - want;
                                if got.abs() > 2e-6 + hair {
                                    off.push(format!("{of}: {got:.2e} off"));
                                }
                                let to = made
                                    .body
                                    .vertices()
                                    .map(|v| v.point().z - up)
                                    .fold(f64::NEG_INFINITY, f64::max);
                                if (to - (7.0 + h)).abs() > 2e-8 {
                                    off.push(format!("{of}: top {:.3e} off", to - 7.0 - h));
                                }
                            }
                            Err(e) => off.push(format!("{of}: {:?}", e.kind())),
                        }
                    }
                }
            }
        });
    }
    assert!(off.is_empty(), "{} off: {off:#?}", off.len());
}
