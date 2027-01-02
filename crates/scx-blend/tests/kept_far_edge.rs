// Written for solidcorex. Apache-2.0.
//! A lone blend wider than a flat or round side beside its edge ends at that side's far edge, by
//! default (row `PF7858`, the owner's D134 to D136; the pin's #35133): rounds and chamfers on a straight
//! low step, a low boss and a shallow counterbore, whose far edge is a foot. On a plate and a
//! disc, whose far edge is an outer one, rounds do and chamfers roll past. A typed angle is kept instead, the blend rolled past the
//! edge and said so. Volumes are closed forms or integrals of them, never a kernel's answer.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, EndStyle, InsertError, RollWhy, Size, WallFoot,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, cut, cylinder, edge_at, extrude_in, extrude_xy, frame, line, mm, polygon, union,
    vol, with_cx,
};

/// Every case of a test, printed; those that went wrong said together at its end.
#[derive(Default)]
struct Cases(Vec<String>);

impl Cases {
    fn say(&mut self, what: &str, said: Result<String, String>) {
        match said {
            Ok(s) => println!("ok    {what}: {s}"),
            Err(s) => {
                println!("WRONG {what}: {s}");
                self.0.push(format!("{what}: {s}"));
            }
        }
    }

    /// `r` built, sound, `took` less than `b` to 1e-7, warned of `why` alone.
    fn took(
        &mut self,
        what: &str,
        b: &Brep,
        r: Result<(Brep, Vec<NotHonoured>), InsertError>,
        took: f64,
        why: &[NotHonoured],
    ) {
        let said = match r {
            Err(e) => Err(format!("refused: {e:.260}")),
            Ok((o, warned)) => {
                let got = vol(b) - vol(&o);
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                if !(report.is_clean() && report.class == Class::Solid) {
                    Err(format!("took {got}, not sound: {report:.300?}"))
                } else if (got - took).abs() > 1e-7 {
                    Err(format!("took {got}, not {took}"))
                } else if warned != why {
                    Err(format!("took {got}, warned {warned:?}, not {why:?}"))
                } else {
                    Ok(format!("took {got}"))
                }
            }
        };
        self.say(what, said);
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// Far edges kept, asked for by name.
fn keeping() -> BlendOptions {
    BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    }
}

fn blended(
    b: &Brep,
    e: EdgeId,
    size: Size,
    options: &BlendOptions,
) -> Result<(Brep, Vec<NotHonoured>), InsertError> {
    let (body, said) = blended_naming(b, e, size, options)?;
    Ok((body, said.into_iter().map(|(_, why)| why).collect()))
}

/// [`blended`], with what each warning is on.
fn blended_naming(
    b: &Brep,
    e: EdgeId,
    size: Size,
    options: &BlendOptions,
) -> Result<(Brep, Vec<(Entity, NotHonoured)>), InsertError> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    with_cx(|cx| blend_with(b, &[ask], options, cx)).map(|d| {
        let warned = d
            .done
            .report
            .warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
                _ => None,
            })
            .collect();
        (d.done.body, warned)
    })
}

fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let step = (b - a) / f64::from(n);
    let odd = |i: i32| if i % 2 == 0 { 2.0 } else { 4.0 };
    let inner: f64 = (1..n).map(|i| odd(i) * f(a + step * f64::from(i))).sum();
    (f(a) + inner + f(b)) * step / 3.0
}

/// `f` over a short stretch where it is smooth, by eight panels of Gauss's three points.
fn gauss([a, b]: [f64; 2], f: &dyn Fn(f64) -> f64) -> f64 {
    let half = (b - a) / 16.0;
    let at = 0.6_f64.sqrt() * half;
    (0..8)
        .map(|k| {
            let mid = a + (2.0 * f64::from(k) + 1.0) * half;
            half * (5.0 * f(mid - at) + 8.0 * f(mid) + 5.0 * f(mid + at)) / 9.0
        })
        .sum()
}

/// A side beside a blended edge: `h` from the edge to its far one.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Shape {
    /// The top edge of a step `h` high on a slab, 20 long.
    Step,
    /// The top rim of a boss 5 in radius, `h` high on a slab.
    Boss,
    /// The rim of a counterbore 5 in radius, `h` deep.
    Bore,
    /// The top edge of a plate `h` thick, 20 long.
    Plate,
    /// The top rim of a disc 5 in radius, `h` thick.
    Disc,
}

const SHAPES: [Shape; 5] = [
    Shape::Step,
    Shape::Boss,
    Shape::Bore,
    Shape::Plate,
    Shape::Disc,
];

impl Shape {
    /// Whether the side's far edge is a foot.
    fn foot(self) -> bool {
        !matches!(self, Self::Plate | Self::Disc)
    }

    /// What a round of `r` takes whose ball touches the top `reach` in and passes through the
    /// far edge: over the ball's angle, smooth to both ends.
    fn takes_round(self, r: f64, reach: f64) -> f64 {
        let part = |around: &dyn Fn(f64) -> f64| {
            integral(0.0, fmath::asin(reach / r), |t| {
                let (s, c) = (fmath::sin(t), fmath::cos(t));
                r * (1.0 - c) * around(reach - r * s) * r * c
            })
        };
        match self {
            Self::Step | Self::Plate => part(&|_| 20.0),
            Self::Boss | Self::Disc => part(&|u| 2.0 * PI * (5.0 - u)),
            Self::Bore => part(&|u| 2.0 * PI * (5.0 + u)),
        }
    }

    /// The body, the points on the blended edge and on the far one, and a point of the top.
    fn body(self, h: f64) -> (Brep, [f64; 3], [f64; 3]) {
        let slab = || block([-10.0, -10.0, -10.0], [20.0, 20.0, 10.0]);
        let up = [0.0, 0.0, 1.0];
        match self {
            Self::Step => (
                union(&slab(), &block([0.0, -10.0, 0.0], [10.0, 20.0, h])),
                [0.0, 0.0, h],
                [0.0, 0.0, 0.0],
            ),
            Self::Boss => (
                union(&slab(), &cylinder([0.0; 3], up, 5.0, h)),
                [0.0, 5.0, h],
                [0.0, 5.0, 0.0],
            ),
            Self::Bore => (
                cut(&slab(), &cylinder([0.0, 0.0, -h], up, 5.0, h + 1.0)),
                [0.0, 5.0, 0.0],
                [0.0, 5.0, -h],
            ),
            Self::Plate => (
                block([0.0, -10.0, 0.0], [10.0, 20.0, h]),
                [0.0, 0.0, h],
                [0.0, 0.0, 0.0],
            ),
            Self::Disc => (
                cylinder([0.0; 3], up, 5.0, h),
                [0.0, 5.0, h],
                [0.0, 5.0, 0.0],
            ),
        }
    }

    /// What is taken where the section is `depth(u)` deep at `u` from the edge, up to `reach`.
    fn takes(self, reach: f64, depth: impl Fn(f64) -> f64) -> f64 {
        // u = reach (1 - s^2): a round is steep where it leaves the top
        let over = |f: &dyn Fn(f64) -> f64| {
            integral(0.0, 1.0, |s| {
                let u = reach * (1.0 - s * s);
                depth(u) * f(u) * 2.0 * reach * s
            })
        };
        match self {
            Self::Step | Self::Plate => over(&|_| 20.0),
            Self::Boss | Self::Disc => over(&|u| 2.0 * PI * (5.0 - u)),
            Self::Bore => over(&|u| 2.0 * PI * (5.0 + u)),
        }
    }

    /// What a chamfer `d` in on the top takes, `slope` deep for each mm toward the edge, cut off
    /// at the depth `h`: the two pieces apart, since a corner stands between them.
    fn takes_past(self, d: f64, slope: f64, h: f64) -> f64 {
        let flat = (d - h / slope).max(0.0);
        let around = |u: f64| match self {
            Self::Step | Self::Plate => 20.0,
            Self::Boss | Self::Disc => 2.0 * PI * (5.0 - u),
            Self::Bore => 2.0 * PI * (5.0 + u),
        };
        integral(0.0, flat, |u| h * around(u)) + integral(flat, d, |u| slope * (d - u) * around(u))
    }

    /// The side beside the edge, which its blend passes.
    fn side(b: &Brep, [at, far]: [[f64; 3]; 2]) -> FaceId {
        let on = |p| -> Vec<FaceId> {
            let e = b.edge(edge_at(b, p)).unwrap();
            e.fins().map(|f| f.face).collect()
        };
        let far = on(far);
        on(at).into_iter().find(|f| far.contains(f)).unwrap()
    }
}

/// A round of `r` keeps the far edge: its ball touches the top at `sqrt(r^2 - (r - h)^2)`. A chamfer
/// of `d` runs from `d` in on the top to a foot, and rolls past an outer far edge, which is said.
#[test]
fn a_blend_wider_than_its_side_ends_at_the_far_edge() {
    let mut cases = Cases::default();
    let keep = keeping();
    for shape in SHAPES {
        for (h, size) in [
            (0.2, 1.0),
            (0.5, 2.0),
            (0.2, 0.202),
            (1.0, 1.01),
            (2.0, 2.5),
        ] {
            let (b, at, far) = shape.body(h);
            let (e, far) = (edge_at(&b, at), edge_at(&b, far));
            let reach = (size * size - (size - h) * (size - h)).sqrt();
            let ball = shape.takes_round(size, reach);
            let what = format!("{shape:?} {h} round {size}");
            // (a hair wider than an outer edge's side it is trimmed there: `keeps_far_edge`)
            if shape.foot() || size - h > 0.005 {
                let made = blended(&b, e, Size::Radius(mm(size)), &keep);
                cases.took(&what, &b, made, ball, &[]);
            }
            let (chord, said) = if shape.foot() {
                (
                    shape.takes(size, |u| h * (1.0 - u / size)),
                    vec![NotHonoured::DistanceStopsAtEdge { edge: far }],
                )
            } else {
                (
                    shape.takes_past(size, 1.0, h),
                    vec![NotHonoured::EdgeRolledPast],
                )
            };
            let made = blended(&b, e, Size::Chamfer(Chamfer::Equal(mm(size))), &keep);
            let what = format!("{shape:?} {h} chamfer {size}");
            cases.took(&what, &b, made, chord, &said);
        }
    }
    cases.done();
}

/// Two typed distances: the one along the top is kept, the other stops at the far edge. One that fits
/// its side is as asked, whatever the other. Past an outer far edge both are kept, rolled past.
#[test]
fn of_two_distances_only_the_one_past_its_side_stops() {
    let mut cases = Cases::default();
    let keep = keeping();
    for shape in SHAPES {
        let h = 0.5;
        let (b, at, far) = shape.body(h);
        let side = Shape::side(&b, [at, far]);
        let (e, far) = (edge_at(&b, at), edge_at(&b, far));
        for (top, down) in [(1.0, 2.0), (2.0, 1.0), (1.5, 0.3)] {
            let size = Size::Chamfer(Chamfer::Distances {
                first: mm(down),
                second: mm(top),
                along: side,
            });
            let deep = h.min(down);
            let want = if shape.foot() {
                shape.takes(top, |u| deep * (1.0 - u / top))
            } else {
                shape.takes_past(top, down / top, h)
            };
            let said: &[NotHonoured] = match (down > h, shape.foot()) {
                (true, true) => &[NotHonoured::DistanceStopsAtEdge { edge: far }],
                (true, false) => &[NotHonoured::EdgeRolledPast],
                _ => &[],
            };
            let what = format!("{shape:?} {top} along the top, {down} down the side");
            cases.took(&what, &b, blended(&b, e, size, &keep), want, said);
        }
    }
    cases.done();
}

/// A typed angle never changes: the chamfer rolls past the far edge at it and says so, or is refused
/// naming the distance that ends at that edge, which builds.
#[test]
fn a_typed_angle_is_kept_past_the_far_edge() {
    let mut cases = Cases::default();
    let keep = keeping();
    for shape in SHAPES {
        for angle in [PI / 4.0, PI / 6.0] {
            let (h, d) = (0.2, 1.0);
            let slope = fmath::sin(angle) / fmath::cos(angle);
            let (b, at, far) = shape.body(h);
            let side = Shape::side(&b, [at, far]);
            let e = edge_at(&b, at);
            let top = b
                .edge(e)
                .unwrap()
                .fins()
                .map(|f| f.face)
                .find(|f| *f != side);
            let size = |d: f64| {
                Size::Chamfer(Chamfer::DistanceAngle {
                    distance: mm(d),
                    angle,
                    along: top.unwrap(),
                })
            };
            let what = format!("{shape:?} {d} at {angle:.4}");
            match blended(&b, e, size(d), &keep) {
                Err(InsertError::TooLarge { edge, fits, .. }) => {
                    let right = edge == e && (fits - h / slope).abs() <= 1e-9;
                    cases.say(
                        &what,
                        if right {
                            Ok(format!("refused, {fits} fits"))
                        } else {
                            Err(format!("refused naming {fits}, not {}", h / slope))
                        },
                    );
                    let want = shape.takes(fits, |u| slope * (fits - u));
                    let what = format!("{what}: the {fits} named");
                    cases.took(&what, &b, blended(&b, e, size(fits), &keep), want, &[]);
                }
                made => {
                    let want = shape.takes_past(d, slope, h);
                    cases.took(&what, &b, made, want, &[NotHonoured::EdgeRolledPast]);
                }
            }
        }
    }
    cases.done();
}

/// Asked to roll past, a step's blends do, with nothing to say; asked to cut under a wall's foot, a
/// chamfer takes its whole triangle, the far edge kept by neither.
#[test]
fn a_step_s_blend_rolls_past_or_cuts_under_where_asked() {
    let mut cases = Cases::default();
    let (b, at, _) = Shape::Step.body(0.2);
    let e = edge_at(&b, at);
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let equal = || Size::Chamfer(Chamfer::Equal(mm(1.0)));
    cases.took("rolled past", &b, blended(&b, e, equal(), &past), 3.6, &[]);
    let under = BlendOptions {
        wall_foot: WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    cases.took("cut under", &b, blended(&b, e, equal(), &under), 10.0, &[]);
    cases.done();
}

/// A tread 20 long, 3 wide in front of a wall: `wall` gives the points of the wall's solid over
/// `y` in `from..to`, in `(x, z)`, on a block whose front face is `x = 0`, its top `z = 0`.
fn tread(walls: &[(&[[f64; 2]], f64, f64)]) -> Brep {
    let mut b = block([0.0, 0.0, -10.0], [12.0, 20.0, 10.0]);
    for (ring, from, to) in walls {
        // the frame's (x, y) are the part's (x, z), its z the part's -y
        let f = frame([0.0, *to, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        b = union(
            &b,
            &extrude_in(&f, polygon(ring), Vec::new(), 0.0, to - from),
        );
    }
    b
}

const UPRIGHT: [[f64; 2]; 4] = [[3.0, 0.0], [12.0, 0.0], [12.0, 6.0], [3.0, 6.0]];
/// A wall on the same foot, leaning back.
const LEANING: [[f64; 2]; 4] = [[3.0, 0.0], [12.0, 0.0], [12.0, 6.0], [6.0, 6.0]];
/// The upright wall, far higher.
const HIGH: [[f64; 2]; 4] = [[3.0, 0.0], [12.0, 0.0], [12.0, 40.0], [3.0, 40.0]];

/// The foot of a wall in front of which the tread is narrower than the blend is kept, whatever the
/// wall's height, and also where the wall's front is two faces on one foot: a chamfer of 5 takes
/// `20 * 3 * 5 / 2`. A foot along half the edge is no edge to fit the blend to: there the chamfer
/// keeps its 45 degrees and stops at the wall, `3 * 5 - 3^2 / 2` a mm, and beyond the wall it takes its
/// whole `5^2 / 2`.
#[test]
fn a_chamfer_keeps_a_foot_only_where_it_runs_along_the_whole_edge() {
    let mut cases = Cases::default();
    let keep = keeping();
    let equal = || Size::Chamfer(Chamfer::Equal(mm(5.0)));
    for (what, walls) in [
        ("upright", vec![(&UPRIGHT[..], 0.0, 20.0)]),
        ("40 high", vec![(&HIGH[..], 0.0, 20.0)]),
        ("leaning back", vec![(&LEANING[..], 0.0, 20.0)]),
        (
            "two fronts on one foot",
            vec![(&UPRIGHT[..], 0.0, 10.0), (&LEANING[..], 10.0, 20.0)],
        ),
    ] {
        let b = tread(&walls);
        let e = edge_at(&b, [0.0, 5.0, 0.0]);
        let made = blended(&b, e, equal(), &keep);
        let far = made.as_ref().ok().and_then(|(_, said)| match said[..] {
            [NotHonoured::DistanceStopsAtEdge { edge }] => Some(edge),
            _ => None,
        });
        let feet = [[3.0, 5.0, 0.0], [3.0, 15.0, 0.0]].map(|p| edge_at(&b, p));
        if far.is_none_or(|f| !feet.contains(&f)) {
            cases.say(what, Err(format!("names {far:?}, not a foot of {feet:?}")));
        }
        let said: Vec<_> = far
            .map(|edge| NotHonoured::DistanceStopsAtEdge { edge })
            .into_iter()
            .collect();
        cases.took(what, &b, made, 150.0, &said);
        let past = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            ..BlendOptions::default()
        };
        if what != "leaning back" && what != "two fronts on one foot" {
            let what = format!("{what}, rolled past");
            cases.took(&what, &b, blended(&b, e, equal(), &past), 210.0, &[]);
        }
    }
    let half = tread(&[(&UPRIGHT[..], 0.0, 10.0)]);
    let e = edge_at(&half, [0.0, 5.0, 0.0]);
    let made = blended(&half, e, equal(), &keep);
    cases.took("half a wall", &half, made, 105.0 + 125.0, &[]);
    cases.done();
}

/// A tread that widens along the edge, 3 to 4 wide: no one section ends at its foot all along, so
/// the chamfer keeps its 45 degrees, stops at the wall, and says it rolled past the foot. Of
/// 3.5, wider than the tread on half its run, `(3.5 - w)^2 / 2` is left under the wall; of 5
/// all along; of 2.5 the tread has room, and nothing is said.
#[test]
fn a_chamfer_on_a_tread_that_widens_rolls_past_its_foot_and_says_so() {
    let mut cases = Cases::default();
    let slant = [[3.0, 0.0], [12.0, 0.0], [12.0, 20.0], [4.0, 20.0]];
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let b = union(
        &block([0.0, 0.0, -10.0], [12.0, 20.0, 10.0]),
        &extrude_in(&up, polygon(&slant), Vec::new(), 0.0, 6.0),
    );
    let e = edge_at(&b, [0.0, 10.0, 0.0]);
    let past = [NotHonoured::EdgeRolledPast];
    let cube = |x: f64| x * x * x;
    for (d, left, said) in [
        (2.5, 0.0, &[][..]),
        (3.5, 20.0 * cube(0.5) / 6.0, &past[..]),
        (5.0, 20.0 * (cube(2.0) - cube(1.0)) / 6.0, &past[..]),
    ] {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let made = blended(&b, e, size, &keeping());
        cases.took(&format!("{d}"), &b, made, 20.0 * d * d / 2.0 - left, said);
    }
    cases.done();
}

/// Beside another picked edge a foot is kept as alone where the two share no corner, whether they
/// are one ask or two. Where they do, the kept chamfer would need a corner of its own there: both
/// roll past as before, and the body says so.
#[test]
fn a_foot_is_kept_beside_another_pick_that_shares_no_corner() {
    let mut cases = Cases::default();
    let b = tread(&[(&UPRIGHT[..], 0.0, 20.0)]);
    let front = edge_at(&b, [0.0, 5.0, 0.0]);
    let back = edge_at(&b, [12.0, 5.0, 6.0]);
    let foot = edge_at(&b, [3.0, 5.0, 0.0]);
    let size = |d: f64| Size::Chamfer(Chamfer::Equal(mm(d)));
    let ask = |edges: &[EdgeId], d: f64| BlendAsk {
        edges: edges.to_vec(),
        size: size(d),
        section: Section::Chord,
    };
    let blend = |asks: &[BlendAsk]| -> Result<(Brep, Vec<NotHonoured>), InsertError> {
        let done = with_cx(|cx| blend_with(&b, asks, &keeping(), cx))?;
        let said = done
            .done
            .report
            .warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::PickNotHonoured { why } => Some(why),
                _ => None,
            });
        let said = said.collect();
        Ok((done.done.body, said))
    };
    let kept = [NotHonoured::DistanceStopsAtEdge { edge: foot }];
    // the far edge's own chamfer takes 20 d^2 / 2
    for (what, asks, takes) in [
        ("one ask", vec![ask(&[front, back], 5.0)], 150.0 + 250.0),
        (
            "one ask turned round",
            vec![ask(&[back, front], 5.0)],
            150.0 + 250.0,
        ),
        (
            "two asks",
            vec![ask(&[back], 1.0), ask(&[front], 5.0)],
            150.0 + 10.0,
        ),
    ] {
        cases.took(what, &b, blend(&asks), takes, &kept);
    }
    // the front's upright end edge, from the slab's bottom to the tread
    let end = edge_at(&b, [0.0, 0.0, -5.0]);
    match blend(&[ask(&[front, end], 4.0)]) {
        Ok((_, said)) => {
            let right = said == [NotHonoured::EdgeRolledPast];
            cases.say(
                "at a corner",
                if right {
                    Ok("said".into())
                } else {
                    Err(format!("{said:?}"))
                },
            );
        }
        Err(e) => println!("at a corner: refused {e:.200}"),
    }
    cases.done();
}

/// `SolidCraft`'s step, 1 high and 20 wide on a block 60 x 60 x 19: a chamfer of 5 on its top edge.
/// Each setting has its own answer. Keeping the foot is the default and says where the
/// distance stops; the others do what they are asked, and say nothing.
#[test]
fn a_wide_chamfer_on_a_low_step_answers_each_setting() {
    let mut cases = Cases::default();
    let b = union(
        &block([0.0; 3], [60.0, 60.0, 19.0]),
        &block([0.0, 20.0, 19.0], [60.0, 20.0, 1.0]),
    );
    let e = edge_at(&b, [25.0, 40.0, 20.0]);
    let foot = edge_at(&b, [25.0, 40.0, 19.0]);
    let kept = [NotHonoured::DistanceStopsAtEdge { edge: foot }];
    let with = |edge_overflow, wall_foot| BlendOptions {
        edge_overflow,
        wall_foot,
        ..BlendOptions::default()
    };
    for (what, options, takes, said) in [
        // 60 long: a triangle 5 by 1; the whole one less its tip under the floor; the whole one
        ("default", BlendOptions::default(), 150.0, &kept[..]),
        (
            "keep edges",
            with(EdgeOverflow::KeepEdges, WallFoot::Stop),
            150.0,
            &kept[..],
        ),
        (
            "roll past",
            with(EdgeOverflow::RollPast, WallFoot::Stop),
            270.0,
            &[],
        ),
        (
            "roll past, cut under",
            with(EdgeOverflow::RollPast, WallFoot::CutUnder),
            750.0,
            &[],
        ),
        (
            "keep edges, cut under",
            with(EdgeOverflow::KeepEdges, WallFoot::CutUnder),
            750.0,
            &[],
        ),
    ] {
        let size = Size::Chamfer(Chamfer::Equal(mm(5.0)));
        cases.took(what, &b, blended(&b, e, size, &options), takes, said);
    }
    cases.done();
}

/// A boss of radius 7 whose axis stands 0.5 beside its disc's of 10: its foot, all of it in the band
/// of a round of 4 on the disc's rim, is at another distance at each place, so no one ball
/// keeps it. The round stops on the boss (t2's volume left, `wall_foot`), and says so.
#[test]
fn a_foot_beside_the_rim_s_axis_is_rolled_past_and_said() {
    let mut cases = Cases::default();
    let up = [0.0, 0.0, 1.0];
    let b = union(
        &cylinder([0.0; 3], up, 10.0, 5.0),
        &cylinder([0.5, 0.0, 5.0], up, 7.0, 5.0),
    );
    let e = edge_at(&b, [0.0, 10.0, 5.0]);
    let takes = 745.0 * PI - 2_146.519_027_211;
    let made = blended(&b, e, Size::Radius(mm(4.0)), &keeping());
    let said = [NotHonoured::EdgeRolledPast];
    cases.took("beside the axis", &b, made, takes, &said);
    cases.done();
}

/// The warnings of `why` a pick is not honoured, with the edge picked, and how many records of a
/// second try.
fn said(d: &scx_blend::Blended) -> (Vec<(Entity, NotHonoured)>, usize) {
    let warnings = &d.done.report.warnings;
    let picks = warnings.iter().filter_map(|w| match w.kind {
        WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
        _ => None,
    });
    let retry = Owed::ScxRetry;
    let again = |w: &&scx_brep::op::Warning| matches!(w.kind, WarningKind::Sampled { owed } if owed == retry);
    (picks.collect(), warnings.iter().filter(again).count())
}

/// An end edge whose chamfer would run out over a kept foot: read before anything is cut, so the
/// request is built whole, its feet rolled past and said so, in both modes, and no second try is owed.
/// On a wall 6 high that leans back over the tread in front, 3 to 6 from its edge,
/// with a step 3 wide low behind, 20 long:
/// - a round of 6 in front takes, at each depth `t`, up to the ball or the wall's plane, `3 - t / 2`;
/// - a chamfer of 5 behind takes `3 * 5 - 3^2 / 2` a mm;
/// - a chamfer of 6.5 on the wall's top end edge takes `6.5 - t` over `6 + t / 2`, and 9 under it: it
///   comes down past the front's foot.
#[test]
fn a_foot_another_pick_would_run_over_is_rolled_past_from_the_start() {
    let leaning = [[3.0, 0.0], [12.0, 0.0], [12.0, 6.0], [6.0, 6.0]];
    let f = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = union(
        &union(
            &block([0.0, 0.0, -10.0], [12.0, 20.0, 10.0]),
            &block([0.0, 0.0, -20.0], [15.0, 20.0, 10.0]),
        ),
        &extrude_in(&f, polygon(&leaning), Vec::new(), 0.0, 20.0),
    );
    let (front, back) = (
        edge_at(&b, [0.0, 5.0, 0.0]),
        edge_at(&b, [15.0, 5.0, -10.0]),
    );
    let chamfer = |e: EdgeId, d: f64| BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let asks = [
        chamfer(back, 5.0),
        BlendAsk {
            edges: vec![front],
            size: Size::Radius(mm(6.0)),
            section: Section::Circle,
        },
        chamfer(edge_at(&b, [8.0, 0.0, 6.0]), 6.5),
    ];
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    // the ball stands before the wall's plane from the depth `d` where the two meet
    let ball = |t: f64| 6.0 - (12.0 * t - t * t).max(0.0).sqrt();
    let meet = {
        // `6 - sqrt(12 t - t^2) = 3 - t / 2`: `1.25 t^2 - 9 t + 9 = 0`
        (9.0 - 36.0_f64.sqrt()) / 2.5
    };
    let round = 3.0 * meet - meet * meet / 4.0
        + integral(0.0, 1.0, |s| {
            // smooth where the ball meets the front: `t = 6 - (6 - meet) (1 - s)`
            (6.0 - meet) * ball(6.0 - (6.0 - meet) * (1.0 - s))
        });
    let end = integral(0.0, 6.0, |t| (6.5 - t) * (6.0 + 0.5 * t)) + 9.0 * 0.125;
    let takes = 20.0 * round + 20.0 * 10.5 + end;
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let run = |opts: &BlendOptions| {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(&b, &asks, opts, &mut cx).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        };
        let made = run(&keeping());
        let took = vol(&b) - vol(&made.done.body);
        let (picks, again) = said(&made);
        println!("{proofs:?}: took {took}, {picks:?}, owes {again}");
        assert!(
            (took - takes).abs() < 1e-6,
            "{proofs:?}: {took}, not {takes}"
        );
        let mut want: Vec<_> = [front, back]
            .map(|e| (Entity::Edge(e), NotHonoured::EdgeRolledPast))
            .to_vec();
        want.sort();
        assert_eq!(picks, want, "{proofs:?}");
        assert_eq!(again, said(&run(&past)).1, "{proofs:?}");
    }
    let b = tread(&[(&UPRIGHT[..], 0.0, 20.0)]);
    let at_corner = [[0.0, 5.0, 0.0], [0.0, 0.0, -5.0]].map(|p| chamfer(edge_at(&b, p), 4.0));
    if let Ok(d) = with_cx(|cx| blend_with(&b, &at_corner, &keeping(), cx)) {
        assert_eq!(said(&d).1, 0, "{:?}", d.done.report.warnings);
    }
}

/// A foot that runs on past both ends of the pick, or is there in two pieces, is kept, and nothing is
/// said but where the distance stops, beside another pick too. The slab's front is 10 long before
/// a notch, the wall behind it 40: a chamfer of 4 takes `10 * 3 * 4 / 2`.
#[test]
fn a_longer_or_split_foot_is_kept_and_not_said_to_be_passed() {
    let mut cases = Cases::default();
    let size = || Size::Chamfer(Chamfer::Equal(mm(4.0)));
    let long = cut(
        &union(
            &block([0.0, 0.0, -10.0], [12.0, 40.0, 10.0]),
            &block([3.0, 0.0, 0.0], [9.0, 40.0, 6.0]),
        ),
        &block([-1.0, 10.0, -11.0], [2.0, 31.0, 12.0]),
    );
    let foot = edge_at(&long, [3.0, 20.0, 0.0]);
    let kept = [NotHonoured::DistanceStopsAtEdge { edge: foot }];
    let e = edge_at(&long, [0.0, 5.0, 0.0]);
    let made = blended(&long, e, size(), &keeping());
    cases.took("long", &long, made, 60.0, &kept);
    // in two pieces, another edge picked with it: `20 * 3 * 5 / 2` and `20 * 5^2 / 2`
    let split = tread(&[(&UPRIGHT[..], 0.0, 10.0), (&LEANING[..], 10.0, 20.0)]);
    let ask = BlendAsk {
        edges: [[0.0, 5.0, 0.0], [12.0, 5.0, -10.0]]
            .map(|p| edge_at(&split, p))
            .to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend_with(&split, &[ask], &keeping(), cx))
        .unwrap()
        .done;
    let said: Vec<_> = done.report.warnings.iter().map(|w| w.kind).collect();
    let feet = [5.0, 15.0].map(|y| WarningKind::PickNotHonoured {
        why: NotHonoured::DistanceStopsAtEdge {
            edge: edge_at(&split, [3.0, y, 0.0]),
        },
    });
    assert!(said.len() == 1 && feet.contains(&said[0]), "{said:?}");
    let took = vol(&split) - vol(&done.body);
    assert!((took - 400.0).abs() < 1e-7, "{took}");
    cases.done();
}

/// The foot of a net about an axis is read after the blend, on what is left of the budget. However
/// little that is, the blend is either given with its warning or refused as out of budget, never
/// given without it.
#[test]
fn a_budget_that_ends_in_the_reading_of_a_foot_is_not_a_foot_kept() {
    let up = [0.0, 0.0, 1.0];
    let b = union(
        &cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0),
        // off the disc's axis: about it the foot is kept, on nets too (row PF8422)
        &cylinder([0.2, 0.0, 0.0], up, 19.5, 5.0),
    );
    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let ask = [BlendAsk {
        edges: vec![edge_at(&b, [-20.0, 0.0, 0.0])],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let mut step = PlainCx::new();
    scx_blend::blend_step(&b, &ask, &keeping(), &mut step.cx(&doc)).unwrap();
    let mut whole = PlainCx::new();
    blend_with(&b, &ask, &keeping(), &mut whole.cx(&doc)).unwrap();
    let (from, to) = (step.charged(), whole.charged());
    assert!(from < to, "{from}, {to}");
    let (mut given, mut out) = (0, 0);
    for limit in (from..=to).take(60).chain([to]) {
        let mut cx = PlainCx::with_budget(limit);
        match blend_with(&b, &ask, &keeping(), &mut cx.cx(&doc)) {
            Ok(d) => {
                given += 1;
                let past = WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast,
                };
                let said = d.done.report.warnings.iter().any(|w| w.kind == past);
                assert!(
                    said,
                    "{limit} of {from} to {to}: {:?}",
                    d.done.report.warnings
                );
            }
            Err(InsertError::Exhausted(_)) => out += 1,
            Err(e) => panic!("{limit}: {e:?}"),
        }
    }
    println!("{from} to {to}: {given} given, {out} out of budget");
    assert!(given > 0 && out > 1, "{given} given, {out} out of budget");
}

/// A rim of half a turn under a boss of a whole one: the boss's bottom rim runs on over the open half on
/// the foot's own circle, and stands whatever the round of the rim does. The round of 1 has no room
/// to be turned about the axis there, so it rolls past the foot, 0.5 in, and says so though that
/// other arc is still there; so does its net twin's. It takes `1 - sqrt(1 - (1 - x)^2)` at `x` in from
/// the rim, half a turn at `20 - x`.
///
/// Under a boss of the same half turn the foot is kept, `1 - sqrt(3) / 2` less deep, and nothing is
/// said. A foot of two arcs, the boss leaning in over one of them, is one foot: kept, or rolled past
/// and said, or refused.
#[test]
fn another_arc_of_the_foot_s_circle_is_no_foot_kept() {
    let up = [0.0, 0.0, 1.0];
    let half_of = |b: &Brep| cut(b, &block([0.0, -30.0, -11.0], [30.0, 60.0, 30.0]));
    let half = half_of(&cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0));
    let boss = cylinder([0.0; 3], up, 19.5, 5.0);
    let over = union(&half, &boss);
    let nets = scx_bodyq::nurbs_twin(&over, &[]).unwrap().body;
    let same = union(&half, &half_of(&boss));
    let two = {
        let ring = polygon(&[[0.0, 0.0], [19.5, 0.0], [17.0, 5.0], [0.0, 5.0]]);
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let cone = crate::sc::revolve_in(&f, ring);
        let front = cut(&cone, &block([-30.0, -30.0, -1.0], [60.0, 30.0, 10.0]));
        let back = cut(&boss, &block([-30.0, 0.0, -1.0], [60.0, 30.0, 10.0]));
        union(&half, &half_of(&union(&front, &back)))
    };
    // with `t = 1 - x`, the integral of `(1 - sqrt(1 - t^2)) (19 + t)`; the kept one is less by the
    // foot's height over the ring's `(20^2 - 19.5^2) / 2`
    let at = |t: f64| {
        let s = (1.0 - t * t).sqrt();
        19.0 * (t - 0.5 * (t * s + fmath::asin(t))) + 0.5 * t * t + s * s * s / 3.0
    };
    let past = PI * (at(1.0) - at(0.5));
    let kept = past - PI * (1.0 - 0.75_f64.sqrt()) * 9.875;
    let round = |b: &Brep| {
        let at = 200.0_f64.sqrt();
        let e = edge_at(b, [-at, at, 0.0]);
        let (made, said) = blended(b, e, Size::Radius(mm(1.0)), &keeping())?;
        Ok::<_, InsertError>((vol(b) - vol(&made), said, made))
    };
    for (what, b, want, why) in [
        ("as made", &over, past, &[NotHonoured::EdgeRolledPast][..]),
        ("nets", &nets, past, &[NotHonoured::EdgeRolledPast]),
        ("the same turn", &same, kept, &[]),
    ] {
        let (took, said, made) = round(b).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        println!("{what}: took {took}, {said:?}");
        if !why.is_empty() {
            let other = crate::sc::pick_edges(&made, crate::sc::p3([19.5, 0.0, 0.0]));
            assert!(!other.is_empty(), "{what}: the arc over the open half");
        }
        assert!((took - want).abs() < 1e-7, "{what}: {took}, not {want}");
        assert_eq!(said, why, "{what}");
    }
    match round(&two) {
        Ok((took, said, _)) => {
            println!("two arcs: took {took}, {said:?}");
            assert_eq!(
                said.is_empty(),
                (took - kept).abs() < 1e-6,
                "{took}: {said:?}"
            );
        }
        Err(e) => println!("two arcs: refused {e}"),
    }
}

/// Picks on one line, or on one circle, that stand apart do not keep each other from their feet: each
/// takes what it takes alone and says what it says alone. A block notched across, two edges 10 long
/// 20 apart, chamfered 4 on a tread 3 wide, loses `2 * 10 * 3 * 4 / 2`. Half a disc under half
/// a boss keeps the boss's foot beside a chamfer of the boss's own rim, 1 above it.
#[test]
fn picks_apart_on_one_line_or_circle_each_keep_their_foot() {
    let notched = cut(
        &union(
            &block([0.0, 0.0, -10.0], [12.0, 40.0, 10.0]),
            &block([3.0, 0.0, 0.0], [9.0, 40.0, 6.0]),
        ),
        &block([-1.0, 10.0, -6.0], [14.0, 20.0, 20.0]),
    );
    let up = [0.0, 0.0, 1.0];
    // half a disc, half a boss on it to the same cut
    let half = cut(
        &union(
            &cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0),
            &cylinder([0.0; 3], up, 17.0, 5.0),
        ),
        &block([-30.0, -30.0, -11.0], [60.0, 30.0, 30.0]),
    );
    let chamfer = |d: f64| (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
    // the kept one alone: `4 (1 - u / 3)` deep at `u` from the rim, half a turn at `20 - u`
    let arc = PI * 114.0;
    for (what, b, at, (size, section), kept) in [
        (
            "notched",
            &notched,
            [[0.0, 5.0, 0.0], [0.0, 35.0, 0.0]],
            chamfer(4.0),
            [Some(60.0), Some(60.0)],
        ),
        (
            "half",
            &half,
            [[0.0, 20.0, 0.0], [0.0, 17.0, 5.0]],
            chamfer(4.0),
            [Some(arc), None],
        ),
    ] {
        let run = |edges: Vec<EdgeId>| {
            let ask = BlendAsk {
                edges,
                size: size.clone(),
                section,
            };
            let made = with_cx(|cx| blend_with(b, &[ask], &keeping(), cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            (vol(b) - vol(&made.done.body), said(&made).0)
        };
        let picks = at.map(|p| edge_at(b, p));
        let (took, both) = run(picks.to_vec());
        let one = picks.map(|e| run(vec![e]));
        println!("{what}: took {took}, {both:?}; alone {one:?}");
        let mut alone = Vec::new();
        for ((t, why), kept) in one.iter().zip(kept) {
            if let Some(takes) = kept {
                assert!((t - takes).abs() < 1e-7, "{what}: {t}, not {takes}");
                let stops = matches!(why[..], [(_, NotHonoured::DistanceStopsAtEdge { .. })]);
                assert!(stops, "{what}: {why:?}");
            }
            alone.extend(why.iter().copied());
        }
        alone.sort();
        assert!((took - one[0].0 - one[1].0).abs() < 1e-7, "{what}: {took}");
        assert_eq!(both, alone, "{what}");
    }
}

/// Half a disc under half a boss, and on the far side of their axis a pad on the same base, whose picked
/// edge starts on the circle of the boss's foot, a hair inside it or outside: no part of the half
/// rim's own foot, so the rim keeps it as alone, `114 pi`, and the pad's edge loses `10 * 4 * 4 / 2`, in
/// either order and whichever ask names which.
/// So too where it is more than the half, cut 5 past the axis, or less, cut 5 short of it: the foot
/// then turns further than the rim, or less far, and both end on the cut.
#[test]
fn a_corner_on_the_far_side_of_a_half_rim_s_circle_is_not_on_its_foot() {
    let up = [0.0, 0.0, 1.0];
    let whole = union(
        &cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0),
        &cylinder([0.0; 3], up, 17.0, 5.0),
    );
    for (front, y) in [
        (0.0, -17.0),
        (0.0, -17.001),
        (0.0, -16.999),
        (-5.0, -17.0),
        (5.0, -17.0),
    ] {
        let part = cut(
            &whole,
            &block([-30.0, front - 30.0, -11.0], [60.0, 30.0, 30.0]),
        );
        let based = union(&block([-30.0, -30.0, -20.0], [60.0, 60.0, 10.0]), &part);
        // as deep as `4 (1 - u / 3)` at `u` in from the rim, over what the front leaves of the circle there
        let rim_takes = integral(17.0, 20.0, |rho| {
            let turn = PI - 2.0 * fmath::asin(front / rho);
            rho * turn * 4.0 * (1.0 - (20.0 - rho) / 3.0)
        });
        assert!(front != 0.0 || (rim_takes - PI * 114.0).abs() < 1e-9);
        let b = union(&based, &block([0.0, y, -10.0], [10.0, 10.0, 10.0]));
        let [rim, pad] = [[0.0, 20.0, 0.0], [5.0, y, 0.0]].map(|p| edge_at(&b, p));
        let ask = |edges: &[EdgeId]| BlendAsk {
            edges: edges.to_vec(),
            size: Size::Chamfer(Chamfer::Equal(mm(4.0))),
            section: Section::Chord,
        };
        let (alone, why) = with_cx(|cx| blend_with(&b, &[ask(&[rim])], &keeping(), cx))
            .map(|made| (vol(&b) - vol(&made.done.body), said(&made).0))
            .unwrap();
        assert!((alone - rim_takes).abs() < 1e-7, "{front}, {y}: {alone}");
        let stops = matches!(why[..], [(_, NotHonoured::DistanceStopsAtEdge { .. })]);
        assert!(stops, "{front}, {y}: {why:?}");
        for asks in [
            vec![ask(&[rim, pad])],
            vec![ask(&[pad, rim])],
            vec![ask(&[rim]), ask(&[pad])],
            vec![ask(&[pad]), ask(&[rim])],
        ] {
            let made = with_cx(|cx| blend_with(&b, &asks, &keeping(), cx))
                .unwrap_or_else(|e| panic!("{front}, {y}: {e:?}"));
            let (took, why) = (vol(&b) - vol(&made.done.body), said(&made).0);
            println!("{front}, {y}: {took}, {why:?}");
            assert!(
                (took - rim_takes - 80.0).abs() < 1e-7,
                "{front}, {y}: {took}"
            );
            let stops = matches!(
                why[..],
                [(Entity::Edge(e), NotHonoured::DistanceStopsAtEdge { .. })] if e == rim
            );
            assert!(stops, "{front}, {y}: {why:?}");
            let report = with_cx(|cx| scx_check::check(&made.done.body, cx, Scope::Full).unwrap());
            assert!(report.is_clean(), "{front}, {y}: {report:?}");
        }
    }
}

/// A rim cut short of its axis, or past it, keeps the foot inside it, which ends on the same cut and turns
/// less far than the rim, or further. A disc of 20 under a boss of 17, cut at `y`;
/// A round of 4 is tangent to the wall and stands on the foot, its
/// centre at 16. Rolling past, asked for, takes more and says nothing.
#[test]
fn a_rim_cut_beside_its_axis_keeps_the_foot_that_ends_on_the_cut() {
    let up = [0.0, 0.0, 1.0];
    let whole = union(
        &cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0),
        &cylinder([0.0; 3], up, 17.0, 5.0),
    );
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let mut cases = Cases::default();
    for front in [-12.0, -5.0, 0.0, 5.0, 12.0] {
        let b = cut(
            &whole,
            &block([-30.0, front - 60.0, -11.0], [60.0, 60.0, 30.0]),
        );
        let left = |rho: f64| rho * (PI - 2.0 * fmath::asin(front / rho));
        let chamfer = integral(17.0, 20.0, |rho| {
            left(rho) * 4.0 * (1.0 - (20.0 - rho) / 3.0)
        });
        // by the angle at the ball's centre, from straight up
        let round = integral(fmath::asin(0.25), 0.5 * PI, |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            left(16.0 + 4.0 * s) * (15.0_f64.sqrt() - 4.0 * c) * 4.0 * c
        });
        for (what, size, section, want) in [
            (
                "chamfer",
                Size::Chamfer(Chamfer::Equal(mm(4.0))),
                Section::Chord,
                chamfer,
            ),
            ("round", Size::Radius(mm(4.0)), Section::Circle, round),
        ] {
            let ask = [BlendAsk {
                edges: vec![edge_at(&b, [0.0, 20.0, 0.0])],
                size,
                section,
            }];
            let run = |opts: &BlendOptions| {
                with_cx(|cx| blend_with(&b, &ask, opts, cx)).map(|made| {
                    (
                        vol(&b) - vol(&made.done.body),
                        said(&made).0,
                        made.done.body,
                    )
                })
            };
            let what = format!("{what}, cut at {front}");
            cases.say(
                &what,
                match run(&keeping()) {
                    Err(e) => Err(format!("refused: {e:.200}")),
                    Ok((took, why, made)) => {
                        let report =
                            with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                        let says = match why[..] {
                            [(_, NotHonoured::DistanceStopsAtEdge { .. })] => {
                                section == Section::Chord
                            }
                            [] => section == Section::Circle,
                            _ => false,
                        };
                        let line = format!(
                            "{took}, wanted {want}, {why:?}, clean {}",
                            report.is_clean()
                        );
                        if (took - want).abs() < 1e-6 && says && report.is_clean() {
                            Ok(line)
                        } else {
                            Err(line)
                        }
                    }
                },
            );
            cases.say(
                &format!("{what}, past"),
                match run(&past) {
                    Err(e) => Ok(format!("refused: {e:.200}")),
                    Ok((took, why, _)) if took > want + 1.0 && why.is_empty() => {
                        Ok(format!("{took}"))
                    }
                    Ok((took, why, _)) => Err(format!("{took}, {why:?}")),
                },
            );
        }
    }
    cases.done();
}

/// The same foot in two pieces, split half way round, longer than the rim (cut 5 past the axis) or
/// shorter (5 short of it), the disc made up its axis or down it, so that the rim runs with the foot's
/// circle or against it: neither
/// piece covers the run alone, together they do, and the chamfer of 4 and the round keep it. A rib 2
/// wide from the boss half over the ring leaves a real gap: no foot along the whole rim, which rolls
/// past what there is and says so: it takes its whole section but for what stands under the rib.
#[test]
fn a_foot_in_pieces_is_kept_and_a_broken_one_said_to_be_passed() {
    let up = [0.0, 0.0, 1.0];
    let round_edge = |b: &Brep, e: EdgeId| match b.edge(e).unwrap().shape() {
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            interval,
        } => (*c, *interval),
        _ => panic!("no arc"),
    };
    let mut cases = Cases::default();
    for front in [-5.0, 5.0] {
        let away = block([-30.0, front - 60.0, -11.0], [60.0, 60.0, 30.0]);
        let left = |rho: f64| rho * (PI - 2.0 * fmath::asin(front / rho));
        let chamfer = integral(17.0, 20.0, |rho| {
            left(rho) * 4.0 * (1.0 - (20.0 - rho) / 3.0)
        });
        let round = integral(fmath::asin(0.25), 0.5 * PI, |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            left(16.0 + 4.0 * s) * (15.0_f64.sqrt() - 4.0 * c) * 4.0 * c
        });
        for down in [false, true] {
            let disc = if down {
                cylinder([0.0; 3], [0.0, 0.0, -1.0], 20.0, 10.0)
            } else {
                cylinder([0.0, 0.0, -10.0], up, 20.0, 10.0)
            };
            let boss = union(&disc, &cylinder([0.0; 3], up, 17.0, 5.0));
            let gap = union(&boss, &block([-1.0, 0.0, 0.0], [2.0, 18.0, 5.0]));
            let [one, gap] = [&boss, &gap].map(|b| cut(b, &away));
            let rim = |b: &Brep| edge_at(b, [0.0, 20.0, 0.0]);
            let foot = edge_at(&one, [0.0, 17.0, 0.0]);
            let (circle, over) = round_edge(&one, foot);
            let split = with_cx(|cx| scx_local::split_edge(&one, foot, over.mid(), cx))
                .unwrap()
                .done
                .body;
            assert_eq!(split.edges().count(), one.edges().count() + 1);
            // which way each runs about the common axis
            let way = |c: &scx_curve::Circle| {
                let z: scx_num::vector3d::Vec3 = c.frame().z().into();
                (z.z > 0.0) == (c.sense() == scx_num::frame::Sense::Forward)
            };
            let against = way(&circle) != way(&round_edge(&one, rim(&one)).0);
            assert_eq!(against, down, "cut at {front}");
            // rolled past: the depth at `rho` over the ring, less the rib's 1 either side out to 18
            let past = |depth: &dyn Fn(f64) -> f64| {
                let ring = integral(fmath::asin(0.25), 0.5 * PI, |t| {
                    let rho = 16.0 + 4.0 * fmath::sin(t);
                    left(rho) * depth(rho) * 4.0 * fmath::cos(t)
                });
                let under = gauss([-1.0, 1.0], &|x| {
                    let from = (289.0 - x * x).sqrt();
                    gauss([from, 18.0], &|y| depth((x * x + y * y).sqrt()))
                });
                ring - under
            };
            let bevel = past(&|rho| rho - 16.0);
            let ball = past(&|rho| 4.0 - (16.0 - (rho - 16.0) * (rho - 16.0)).max(0.0).sqrt());
            for (what, size, want, passed) in [
                (
                    "chamfer",
                    Size::Chamfer(Chamfer::Equal(mm(4.0))),
                    chamfer,
                    bevel,
                ),
                ("round", Size::Radius(mm(4.0)), round, ball),
            ] {
                let chord = what == "chamfer";
                let what = format!("{what}, cut at {front}, down {down}");
                let line = match blended(&split, rim(&split), size.clone(), &keeping()) {
                    Err(e) => Err(format!("refused: {e:.200}")),
                    Ok((made, why)) => {
                        let took = vol(&split) - vol(&made);
                        let report =
                            with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                        let says = match why[..] {
                            [NotHonoured::DistanceStopsAtEdge { .. }] => chord,
                            [] => !chord,
                            _ => false,
                        };
                        let line = format!("{took}, wanted {want}, {why:?}");
                        if (took - want).abs() < 1e-6 && says && report.is_clean() {
                            Ok(line)
                        } else {
                            Err(format!("{line}, clean {}", report.is_clean()))
                        }
                    }
                };
                cases.say(&what, line);
                let line = match blended(&gap, rim(&gap), size, &keeping()) {
                    Err(e) => Err(format!("refused: {e:.200}")),
                    Ok((made, why)) => {
                        let took = vol(&gap) - vol(&made);
                        let report =
                            with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                        let line = format!(
                            "{took}, wanted {passed}, {why:?}, clean {}",
                            report.is_clean()
                        );
                        if why == [NotHonoured::EdgeRolledPast]
                            && (took - passed).abs() < 1e-6
                            && report.is_clean()
                        {
                            Ok(line)
                        } else {
                            Err(line)
                        }
                    }
                };
                cases.say(&format!("{what}, a gap"), line);
            }
        }
    }
    cases.done();
}

/// On nets with their promotion to planes off, a round or chamfer of 5 keeps the foot of a tread 3 wide as on
/// the exact part: the foot it rests on is no wall it runs over (row PF8174's check of an outer
/// edge's round). The chamfer takes `20 * 3 * 5 / 2`; the round is tangent to the front face through the
/// foot, its centre `sqrt(21)` down.
#[test]
fn a_foot_is_kept_on_nets_that_are_not_promoted() {
    let b = scx_bodyq::nurbs_twin(&tread(&[(&UPRIGHT[..], 0.0, 20.0)]), &[])
        .unwrap()
        .body;
    let e = edge_at(&b, [0.0, 5.0, 0.0]);
    // the circle's own area over the tread, from its centre's height, taken from the box there
    let down = 21.0_f64.sqrt();
    let under = 12.5 * (0.5 * PI - fmath::asin(0.4)) - down;
    let round = 20.0 * (3.0 * down - under);
    let mut cases = Cases::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (what, size, want) in [
            ("chamfer", Size::Chamfer(Chamfer::Equal(mm(5.0))), 150.0),
            ("round", Size::Radius(mm(5.0)), round),
        ] {
            let chord = what == "chamfer";
            let ask = [BlendAsk {
                edges: vec![e],
                size,
                section: if chord {
                    Section::Chord
                } else {
                    Section::Circle
                },
            }];
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let line = match blend_with(&b, &ask, &keeping(), cx) {
                Err(e) => Err(format!("refused: {e:.260}")),
                Ok(made) => {
                    let took = vol(&b) - vol(&made.done.body);
                    let why = said(&made).0;
                    let stops = why
                        .iter()
                        .any(|w| matches!(w.1, NotHonoured::DistanceStopsAtEdge { .. }));
                    let line = format!("{took}, wanted {want}, {why:?}");
                    if (took - want).abs() < 1e-5
                        && stops == chord
                        && why.len() == usize::from(chord)
                    {
                        Ok(line)
                    } else {
                        Err(line)
                    }
                }
            };
            cases.say(&format!("{what}, {proofs:?}"), line);
        }
    }
    cases.done();
}

/// A ridge with a step 3 low on either side, both its top edges rounded 6. Fitted to the feet the
/// two take `sqrt(6^2 - 3^2)` of the top each, 10.39 together: a top 10.5 wide has room for them,
/// where two that roll past have not. One 10 wide has none either way, and is refused as the
/// request that rolls past is; neither has one 7 wide for two chamfers of 4.
#[test]
fn two_feet_on_a_crowded_lip_leave_each_other_no_room() {
    let ridge = |w: f64| {
        union(
            &block([0.0, 0.0, -10.0], [40.0, 20.0, 10.0]),
            &block([10.0, 0.0, 0.0], [w, 20.0, 3.0]),
        )
    };
    let run = |w: f64, size: Size, section: Section, opts: &BlendOptions| {
        let b = ridge(w);
        let ask = BlendAsk {
            edges: [10.0, 10.0 + w]
                .map(|x| edge_at(&b, [x, 5.0, 3.0]))
                .to_vec(),
            size,
            section,
        };
        with_cx(|cx| blend_with(&b, &[ask], opts, cx))
            .map(|d| (vol(&b) - vol(&d.done.body), said(&d)))
    };
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let ball = || Size::Radius(mm(6.0));
    let reach = 27.0_f64.sqrt();
    let takes = 40.0 * integral(0.0, reach, |u| 6.0 - (36.0 - u * u).sqrt());
    let (took, notes) = run(10.5, ball(), Section::Circle, &keeping()).unwrap();
    println!("10.5 wide: took {took}, not {takes}, {notes:?}");
    assert!((took - takes).abs() < 1e-6, "{took}, not {takes}");
    assert_eq!(notes, (Vec::new(), 0));
    let chamfer = || Size::Chamfer(Chamfer::Equal(mm(4.0)));
    for (w, size, section) in [
        (10.0, ball(), Section::Circle),
        (7.0, chamfer(), Section::Chord),
    ] {
        for (how, o) in [("kept", &keeping()), ("rolled past", &past)] {
            let e = run(w, size.clone(), section, o).unwrap_err();
            println!("{w} wide, {how}: {e}");
            assert!(matches!(e, InsertError::TooLarge { .. }), "{w}: {e:?}");
        }
    }
}

/// A plate 10 wide and 20 high whose side from (0, 0) to (0, 10) goes on as an arc of 30 turned in by
/// `turned` degrees.
fn plate_beside_an_arc(turned: f64) -> Brep {
    let (t, back) = (turned.to_radians(), 15.885_280_65);
    let c = [30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t)];
    let far = [c[0] - (900.0 - (back - c[1]) * (back - c[1])).sqrt(), back];
    let from = fmath::atan2(far[1] - c[1], far[0] - c[0]);
    let outer = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, back]),
        line([10.0, back], far),
        arc(c, 30.0, from, PI - t - from),
        line([0.0, 10.0], [0.0, 0.0]),
    ];
    extrude_xy(outer, Vec::new(), 0.0, 20.0)
}

/// A plate whose picked edge ends on an arc turned in by 0 or 5 degrees, its top 10 wide: a kept round wider
/// than the top ends square at the edge's end (Brett D166), so it keeps the top's far edge there as anywhere,
/// on exact faces as on nets, and has nothing to say: it takes the kept section times the edge's 10. (It
/// rolled past the far edge there, as no plane is read at that end.)
#[test]
fn a_kept_round_that_ends_on_an_arc_keeps_its_far_edge_on_exact_faces_and_nets() {
    let mut cases = Cases::default();
    for turned in [0.0_f64, 5.0] {
        let exact = plate_beside_an_arc(turned);
        let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
        for (on, b) in [("exact", &exact), ("nets", &nets)] {
            let e = edge_at(b, [0.0, 5.0, 20.0]);
            for r in [10.1_f64, 11.0, 15.0] {
                let what = format!("in {turned}, {on}, round {r}");
                let kept = blended(b, e, Size::Radius(mm(r)), &keeping());
                cases.took(&what, b, kept, 10.0 * kept_section(r), &[]);
            }
        }
    }
    cases.done();
}

/// The same plate asked to roll past: the round goes over the top's far edge, says nothing, and takes more
/// than the kept one, the same on nets as on exact faces.
#[test]
fn a_round_rolled_past_that_ends_on_an_arc_is_no_kept_one() {
    for turned in [0.0_f64, 5.0] {
        let exact = plate_beside_an_arc(turned);
        let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
        for r in [10.1_f64, 11.0, 15.0] {
            let takes = |b: &Brep| {
                let opts = BlendOptions {
                    edge_overflow: EdgeOverflow::RollPast,
                    ..BlendOptions::default()
                };
                let e = edge_at(b, [0.0, 5.0, 20.0]);
                let (past, said) = blended(b, e, Size::Radius(mm(r)), &opts).unwrap();
                assert_eq!(said, [], "in {turned}, round {r}");
                let report = with_cx(|cx| scx_check::check(&past, cx, Scope::Full).unwrap());
                assert!(report.is_clean(), "in {turned}, round {r}: {report:?}");
                vol(b) - vol(&past)
            };
            let (on_exact, on_nets) = (takes(&exact), takes(&nets));
            let kept = 10.0 * kept_section(r);
            assert!(
                on_exact > kept + 0.01,
                "in {turned}, round {r}: {on_exact}, kept {kept}"
            );
            assert!(
                (on_exact - on_nets).abs() < 1e-4,
                "in {turned}, round {r}: {on_exact}, on nets {on_nets}"
            );
        }
    }
}

/// Row `PF9623`: a wall 10 high under a top 20 wide whose outline has curved edges, a round wider than the
/// wall. Clear of the line the ball rests on (a side that runs on in an arc, a hole past it or in the
/// round's band), they do not keep the round from the wall's far edge. It rolled past that edge with nothing
/// said, 382.721667 for 254.961634 beside the arc at 11.
#[test]
fn a_round_kept_on_a_face_with_curved_edges_keeps_the_walls_far_edge() {
    let mut cases = Cases::default();
    let (r, off) = (11.0_f64, 1.0_f64);
    let level = (r * r - off * off).sqrt();
    let mut parts: Vec<(String, Brep, f64)> = Vec::new();
    for turned in [-5.0_f64, 0.0, 5.0] {
        let (t, back) = (turned.to_radians(), 15.0);
        let c = [30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t)];
        let far = [c[0] - (900.0 - (back - c[1]) * (back - c[1])).sqrt(), back];
        let from = fmath::atan2(far[1] - c[1], far[0] - c[0]);
        let outer = vec![
            line([0.0, 0.0], [20.0, 0.0]),
            line([20.0, 0.0], [20.0, back]),
            line([20.0, back], far),
            arc(c, 30.0, from, PI - t - from),
            line([0.0, 10.0], [0.0, 0.0]),
        ];
        let b = extrude_xy(outer, Vec::new(), 0.0, 10.0);
        parts.push((format!("arc in {turned}"), b, 10.0 * kept_section(r)));
    }
    for x in [15.0, 5.0] {
        // what of the round's section the hole had taken already: its chords times the round's depth
        let depth = |u: f64| {
            if u < level {
                r - (r * r - (u - level) * (u - level)).sqrt()
            } else {
                0.0
            }
        };
        let n = 64;
        let had: f64 = (0..n)
            .map(|k| {
                let a = PI * (f64::from(k) + 0.5) / f64::from(n);
                let s = 1.5 * fmath::sin(a);
                2.0 * s * s * depth(x - 1.5 * fmath::cos(a)) * PI / f64::from(n)
            })
            .sum();
        let b = holed(x);
        parts.push((format!("hole at {x}"), b, 10.0 * kept_section(r) - had));
    }
    for (name, exact, want) in &parts {
        let nets = scx_bodyq::nurbs_twin(exact, &[]).unwrap().body;
        for (on, b) in [("exact", exact), ("nets", &nets)] {
            let e = edge_at(b, [0.0, 5.0, 10.0]);
            let made = blended(b, e, Size::Radius(mm(r)), &keeping());
            cases.took(&format!("{name}, {on}"), b, made, *want, &[]);
        }
    }
    cases.done();
}

/// A block 20 by 10 and 10 high with a hole of 1.5 through it at `x`, midway along `y`.
fn holed(x: f64) -> Brep {
    let square = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]]);
    extrude_xy(square, vec![crate::sc::circle([x, 5.0], 1.5)], 0.0, 10.0)
}

/// Row `PF9623`: where the kept face's outline crosses the line the ball rests on, no one ball is kept over the
/// edge: the round of 11 rolls past the wall's far edge and says so, whether a slanted straight edge crosses
/// (a top cut from 9 to 13 along the edge) or a curved one (a hole on the line). It said nothing.
#[test]
fn a_round_says_it_rolls_past_where_the_kept_faces_outline_crosses_its_line() {
    let wedge = polygon(&[[0.0, 0.0], [9.0, 0.0], [13.0, 10.0], [0.0, 10.0]]);
    let mut wrong = Vec::new();
    for (name, exact) in [
        ("slanted", extrude_xy(wedge, Vec::new(), 0.0, 10.0)),
        ("hole", holed(120.0_f64.sqrt())),
    ] {
        let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
        for (on, b) in [("exact", &exact), ("nets", &nets)] {
            let e = edge_at(b, [0.0, 5.0, 10.0]);
            let size = || Size::Radius(mm(11.0));
            let past = BlendOptions {
                edge_overflow: EdgeOverflow::RollPast,
                ..BlendOptions::default()
            };
            let asked = blended(b, e, size(), &keeping());
            let rolled = blended(b, e, size(), &past);
            let took = |r: Result<(Brep, Vec<NotHonoured>), InsertError>| {
                r.map(|(o, said)| (vol(b) - vol(&o), said))
                    .map_err(|e| format!("{e:.200}"))
            };
            match (took(asked), took(rolled)) {
                (Ok((a, said)), Ok((p, none)))
                    if (a - p).abs() < 1e-7
                        && said == [NotHonoured::EdgeRolledPast]
                        && none.is_empty() => {}
                (a, p) => wrong.push(format!("{name}, {on}: {a:?}, rolled {p:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF9623`: a boss of 2 in the round's band and a hole on the line its ball rests on, in one top 20 by 10.
/// The crossing tells, whichever of the two has the lower ids: the round of 11 rolls past the wall's far edge
/// and says so, both ways round alike.
#[test]
fn a_hole_on_the_line_tells_beside_a_boss_in_the_band_in_either_order() {
    let at = 120.0_f64.sqrt();
    let boss = cylinder([5.0, 5.0, 8.0], [0.0, 0.0, 1.0], 2.0, 6.0);
    let drill = cylinder([at, 5.0, -5.0], [0.0, 0.0, 1.0], 1.5, 20.0);
    let plain = block([0.0; 3], [20.0, 10.0, 10.0]);
    let hole_first = union(&holed(at), &boss);
    let boss_first = cut(&union(&plain, &boss), &drill);
    let mut wrong = Vec::new();
    let mut took = Vec::new();
    for (name, b, first) in [("hole", &hole_first, true), ("boss", &boss_first, false)] {
        let (hole, foot) = (
            edge_at(b, [at - 1.5, 5.0, 10.0]),
            edge_at(b, [3.0, 5.0, 10.0]),
        );
        assert_eq!(hole < foot, first, "{name} first: {hole:?}, {foot:?}");
        let e = edge_at(b, [0.0, 5.0, 10.0]);
        let past = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            ..BlendOptions::default()
        };
        // once, and on the pick: the blend beside the boss and the whole one both read it
        let once = vec![(Entity::Edge(e), NotHonoured::EdgeRolledPast)];
        for (opts, says) in [(keeping(), once), (past, vec![])] {
            match blended_naming(b, e, Size::Radius(mm(11.0)), &opts) {
                Ok((o, said)) => {
                    took.push(vol(b) - vol(&o));
                    let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                    if said != says || !report.is_clean() {
                        wrong.push(format!("{name} first: {said:?}, {report:.200?}"));
                    }
                }
                Err(x) => wrong.push(format!("{name} first: {x:.200}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{took:?} {wrong:#?}");
    assert!(took.iter().all(|t| (t - took[0]).abs() < 1e-7), "{took:?}");
}

/// Row `PF9623`: a round wider than both its faces, 10 by 10, keeps neither far edge, since no ball touches
/// one and rests on the other face: it rolls past both and says so. (It said nothing.)
#[test]
fn a_round_wider_than_both_its_faces_says_it_rolls_past() {
    let mut cases = Cases::default();
    let exact = block([0.0; 3], [10.0; 3]);
    let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (on, b) in [("exact", &exact), ("nets", &nets)] {
        let e = edge_at(b, [0.0, 5.0, 10.0]);
        for r in [10.00002_f64, 10.1, 11.0, 14.0] {
            // the ball leaves the square's side at `from`: all of the square short of that goes
            let from = r - (r * r - (r - 10.0) * (r - 10.0)).sqrt();
            let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
            let section = 10.0 * from + r * (10.0 - from) - (under(r - from) - under(r - 10.0));
            let made = blended(b, e, Size::Radius(mm(r)), &keeping());
            let what = format!("{on}, round {r}");
            cases.took(
                &what,
                b,
                made,
                10.0 * section,
                &[NotHonoured::EdgeRolledPast],
            );
        }
    }
    cases.done();
}

/// Row `PF9187`: beside a side turned in by up to 10 degrees past the picked edge's end, a round wider than
/// the top 10 wide, or than the wall 10 high, keeps that face's far edge and ends square, from a hair past
/// the width on: the kept section times the edge's 10. It went on over the side with nothing said, 311.500871
/// at 10.00002 for 214.602695 and 370.949667 at 11 for 254.961634.
#[test]
fn a_kept_round_ends_square_beside_a_straight_side_turned_in() {
    let mut cases = Cases::default();
    for (w, h) in [(10.0, 20.0), (20.0, 10.0)] {
        for turned in [0.5_f64, 5.71, 9.9] {
            let far = [5.0 * fmath::tan(turned.to_radians()), 15.0];
            let outer = polygon(&[[0.0, 0.0], [w, 0.0], [w, 15.0], far, [0.0, 10.0]]);
            let exact = extrude_xy(outer, Vec::new(), 0.0, h);
            let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
            for (on, b) in [("exact", &exact), ("nets", &nets)] {
                let e = edge_at(b, [0.0, 5.0, h]);
                for r in [10.00002_f64, 10.001, 10.1, 11.0, 14.0] {
                    let what = format!("{w} by {h}, in {turned}, {on}, round {r}");
                    let kept = blended(b, e, Size::Radius(mm(r)), &keeping());
                    cases.took(&what, b, kept, 10.0 * kept_section(r), &[]);
                }
            }
        }
    }
    cases.done();
}

/// The section a round of `r` wider than a face 10 wide takes, kept on that face's far edge: the ball
/// stands on the other face and on that edge, its centre `off` past it. That is the centre's height
/// over the 10 of the face less the area under the arc.
fn kept_section(r: f64) -> f64 {
    let off = r - 10.0;
    let level = (r * r - off * off).sqrt();
    let under = 0.5 * (r * r * (core::f64::consts::FRAC_PI_2 - fmath::asin(off / r)) - off * level);
    10.0 * level - under
}

/// The slab 30 x 40 x 10, its side `x = 30` cut into at its ends by through bites of radius 10.
fn bitten_slab(bites: &[([f64; 3], [f64; 3])]) -> Brep {
    let slab = block([0.0, -20.0, 0.0], [30.0, 40.0, 10.0]);
    bites.iter().fold(slab, |b, (at, along)| {
        cut(&b, &cylinder(*at, *along, 10.0, 60.0))
    })
}

/// `b` with `e` rounded by `r` under `law` and `proofs`: what that takes and whether it says that
/// `e` rolls past, once sound.
fn law_round(
    b: &Brep,
    e: EdgeId,
    r: f64,
    law: EdgeOverflow,
    proofs: Proofs,
) -> Result<(f64, bool), String> {
    set_round(b, e, r, law, &Settings::new().with_proofs(proofs))
}

/// [`law_round`] under `settings`.
fn set_round(
    b: &Brep,
    e: EdgeId,
    r: f64,
    law: EdgeOverflow,
    settings: &Settings,
) -> Result<(f64, bool), String> {
    let ask = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let options = BlendOptions {
        edge_overflow: law,
        ..BlendOptions::default()
    };
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(b, &ask, &options, cx).map_err(|e| format!("refused: {e:.260}"))?;
    crate::sc::sound("a round past its face", &made.done.body);
    let past = said(&made)
        .0
        .contains(&(Entity::Edge(e), NotHonoured::EdgeRolledPast));
    Ok((vol(b) - vol(&made.done.body), past))
}

/// How far in from the edge the arc of a round of `r` stands, `t` down a face 10 wide that it is wider
/// than: kept on the face's far edge, or rolled past it.
fn arc_in(r: f64, kept: bool, t: f64) -> f64 {
    let foot = if kept {
        (r * r - (r - 10.0) * (r - 10.0)).sqrt()
    } else {
        r
    };
    foot - (r * r - (r - t) * (r - t)).max(0.0).sqrt()
}

/// That arc's reach over the whole face times `width` there (by `t = u^2`, smooth where it starts).
fn arc_over(r: f64, kept: bool, width: &dyn Fn(f64) -> f64) -> f64 {
    integral(0.0, 10.0_f64.sqrt(), |u| {
        2.0 * u * arc_in(r, kept, u * u) * width(u * u)
    })
}

/// A round wider than the side of a slab whose ends are hollow bites: the edge below is kept, the ball
/// resting on the top and passing through it, and the bites cut the round. What it takes is the section
/// times the slab's width at each height (bites along the side's normal) or depth (an upright one).
/// Asked to roll past, the round takes its nominal section. Neither says anything. As planes and as
/// nets. Row PF9129: the edge was rolled past, and nothing said so.
#[test]
fn a_round_between_bitten_ends_keeps_the_far_edge() {
    type Truth<'a> = &'a dyn Fn(f64, bool) -> f64;
    let bite = |y: f64, z: f64| ([-1.0, y, z], [1.0, 0.0, 0.0]);
    let chord = |h: f64| (100.0 - h * h).sqrt();
    // beside one upright bite: the slab's whole width less the bite's at the depth `10 sin t`
    let beside = |r: f64, kept: bool| {
        let foot = arc_in(r, kept, 0.0);
        let down = |d: f64| (r - (r * r - (foot - d) * (foot - d)).max(0.0).sqrt()).min(10.0);
        arc_over(r, kept, &|_| 40.0)
            - integral(0.0, 0.5 * PI, |t| {
                100.0 * fmath::cos(t) * fmath::cos(t) * down(10.0 * fmath::sin(t))
            })
    };
    let one = |r: f64, kept: bool| arc_over(r, kept, &|t| 40.0 - chord(5.0 - t));
    let two = |r: f64, kept: bool| arc_over(r, kept, &|t| 40.0 - 2.0 * chord(5.0 - t));
    let parts: [(&str, Brep, Truth<'_>); 3] = [
        ("one bite", bitten_slab(&[bite(20.0, 5.0)]), &one),
        (
            "two bites",
            bitten_slab(&[bite(20.0, 5.0), bite(-20.0, 5.0)]),
            &two,
        ),
        (
            "an upright bite",
            bitten_slab(&[([30.0, 20.0, -1.0], [0.0, 0.0, 1.0])]),
            &beside,
        ),
    ];
    let mut cases = Cases::default();
    for (what, b, truth) in parts {
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (form, b) in [("planes", &b), ("nets", &nets)] {
            let e = edge_at(b, [30.0, 0.0, 10.0]);
            for (law, proofs) in [
                (EdgeOverflow::KeepEdges, Proofs::Sample),
                (EdgeOverflow::KeepEdges, Proofs::Prove),
                (EdgeOverflow::RollPast, Proofs::Sample),
            ] {
                let want = truth(12.0, law == EdgeOverflow::KeepEdges);
                let line = law_round(b, e, 12.0, law, proofs).and_then(|(took, past)| {
                    let line = format!("took {took}, wanted {want}, rolled past {past}");
                    if (took - want).abs() < 1e-5 && !past {
                        Ok(line)
                    } else {
                        Err(line)
                    }
                });
                cases.say(&format!("{what}, {form}, {law:?}, {proofs:?}"), line);
            }
        }
    }
    cases.done();
}

/// Where the far edge is not kept the round says that it rolls past it, whatever route built it: here
/// beside a bite whose wall turns back along the edge
/// ([`a_bite_that_turns_back_along_the_edge_does_not_keep_the_far_edge`]), and on a step 0.5 high whose
/// flat ends 0.8 in at a wall, both nearer than its ball of 1 reaches. Asked to roll past it takes the same
/// and says nothing, and short of the far edge there is nothing to say. Rows PF9129, PF9073.
#[test]
fn a_round_that_does_not_keep_the_far_edge_says_so() {
    let bitten = bitten_slab(&[([30.0, 19.9, -1.0], [0.0, 0.0, 1.0])]);
    let step = [
        ([0.0, 6.0, 3.0], [10.0, 4.8, 0.5]),
        ([0.0, 6.8, 3.0], [10.0, 4.0, 5.5]),
    ]
    .iter()
    .fold(block([0.0; 3], [10.0, 10.8, 3.0]), |b, (at, size)| {
        union(&b, &block(*at, *size))
    });
    for (b, pick, r, short) in [
        (&bitten, [30.0, 0.0, 10.0], 12.0, 9.0),
        (&step, [5.0, 6.0, 3.5], 1.0, 0.4),
    ] {
        let e = edge_at(b, pick);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let round = |r, law| law_round(b, e, r, law, proofs).unwrap();
            let (kept, said) = round(r, EdgeOverflow::KeepEdges);
            let (rolled, unasked) = round(r, EdgeOverflow::RollPast);
            assert!((kept - rolled).abs() < 1e-9, "{proofs:?}: {kept} {rolled}");
            assert!(said && !unasked, "{proofs:?}: {said} {unasked}");
            assert!(!round(short, EdgeOverflow::KeepEdges).1, "{proofs:?}");
        }
    }
}

/// A round of 11 on an edge 10 long of a top 10 wide, where the side goes on past the edge's end in
/// line with it, straight or as an arc of 30: it keeps the top's far edge (row PF9187), or rolls past it where
/// asked to, ending square at the edge's end, and has nothing to say in either case. Row PF9256: asked to
/// keep the edge it rolled past, and nothing said so.
#[test]
fn a_round_beside_a_side_that_goes_on_in_line_does_as_asked() {
    let far = [30.0 * fmath::cos(0.2) - 30.0, 10.0 + 30.0 * fmath::sin(0.2)];
    let straight = [0.0, 16.0];
    let mut cases = Cases::default();
    for (what, to, side) in [
        ("arc", far, arc([-30.0, 10.0], 30.0, 0.2, -0.2)),
        ("straight", straight, line(straight, [0.0, 10.0])),
    ] {
        let outline = vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, to[1]]),
            line([10.0, to[1]], to),
            side,
            line([0.0, 10.0], [0.0, 0.0]),
        ];
        let b = extrude_xy(outline, Vec::new(), 0.0, 20.0);
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (form, b) in [("planes", &b), ("nets", &nets)] {
            let e = edge_at(b, [0.0, 5.0, 20.0]);
            for law in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                let want = arc_over(11.0, law == EdgeOverflow::KeepEdges, &|_| 10.0);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let said = law_round(b, e, 11.0, law, proofs).and_then(|(took, past)| {
                        let said = format!("took {took}, wanted {want}, rolled past {past}");
                        if (took - want).abs() < 1e-5 && !past {
                            Ok(said)
                        } else {
                            Err(said)
                        }
                    });
                    cases.say(&format!("{what}, {form}, {law:?}, {proofs:?}"), said);
                }
            }
        }
    }
    cases.done();
}

/// An upright bite of 10 about `(30, y)` through a slab's corner, whose wall runs along the picked edge
/// where it meets the slab's own end, 10 in from that edge. Up to that place, or a hair past it
/// (`y` 19.999, where the wall falls back by 5e-8), a line along the edge leaves the part once: the round
/// of 12 keeps the far edge. With `y` 19.9 the wall falls back by 5e-4 and part of the slab stands behind
/// it: the round rolls past and says so. All that is read on the wall as it is stored, so it is one with
/// nets read as the surfaces they are and not. Row PF9129.
#[test]
fn a_bite_that_turns_back_along_the_edge_does_not_keep_the_far_edge() {
    let mut cases = Cases::default();
    for (y, keeps) in [(20.1, true), (19.999, true), (19.9, false)] {
        let b = bitten_slab(&[([30.0, y, -1.0], [0.0, 0.0, 1.0])]);
        // the slab's whole width, less the bite's at each depth, `t = 10 sin a` in from the edge
        let foot = arc_in(12.0, keeps, 0.0);
        let down = |d: f64| (12.0 - (144.0 - (foot - d) * (foot - d)).max(0.0).sqrt()).min(10.0);
        let end = fmath::asin((1.0 - (20.0 - y) * (20.0 - y) / 100.0).sqrt());
        // (past the tangent the wall stands beyond the slab's end but for a sliver under 1e-6)
        let bitten = integral(0.0, end, |a| {
            let (across, d) = (10.0 * fmath::cos(a), 10.0 * fmath::sin(a));
            (20.0 - y + across) * across * down(d)
        });
        let want = arc_over(12.0, keeps, &|_| 40.0) - bitten;
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (form, b) in [("stored", &b), ("nets", &nets)] {
            let e = edge_at(b, [30.0, 0.0, 10.0]);
            for off in [false, true] {
                let settings = Settings::new().with_geometry_promotion_disabled(off);
                let made = set_round(b, e, 12.0, EdgeOverflow::KeepEdges, &settings);
                // with nets not read as cylinders no route rolls past beside one: refused, never kept
                if let (false, "nets", true) = (keeps, form, off) {
                    cases.say(
                        &format!("{y}, {form}, off"),
                        made.map_or_else(Ok, |m| Err(format!("{m:?}"))),
                    );
                    continue;
                }
                let line = made.and_then(|(took, past)| {
                    let line = format!("took {took}, wanted {want}, rolled past {past}");
                    if (took - want).abs() < 1e-3 && past != keeps {
                        Ok(line)
                    } else {
                        Err(line)
                    }
                });
                cases.say(&format!("{y}, {form}, promotion off {off}"), line);
            }
        }
    }
    cases.done();
}

/// A wall `h` high over a ceiling `t` wide, 30 long at the wall, with sides that lean by `m` and meet no later than
/// they would: a plate, or a wall with a window cut under it 30 high. The picked edge runs through the origin.
fn leaning(window: bool, [t, h]: [f64; 2], m: [f64; 2]) -> Brep {
    let y = |k: usize, x: f64| 15.0 + m[k] * x;
    let meet = 30.0 / -(m[0] + m[1]).min(-1e-9);
    let plan = |a: f64, b: f64| {
        if b >= meet {
            polygon(&[[a, -y(0, a)], [meet, y(1, meet)], [a, y(1, a)]])
        } else {
            polygon(&[[a, -y(0, a)], [b, -y(0, b)], [b, y(1, b)], [a, y(1, a)]])
        }
    };
    if window {
        let wall = block([0.0, -40.0, -40.0], [t, 80.0, 40.0 + h]);
        cut(
            &wall,
            &extrude_xy(plan(-1.0, t + 1.0), Vec::new(), -30.0, 0.0),
        )
    } else {
        extrude_xy(plan(0.0, t), Vec::new(), 0.0, h)
    }
}

/// What a ball of `r` about `c` (from the wall, from the ceiling) takes from [`leaning`] over the ceiling's first `to`:
/// the integral of the height it leaves under it times the length between the sides.
fn under_ball(r: f64, c: [f64; 2], to: f64, m: [f64; 2]) -> f64 {
    let s = |u: f64| (r * r - u * u).max(0.0).sqrt();
    let (a, b) = (c[0] - to, c[0]);
    let area = |u: f64| 0.5 * (u * s(u) + r * r * fmath::asin(u / r));
    let moment = |u: f64| -s(u) * s(u) * s(u) / 3.0;
    let plain = c[1] * to - (area(b) - area(a));
    // the height times the distance from the wall, `c[0] - u`
    let first = c[1] * to * to / 2.0 - (c[0] * (area(b) - area(a)) - (moment(b) - moment(a)));
    30.0 * plain + (m[0] + m[1]) * first
}

/// The round of `r` on [`leaning`]'s picked edge, on planes and on nets, against what it should take.
fn leaning_takes(
    cases: &mut Cases,
    (window, size, m): (bool, [f64; 2], [f64; 2]),
    (r, over): (f64, EdgeOverflow),
    took: f64,
    why: &[NotHonoured],
) {
    let exact = leaning(window, size, m);
    let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (on, b) in [("exact", &exact), ("nets", &nets)] {
        let what = format!("window {window}, {size:?}, {m:?}, {on}, round {r}, {over:?}");
        let opts = BlendOptions {
            edge_overflow: over,
            ..BlendOptions::default()
        };
        let made = blended(b, edge_at(b, [0.0; 3]), Size::Radius(mm(r)), &opts);
        cases.took(&what, b, made, took, why);
    }
}

/// Row `PF9311`: a round wider than a plate 3 thick whose ends lean in keeps the ceiling's far edge, though that
/// is shorter than the picked one, as on a square plate. It rolled past with nothing said, 784.347006 at 15 for
/// 255.147006, as solidcore does and as it still does asked to roll past.
#[test]
fn a_round_wider_than_a_plate_whose_ends_lean_in_keeps_its_far_edge() {
    let mut cases = Cases::default();
    let size = [3.0, 15.0];
    for m in [[-0.2, -0.2], [-0.2, 0.2], [0.0, 0.0]] {
        for r in [3.5_f64, 5.000_001, 9.0, 15.0] {
            let up = (r * r - (r - 3.0) * (r - 3.0)).sqrt();
            let kept = under_ball(r, [r, up], 3.0, m);
            leaning_takes(
                &mut cases,
                (false, size, m),
                (r, EdgeOverflow::KeepEdges),
                kept,
                &[],
            );
            let rolled = under_ball(r, [r, r], 3.0, m);
            leaning_takes(
                &mut cases,
                (false, size, m),
                (r, EdgeOverflow::RollPast),
                rolled,
                &[],
            );
        }
    }
    cases.done();
}

/// Row `PF9311`: on a plate 3 by 4 no ball keeps the ceiling's far edge from 5 on. Between ends that lean in it is
/// held on the wall's top edge, tangent to the ceiling carried on, as solidcore builds it (249.895098 at 15),
/// and says that it passed the ceiling's edge.
#[test]
fn a_round_past_both_far_edges_of_a_narrowing_plate_says_so() {
    let mut cases = Cases::default();
    let size = [3.0, 4.0];
    for m in [[-0.2, -0.2], [-0.2, 0.2], [0.0, -0.5]] {
        for r in [5.0_f64, 9.0, 15.0, 20.0] {
            let out = (r * r - (r - 4.0) * (r - 4.0)).sqrt();
            let held = under_ball(r, [out, r], 3.0, m);
            let over = EdgeOverflow::KeepEdges;
            let why = [NotHonoured::EdgeRolledPast];
            leaning_takes(&mut cases, (false, size, m), (r, over), held, &why);
        }
    }
    cases.done();
}

/// Row `PF9770`: a window whose sides meet 10 in, under a wall 5 high, and a round whose contact line lies past
/// that corner (at 15 it is 11.18 in): the round ends on both sides, up to where they meet. It took 0.0162 and
/// 0.6810 and left an unsound body with nothing said; the plate of that outline was right.
#[test]
fn a_round_past_the_corner_of_a_triangular_window_ends_on_its_two_sides() {
    let mut cases = Cases::default();
    let m = [-1.5, -1.5];
    for r in [15.0_f64, 20.0] {
        let out = (r * r - (r - 5.0) * (r - 5.0)).sqrt();
        let kept = under_ball(r, [out, r], 10.0, m);
        for window in [false, true] {
            let over = EdgeOverflow::KeepEdges;
            leaning_takes(&mut cases, (window, [30.0, 5.0], m), (r, over), kept, &[]);
        }
    }
    cases.done();
}

/// A wall 8 by 4, 10 high, its top's far side straight or one spline of 200 cubics, straight but for a bump of
/// a control point raised `bump`.
fn wall_with_a_bump(bump: Option<f64>) -> Brep {
    let step = 0.04;
    // the bump's four cubics by their control points, in sixths of its height
    let raised = |i: usize| match i {
        69 => [0.0, 0.0, 0.0, 1.0],
        70 => [1.0, 2.0, 4.0, 4.0],
        71 => [4.0, 4.0, 2.0, 1.0],
        72 => [1.0, 0.0, 0.0, 0.0],
        _ => [0.0; 4],
    };
    let mut segs: Vec<Segment> = match bump {
        None => vec![line([0.0, 0.0], [8.0, 0.0])],
        Some(height) => (0..200_u32)
            .map(|i| {
                let [start, c1, c2, end] = core::array::from_fn(|k| {
                    let x = step * (f64::from(i) + [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0][k]);
                    Point2::new(x, height * raised(i as usize)[k] / 6.0)
                });
                Segment::Cubic { start, c1, c2, end }
            })
            .collect(),
    };
    let far = segs.len();
    let corners = [[8.0, 0.0], [8.0, -4.0], [0.0, -4.0], [0.0, 0.0]];
    segs.extend(corners.windows(2).map(|w| line(w[0], w[1])));
    let joins = vec![
        (0..segs.len())
            .map(|i| i > 0 && i < far)
            .collect::<Vec<_>>(),
    ];
    let at = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(10.0));
        scx_make::extrude_joined(&region, &joins, &at, span, cx)
            .unwrap()
            .body
    })
}

/// A round whose ball would rest past the far side of its top keeps no edge of the wall: the straight far side is
/// kept, one with a small bump is rolled past and said to be, and neither takes a round of 50 (a ball once stood on
/// the top's plane beyond the wall and on its foot).
#[test]
fn a_round_does_not_rest_past_a_far_side_with_a_small_bump() {
    let r = 11.0_f64;
    // the ball's centre is `r` in from the picked wall and `r` below the top; `u` is the way back from it
    let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    let near = r - 4.0;
    let level = (r * r - near * near).sqrt();
    let foot = (r * r - (r - 10.0) * (r - 10.0)).sqrt();
    // kept, the ball stands on the wall and the far edge instead: its centre `level` below the top
    let kept = 8.0 * (4.0 * (10.0 - level) + under(r) - under(near));
    let rolled = 8.0 * (under(foot) - under(near) - (r - 10.0) * (foot - near));
    // a uniform cubic's control point raised `h` adds its spacing times `h`, up to the round there
    let bump = 0.003;
    let added = 0.04 * bump * (level - (r - 10.0));
    let mut wrong = Vec::new();
    let mut refusals = Vec::new();
    for (height, want, says) in [
        (None, kept, vec![]),
        (
            Some(bump),
            rolled + added,
            vec![NotHonoured::EdgeRolledPast],
        ),
    ] {
        let b = wall_with_a_bump(height);
        let e = edge_at(&b, [4.0, -4.0, 10.0]);
        match blended(&b, e, Size::Radius(mm(r)), &keeping()) {
            Ok((o, said)) => {
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                if (vol(&o) - want).abs() > 1e-6 || said != says || !report.is_clean() {
                    wrong.push(format!("{height:?}: {} for {want}, {said:?}", vol(&o)));
                }
            }
            Err(x) => wrong.push(format!("{height:?}: {x}")),
        }
        match blended(&b, e, Size::Radius(mm(50.0)), &keeping()) {
            Ok((o, said)) => wrong.push(format!("{height:?} at 50: {}, {said:?}", vol(&o))),
            Err(x) => refusals.push(x),
        }
    }
    if let [a, b] = &refusals[..]
        && core::mem::discriminant(a) != core::mem::discriminant(b)
    {
        wrong.push(format!("at 50: {a}, but {b}"));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round over a triangular top is cut by the two end walls where they meet, short of the line its ball rests on:
/// it keeps the wall's far edge.
#[test]
fn a_round_past_the_apex_of_a_triangular_top_keeps_the_walls_far_edge() {
    let (r, deep) = (9.0_f64, 8.0);
    let b = extrude_xy(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [5.0, deep]]),
        Vec::new(),
        0.0,
        5.0,
    );
    let e = edge_at(&b, [5.0, 0.0, 5.0]);
    let (o, said) = blended(&b, e, Size::Radius(mm(r)), &keeping()).unwrap();
    // the ball's centre is `r` below the top and `line` in from the wall; `u` is the way back from it, where
    // the top is `10 (deep - line + u) / deep` wide and the round's height is over the wall's foot
    let line = (r * r - (r - 5.0) * (r - 5.0)).sqrt();
    let left = |u: f64| {
        let root = (r * r - u * u).sqrt();
        let height = 0.5 * (u * root + r * r * fmath::asin(u / r)) - (r - 5.0) * u;
        let moment = -root * root * root / 3.0 - 0.5 * (r - 5.0) * u * u;
        10.0 / deep * ((deep - line) * height + moment)
    };
    let want = left(line) - left(line - deep);
    assert!(
        line > deep && (vol(&o) - want).abs() < 1e-6,
        "{} for {want}",
        vol(&o)
    );
    assert!(said.is_empty(), "{said:?}");
    let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:.300?}");
}

/// A wall 8 long and 3.9 thick at its ends, `h` high, its top's far side two arcs that bulge by 0.1 and 0.7 and
/// meet in the middle; and how thick it is at `x`.
fn wall_with_two_bows(h: f64) -> (Brep, impl Fn(f64) -> f64) {
    let bow = |sag: f64| (4.0 + sag * sag) / (2.0 * sag);
    let side = |mid: f64, sag: f64| {
        let r = bow(sag);
        let half = fmath::asin(2.0 / r);
        arc([mid, 3.9 + sag - r], r, PI / 2.0 - half, 2.0 * half)
    };
    let plan = vec![
        line([0.0, 0.0], [8.0, 0.0]),
        line([8.0, 0.0], [8.0, 3.9]),
        side(6.0, 0.1),
        side(2.0, 0.7),
        line([0.0, 3.9], [0.0, 0.0]),
    ];
    let thick = move |x: f64| {
        let (mid, sag) = if x > 4.0 { (6.0, 0.1) } else { (2.0, 0.7) };
        let r = bow(sag);
        3.9 + sag - r + (r * r - (x - mid) * (x - mid)).sqrt()
    };
    (extrude_xy(plan, Vec::new(), 0.0, h), thick)
}

/// What a round of `r` rolled past both far edges leaves of a wall `h` high, 8 long and `thick` thick.
fn left_rolled_past(r: f64, h: f64, thick: impl Fn(f64) -> f64) -> f64 {
    let area = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    // under the ball from where it is above the wall's foot
    let from = r - (r * r - (r - h) * (r - h)).sqrt();
    let left = |d: f64| area(r - from) - area(r - d) - (r - h) * (d - from);
    integral(0.0, 4.0, |x| left(thick(x))) + integral(4.0, 8.0, |x| left(thick(x)))
}

/// The reading of where the ball would rest does not hang on where two arcs of the far side meet: a joint half way
/// along the wall was counted once for two, and the ball stood on nothing. Nor does it rest past a far side of
/// two straight edges that meet at a point (docs/12 `keep-edges-ball-rests-past-the-face`). Rolled past, and said, in
/// both modes.
#[test]
fn a_round_does_not_rest_past_a_far_side_in_two_pieces() {
    let mut wrong = Vec::new();
    for (h, r) in [(10.0, 11.0_f64), (10.0, 20.0), (3.0, 6.0)] {
        let (bows, thick) = wall_with_two_bows(h);
        let plan = [[0.0, 0.0], [8.0, 0.0], [8.0, 4.0], [4.0, 4.3], [0.0, 4.0]];
        let point = extrude_xy(polygon(&plan), Vec::new(), 0.0, h);
        let to_point = |x: f64| 4.3 - 0.075 * (x - 4.0).abs();
        for (what, b, want) in [
            ("bows", &bows, left_rolled_past(r, h, thick)),
            ("point", &point, left_rolled_past(r, h, to_point)),
        ] {
            let e = edge_at(b, [3.0, 0.0, h]);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                match law_round(b, e, r, EdgeOverflow::KeepEdges, proofs) {
                    Ok((took, true)) if (vol(b) - took - want).abs() < 1e-6 => {}
                    other => wrong.push(format!("{what}, {r} on {h}: {other:?}, {want} left")),
                }
            }
        }
    }
    let (b, _) = wall_with_two_bows(10.0);
    let e = edge_at(&b, [3.0, 0.0, 10.0]);
    let at_50 = blended(&b, e, Size::Radius(mm(50.0)), &keeping());
    if !matches!(at_50, Err(InsertError::TooLarge { .. })) {
        wrong.push(format!("at 50: {at_50:?}"));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Whether the ball rests is asked on the call's budget: with less than it takes the round is refused as out of
/// budget, never kept nor rolled past in silence.
#[test]
fn a_budget_that_ends_in_the_reading_of_a_rest_is_not_an_answer() {
    let (b, _) = wall_with_two_bows(3.0);
    let ask = [BlendAsk {
        edges: vec![edge_at(&b, [3.0, 0.0, 3.0])],
        size: Size::Radius(mm(6.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let mut whole = PlainCx::new();
    blend_with(&b, &ask, &keeping(), &mut whole.cx(&doc)).unwrap();
    let to = whole.charged();
    let past = WarningKind::PickNotHonoured {
        why: NotHonoured::EdgeRolledPast,
    };
    let (mut given, mut out) = (0, 0);
    for limit in (0..to)
        .step_by(1 + usize::try_from(to / 400).unwrap())
        // and one with room to spare: a search asks for more in hand than it spends
        .chain([1 << 20])
    {
        let mut cx = PlainCx::with_budget(limit);
        match blend_with(&b, &ask, &keeping(), &mut cx.cx(&doc)) {
            Ok(d) => {
                given += 1;
                let said = &d.done.report.warnings;
                assert!(said.iter().any(|w| w.kind == past), "{limit}: {said:?}");
            }
            Err(e) => {
                out += 1;
                let e = format!("{e:?}");
                assert!(e.contains("Exhausted"), "{limit} of {to}: {e:.300}");
            }
        }
    }
    assert!(given > 0 && out > 100, "{given} given, {out} out of budget");
}

/// A triangular top whose one side is drawn in two pieces keeps the wall's far edge as one drawn whole does,
/// whether the ball rests past the apex, on the top beyond the split, or before it.
#[test]
fn a_triangular_top_with_a_side_in_two_pieces_keeps_as_one_in_one() {
    let (deep, high) = (8.0, 5.0);
    let whole = [[0.0, 0.0], [10.0, 0.0], [5.0, deep]];
    let split = [[0.0, 0.0], [10.0, 0.0], [7.5, 4.0], [5.0, deep]];
    let mut wrong = Vec::new();
    for r in [5.2_f64, 6.0, 7.0, 9.0] {
        let line = (r * r - (r - high) * (r - high)).sqrt();
        // what stands under the ball from `line` in to where the top ends, and the wall whole past it
        let left = |u: f64| {
            let root = (r * r - u * u).sqrt();
            let height = 0.5 * (u * root + r * r * fmath::asin(u / r)) - (r - high) * u;
            let moment = -root * root * root / 3.0 - 0.5 * (r - high) * u * u;
            10.0 / deep * ((deep - line) * height + moment)
        };
        let past = (deep - line).max(0.0);
        let want = left(line) - left((line - deep).max(0.0)) + high * 5.0 / deep * past * past;
        for (what, plan) in [("whole", &whole[..]), ("split", &split[..])] {
            let exact = extrude_xy(polygon(plan), Vec::new(), 0.0, high);
            let nets = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
            for (on, b) in [("planes", &exact), ("nets", &nets)] {
                let e = edge_at(b, [5.0, 0.0, high]);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    match law_round(b, e, r, EdgeOverflow::KeepEdges, proofs) {
                        Ok((took, false)) if (vol(b) - took - want).abs() < 1e-6 => {}
                        other => {
                            wrong.push(format!("{what}, {on}, at {r}: {other:?}, {want} left"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Rows `PF10358` and `PF9234`: the wall with two bows, its picked edge going on in an arc of 30. The round's ball
/// rests on nothing, so it cannot keep the wall's foot: asked to stop square there and keep it, it is refused
/// by that foot's name; asked to roll past, it takes the section over the picked edge alone; asked for
/// nothing, it rolls past and says so.
#[test]
fn a_stop_beside_a_ball_that_rests_on_nothing_is_refused_by_the_foot_s_name() {
    let bow = |mid: f64, sag: f64| {
        let r = (4.0 + sag * sag) / (2.0 * sag);
        let half = fmath::asin(2.0 / r);
        arc([mid, 3.9 + sag - r], r, PI / 2.0 - half, 2.0 * half)
    };
    let rise = 30.0 - (900.0_f64 - 16.0).sqrt();
    for (h, r) in [(10.0, 11.0_f64), (3.0, 6.0)] {
        let plan = vec![
            line([0.0, 0.0], [8.0, 0.0]),
            arc([8.0, 30.0], 30.0, -PI / 2.0, fmath::asin(4.0 / 30.0)),
            line([12.0, rise], [12.0, 3.9]),
            line([12.0, 3.9], [8.0, 3.9]),
            bow(6.0, 0.1),
            bow(2.0, 0.7),
            line([0.0, 3.9], [0.0, 0.0]),
        ];
        let b = extrude_xy(plan, Vec::new(), 0.0, h);
        let (_, thick) = wall_with_two_bows(h);
        let top = integral(0.0, 4.0, &thick) + integral(4.0, 8.0, &thick);
        let want = top * h - left_rolled_past(r, h, thick);
        let (e, foot) = (edge_at(&b, [3.0, 0.0, h]), edge_at(&b, [3.0, 0.0, 0.0]));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let round = |ends, edge_overflow| {
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let ask = [BlendAsk {
                    edges: vec![e],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                }];
                let opts = BlendOptions {
                    ends,
                    edge_overflow,
                    ..BlendOptions::default()
                };
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                blend_with(&b, &ask, &opts, cx)
            };
            let kept = round(EndStyle::Square, EdgeOverflow::KeepEdges).map(|d| vol(&d.done.body));
            assert!(
                matches!(&kept, Err(InsertError::Unrolled { why: RollWhy::FarEdge { edge }, .. }) if *edge == foot),
                "{r} on {h}, {proofs:?}: {kept:?}"
            );
            let past = round(EndStyle::Square, EdgeOverflow::RollPast).unwrap();
            let took = vol(&b) - vol(&past.done.body);
            assert!((took - want).abs() < 1e-6, "{r} on {h}: {took}, {want}");
            let before = round(EndStyle::AsBefore, EdgeOverflow::KeepEdges).unwrap();
            let past = WarningKind::PickNotHonoured {
                why: NotHonoured::EdgeRolledPast,
            };
            let said = &before.done.report.warnings;
            assert!(said.iter().any(|w| w.kind == past), "{said:?}");
        }
    }
}
