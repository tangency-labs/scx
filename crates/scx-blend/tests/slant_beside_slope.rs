// Written for solidcorex. Apache-2.0.
//! Two edges of a slanted face blended together where both end beside a shallow slope (row `PF13424`).
//!
//! A block 96 x 36 x 18 whose top falls behind `y` = 8 right of `x` = 66; a slanted face through the slope's
//! side ends it there. The slanted face's top and back edges meet in a corner, and both end on the foot of the
//! slope. What the blend leaves is the block cut by the slanted face alone, its two edges blended, joined with
//! all that stands under the slope's own plane: the blend ends on that plane, carried on under the face.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EndAt, EndStyle, InsertError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Span};

use crate::sc::b3::{chamfer_ask, edge_at, round_ask};
use crate::sc::{
    common, cut, cylinder, extrude_in, frame, mm, polygon, sound, union, vol, with_cx,
};

/// The profile `ring` in `y` and `z` along `x`, from `x[0]` to `x[1]`.
fn along_x(ring: &[[f64; 2]], x: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(polygon(ring), Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    made::extrude(&region, &frame, Span::new(mm(x[0]), mm(x[1])), &doc)
        .unwrap()
        .body
}

/// The slope of `degrees`, turned over the middle of the block where `turned`.
struct Part {
    fall: f64,
    turned: bool,
}

impl Part {
    fn new(degrees: f64, turned: bool) -> Self {
        let fall = scx_num::fmath::tan(degrees.to_radians());
        Self { fall, turned }
    }

    fn at(&self, x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(if self.turned { 96.0 - x } else { x }, y, z)
    }

    /// All that stands under the slanted face's plane.
    fn under_the_face(&self) -> Brep {
        let down = Vec3::from(Vec3::new(0.0, 1.0, -self.fall).normalized().unwrap());
        let level = self.at(42.0, 42.0, 18.0) - self.at(66.0, 8.0, 18.0);
        let up = Vec3::from(down.cross(level).normalized().unwrap());
        let up = if up.z < 0.0 { -up } else { up };
        let corner = self.at(66.0, 8.0, 18.0) - (up + down + up.cross(down)) * 200.0;
        let frame = Frame::new(corner, up, down).unwrap();
        let size = [400.0, 400.0, 200.0].map(mm);
        with_cx(|cx| scx_make::block(&frame, size, cx))
            .unwrap()
            .body
    }

    /// The part, the block cut by the slanted face alone, and the block under the slope.
    fn bodies(&self) -> [Brep; 3] {
        let end = 18.0 - 28.0 * self.fall;
        let block = along_x(
            &[[0.0, 0.0], [36.0, 0.0], [36.0, 18.0], [0.0, 18.0]],
            [0.0, 96.0],
        );
        let sloped = along_x(
            &[
                [0.0, 0.0],
                [36.0, 0.0],
                [36.0, end],
                [8.0, 18.0],
                [0.0, 18.0],
            ],
            [0.0, 96.0],
        );
        let cut_off = common(&block, &self.under_the_face());
        let far = 18.0 - 48.0 * self.fall;
        let over = along_x(
            &[[8.0, 18.0], [56.0, far], [56.0, 33.0], [8.0, 33.0]],
            if self.turned {
                [-20.0, 76.0]
            } else {
                [20.0, 116.0]
            },
        );
        let part = cut(&block, &cut(&over, &self.under_the_face()));
        [part, cut_off, sloped]
    }

    /// The slanted face's top and back edges.
    fn picks(&self) -> [Point3; 2] {
        // the back edge starts where the top one meets the block's back, at `x` = 46.2353
        let corner = 42.0 + 24.0 * 6.0 / 34.0;
        let middle = 0.5 * (corner + 66.0);
        [
            self.at(middle, 22.0, 18.0),
            self.at(middle, 36.0, 18.0 - 14.0 * self.fall),
        ]
    }
}

fn ask(body: &Brep, picks: [Point3; 2], size: f64, round: bool) -> BlendAsk {
    let edges = picks.map(|p| edge_at(body, p)).to_vec();
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

/// `body` with the two edges blended, checked in full; what it takes.
fn takes(body: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<(Brep, f64), InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(body, &[ask], &BlendOptions::default(), &mut cx);
    let made = made?.done.body;
    sound("blended", &made);
    let taken = vol(body) - vol(&made);
    Ok((made, taken))
}

/// What the blend leaves, built without one that ends beside the slope: see the module.
fn left(part: &Part, size: f64, round: bool) -> Brep {
    let [_, cut_off, sloped] = part.bodies();
    let ask = ask(&cut_off, part.picks(), size, round);
    union(&takes(&cut_off, ask, Proofs::Sample).unwrap().0, &sloped)
}

/// The blend of both edges of `body` against what it should leave: the volume, and every corner.
fn holds(
    part: &Part,
    (what, body): (&str, &Brep),
    (size, round): (f64, bool),
    proofs: Proofs,
) -> Result<f64, String> {
    let want = left(part, size, round);
    let mut takes_so = f64::NAN;
    for turned in [false, true] {
        let mut ask = ask(body, part.picks(), size, round);
        if turned {
            ask.edges.reverse();
        }
        let (made, taken) = takes(body, ask, proofs).map_err(|e| format!("{what}: {e}"))?;
        let off = vol(&made) - vol(&want);
        if off.abs() > 1e-4 {
            return Err(format!("{what}: {off:e} more than it should leave"));
        }
        for v in made.vertices() {
            let near = |w: scx_brep::Vertex<'_>| (w.point() - v.point()).length() < 1e-4;
            if !want.vertices().any(near) {
                return Err(format!("{what}: a corner at {:?}", v.point()));
            }
        }
        takes_so = taken;
    }
    Ok(takes_so)
}

/// Slopes of 3 to 7 degrees, where the slope's foot runs back over the back edge's end: both edges end on the
/// slope's plane, in either order of the picks, on planes and on nets, and on the part turned over.
#[test]
fn two_edges_of_a_slanted_face_end_on_the_slope_beside_it() {
    let mut wrong = Vec::new();
    for degrees in [3.0, 5.0, 7.0] {
        for turned in [false, true] {
            let part = Part::new(degrees, turned);
            let [planes, ..] = part.bodies();
            let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
            for (size, round) in [
                (0.4, true),
                (1.0, true),
                (2.0, true),
                (0.4, false),
                (2.0, false),
            ] {
                let bodies = [
                    ("planes", &planes, Proofs::Sample),
                    ("planes, proved", &planes, Proofs::Prove),
                    ("nets", &nets, Proofs::Sample),
                ];
                for (on, body, proofs) in bodies {
                    let what = format!("{on} {degrees} {size} round {round} turned {turned}");
                    let got = holds(&part, (&what, body), (size, round), proofs);
                    wrong.extend(got.err());
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// What the round takes, by an integral over columns worked out apart from the kernel (to 5e-5).
#[test]
fn the_round_takes_what_the_integral_says() {
    for (degrees, r, want) in [
        (3.0, 1.0, 3.73468),
        (5.0, 0.4, 0.55632),
        (5.0, 1.0, 3.46184),
        (5.0, 2.0, 13.74647),
        (7.0, 1.0, 3.22276),
    ] {
        let part = Part::new(degrees, false);
        let [body, ..] = part.bodies();
        let got = holds(&part, ("planes", &body), (r, true), Proofs::Sample).unwrap();
        assert!((got - want).abs() < 5e-5, "{degrees} {r}: {got} for {want}");
    }
}

/// On a slope of 1 or 2 degrees the slope's plane cuts a large blend many sizes on, past the corner where the
/// picked edges meet: it holds the blend there too.
#[test]
fn a_slight_slope_holds_a_large_blend_past_the_corner() {
    for (degrees, size) in [(1.0, 1.0), (1.0, 2.0), (2.0, 2.0), (2.0, 3.0)] {
        let part = Part::new(degrees, false);
        let [body, ..] = part.bodies();
        for round in [true, false] {
            let what = format!("{degrees} {size} round {round}");
            holds(&part, (&what, &body), (size, round), Proofs::Sample).unwrap();
        }
    }
}

/// The block from `lo` to `hi`.
fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| scx_make::block(&frame, size, cx))
        .unwrap()
        .body
}

/// The picks of a request, each with whether the sloping or leaning wall ends it.
type Held = [(Point3, bool)];

/// `plain` with `wall` joined, and then `block` where there is one, its edges at `picks` blended in either order.
/// What is left should be the blend of them all on `plain` alone, with what the blend of the picks `wall` doesn't
/// end leaves of the wall, and the block. `None` where it is, else how it is not.
fn beside_a_wall(
    plain: &Brep,
    walls: (&Brep, Option<&Brep>),
    picks: &Held,
    size: (f64, bool),
) -> Option<String> {
    let orders = beside_a_wall_or_refused(plain, walls, picks, size, |_| false);
    orders.into_iter().flatten().next()
}

/// As [`beside_a_wall`], of each order by itself, where a refusal that `may` takes is as good as the body.
fn beside_a_wall_or_refused(
    plain: &Brep,
    (wall, block): (&Brep, Option<&Brep>),
    picks: &Held,
    (size, round): (f64, bool),
    may: fn(&InsertError) -> bool,
) -> [Option<String>; 2] {
    let ask = |body: &Brep, all: bool, turned: bool| {
        let of = picks.iter().filter(|(_, held)| all || !held);
        let mut edges: Vec<_> = of.map(|&(p, _)| edge_at(body, p)).collect();
        if turned {
            edges.reverse();
        }
        if round {
            round_ask(edges, size)
        } else {
            chamfer_ask(edges, size)
        }
    };
    let on_plain = |all: bool| {
        let made = takes(plain, ask(plain, all, false), Proofs::Sample);
        made.unwrap().0
    };
    let kept = if picks.iter().all(|&(_, held)| held) {
        wall.clone()
    } else {
        // (the wall itself stands outside `plain`; under the face it keeps what the other picks leave)
        union(&cut(wall, plain), &common(wall, &on_plain(false)))
    };
    let (mut part, mut want) = (union(plain, wall), union(&on_plain(true), &kept));
    if let Some(block) = block {
        (part, want) = (union(&part, block), union(&want, block));
    }
    [false, true].map(|turned| {
        let made = match takes(&part, ask(&part, true, turned), Proofs::Sample) {
            Ok((made, _)) => made,
            Err(e) if may(&e) => return None,
            Err(e) => return Some(format!("turned {turned}: {e}")),
        };
        let off = vol(&made) - vol(&want);
        let near = |p: Point3| want.vertices().any(|w| (w.point() - p).length() < 1e-4);
        let stray = made.vertices().find(|v| !near(v.point()));
        (off.abs() > 1e-4 || stray.is_some()).then(|| {
            format!(
                "turned {turned}: {off:.6}, {:?}",
                stray.map(scx_brep::Vertex::point)
            )
        })
    })
}

const SIZES: [(f64, bool); 4] = [(0.5, true), (1.0, true), (2.0, true), (1.0, false)];

/// A ledge in the corner of a block, both its outer edges ended by one wall on one foot: a flat wall at 30 to 120
/// degrees holds both blends on its plane, a round post on its arc holds each past its own end.
#[test]
fn a_ledge_before_a_flat_wall_or_a_round_post() {
    let mut wrong = Vec::new();
    let plain = boxed([0.0; 3], [20.0, 20.0, 10.0]);
    let tall = boxed([0.0; 3], [20.0, 20.0, 20.0]);
    let ledge = [[20.0, 17.0], [17.0, 20.0]].map(|[x, y]| (Point3::new(x, y, 10.0), true));
    let mut walls = Vec::new();
    for lean in [30.0_f64, 60.0, 80.0, 90.0, 100.0, 120.0] {
        let angle = lean.to_radians();
        let (s, c) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (out, along) = (Vec3::new(h * s, h * s, c), Vec3::new(h, -h, 0.0));
        let foot = Point3::new(16.0, 16.0, 10.0);
        let corner = foot - (out + along + out.cross(along)) * 100.0;
        let frame = Frame::new(corner, out, along).unwrap();
        let half = with_cx(|cx| scx_make::block(&frame, [200.0, 200.0, 100.0].map(mm), cx));
        walls.push((format!("flat {lean}"), half.unwrap().body));
    }
    let upright = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let post = with_cx(|cx| scx_make::cylinder(&upright, mm(24.0), mm(20.0), cx));
    walls.push(("post".to_owned(), post.unwrap().body));
    for (what, wall) in &walls {
        let wall = common(&tall, wall);
        for set in SIZES {
            let got = beside_a_wall(&plain, (&wall, None), &ledge, set);
            wrong.extend(got.map(|got| format!("{what} {set:?}: {got}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The slope ends the slanted face's top edge alone: the other pick meets that one at the corner and turns away, the
/// back edge onto an upright block, or the block's own back edge, which shares the corner's vertex and not the face.
/// The slope holds no blend but the top edge's, and that on its whole plane, also where the plane is less deep under
/// the corner than the blends are high (row `PF13923`), and on the part turned over.
#[test]
fn a_slope_holds_no_pick_that_ends_elsewhere() {
    let mut wrong = Vec::new();
    for degrees in [1.0, 2.0, 3.0, 5.0, 12.0] {
        for turned in [false, true] {
            let beside = Beside::new(degrees, turned);
            for set in SIZES {
                for (what, other, block) in beside.others() {
                    // (beside the block's own back edge these are refused, here as before this rule: an edge at
                    // the corner can't be trimmed back)
                    // (the rounds of 1 at 1 degree and of 2 at 2 degrees are refused since the rails' ends are searched
                    // for (#4026); they came out wrong without a word before, and right with this rule alone)
                    let refused = [
                        (1.0, (0.5, true)),
                        (1.0, (1.0, true)),
                        (1.0, (1.0, false)),
                        (2.0, (1.0, true)),
                        (2.0, (1.0, false)),
                        (2.0, (2.0, true)),
                        (3.0, (2.0, true)),
                    ];
                    let picks = [(beside.top, true), (other, false)];
                    let [_, cut_off, sloped] = &beside.bodies;
                    // (never another refusal, nor a body that is not the one by hand)
                    let may: fn(&InsertError) -> bool =
                        if block.is_none() && refused.contains(&(degrees, set)) {
                            |e| matches!(e, InsertError::Trim { .. })
                        } else {
                            |_| false
                        };
                    let walls = (sloped, block);
                    let got = beside_a_wall_or_refused(cut_off, walls, &picks, set, may);
                    let got = got.into_iter().flatten();
                    wrong
                        .extend(got.map(|got| format!("{what} {degrees} {turned} {set:?}: {got}")));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A slanted face beside a slope, and an upright block on the back edge's end.
struct Beside {
    bodies: [Brep; 3],
    block: Brep,
    top: Point3,
    back: Point3,
    behind: Point3,
}

impl Beside {
    fn new(degrees: f64, turned: bool) -> Self {
        let part = Part::new(degrees, turned);
        let corner = 42.0 + 24.0 * 6.0 / 34.0;
        let down = 28.0 * part.fall * (50.0 - corner) / (66.0 - corner);
        let x = if turned { [0.0, 36.0] } else { [60.0, 96.0] };
        Self {
            bodies: part.bodies(),
            block: boxed([x[0], 30.0, 0.0], [x[1], 36.0, 30.0]),
            top: part.picks()[0],
            back: part.at(50.0, 36.0, 18.0 - down),
            behind: part.at(20.0, 36.0, 18.0),
        }
    }

    /// The other picks at the corner, each with what stands on its end.
    fn others(&self) -> [(&'static str, Point3, Option<&Brep>); 2] {
        [
            ("block", self.back, Some(&self.block)),
            ("behind", self.behind, None),
        ]
    }

    /// The part with the block.
    fn part(&self) -> Brep {
        let [_, cut_off, sloped] = &self.bodies;
        union(&union(cut_off, sloped), &self.block)
    }
}

/// `body` with the picks blended in turn, every size its own ask, under `style`; what is left of it.
fn blended(
    body: &Brep,
    picks: &[(Point3, f64)],
    round: bool,
    (style, proofs): (EndStyle, Proofs),
) -> Result<Brep, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let one = picks.iter().all(|p| p.1 == picks[0].1);
    let ask = |on: &[(Point3, f64)]| {
        let edges = on.iter().map(|p| edge_at(body, p.0)).collect();
        if round {
            round_ask(edges, on[0].1)
        } else {
            chamfer_ask(edges, on[0].1)
        }
    };
    let asks: Vec<BlendAsk> = if one {
        vec![ask(picks)]
    } else {
        picks.chunks(1).map(ask).collect()
    };
    let opts = BlendOptions {
        ends: style,
        ..BlendOptions::default()
    };
    let made = blend_with(body, &asks, &opts, &mut cx)?;
    sound("blended", &made.done.body);
    Ok(made.done.body)
}

/// The top edge ends on the slope, the back edge on an upright block: the volumes of issue 4642.
#[test]
fn a_slight_slope_holds_the_top_edge_and_a_block_the_back_edge() {
    let old = EndStyle::AsBefore;
    for (degrees, size, round, want) in [
        (1.0, 0.5, true, 64_640.302_5),
        (1.0, 1.0, true, 64_636.709_4),
        (1.0, 2.0, true, 64_620.264_4),
        (1.0, 1.0, false, 64_628.152_3),
        (2.0, 2.0, true, 64_465.191_7),
        (3.0, 2.0, true, 64_308.744_7),
        (3.0, 2.0, false, 64_273.482_0),
    ] {
        let beside = Beside::new(degrees, false);
        let part = beside.part();
        let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
        for (what, body, how) in [
            ("sample", &part, (old, Proofs::Sample)),
            ("prove", &part, (old, Proofs::Prove)),
            ("square", &part, (EndStyle::Square, Proofs::Sample)),
            ("nets", &nets, (old, Proofs::Sample)),
        ] {
            // (a chamfer of the two on nets is refused at the corner, here as before this rule)
            if what == "nets" && !round {
                continue;
            }
            for picks in [[beside.top, beside.back], [beside.back, beside.top]] {
                let got = blended(body, &picks.map(|p| (p, size)), round, how);
                let got = match got {
                    Ok(got) => vol(&got),
                    Err(e) => panic!("{what} {degrees} {size} {round}: {e}"),
                };
                assert!(
                    (got - want).abs() < 1e-4,
                    "{what} {degrees} {size} {round}: {got}"
                );
            }
        }
    }
}

/// With the block's own back edge picked too, the back edge's blend runs through the corner, and nothing goes on past
/// it for the slope to hold: the three build as they did.
#[test]
fn three_picks_at_the_corner_build() {
    let beside = Beside::new(1.0, false);
    let [_, cut_off, sloped] = &beside.bodies;
    let picks = [
        (beside.top, true),
        (beside.back, false),
        (beside.behind, false),
    ];
    for set in SIZES {
        let got = beside_a_wall(cut_off, (sloped, Some(&beside.block)), &picks, set);
        assert!(got.is_none(), "{set:?}: {got:?}");
    }
}

/// The top edge in two pieces, both picked, is held as the whole one is, and so is one of another size than the back
/// edge.
#[test]
fn a_parted_edge_and_unlike_sizes_are_held_too() {
    let old = (EndStyle::AsBefore, Proofs::Sample);
    let beside = Beside::new(1.0, false);
    let [_, cut_off, sloped] = &beside.bodies;
    let part = beside.part();
    let whole = blended(&part, &[(beside.top, 2.0), (beside.back, 2.0)], true, old).unwrap();

    let e = edge_at(&part, beside.top);
    let Some(scx_brep::EdgeShape::Curve { interval, .. }) = part.edge(e).map(scx_brep::Edge::shape)
    else {
        panic!("the top edge has no curve")
    };
    let at = interval.evaluate(0.4);
    let (doc, mut draft) = (Document::default(), part.clone().into_draft());
    draft.split_edge(e, at).unwrap();
    let parted = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let (corner, foot) = (
        Point3::new(46.235_294, 36.0, 18.0),
        Point3::new(66.0, 8.0, 18.0),
    );
    let along = |s: f64| (corner + (foot - corner) * s, 2.0);
    for picks in [
        [along(0.05), along(0.95), (beside.back, 2.0)],
        [(beside.back, 2.0), along(0.95), along(0.05)],
    ] {
        let got = blended(&parted, &picks, true, old).unwrap();
        assert!((vol(&got) - vol(&whole)).abs() < 1e-4, "{}", vol(&got));
    }

    let (top, back) = ((beside.top, 0.6), (beside.back, 1.0));
    let all = blended(cut_off, &[top, back], false, old).unwrap();
    let one = blended(cut_off, &[back], false, old).unwrap();
    let kept = union(&cut(sloped, cut_off), &common(sloped, &one));
    let want = vol(&union(&union(&all, &kept), &beside.block));
    for picks in [[top, back], [back, top]] {
        let got = blended(&part, &picks, false, old).unwrap();
        assert!((vol(&got) - want).abs() < 1e-4, "{} for {want}", vol(&got));
    }
}

/// What one blend of the two picks leaves names every face it made: each by its pick, in the order the picks stand
/// in, and at the end of each pick its own faces. In one ask or two, whichever pick is first.
#[test]
fn the_held_blend_names_the_faces_of_both_picks() {
    for (degrees, size, round) in [(1.0, 2.0, true), (2.0, 2.0, true), (1.0, 1.0, false)] {
        let beside = Beside::new(degrees, false);
        let part = beside.part();
        let flat = |body: &Brep| -> Vec<Vec3> {
            let on = body.faces().filter_map(scx_brep::Face::outward_flat);
            on.map(|(_, n)| n).collect()
        };
        let edges = [beside.top, beside.back].map(|p| edge_at(&part, p));
        let sized = |on: &[scx_brep::EdgeId]| {
            if round {
                round_ask(on.to_vec(), size)
            } else {
                chamfer_ask(on.to_vec(), size)
            }
        };
        // the part's flat faces, and the flat end the back edge's blend alone has at the corner, which stands under
        // the slope's plane here too: an end is no face of a pick
        let mut given = flat(&part);
        let lone = with_cx(|cx| {
            let asks = [sized(&edges[1..])];
            blend_with(&part, &asks, &BlendOptions::default(), cx).unwrap()
        });
        let of_lone = |n: &Vec3| {
            let mut made = lone
                .made
                .iter()
                .filter_map(|m| lone.done.body.face(m.face()));
            made.any(|f| {
                f.outward_flat()
                    .is_some_and(|(_, m)| m.cross(*n).length() <= 1e-9)
            })
        };
        given.extend(flat(&lone.done.body).into_iter().filter(|n| !of_lone(n)));
        for (order, apart) in [
            ([0, 1], false),
            ([1, 0], false),
            ([0, 1], true),
            ([1, 0], true),
        ] {
            let what = format!("{degrees} {size} {round} {order:?} {apart}");
            let picks = order.map(|i| edges[i]);
            let asks: Vec<BlendAsk> = if apart {
                picks.chunks(1).map(sized).collect()
            } else {
                vec![sized(&picks)]
            };
            let (doc, settings) = (
                Document::default(),
                Settings::new().with_proofs(Proofs::Sample),
            );
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend_with(&part, &asks, &BlendOptions::default(), &mut cx).unwrap();
            let body = &got.done.body;
            sound(&what, body);

            // every other face is a pick's, and named once
            let mut new: Vec<scx_brep::FaceId> = body
                .faces()
                .filter(|f| {
                    let flat = f.outward_flat();
                    flat.is_none_or(|(_, n)| given.iter().all(|g| n.cross(*g).length() > 1e-9))
                })
                .map(scx_brep::Face::id)
                .collect();
            new.sort();
            let mut named: Vec<_> = got.made.iter().map(scx_blend::MadeFace::face).collect();
            named.sort();
            assert_eq!(named, new, "{what}");

            // in the order of the picks, by their own asks, each face made from its pick
            let mut runs: Vec<(scx_brep::EdgeId, usize, usize)> = (got.made.iter())
                .map(|m| (m.edge(), m.ask(), m.chain()))
                .collect();
            runs.dedup();
            let asked: Vec<_> = runs.iter().map(|r| (r.0, r.1)).collect();
            let want = [(picks[0], 0), (picks[1], usize::from(apart))];
            assert_eq!(asked, want, "{what}");
            assert_ne!(runs[0].2, runs[1].2, "{what}");
            for m in &got.made {
                let from = got.done.changes.faces.origins(m.face()).unwrap();
                assert!(
                    from.contains(scx_brep::Origin::Edge(m.edge())),
                    "{what}: {from:?}"
                );
            }

            // each pick has one free end, and its record there has its faces
            assert_eq!(got.ends.len(), 2, "{what}");
            for e in picks {
                let end = got.ends.iter().find(|x| x.edge == e).unwrap();
                let own = got.made.iter().filter(|m| m.edge() == e);
                let own: Vec<_> = own.map(scx_blend::MadeFace::face).collect();
                assert!(!own.is_empty(), "{what}");
                assert_eq!(end.made, own, "{what}");
            }
        }
    }
}

/// On a grant short of its work the held blend is out of budget, and has done little more than the grant: the last
/// step is counted whole. Both orders, one ask and two.
#[test]
fn a_short_grant_of_the_held_blend_is_spent_as_such() {
    let beside = Beside::new(1.0, false);
    let part = beside.part();
    let edges = [beside.top, beside.back].map(|p| edge_at(&part, p));
    for (order, apart) in [
        ([0, 1], false),
        ([1, 0], false),
        ([0, 1], true),
        ([1, 0], true),
    ] {
        let picks = order.map(|i| edges[i]);
        let asks: Vec<BlendAsk> = if apart {
            picks.iter().map(|&e| round_ask(vec![e], 2.0)).collect()
        } else {
            vec![round_ask(picks.to_vec(), 2.0)]
        };
        let on = |grant: u64| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(grant);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(&part, &asks, &BlendOptions::default(), &mut cx);
            (made, scratch.charged())
        };
        let (made, all) = on(u64::MAX);
        assert_eq!(made.unwrap().done.report.work, all, "{order:?} {apart}");
        assert!(on(all).0.is_ok(), "{order:?} {apart}");
        for i in 0..60 {
            let grant = all * i / 60;
            let (made, spent) = on(grant);
            let got = made.map(|_| ()).unwrap_err();
            assert_eq!(got.kind(), ErrorKind::Exhausted, "{grant} of {all}: {got}");
            assert!(spent <= grant + 100, "{spent} on {grant} of {all}");
        }
    }
}

/// What an outline of x and y over the heights `z` shares with one of x and z over the depths `y`.
fn post((plan, z): (&[[f64; 2]], [f64; 2]), (front, y): (&[[f64; 2]], [f64; 2])) -> Brep {
    let (up, out, x) = ([0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let level = extrude_in(
        &frame([0.0; 3], up, x),
        polygon(plan),
        Vec::new(),
        z[0],
        z[1],
    );
    let upright = extrude_in(
        &frame([0.0; 3], out, x),
        polygon(front),
        Vec::new(),
        -y[1],
        -y[0],
    );
    common(&level, &upright)
}

/// A post with two leaning walls on the back edge's end, every face a spline: with a run-on asked there alone, the
/// faces are put on their planes, and there no wall of the post ends the blend any more. The slight slope still
/// holds the corner of the two picks. By hand: both edges rounded on the part without the slope, then the slope's
/// piece with the back edge rounded, then the post.
#[test]
fn nets_put_on_their_planes_are_held_by_the_slope_too() {
    let beside = Beside::new(1.0, false);
    let corner = 42.0 + 24.0 * 6.0 / 34.0;
    // the back edge's height at the post
    let h = 18.0 - 28.0 * fmath::tan(1.0_f64.to_radians()) * (60.0 - corner) / (66.0 - corner);
    let post = post(
        (
            &[[61.6, 32.0], [99.0, 32.0], [99.0, 42.0], [57.6, 42.0]],
            [h - 6.0, h + 6.0],
        ),
        (
            &[
                [58.8, h - 6.0],
                [99.0, h - 6.0],
                [99.0, h + 6.0],
                [61.2, h + 6.0],
            ],
            [32.0, 42.0],
        ),
    );
    let [_, plain, wall] = &beside.bodies;
    let old = (EndStyle::AsBefore, Proofs::Sample);
    let both = blended(plain, &[(beside.top, 1.0), (beside.back, 1.0)], true, old).unwrap();
    let back = blended(plain, &[(beside.back, 1.0)], true, old).unwrap();
    let kept = union(&cut(wall, plain), &common(wall, &back));
    let by_hand = vol(&union(&union(&both, &kept), &post));
    assert!((by_hand - 65_757.368_930_212).abs() < 1e-6, "{by_hand}");

    let part = union(&union(plain, wall), &post);
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    let edge = edge_at(&nets, beside.back);
    let x = |v| nets.vertex(v).unwrap().point().x;
    let [a, b] = nets.edge(edge).unwrap().ends();
    let opts = BlendOptions {
        end_at: vec![EndAt {
            edge,
            vertex: if x(a) > x(b) { a } else { b },
            style: EndStyle::RunOn,
        }],
        ..BlendOptions::default()
    };
    rounds_take_to(&nets, [beside.top, beside.back], &opts, by_hand);
}

/// Rounds the edges at `picks` by 1 in one request, in both orders and with both kinds of proof: a sound body of the
/// volume `want`.
fn rounds_take_to(body: &Brep, [first, second]: [Point3; 2], opts: &BlendOptions, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for picks in [[first, second], [second, first]] {
            let edges = picks.iter().map(|p| edge_at(body, *p)).collect();
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(body, &[round_ask(edges, 1.0)], opts, &mut cx).unwrap();
            sound("two rounds", &made.done.body);
            let left = vol(&made.done.body);
            assert!((left - want).abs() < 1e-6, "{proofs:?} {picks:?}: {left}");
        }
    }
}

/// The rim of a hole near a long leaning wall, and the plate's front edge that ends at a post with two leaning
/// walls, rounded in one request: the rim's round is cut off by its wall, the front's runs on into both walls of the
/// post. By hand over the depth `t`: the round takes `u = 1 - sqrt(2 t - t^2)` of the plate's top there.
#[test]
fn a_rim_by_a_leaning_wall_and_an_edge_into_two_walls_in_one_request() {
    let plate = boxed([0.0, 0.0, -10.0], [200.0, 30.0, 0.0]);
    let wall = [[20.0, 0.0], [30.0, 0.0], [30.0, 10.0], [22.0, 10.0]];
    let wall = along_x(&wall, [0.0, 200.0]);
    let hole = cylinder([106.25, 16.5, -5.0], [0.0, 0.0, 1.0], 3.0, 5.0);
    let post = post(
        (
            &[[20.0, -3.0], [61.2, -3.0], [58.8, 3.0], [20.0, 3.0]],
            [-4.0, 5.0],
        ),
        (
            &[[20.0, -4.0], [59.2, -4.0], [61.0, 5.0], [20.0, 5.0]],
            [-3.0, 3.0],
        ),
    );
    let part = union(&cut(&union(&plate, &wall), &hole), &post);

    // midpoints over the angle, where t = 1 - cos and u = 1 - sin
    let (n, mut takes) = (20_000, 0.0);
    let step = core::f64::consts::FRAC_PI_2 / f64::from(n);
    for i in 0..n {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
        let (t, u) = (1.0 - c, 1.0 - s);
        // the ring about the hole, less what the wall carried on down holds of it
        let (wide, off) = (3.0 + u, 3.5 - 0.2 * t);
        let held = if off < wide {
            wide * wide * fmath::acos(off / wide) - off * (wide * wide - off * off).sqrt()
        } else {
            0.0
        };
        let ring = core::f64::consts::PI * (wide * wide - 9.0) - held;
        // the front edge from the wall of the post that stands farther out, 140 + max(0.4 y, 0.2 t) long
        let turn = u.min(0.5 * t);
        let front = 140.0 * u + 0.2 * t * turn + 0.2 * (u * u - turn * turn);
        takes += (ring + front) * s * step;
    }
    assert!((takes - 34.373_307_154).abs() < 1e-6, "{takes}");

    let opts = BlendOptions {
        ends: EndStyle::RunOn,
        ..BlendOptions::default()
    };
    let picks = [Point3::new(103.25, 16.5, 0.0), Point3::new(130.0, 0.0, 0.0)];
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    for body in [&part, &nets] {
        rounds_take_to(body, picks, &opts, vol(body) - takes);
    }
}
