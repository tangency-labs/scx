// Written for solidcorex. Apache-2.0.
//! A block's lower edge chamfered past a bend of its end walls above which they lean out less (#4681), and past
//! a line that parts an end wall in two faces of one plane (#4597). The body beside the
//! blend is then on the inner side of the lowest part's plane, which ends the blend whatever end style is asked. It
//! was capped square to the edge at the bend or the line.
//!
//! **By hand.** The edge runs along x at the foot of the upright side y = -8. At the height `z` the blend takes
//! its section's width there times the block's length there. Where a wall bends out further above, a style that
//! stops ends on the lowest part's plane carried on.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndStyle, Size, blend_ends, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::arcs_used_up::under;
use crate::chamfer_under_overhang::intersect;
use crate::end_wall_bends::simpson;
use crate::sc::{edge_at, extrude_in, frame, mm, polygon, vol};

/// Half the block's length at its foot, which is half its depth too, and its height.
const HALF: f64 = 8.0;
const TOP: f64 = 9.0;

/// An end wall: from each height on, its angle to the floor in degrees.
type Wall = Vec<(f64, f64)>;

fn bent(below: f64, above: f64) -> Wall {
    vec![(0.0, below), (1.5, above)]
}

/// #4597's wall: one plane up to the bend at 1.5, in two faces that meet at the height `line`.
fn parted(line: f64) -> Wall {
    vec![(0.0, 80.0), (line, 80.0), (1.5, 72.0)]
}

/// How far out the wall stands at the height `z`.
fn out(wall: &[(f64, f64)], z: f64) -> f64 {
    let tops = wall.iter().skip(1).map(|p| p.0).chain([f64::INFINITY]);
    let each = wall.iter().zip(tops).map(|(&(from, degrees), to)| {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        (z.min(to) - from).max(0.0) * c / s
    });
    HALF + each.sum::<f64>()
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    /// This far up the side and this far along the floor.
    Chamfer(f64, f64),
    Round(f64),
}

/// The block between the walls at -x and at +x. `yaw` turns the walls about z against the sides, `turned` the
/// whole block; `net` makes every face a spline.
#[derive(Clone, Debug)]
struct Block {
    walls: [Wall; 2],
    yaw: f64,
    turned: f64,
    net: bool,
}

/// The heights at which `wall` passes through its lowest part's plane, where it stands off it in between.
fn through_the_lowest(wall: &Wall) -> Vec<f64> {
    let per = |degrees: f64| {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        c / s
    };
    let off = |z: f64| out(wall, z) - out(&wall[..1], z);
    let tops = wall.iter().skip(1).map(|p| p.0).chain([f64::INFINITY]);
    (wall.iter().zip(tops))
        .filter_map(|(&(from, degrees), to)| {
            let z = from - off(from) / (per(degrees) - per(wall[0].1));
            (off(from).abs() > 1e-9 && z > from && z < to).then_some(z)
        })
        .collect()
}

impl Block {
    fn of(walls: [Wall; 2]) -> Self {
        Self {
            walls,
            yaw: 0.0,
            turned: 0.0,
            net: false,
        }
    }

    fn both(wall: &Wall) -> Self {
        Self::of([wall.clone(), wall.clone()])
    }

    fn turn(&self, [x, y, z]: [f64; 3], by: f64) -> [f64; 3] {
        let (s, c) = fmath::sin_cos((self.turned + by).to_radians());
        [x * c - y * s, x * s + y * c, z]
    }

    /// The outline of x and z carried through `deep` to either side, turned by `by` more than the block.
    fn prism(&self, ring: &[[f64; 2]], deep: f64, by: f64) -> Brep {
        let to = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0]].map(|d| self.turn(d, by));
        extrude_in(
            &frame([0.0; 3], to[0], to[1]),
            polygon(ring),
            Vec::new(),
            -deep,
            deep,
        )
    }

    fn body(&self) -> Brep {
        let side = |wall: &Wall, sign: f64| -> Vec<[f64; 2]> {
            let heights = wall.iter().map(|p| p.0).chain([TOP]);
            heights.map(|z| [sign * out(wall, z), z]).collect()
        };
        let mut ring = side(&self.walls[1], 1.0);
        ring.extend(side(&self.walls[0], -1.0).into_iter().rev());
        let body = if self.yaw == 0.0 {
            self.prism(&ring, HALF, 0.0)
        } else {
            let wide = [[-60.0, 0.0], [60.0, 0.0], [60.0, TOP], [-60.0, TOP]];
            intersect(
                &self.prism(&ring, 50.0, self.yaw),
                &self.prism(&wide, HALF, 0.0),
            )
        };
        if self.net {
            return scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        body
    }

    fn lower_edge(&self, body: &Brep, y: f64) -> EdgeId {
        edge_at(
            body,
            self.turn([-y * fmath::tan(self.yaw.to_radians()), y, 0.0], 0.0),
        )
    }

    /// What the blend of one lower edge takes.
    fn takes(&self, kind: Kind, ends: EndStyle) -> f64 {
        let reach = |w: &Wall, z: f64| {
            let whole = out(w, z);
            if ends == EndStyle::Square {
                whole.min(out(&w[..1], z))
            } else {
                whole
            }
        };
        let long = |z: f64| {
            self.walls.iter().map(|w| reach(w, z)).sum::<f64>() / fmath::cos(self.yaw.to_radians())
        };
        let (high, last, steps) = match kind {
            Kind::Chamfer(high, _) => (high, high, 1),
            Kind::Round(r) => (r, FRAC_PI_2, 400),
        };
        let at = |t: f64| match kind {
            Kind::Chamfer(high, wide) => (1.0 - t / high) * wide * long(t),
            // at the angle `t` from the foot on the floor: `r (1 - cos t)` up, `r (1 - sin t)` wide
            Kind::Round(r) => {
                let (s, c) = fmath::sin_cos(t);
                r * (1.0 - s) * long(r * (1.0 - c)) * r * s
            }
        };
        let kinks = self.walls.iter().flat_map(through_the_lowest);
        let mut bends: Vec<f64> = (self.walls.iter().flatten().map(|p| p.0))
            .chain(kinks)
            .filter(|z| *z < high)
            .map(|z| match kind {
                Kind::Chamfer(..) => z,
                Kind::Round(r) => fmath::acos(1.0 - z / r),
            })
            .chain([last])
            .collect();
        bends.sort_by(f64::total_cmp);
        bends
            .windows(2)
            .map(|k| simpson(&at, [k[0], k[1]], steps))
            .sum()
    }
}

/// The ask for `edge`; `floor` is the face a chamfer's second size runs along.
fn ask(edge: EdgeId, kind: Kind, side: FaceId) -> BlendAsk {
    let (size, section) = match kind {
        Kind::Chamfer(high, wide) if high == wide => {
            (Size::Chamfer(Chamfer::Equal(mm(high))), Section::Chord)
        }
        Kind::Chamfer(high, wide) => {
            let sizes = Chamfer::Distances {
                first: mm(high),
                second: mm(wide),
                along: side,
            };
            (Size::Chamfer(sizes), Section::Chord)
        }
        Kind::Round(r) => (Size::Radius(mm(r)), Section::Circle),
    };
    BlendAsk {
        edges: vec![edge],
        size,
        section,
    }
}

/// The edge's face that is no floor: none of the floor's vertices leave z = 0.
fn upright(body: &Brep, edge: EdgeId) -> FaceId {
    let floor = |f: FaceId| {
        body.edges()
            .filter(|e| e.fins().any(|u| u.face == f))
            .all(|e| {
                e.ends()
                    .iter()
                    .all(|v| body.vertex(*v).unwrap().point().z.abs() < 1e-9)
            })
    };
    body.edge(edge)
        .unwrap()
        .fins()
        .map(|u| u.face)
        .find(|f| !floor(*f))
        .unwrap()
}

const STYLES: [EndStyle; 3] = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];

/// The blends of the edges at the sides `y`, in one request: what is taken, the faces more, and whether the full
/// check is clean.
fn taken(
    block: &Block,
    body: &Brep,
    blends: &[(f64, Kind)],
    ends: EndStyle,
    proofs: Proofs,
) -> Result<(f64, usize, bool), String> {
    let asks: Vec<BlendAsk> = blends
        .iter()
        .map(|&(y, kind)| {
            let edge = block.lower_edge(body, y);
            ask(edge, kind, upright(body, edge))
        })
        .collect();
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let made =
        under(proofs, |cx| blend_with(body, &asks, &opts, cx)).map_err(|e| format!("{e:?}"))?;
    let solid = &made.done.body;
    let report = under(proofs, |cx| scx_check::check(solid, cx, Scope::Full)).unwrap();
    let clean = report.is_clean() && report.class == Class::Solid;
    Ok((
        vol(body) - vol(solid),
        solid.faces().len() - body.faces().len(),
        clean,
    ))
}

/// The blends at the sides `y` under every style and both kinds of proof: the volume by hand, a solid the full
/// check has nothing to say of, and one face more for each blend.
fn holds(block: &Block, blends: &[(f64, Kind)]) {
    let body = block.body();
    for ends in STYLES {
        let want: f64 = blends.iter().map(|b| block.takes(b.1, ends)).sum();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{block:?} {blends:?} {ends:?} {proofs:?}");
            let (took, faces, clean) =
                taken(block, &body, blends, ends, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
            assert!((took - want).abs() < 1e-6, "{case}: {took} for {want}");
            assert!(clean, "{case}");
            assert_eq!(faces, blends.len(), "{case}");
        }
    }
}

fn one(d: f64) -> [(f64, Kind); 1] {
    [(-HALF, Kind::Chamfer(d, d))]
}

/// #4681's table, its column of right volumes too, and the sizes below the bend, at it and just past it.
#[test]
fn a_chamfer_past_a_bend_ends_on_a_wall_that_leans_out_less_above() {
    for (below, above, d, right) in [
        (45.0, 72.0, 4.0, 145.817_290),
        (45.0, 72.0, 6.0, 339.494_436),
        (60.0, 72.0, 2.5, 52.922_889),
        (60.0, 72.0, 4.0, 139.002_063),
        (75.0, 85.0, 4.0, 132.776_351),
    ] {
        let block = Block::both(&bent(below, above));
        let by_hand = block.takes(Kind::Chamfer(d, d), EndStyle::RunOn);
        assert!((by_hand - right).abs() < 1e-6, "{by_hand} for {right}");
        holds(&block, &one(d));
    }
    for d in [1.4, 1.5, 1.500_1, 1.6] {
        holds(&Block::both(&bent(45.0, 72.0)), &one(d));
    }
}

/// With one bent wall, and with walls that stand upright or lean in above the bend.
#[test]
fn a_chamfer_past_a_bend_at_one_end_or_under_a_wall_that_leans_in() {
    let upright = vec![(0.0, 90.0)];
    holds(&Block::of([upright.clone(), bent(45.0, 72.0)]), &one(4.0));
    holds(&Block::of([bent(45.0, 72.0), upright]), &one(4.0));
    for above in [90.0, 120.0] {
        holds(&Block::both(&bent(60.0, above)), &one(4.0));
    }
}

/// #4597's block, chamfered to the bend at 1.5 and below it, wherever the line between the two faces of the
/// lower part lies, close to the bend too. A round of the height of the bend ends there alike.
#[test]
fn a_chamfer_to_the_bend_passes_a_line_in_the_wall_s_lower_plane() {
    let right = Block::both(&parted(0.7)).takes(Kind::Chamfer(1.5, 1.5), EndStyle::Square);
    assert!((right - 18.198_368).abs() < 1e-6, "{right}");
    for line in [0.02, 0.7, 1.2, 1.45, 1.47, 1.49] {
        let block = Block::both(&parted(line));
        holds(&block, &one(1.5));
        holds(&block, &[(-HALF, Kind::Round(1.5))]);
    }
    holds(&Block::both(&parted(0.7)), &one(1.4));
    // the same plane to the top
    holds(&Block::both(&vec![(0.0, 72.0), (0.7, 72.0)]), &one(2.5));
}

/// The same wall with its faces' planes parted at the heights `lines`, in as many faces.
fn with_lines(wall: &Wall, lines: &[f64]) -> Wall {
    let angle = |z: f64| wall.iter().rev().find(|p| p.0 <= z).unwrap().1;
    let mut all: Wall = (lines.iter().map(|&z| (z, angle(z))))
        .chain(wall.iter().copied())
        .collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    all
}

/// A line in a plane changes nothing: with the lower or the upper part of an end wall in two or three faces of one
/// plane each blend takes what it takes of the same wall in whole faces, by the same rule at its ends, in every
/// style. With none asked that is what `RunOn` takes, where the wall bends out further above (#4451), and was the
/// body of neither style.
#[test]
fn lines_in_a_wall_s_planes_change_no_blend_in_any_style() {
    let wall = bent(80.0, 72.0);
    for lines in [
        &[0.7][..],
        &[0.02],
        &[1.49],
        &[0.4, 0.9],
        &[1.9],
        &[0.7, 1.9],
    ] {
        let parted = Block::both(&with_lines(&wall, lines));
        for d in [1.4, 1.5, 1.6, 2.5, 4.0] {
            same_as_whole(&Block::both(&wall), &parted, Kind::Chamfer(d, d));
            same_as_whole(&Block::both(&wall), &parted, Kind::Round(d));
        }
    }
    for net in [false, true] {
        let whole = Block {
            net,
            turned: 33.7,
            ..Block::of([wall.clone(), bent(45.0, 72.0)])
        };
        let lined = Block {
            walls: [
                with_lines(&wall, &[0.7]),
                with_lines(&bent(45.0, 72.0), &[0.9]),
            ],
            ..whole.clone()
        };
        same_as_whole(&whole, &lined, Kind::Chamfer(2.5, 2.5));
        same_as_whole(&whole, &lined, Kind::Round(2.5));
    }
    // as high as the bend, where three spline faces, two of them in one plane, were not put on their planes
    for net in [false, true] {
        let of = |w: &Wall| Block {
            net,
            ..Block::both(w)
        };
        for kind in [Kind::Chamfer(1.5, 1.5), Kind::Round(1.5)] {
            same_as_whole(&of(&wall), &of(&parted(0.7)), kind);
        }
    }
}

/// Under a wall that is nearly level above the bend (#4598) too.
#[test]
fn lines_change_nothing_under_a_nearly_level_wall() {
    let wall = bent(80.0, 10.0);
    let whole = Block::both(&wall);
    for (d, right) in [(4.0, 160.381_198_708), (6.0, 467.604_795_843)] {
        let by_hand = whole.takes(Kind::Chamfer(d, d), EndStyle::AsBefore);
        assert!((by_hand - right).abs() < 1e-8, "{d}: {by_hand}");
    }
    for lines in [&[0.7][..], &[1.2], &[0.4, 0.9]] {
        let parted = Block::both(&with_lines(&wall, lines));
        for kind in [
            Kind::Chamfer(2.5, 2.5),
            Kind::Chamfer(4.0, 4.0),
            Kind::Chamfer(6.0, 6.0),
            Kind::Round(4.0),
        ] {
            same_as_whole(&whole, &parted, kind);
        }
        // every face a spline surface
        let [whole, parted] = [&whole, &parted].map(|b| Block {
            net: true,
            ..b.clone()
        });
        same_as_whole(&whole, &parted, Kind::Chamfer(4.0, 4.0));
        same_as_whole(&whole, &parted, Kind::Round(4.0));
    }
}

/// The blend of `whole` and of `parted`, the same solid with lines in its walls: by every style and kind of proof
/// the hand's volume of both, as many faces more, clean in the full check, and the same told of the ends.
fn same_as_whole(whole: &Block, parted: &Block, kind: Kind) {
    let bodies = [whole, parted].map(Block::body);
    let blends = [(-HALF, kind)];
    for ends in STYLES {
        let want = whole.takes(kind, ends);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{parted:?} {kind:?} {ends:?} {proofs:?}");
            let [a, b] = [(whole, &bodies[0]), (parted, &bodies[1])].map(|(block, body)| {
                taken(block, body, &blends, ends, proofs).unwrap_or_else(|e| panic!("{case}: {e}"))
            });
            assert!((a.0 - want).abs() < 1e-6, "{case}: {} for {want}", a.0);
            assert!((b.0 - want).abs() < 1e-6, "{case}: {} for {want}", b.0);
            assert!(a.2 && b.2, "{case}");
            assert_eq!(a.1, b.1, "{case}");
        }
    }
    let told = [(whole, &bodies[0]), (parted, &bodies[1])].map(|(block, body)| {
        let edge = block.lower_edge(body, -HALF);
        let asks = [ask(edge, kind, upright(body, edge))];
        let ends = under(Proofs::Prove, |cx| {
            blend_ends(body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap();
        let mut told: Vec<_> = (ends.iter())
            .map(|e| format!("{:?} {:?}", e.choice, e.old_rule))
            .collect();
        told.sort();
        told
    });
    assert_eq!(told[0], told[1], "{parted:?} {kind:?}");
}

/// A line close under a bend above which the wall leans out less, a blend as high as the bend: the rail passes
/// the line by little, where the blend was run on and refused.
#[test]
fn a_blend_to_a_bend_just_above_a_line_ends_on_the_wall() {
    for line in [1.25, 1.43, 1.49] {
        let block = Block::both(&vec![(0.0, 60.0), (line, 60.0), (1.5, 80.0)]);
        holds(&block, &one(1.5));
        holds(&block, &[(-HALF, Kind::Round(1.5))]);
    }
}

/// Above two bends, out less at the first and further out at the second, the wall stays inside its lowest part's
/// plane at 2.5 and comes past it at 4: a style that stops ends on that plane, which the wall crosses at the
/// height `z` below.
#[test]
fn a_wall_that_turns_back_and_then_out_ends_a_stopped_chamfer_on_its_lowest_plane() {
    let wall = vec![(0.0, 60.0), (0.8, 80.0), (1.8, 50.0)];
    let block = Block::both(&wall);
    holds(&block, &one(2.5));
    let body = block.body();
    let (took, _, clean) =
        taken(&block, &body, &one(4.0), EndStyle::Square, Proofs::Prove).unwrap();
    // the integral of 2 (4 - z) min(wall, lowest plane), its kink told apart
    assert!((took - 138.262_966).abs() < 1e-6 && clean, "{took}");
}

/// A step out above a narrower end ends the blend on that end's front where the step runs along the edge, within an
/// angle of 1e-6, and on the lowest plane where it slants more: a jump of 7/3 between two walls that can hardly be
/// told apart, on purpose. Here the front stands at 9.5 from the height 1.5 to 2, and the step goes out to 12.5.
#[test]
fn a_step_out_within_a_millionth_of_the_edge_s_direction_is_a_narrower_end_s_front() {
    let block = Block::both(&vec![(0.0, 90.0)]);
    let level = 128.0 + 129.0 / 16.0;
    // past the front up to the lowest plane `8 + z`, less what a step of `k` out for 1 up leaves below that plane
    let low = |k: f64| {
        let d = 0.5 / (k - 1.0);
        level + 7.0 / 3.0 - d / 2.0 + d * d / 12.0
    };
    // the whole step, out to 3 past the front
    let whole = |k: f64| {
        let h = 3.0 / k;
        level + k * h * h * (1.0 - h / 3.0) + 1.5 * (2.0 - h) * (2.0 - h)
    };
    let (stops, all) = ([EndStyle::AsBefore, EndStyle::Square], [EndStyle::RunOn]);
    for (degrees, styles, want) in [
        (0.0, &stops[..], 136.062_5),
        (0.000_056, &stops[..], 136.062_5),
        (0.000_058, &stops[..], 138.395_833_080),
        (10.0, &stops[..], 138.343_269_576),
        (10.0, &all[..], 140.615_467_592),
    ] {
        let (s, c) = fmath::sin_cos(f64::to_radians(degrees));
        let by_hand = match degrees {
            d if d < 0.000_057 => level,
            _ if styles == all => whole(c / s),
            _ => low(c / s),
        };
        assert!((by_hand - want).abs() < 1e-8, "{degrees}: {by_hand}");
        let (front, top) = ([9.5, 2.0], [12.5, 2.0 + 3.0 * s / c]);
        let ring = [
            [HALF, 0.0],
            [9.5, 1.5],
            front,
            top,
            [12.5, TOP],
            [-HALF, TOP],
            [-HALF, 0.0],
        ];
        let body = block.prism(&ring, HALF, 0.0);
        for &ends in styles {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{degrees} {ends:?} {proofs:?}");
                let (took, _, clean) = taken(&block, &body, &one(4.0), ends, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
                assert!((took - want).abs() < 1e-6, "{case}: {took} for {want}");
                assert!(clean, "{case}");
            }
        }
    }
}

/// The same where the middle part is so steep that a blend can lie flush on it, and was cut on its plane: taken too
/// little, in every style, or refused. The blend ends on the lowest plane, by hand, or on the whole wall where it is
/// asked to run on.
#[test]
fn a_steep_part_between_two_bends_does_not_end_a_blend() {
    let wall = |top: f64| vec![(0.0, 75.0), (1.5, 87.0), (2.0, top)];
    let four = Kind::Chamfer(4.0, 4.0);
    let plain = Block::both(&wall(40.0));
    for (ends, right) in [
        (EndStyle::Square, 133.574_841_753),
        (EndStyle::RunOn, 135.631_893_414),
    ] {
        let by_hand = plain.takes(four, ends);
        assert!((by_hand - right).abs() < 1e-8, "{ends:?}: {by_hand}");
    }
    for top in [40.0, 45.0] {
        let whole = Block::both(&wall(top));
        let parted = Block::both(&with_lines(&wall(top), &[0.7]));
        for block in [&whole, &parted] {
            ends_low_or_runs_on(block, &[(-HALF, four)]);
            ends_low_or_runs_on(block, &[(-HALF, Kind::Round(4.0))]);
        }
        for d in [3.9, 4.1] {
            ends_low_or_runs_on(&whole, &one(d));
        }
        for (yaw, net) in [(20.0, false), (0.0, true)] {
            let block = Block {
                yaw,
                net,
                ..whole.clone()
            };
            ends_low_or_runs_on(&block, &[(-HALF, four)]);
        }
    }
    // the middle part square to the edge, in no style the end of the blend
    for net in [false, true] {
        let block = Block {
            net,
            ..Block::both(&vec![(0.0, 75.0), (1.5, 90.0), (2.0, 40.0)])
        };
        ends_low_or_runs_on(&block, &[(-HALF, four)]);
    }
    // both lower edges, in either order
    let both = [(-HALF, four), (HALF, Kind::Round(4.0))];
    ends_low_or_runs_on(&plain, &both);
    ends_low_or_runs_on(&plain, &[both[1], both[0]]);
}

/// Under a wall that turns back and then comes out past its lowest plane: `Square` and no style asked end the blend on
/// that plane, `RunOn` on the wall, by hand and clean, by both kinds of proof.
fn ends_low_or_runs_on(block: &Block, blends: &[(f64, Kind)]) {
    let body = block.body();
    for (ends, like) in [
        (EndStyle::Square, EndStyle::Square),
        (EndStyle::AsBefore, EndStyle::Square),
        (EndStyle::RunOn, EndStyle::RunOn),
    ] {
        let want: f64 = blends.iter().map(|b| block.takes(b.1, like)).sum();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{block:?} {blends:?} {ends:?} {proofs:?}");
            let (took, _, clean) =
                taken(block, &body, blends, ends, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
            assert!((took - want).abs() < 1e-6, "{case}: {took} for {want}");
            assert!(clean, "{case}");
        }
    }
}

/// Turned, and with the end walls at a slant to the blended side; spline copies of every face.
#[test]
fn a_block_turned_or_slanted_or_of_splines_ends_alike() {
    for wall in [bent(45.0, 72.0), bent(75.0, 85.0)] {
        let block = Block::both(&wall);
        for (turned, yaw, net) in [
            (33.7, 0.0, false),
            (0.0, 20.0, false),
            (0.0, -35.0, false),
            (0.0, 0.0, true),
            (0.0, 20.0, true),
        ] {
            let block = Block {
                yaw,
                turned,
                net,
                ..block.clone()
            };
            holds(&block, &one(1.5));
            holds(&block, &one(4.0));
        }
    }
    let turned = Block {
        turned: 33.7,
        ..Block::both(&parted(0.7))
    };
    holds(&turned, &one(1.5));
    holds(&turned, &[(HALF, Kind::Chamfer(1.5, 1.5))]);
}

/// A chamfer of two sizes, and the other lower edge chamfered or rounded with it, asked first or last.
#[test]
fn two_sizes_and_both_lower_edges_end_alike() {
    let block = Block::both(&bent(45.0, 72.0));
    for (high, wide) in [(4.0, 1.0), (2.5, 5.0), (1.5, 3.0)] {
        holds(&block, &[(-HALF, Kind::Chamfer(high, wide))]);
    }
    let chamfer = Kind::Chamfer(2.5, 2.5);
    for other in [chamfer, Kind::Round(2.5)] {
        holds(&block, &[(-HALF, chamfer), (HALF, other)]);
        holds(&block, &[(HALF, other), (-HALF, chamfer)]);
    }
}

/// On the work it reports the blend is built, with less it ends as `Exhausted` wherever the grant runs out, and
/// a stop ends it as stopped.
#[test]
fn a_short_grant_and_a_stop_come_out_as_themselves() {
    let doc = Document::default();
    let lines: Vec<f64> = (1..12).map(|k| 0.12 * f64::from(k)).collect();
    let two_bends = vec![(0.0, 75.0), (1.5, 87.0), (2.0, 40.0)];
    for (wall, d) in [
        (bent(45.0, 72.0), 4.0),
        (parted(1.47), 1.5),
        (with_lines(&bent(45.0, 72.0), &lines), 4.0),
        // out past the steep middle part, in one face and in five
        (two_bends.clone(), 4.0),
        (with_lines(&two_bends, &[1.6, 1.7, 1.8, 1.9]), 4.0),
    ] {
        let block = Block::both(&wall);
        let body = block.body();
        let edge = block.lower_edge(&body, -HALF);
        let asks = [ask(edge, Kind::Chamfer(d, d), upright(&body, edge))];
        let run = |limit: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            blend_with(&body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.report.work)
        };
        let work = run(u64::MAX, &Stop::new()).unwrap();
        assert_eq!(run(work, &Stop::new()).unwrap(), work);
        for limit in (0..work).step_by(53).chain([work - 1]) {
            let e = run(limit, &Stop::new()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            run(u64::MAX, &stop).unwrap_err().kind(),
            ErrorKind::Cancelled
        );
    }
}
