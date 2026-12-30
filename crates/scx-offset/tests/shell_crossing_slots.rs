// Written for solidcorex. Apache-2.0.
//! The shell of a block with slots that cross (#2899). The wanted volumes are worked out from the
//! sizes alone ([`by_hand`]): at each height the hollow is the block's outline moved in by the wall, less
//! every slot made larger by it all round, a slot's floor counting from the wall below it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, shell};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// A box cut from the block: its centre, length and width in plan, how far it is turned in degrees,
/// and its floor, `None` where it goes through.
#[derive(Clone, Copy, Debug)]
struct Slot {
    at: [f64; 2],
    size: [f64; 2],
    turned: f64,
    floor: Option<f64>,
}

const fn slot(at: [f64; 2], size: [f64; 2], turned: f64, floor: Option<f64>) -> Slot {
    Slot {
        at,
        size,
        turned,
        floor,
    }
}

/// The slot cut through.
const fn through(s: Slot) -> Slot {
    Slot { floor: None, ..s }
}

impl Slot {
    fn along(&self) -> Vec2 {
        let (s, c) = sin_cos(self.turned.to_radians());
        Vec2::new(c, s)
    }

    /// The part of `p`, a convex outline, inside the slot made larger by `more` all round.
    fn part(&self, p: &[Point2], more: f64) -> Vec<Point2> {
        let u = self.along();
        let v = Vec2::new(-u.y, u.x);
        let at = Point2::new(self.at[0], self.at[1]);
        let mut p = p.to_vec();
        for (n, half) in [
            (u, self.size[0]),
            (-u, self.size[0]),
            (v, self.size[1]),
            (-v, self.size[1]),
        ] {
            let off = |q: Point2| (q - at).dot(n) - 0.5 * half - more;
            let mut kept = Vec::new();
            for (i, &a) in p.iter().enumerate() {
                let b = p[(i + 1) % p.len()];
                let (x, y) = (off(a), off(b));
                if x <= 0.0 {
                    kept.push(a);
                }
                if x * y < 0.0 {
                    kept.push(a + (b - a) * (x / (x - y)));
                }
            }
            p = kept;
        }
        p
    }
}

/// The area of the convex outline `p` less what `slots`, made larger by `more`, take of it: by inclusion
/// and exclusion.
fn left(p: &[Point2], slots: &[Slot], more: f64) -> f64 {
    if p.len() < 3 {
        return 0.0;
    }
    let o = p[0];
    let own: f64 = (1..p.len() - 1)
        .map(|i| {
            let (a, b) = (p[i] - o, p[i + 1] - o);
            0.5 * (a.x * b.y - a.y * b.x)
        })
        .sum();
    let taken = |(i, s): (usize, &Slot)| left(&s.part(p, more), &slots[i + 1..], more);
    own - slots.iter().enumerate().map(taken).sum::<f64>()
}

/// The volume of the block, moved in by `wall` but for its top, less the slots made larger by it.
fn solid(size: [f64; 3], slots: &[Slot], wall: f64) -> f64 {
    let [x, y, top] = size;
    let (x, y) = ([wall, x - wall], [wall, y - wall]);
    let ring = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, j)| Point2::new(x[i], y[j]));
    let from = |s: &Slot| s.floor.map_or(wall, |z| (z - wall).max(wall));
    let mut at: Vec<f64> = slots.iter().map(from).chain([wall, top]).collect();
    at.sort_by(f64::total_cmp);
    at.windows(2)
        .map(|z| {
            let there: Vec<Slot> = slots.iter().copied().filter(|s| from(s) <= z[0]).collect();
            (z[1] - z[0]) * left(&ring, &there, wall)
        })
        .sum()
}

fn by_hand(size: [f64; 3], slots: &[Slot], wall: f64) -> f64 {
    solid(size, slots, 0.0) - solid(size, slots, wall)
}

/// The block with its corner at the origin of `on` and its height along the frame's z.
fn cut_block(size: [f64; 3], slots: &[Slot], on: Frame) -> Brep {
    let (x, y, z) = (on.x().as_vec(), on.y().as_vec(), on.z().as_vec());
    with_cx(|cx| {
        let made = scx_make::block(&on, size.map(Length::from_mm), cx);
        slots.iter().fold(made.unwrap().body, |b, s| {
            let u = x * s.along().x + y * s.along().y;
            let low = s.floor.unwrap_or(-1.0);
            let mid = on.origin() + x * s.at[0] + y * s.at[1] + z * low;
            let at = mid - u * (0.5 * s.size[0]) - z.cross(u) * (0.5 * s.size[1]);
            let size = [s.size[0], s.size[1], size[2] + 1.0 - low].map(Length::from_mm);
            let tool = scx_make::block(&Frame::new(at, z, u).unwrap(), size, cx);
            boolean(&b, &tool.unwrap().body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    })
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The shell with a wall of 1, open at the top: its volume. A solid that the
/// full check finds clean.
fn shelled(size: [f64; 3], slots: &[Slot], on: Frame) -> Result<f64, OffsetError> {
    let b = cut_block(size, slots, on);
    let up = |f: &scx_brep::Face<'_>| {
        let (o, n) = scx_local::flat_face(*f, 1e-6).unwrap();
        let (z, n) = (on.z().as_vec().dot(o - on.origin()), on.z().as_vec().dot(n));
        n > 0.5 && (z - size[2]).abs() < 1e-6
    };
    let open: Vec<FaceId> = b.faces().filter(up).map(scx_brep::Face::id).collect();
    let made = with_cx(|cx| shell(&b, &open, Length::from_mm(-1.0), Join::Extend, cx))?.body;
    let checked = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(
        checked.is_clean() && checked.class == Class::Solid,
        "{slots:?}"
    );
    Ok(vol(&made))
}

/// The shell comes out with the volume by hand, which is the issue's `table` to its last digit.
fn holds(size: [f64; 3], slots: &[Slot], table: f64) {
    let want = by_hand(size, slots, 1.0);
    assert!((want - table).abs() < 2e-3, "{want}, the table has {table}");
    let far = Frame::new(
        Point3::new(310.0, -170.0, 90.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, 1.0, -2.0),
    );
    for on in [Frame::WORLD, far.unwrap()] {
        match shelled(size, slots, on) {
            Ok(v) => assert!((v - want).abs() < 1e-6, "{slots:?}: {v}, wanted {want}"),
            Err(e) => panic!("{slots:?}: {e:?}, wanted {want}"),
        }
    }
}

const A: Slot = slot([16.0, 25.0], [22.0, 9.0], 90.0, None);
const B: Slot = slot([18.0, 22.0], [26.0, 3.0], 60.0, Some(8.0));
const C: Slot = slot([16.0, 14.0], [18.0, 2.0], 255.0, Some(11.5));
const D: Slot = slot([17.2, 8.2], [15.0, 6.0], 60.0, None);
const E: Slot = slot([9.0, 15.5], [25.0, 3.0], 0.0, None);
const WIDE: [f64; 3] = [60.0, 50.0, 20.0];
const SMALL: [f64; 3] = [30.5, 24.5, 20.5];

/// The corner of A reaches 0.13 past the side of B, so A's end wall is a strip 0.15 wide there, down to
/// B's floor. It closes on the way; carried on, it left the wall of B 0.5 thick.
#[test]
fn a_strip_that_closes_over_a_floor_leaves_the_wall_whole() {
    holds(WIDE, &[A, B], 8429.879);
    holds(WIDE, &[A, through(B)], 8467.578);
}

/// A post of 0.004 mm^2 stands on the floor of C between the three slots. All its sides close at once.
#[test]
fn a_post_that_closes_on_a_floor_is_gone() {
    holds(SMALL, &[C, D, E], 4097.693);
}

/// Without E the strip is the wall of D between C and D's end.
#[test]
fn a_strip_beside_a_slots_end_closes() {
    holds(SMALL, &[C, D], 3690.342);
    holds(SMALL, &[through(C), D], 3781.381);
}

/// Slots that lie apart: nothing closes.
#[test]
fn slots_that_do_not_cross_keep_their_walls() {
    let apart = slot([45.0, 25.0], [30.0, 4.0], 80.0, Some(6.0));
    holds(WIDE, &[A, apart], 9360.0);
}

/// The same blocks with no face open: the hollow ends 1 below the top as well.
#[test]
fn a_closed_shell_keeps_its_wall_there_too() {
    for (size, slots) in [
        (WIDE, vec![A, B]),
        (SMALL, vec![C, D, E]),
        (SMALL, vec![C, D]),
    ] {
        let b = cut_block(size, &slots, Frame::WORLD);
        let made = with_cx(|cx| shell(&b, &[], Length::from_mm(-1.0), Join::Extend, cx));
        let low = [size[0], size[1], size[2] - 1.0];
        let want = solid(size, &slots, 0.0) - solid(low, &slots, 1.0);
        let v = vol(&made.unwrap().body);
        assert!((v - want).abs() < 1e-6, "{slots:?}: {v}, wanted {want}");
    }
}

/// The slots as bars from the ground up, one lower than the other, with a wall of 1 put round them: the
/// sum is the same, with stock for air.
#[test]
fn a_wall_round_two_bars_that_cross() {
    let wide = [(-90.0, -90.0), (90.0, -90.0), (90.0, 90.0), (-90.0, 90.0)];
    let wide = wide.map(|(x, y)| Point2::new(x, y));
    let area = |bars: &[Slot], more: f64| left(&wide, &[], more) - left(&wide, bars, more);
    for ([tall, low], [top, under]) in [
        ([A, B], [20.0, 12.0]),
        ([A, B], [20.0, 20.0]),
        ([D, C], [20.0, 9.0]),
    ] {
        let bars = [tall, low];
        let grown =
            |by: f64| (under + 2.0 * by) * area(&bars, by) + (top - under) * area(&bars[..1], by);
        let v = with_cx(|cx| {
            let [a, b] = [(tall, top), (low, under)].map(|(s, high)| {
                let u = Vec3::new(s.along().x, s.along().y, 0.0);
                let mid = Point3::new(s.at[0], s.at[1], 0.0) - u * (0.5 * s.size[0]);
                let at = Frame::new(mid - Vec3::Z.cross(u) * (0.5 * s.size[1]), Vec3::Z, u);
                let size = [s.size[0], s.size[1], high].map(Length::from_mm);
                scx_make::block(&at.unwrap(), size, cx).unwrap().body
            });
            let both = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
            vol(&shell(&both, &[], Length::from_mm(1.0), Join::Extend, cx)
                .unwrap()
                .body)
        });
        let want = grown(1.0) - grown(0.0);
        assert!((v - want).abs() < 1e-6, "{bars:?}: {v}, wanted {want}");
    }
}

/// A corner of the deeper slot stands in the other one, 0.1 from its end, and comes out of it over its
/// floor. That is not built, and it is said.
#[test]
fn a_corner_that_comes_out_over_a_floor_is_refused_by_name() {
    let slots = [
        slot([16.65, 16.02], [19.67, 3.49], 64.4, Some(12.6)),
        slot([20.25, 17.47], [24.43, 7.45], 37.9, Some(8.2)),
    ];
    let changes = |e: &OffsetError| {
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
        )
    };
    let made = shelled(WIDE, &slots, Frame::WORLD);
    assert!(made.as_ref().is_err_and(changes), "{made:?}");
}

/// Whether a corner of one slot that stands in the other at some time comes out of it as both grow. No wall
/// has that corner any more, so the sum by hand would draw one that is not there.
fn hidden_corner_shows(a: &Slot, b: &Slot) -> bool {
    let one = |a: &Slot, b: &Slot| {
        let across = |u: Vec2| Vec2::new(-u.y, u.x);
        let (u, w) = (a.along(), b.along());
        let d = Vec2::new(a.at[0] - b.at[0], a.at[1] - b.at[1]);
        [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
            .iter()
            .any(|&(i, j)| {
                let past = |more: f64| {
                    let [l, h] = a.size.map(|s| 0.5 * s + more);
                    let p = d + u * (i * l) + across(u) * (j * h);
                    let [l, h] = b.size.map(|s| 0.5 * s + more);
                    (p.dot(w).abs() - l).max(p.dot(across(w)).abs() - h)
                };
                past(1.0) >= 0.0 && (0..=100).any(|k| past(0.01 * f64::from(k)) <= 0.01)
            })
    };
    one(a, b) || one(b, a)
}

/// Numbers in a row that tells nothing, the same every time.
struct Row(u64);

impl Row {
    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        let part = f64::from(u32::try_from(self.0 >> 32).unwrap()) / f64::from(u32::MAX);
        lo + (hi - lo) * part
    }

    fn slot(&mut self, at: [f64; 2], floor: Option<f64>) -> Slot {
        let size = [self.within(12.0, 30.0), self.within(2.0, 9.0)];
        slot(at, size, self.within(0.0, 180.0), floor)
    }

    /// Two slots that cross: both through, one with a floor, each with its own, or both with one.
    fn pair(&mut self, kind: usize) -> [Slot; 2] {
        let mid = [self.within(15.0, 45.0), self.within(15.0, 35.0)];
        let by = [self.within(-6.0, 6.0), self.within(-6.0, 6.0)];
        let (a, b) = (self.within(4.0, 14.0), self.within(4.0, 14.0));
        let floors = [
            [None, None],
            [None, Some(b)],
            [Some(a), Some(b)],
            [Some(a), Some(a)],
        ][kind];
        [
            self.slot(mid, floors[0]),
            self.slot([mid[0] + by[0], mid[1] + by[1]], floors[1]),
        ]
    }
}

/// Slots that cross any way leave the hollow by hand, whichever of them have a floor.
#[test]
fn slots_that_cross_any_way_leave_the_hollow_by_hand() {
    let (mut row, mut read, mut wrong) = (Row(0x9E37_79B9_7F4A_7C15), 0, Vec::new());
    for i in 0..400 {
        let pair = row.pair(i % 4);
        if hidden_corner_shows(&pair[0], &pair[1]) {
            continue;
        }
        read += 1;
        let want = by_hand(WIDE, &pair, 1.0);
        let made = shelled(WIDE, &pair, Frame::WORLD);
        if !made.as_ref().is_ok_and(|v| (v - want).abs() < 1e-6) {
            wrong.push(format!("{pair:?}: {made:?}, wanted {want}"));
        }
    }
    assert!(read > 300, "{read}");
    assert!(wrong.is_empty(), "{} of {read}: {wrong:#?}", wrong.len());
}
