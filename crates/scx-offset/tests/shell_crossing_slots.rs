// Written for solidcorex. Apache-2.0.
//! The shell of a block with slots that cross (#2899). The wanted volumes are worked out from the
//! sizes alone ([`by_hand`]): at each height the hollow is the block's outline moved in by the wall, less
//! every slot made larger by it all round, a slot's floor counting from the wall below it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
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

/// The shell of the block with a wall of 1 all round: the hollow ends 1 below the top as well.
fn closed(size: [f64; 3], slots: &[Slot]) -> f64 {
    solid(size, slots, 0.0) - solid([size[0], size[1], size[2] - 1.0], slots, 1.0)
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
    shelled_by(size, slots, on, 1.0)
}

/// The same with the wall `wall`.
fn shelled_by(size: [f64; 3], slots: &[Slot], on: Frame, wall: f64) -> Result<f64, OffsetError> {
    let b = cut_block(size, slots, on);
    let up = |f: &scx_brep::Face<'_>| {
        let (o, n) = scx_local::flat_face(*f, 1e-6).unwrap();
        let (z, n) = (on.z().as_vec().dot(o - on.origin()), on.z().as_vec().dot(n));
        n > 0.5 && (z - size[2]).abs() < 1e-6
    };
    let open: Vec<FaceId> = b.faces().filter(up).map(scx_brep::Face::id).collect();
    let made = with_cx(|cx| shell(&b, &open, Length::from_mm(-wall), Join::Extend, cx))?.body;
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
    makes(size, slots, want);
}

/// The shell comes out with the volume `want`, where the block stands and turned far off.
fn makes(size: [f64; 3], slots: &[Slot], want: f64) {
    let far = Frame::new(
        Point3::new(310.0, -170.0, 90.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, 1.0, -2.0),
    );
    for on in [Frame::WORLD, far.unwrap()] {
        match shelled(size, slots, on) {
            Ok(v) => assert!((v - want).abs() < 2e-6, "{slots:?}: {v}, wanted {want}"),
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

/// The side of one slot shows for a little way between the side of a second and the end of a third. The third's
/// side closes before it does, and the face goes on beside the third's end. Taken out for a face
/// its two neighbours meet across, it left the wall there too thin.
#[test]
fn a_face_whose_neighbour_closes_first_goes_on_beside_the_next() {
    let slots = [
        slot([29.0, 28.5], [17.0, 7.5], 122.0, None),
        slot([31.0, 24.0], [23.0, 6.0], 121.0, None),
        slot([21.5, 24.5], [12.0, 7.5], 15.0, None),
    ];
    holds(WIDE, &slots, 8561.596);
}

/// Two slots through the block, crossing near their ends. The corner of one is close beside the other's side, and the
/// strip of wall between them closes long before the faces have gone their way. Carried on, it took up to 49 mm^3 off a
/// wall, and the full check said nothing. Cut in either order they are one body.
/// By hand the outline is moved in in small steps: in the last block the slots made larger would show a corner that no
/// wall has.
#[test]
fn two_slots_through_that_cross_near_their_ends_keep_the_wall() {
    let cut = |x, y, l, w, turned| slot([x, y], [l, w], turned, None);
    for (slots, want) in [
        (
            [
                cut(15.5, 11.0, 14.5, 9.0, 110.0),
                cut(11.0, 7.0, 16.0, 6.5, 125.0),
            ],
            3_298.264_825,
        ),
        (
            [
                cut(17.0, 17.5, 15.0, 8.0, 30.0),
                cut(23.0, 11.5, 19.5, 9.0, 40.0),
            ],
            3_646.685_499,
        ),
        (
            [
                cut(11.0, 15.5, 15.5, 9.0, 165.0),
                cut(18.0, 8.0, 14.5, 8.0, 50.0),
            ],
            3_589.813_358,
        ),
        (
            [
                cut(15.5, 16.5, 11.5, 2.5, 110.0),
                cut(14.5, 8.0, 11.0, 6.5, 0.0),
            ],
            3_558.806_420,
        ),
        (
            [
                cut(24.5, 11.0, 17.0, 4.0, 95.0),
                cut(28.0, 9.5, 16.5, 4.0, 40.0),
            ],
            3_562.484_689,
        ),
    ] {
        let size = [36.0, 26.0, 16.0];
        makes(size, &slots, want);
        makes(size, &[slots[1], slots[0]], want);
    }
}

/// Three slots through the block. Two short faces beside each other close, one just before the other, and behind them the
/// walls of the other two slots meet: both are gone. Left for the offset to take out, the shell was refused.
#[test]
fn two_faces_that_close_beside_each_other_go_together() {
    let cut = |x, y, l, w, turned| slot([x, y], [l, w], turned, None);
    for (slots, want) in [
        (
            [
                cut(30.0, 28.5, 13.5, 5.5, 146.0),
                cut(28.5, 25.5, 28.5, 8.5, 176.0),
                cut(22.5, 30.5, 21.0, 8.5, 19.0),
            ],
            8_458.459_113,
        ),
        (
            [
                cut(30.5, 28.0, 13.0, 5.5, 146.0),
                cut(28.5, 25.5, 29.0, 9.0, 176.0),
                cut(22.0, 30.5, 20.5, 8.0, 20.0),
            ],
            8_471.716_204,
        ),
    ] {
        holds(WIDE, &slots, want);
    }
}

/// A deep slot's corner has come to the upright side of a shallower slot that crosses it, the strip between them closed.
/// It goes on under that side, and ends at the shallower one's floor, moved down by the wall: the floor is the roof there.
/// Refused, where no such roof was drawn. By hand each layer is moved in on its own: the
/// slots made larger would have a corner in the second block that no wall has.
#[test]
fn a_corner_goes_on_under_the_side_it_has_come_to() {
    let size = [30.0, 24.0, 20.0];
    makes(
        size,
        &[
            slot([16.0, 17.0], [10.5, 4.0], 110.0, None),
            slot([20.0, 11.5], [8.5, 4.5], 115.0, None),
            slot([11.0, 15.0], [18.0, 3.5], 5.0, Some(13.0)),
        ],
        3_752.535_039,
    );
    makes(
        size,
        &[
            slot([18.5, 10.0], [8.0, 4.0], 15.0, Some(13.0)),
            slot([22.5, 8.5], [9.5, 6.0], 45.0, None),
            slot([20.5, 15.5], [11.5, 5.5], 125.0, Some(14.0)),
            slot([19.0, 13.5], [12.5, 3.0], -25.0, Some(12.0)),
        ],
        3_623.317_761,
    );
}

/// The strip of [`a_strip_that_closes_over_a_floor_leaves_the_wall_whole`] closes at a wall of 0.203 738 644. Walls that
/// are thicker by a hair, or by a little more, come out with the volume by hand: what is read as closed and what is not
/// differ by nothing there.
#[test]
fn a_strip_that_closes_just_before_the_wall_is_done_changes_nothing() {
    let cut = |s: Slot| {
        let floor = s.floor.unwrap_or(-1.0);
        (s.at, s.size, s.turned, [floor, 21.0])
    };
    for more in [-1e-3, 1e-6, 2e-5, 1.5e-4, 2e-4, 1e-3] {
        let wall = 0.203_738_644 + more;
        for slots in [[A, B], [B, A]] {
            roofed_holds(&slots.map(cut), wall, by_hand(WIDE, &slots, wall), true);
        }
    }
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
        let want = closed(size, &slots);
        let v = vol(&made.unwrap().body);
        assert!((v - want).abs() < 1e-6, "{slots:?}: {v}, wanted {want}");
    }
}

/// The slots as bars from the ground up, one lower than the other, with a wall of 1 put round them: the
/// sum is the same, with stock for air. A wall put round is not made in stages, and is refused by name.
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
            shell(&both, &[], Length::from_mm(1.0), Join::Extend, cx).map(|d| vol(&d.body))
        });
        let want = grown(1.0) - grown(0.0);
        let e = v.expect_err("built now: ask for the sum by hand");
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{bars:?}, {want}: {e:?}");
    }
}

/// A slot with a roof: where its middle is in plan, length and width, turn, floor and roof.
type Roofed = ([f64; 2], [f64; 2], f64, [f64; 2]);

/// The block with `slots` cut into it, open at its top, has a shell of the volume `want`, or is refused by name where
/// it need not be built.
fn roofed_holds(slots: &[Roofed], wall: f64, want: f64, builds: bool) {
    let made = with_cx(|cx| {
        let block = scx_make::block(&Frame::WORLD, WIDE.map(Length::from_mm), cx).unwrap();
        let body = slots
            .iter()
            .fold(block.body, |b, &([x, y], [l, w], turned, [low, high])| {
                let (s, c) = sin_cos(f64::to_radians(turned));
                let (u, v) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
                let at = Point3::new(x, y, low) - u * (0.5 * l) - v * (0.5 * w);
                let size = [l, w, high - low].map(Length::from_mm);
                let tool = scx_make::block(&Frame::new(at, Vec3::Z, u).unwrap(), size, cx).unwrap();
                boolean(&b, &tool.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
        let top = |f: &scx_brep::Face<'_>| {
            scx_local::flat_face(*f, 1e-6)
                .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-6)
        };
        let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
        shell(&body, &open, Length::from_mm(-wall), Join::Extend, cx).map(|d| vol(&d.body))
    });
    match made {
        Ok(v) => assert!((v - want).abs() < 1e-5, "{v}, wanted {want}"),
        Err(e) => assert!(
            !builds && matches!(e.kind(), ErrorKind::Unsupported | ErrorKind::Refused),
            "{e:?}"
        ),
    }
}

/// A corner of the deeper slot stands in the other one, 0.1 from its end, and comes out of it under its floor. The
/// corner ends at that floor, moved down by the wall: above it no wall has the corner. By hand the outline of each
/// layer is moved in from one change to the next.
#[test]
fn a_corner_that_comes_out_under_a_floor_ends_at_the_floor() {
    let slots = [
        slot([16.65, 16.02], [19.67, 3.49], 64.4, Some(12.6)),
        slot([20.25, 17.47], [24.43, 7.45], 37.9, Some(8.2)),
    ];
    for slots in [slots, [slots[1], slots[0]]] {
        let v = shelled(WIDE, &slots, Frame::WORLD).unwrap();
        assert!((v - 8_213.339_748).abs() < 1e-5, "{v}");
    }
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

/// Two, three and four upright slots that cross, in walls of 1 and 2.5. A change to the order in
/// which used up faces go made 46 of 47 such shells wrong without a word, or refused them; no test
/// had one.
#[test]
fn two_three_and_four_slots_that_cross_keep_the_wall() {
    let cases: [([f64; 3], f64, &[Slot], f64); 4] = [
        (
            [100.0, 80.0, 25.0],
            2.5,
            &[
                slot([47.0, 45.0], [140.0, 4.0], 30.0, Some(20.0)),
                slot([48.0, 45.0], [50.0, 3.0], 120.0, Some(14.5)),
            ],
            48_425.330_041,
        ),
        (
            WIDE,
            2.5,
            &[
                slot([35.04, 23.34], [24.82, 4.02], 103.0, Some(6.3)),
                slot([29.85, 24.63], [25.17, 3.58], 135.0, None),
                slot([33.11, 14.85], [18.57, 6.44], 178.9, None),
            ],
            21_585.949_905,
        ),
        (
            WIDE,
            2.5,
            &[
                slot([19.59, 18.77], [11.35, 2.51], 57.1, None),
                slot([24.34, 12.09], [14.67, 3.24], 161.5, None),
                slot([13.42, 18.06], [27.78, 7.76], 142.1, Some(9.6)),
                slot([26.36, 15.87], [10.43, 3.7], 137.8, Some(6.51)),
            ],
            20_756.279_552,
        ),
        (
            WIDE,
            1.0,
            &[
                slot([15.58, 17.18], [20.33, 6.33], 135.9, None),
                slot([12.99, 18.94], [15.96, 2.32], 4.0, Some(11.03)),
                slot([18.82, 21.27], [21.89, 2.06], 80.9, None),
            ],
            8_656.014_261,
        ),
    ];
    let mut wrong = Vec::new();
    for (size, wall, slots, want) in cases {
        let hand = by_hand(size, slots, wall);
        assert!((hand - want).abs() < 2e-6, "{hand}, wanted {want}");
        let made = shelled_by(size, slots, Frame::WORLD, wall);
        if !made.as_ref().is_ok_and(|v| (v - want).abs() < 2e-6) {
            wrong.push(format!("{slots:?}: {made:?}, wanted {want}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Two bars that cross on a plate, each with its height, hollowed from below. A corner of the taller one stands
/// a little out of the lower one's side. It sinks into that side on the way, up to the lower bar's end; above
/// it the corner goes on, and from then on it stands on the end's rim and leaves it. By hand each part of the hollow is
/// the bar made smaller all round, from the plate's hollow up.
#[test]
fn a_corner_of_a_taller_bar_that_sinks_into_a_lower_one() {
    let bar = |at, size, turned, high| slot(at, size, turned, Some(high));
    for (plate, bars) in [
        (
            [60.0, 50.0, 6.0],
            [
                bar([30.0, 25.0], [26.0, 3.0], 94.0, 13.0),
                bar([25.6, 21.0], [16.5, 4.0], 60.0, 17.0),
            ],
        ),
        (
            [60.0, 50.0, 5.0],
            [
                bar([30.0, 25.0], [20.0, 8.0], 154.0, 14.0),
                bar([30.0, 20.0], [16.0, 9.0], 114.0, 19.0),
            ],
        ),
    ] {
        let [x, y, z] = plate;
        let wide = [(-90.0, -90.0), (90.0, -90.0), (90.0, 90.0), (-90.0, 90.0)];
        let wide = wide.map(|(x, y)| Point2::new(x, y));
        let area = |bars: &[Slot], by: f64| left(&wide, &[], by) - left(&wide, bars, by);
        let [low, tall] = bars.map(|b| b.floor.unwrap());
        let up = |by: f64| (low - z) * area(&bars, by) + (tall - low) * area(&bars[1..], by);
        let hollow = (x - 2.0) * (y - 2.0) * (z - 1.0) + up(-1.0);
        let want = x * y * z + up(0.0) - hollow;
        for bars in [bars, [bars[1], bars[0]]] {
            let made = with_cx(|cx| {
                let on = |at, z, x| Frame::new(at, z, x).unwrap();
                let base = on(Point3::ORIGIN, Vec3::Z, Vec3::X);
                let first = scx_make::block(&base, plate.map(Length::from_mm), cx);
                let body = bars.iter().fold(first.unwrap().body, |b, s| {
                    let u = Vec3::new(s.along().x, s.along().y, 0.0);
                    let mid = Point3::new(s.at[0], s.at[1], 0.5 * z) - u * (0.5 * s.size[0]);
                    let at = on(mid - Vec3::Z.cross(u) * (0.5 * s.size[1]), Vec3::Z, u);
                    let size = [s.size[0], s.size[1], s.floor.unwrap() - 0.5 * z];
                    let bar = scx_make::block(&at, size.map(Length::from_mm), cx).unwrap();
                    boolean(&b, &bar.body, BooleanOp::Union, cx).unwrap().body
                });
                let under = |f: &scx_brep::Face<'_>| {
                    scx_local::flat_face(*f, 1e-6).is_some_and(|(_, n)| n.dot(Vec3::Z) < -0.5)
                };
                let open: Vec<FaceId> =
                    body.faces().filter(under).map(scx_brep::Face::id).collect();
                shell(&body, &open, Length::from_mm(-1.0), Join::Extend, cx)
            });
            let made = made.unwrap_or_else(|e| panic!("{bars:?}: {e:?}, wanted {want}"));
            let checked = with_cx(|cx| scx_check::check(&made.body, cx, Scope::Full)).unwrap();
            assert!(checked.is_clean() && checked.class == Class::Solid);
            let v = vol(&made.body);
            assert!((v - want).abs() < 1e-6, "{bars:?}: {v}, wanted {want}");
        }
    }
}

/// A block whose flat faces are handed over as splines has the shell of the block itself.
#[test]
fn faces_handed_over_as_splines_change_nothing() {
    let cut = |x, y, l, w, turned| slot([x, y], [l, w], turned, None);
    let crossing = [
        cut(15.5, 11.0, 14.5, 9.0, 110.0),
        cut(11.0, 7.0, 16.0, 6.5, 125.0),
    ];
    for (size, slots) in [
        (WIDE, [A, B]),
        (WIDE, [A, through(B)]),
        ([36.0, 26.0, 16.0], crossing),
    ] {
        let b = cut_block(size, &slots, Frame::WORLD);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let [plain, net] = [&b, &twin].map(|b| {
            let made = with_cx(|cx| shell(b, &[], Length::from_mm(-1.0), Join::Extend, cx));
            vol(&made.unwrap().body)
        });
        let want = closed(size, &slots);
        assert!((plain - want).abs() < 1e-6, "{slots:?}: {plain}, {want}");
        assert!((net - plain).abs() < 1e-6, "{slots:?}: {net}, {plain}");
    }
}

/// A block whose top and bottom are split in two, by a cut from side to side past the crossing, has the shell of the block
/// itself: the split is no edge of the shape.
#[test]
fn faces_in_two_on_one_plane_change_nothing() {
    for slots in [[A, B], [A, through(B)]] {
        let b = cut_block(WIDE, &slots, Frame::WORLD);
        // over the middle of the first slot, whose corners stand clear of the cut, and through the second's
        for x in [16.0, 24.0, 40.0] {
            let at = Frame::new(Point3::new(x, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
            let split = with_cx(|cx| {
                let half = scx_make::block(&at, [90.0, 90.0, 60.0].map(Length::from_mm), cx);
                imprint(&b, &half.unwrap().body, Imprint::Edges, cx)
            });
            let split = split.unwrap().body;
            assert!(split.faces().len() > b.faces().len(), "{x}");
            let made = with_cx(|cx| shell(&split, &[], Length::from_mm(-1.0), Join::Extend, cx));
            let (v, want) = (vol(&made.unwrap().body), closed(WIDE, &slots));
            assert!(
                (v - want).abs() < 1e-6,
                "{slots:?} at {x}: {v}, wanted {want}"
            );
        }
    }
}

/// Four times the crossings cost less than sixteen times the work, each crossing with a strip that closes: the
/// question whether one does is asked of the whole body once.
#[test]
fn more_crossings_cost_no_more_each() {
    let cost = |n: u32| {
        let slots: Vec<Slot> = (0..n)
            .flat_map(|i| {
                let on = |s: Slot| Slot {
                    at: [s.at[0] + 40.0 * f64::from(i), s.at[1]],
                    ..s
                };
                [on(A), on(through(B))]
            })
            .collect();
        let size = [20.0 + 40.0 * f64::from(n), 50.0, 20.0];
        let b = cut_block(size, &slots, Frame::WORLD);
        let mut budget = Budget::unlimited();
        let made = with_cx(|cx| {
            let hollow = |cx: &mut Cx<'_>| shell(&b, &[], Length::from_mm(-1.0), Join::Extend, cx);
            cx.metered(&mut budget, hollow)
        });
        let want = closed(size, &slots);
        assert!(
            (vol(&made.unwrap().body) - want).abs() < 1e-6,
            "{n} crossings"
        );
        budget.used()
    };
    let (few, many) = (cost(1), cost(4));
    assert!(many < 16 * few, "{few} {many}");
}

/// With too little work granted the shell ends out of it, and stopped it ends stopped: never as a body without
/// the question whether a strip closes, nor as a refusal.
#[test]
fn a_shell_short_of_work_or_stopped_says_so() {
    let b = cut_block(WIDE, &[A, B], Frame::WORLD);
    let d = Document::default();
    let run = |settings: &Settings, stop: &Stop| {
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&d, settings, &mut scratch, stop, &NoTrace);
        shell(&b, &[], Length::from_mm(-1.0), Join::Extend, cx)
            .map(|d| (vol(&d.body), d.report.work))
    };
    let (whole, work) = run(&Settings::new(), &Stop::new()).unwrap();
    let mut short = 0;
    for k in 0..24 {
        match run(&Settings::new().with_budget(1 << k), &Stop::new()) {
            Ok((v, _)) => assert!((v - whole).abs() < 1e-9, "{k}: {v}, wanted {whole}"),
            Err(e) => {
                short += 1;
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{k}: {e:?}");
            }
        }
    }
    assert!(short > 8, "{short}");
    // the exact grant is enough, and one unit less is not
    let grant = |k: u64| run(&Settings::new().with_budget(k), &Stop::new());
    assert!((grant(work).unwrap().0 - whole).abs() < 1e-9);
    assert_eq!(grant(work - 1).unwrap_err().kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    let e = run(&Settings::new(), &stop).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// A slot that leans: where its floor's middle is, its length and width, how far it is turned in degrees, and how
/// far its way up leans along x and y for 1 along z.
#[derive(Clone)]
struct Leaning([f64; 3], [f64; 2], f64, [f64; 2]);

impl Leaning {
    /// The box it cuts, 45 long along its way up, made larger by `by` all round.
    fn tool(&self, by: f64, cx: &mut Cx<'_>) -> Brep {
        let Self([x, y, z], [long, wide], turned, [i, j]) = *self;
        let up = Vec3::new(i, j, 1.0).normalized().unwrap().as_vec();
        let (s, c) = sin_cos(f64::to_radians(turned));
        let u = Vec3::new(c, s, 0.0);
        let u = (u - up * u.dot(up)).normalized().unwrap().as_vec();
        let [l, w] = [long, wide].map(|v| v + 2.0 * by);
        let at = Point3::new(x, y, z) - up * by - u * (0.5 * l) - up.cross(u) * (0.5 * w);
        let on = Frame::new(at, up, u).unwrap();
        let size = [l, w, 45.0 + 2.0 * by].map(Length::from_mm);
        scx_make::block(&on, size, cx).unwrap().body
    }
}

/// The shell of the block less slots that lean, a wall of 1 and open at the top: the volume wanted and the one
/// made. The hollow is the block moved in by the wall, but for its top, less each slot made larger by it, drawn
/// here with Booleans.
fn leaning_shell(slots: &[Leaning]) -> (f64, Result<f64, OffsetError>) {
    let (hand, [flat, _]) = leaning_shells(WIDE, 1.0, slots);
    (hand, flat)
}

/// [`leaning_shell`] of a block of any size with any wall: of its flat faces, and of their spline copies.
fn leaning_shells(
    block: [f64; 3],
    wall: f64,
    slots: &[Leaning],
) -> (f64, [Result<f64, OffsetError>; 2]) {
    let cut = |low: f64, size: [f64; 3], by: f64, cx: &mut Cx<'_>| {
        let on = Frame::new(Point3::new(low, low, low), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&on, size.map(Length::from_mm), cx).unwrap();
        slots.iter().fold(block.body, |b, s| {
            let tool = s.tool(by, cx);
            boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body
        })
    };
    with_cx(|cx| {
        let [x, y, z] = block;
        let body = cut(0.0, block, 0.0, cx);
        let inside = cut(wall, [x - 2.0 * wall, y - 2.0 * wall, z - wall], wall, cx);
        let top = |f: &scx_brep::Face<'_>| {
            scx_local::flat_face(*f, 1e-6)
                .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - z).abs() < 1e-6)
        };
        let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let made = [&body, &twin].map(|b| {
            shell(b, &open, Length::from_mm(-wall), Join::Extend, cx).map(|d| {
                let checked = scx_check::check(&d.body, cx, Scope::Full).unwrap();
                assert!(checked.is_clean() && checked.class == Class::Solid);
                vol(&d.body)
            })
        });
        (vol(&body) - vol(&inside), made)
    })
}

/// Three slots that run out of one side. In the first two blocks the last has a roof, and split off and grown alone it
/// took up to 3.9 mm^3 more than any wall asks for. In the third the cap of one slot meets another's wall at 14.5 degrees,
/// and the growth ran on between them and took 21 mm^3 too much. Those may be refused. In the last a face goes in two on the
/// way, where the corner of the slot with the roof comes to its far edge, and the shell is made. By hand each slot is
/// made larger by the wall all round, layer by layer.
#[test]
fn a_slot_with_a_roof_split_off_never_takes_more_than_the_wall() {
    // with the wall and the volume by hand
    let blocks: [([Roofed; 3], f64, f64, bool); 4] = [
        (
            [
                ([7.0, 29.5], [17.0, 7.5], 94.0, [11.5, 21.0]),
                ([7.0, 33.5], [20.0, 5.5], 5.0, [11.5, 21.0]),
                ([9.5, 33.5], [12.0, 8.0], 23.0, [12.5, 15.0]),
            ],
            1.7,
            13_046.879_206,
            false,
        ),
        (
            [
                ([7.5, 29.0], [16.0, 8.5], 93.0, [11.0, 21.0]),
                ([7.0, 33.0], [20.0, 5.0], 5.0, [11.5, 21.0]),
                ([9.5, 33.5], [11.0, 8.5], 22.0, [12.5, 15.0]),
            ],
            1.7,
            13_096.002_232,
            false,
        ),
        (
            [
                ([5.9, 18.5], [11.4, 7.7], 99.0, [3.8, 21.0]),
                ([10.4, 16.5], [17.4, 2.6], 41.0, [11.7, 21.0]),
                ([4.5, 21.4], [13.7, 7.0], 113.5, [3.7, 21.0]),
            ],
            1.3,
            10_348.570_071,
            false,
        ),
        (
            [
                ([8.0, 29.5], [17.0, 8.0], 94.0, [11.5, 21.0]),
                ([7.0, 33.5], [19.0, 5.0], 5.0, [12.0, 21.0]),
                ([10.0, 33.5], [11.0, 9.0], 20.0, [12.5, 15.0]),
            ],
            1.7,
            13_071.236_523,
            true,
        ),
    ];
    for (slots, wall, want, builds) in blocks {
        roofed_holds(&slots, wall, want, builds);
    }
}

/// The smaller slot split off and grown alone, its cap in the other's wall moved with it, took 11 mm^3 more than any wall asks
/// for. That is no shell of a wall of 1. In the second block another edge closes before the strip does.
#[test]
fn a_leaning_slot_split_off_never_takes_more_than_the_wall() {
    for slots in [
        [
            Leaning([19.25, 18.89, 7.17], [22.97, 3.88], 103.74, [-0.1, -0.14]),
            Leaning([23.3, 17.15, 7.17], [12.22, 4.47], 114.24, [0.12, -0.04]),
        ],
        [
            Leaning([42.84, 17.82, 4.7], [25.96, 3.47], 76.87, [-0.11, -0.17]),
            Leaning([47.51, 23.58, 4.7], [25.02, 8.61], 46.47, [0.06, -0.13]),
        ],
    ] {
        let (want, v) = leaning_shell(&slots);
        match v {
            Ok(v) => assert!((v - want).abs() < 1e-6, "{v}, wanted {want}"),
            Err(e) => assert!(
                matches!(
                    e,
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                ),
                "{e:?}"
            ),
        }
    }
}

/// Two slots that lean and cross beside the opening: the sides that meet are narrow ledges for each other, and the wall over those
/// that the shell lacks is added by itself. No more may be added than that: in the first four blocks a piece came to stand in the
/// hollow, 0.07 to 3.7 mm^3 of it, where the sides meet at a small angle and a corner or an edge far from there was read as if
/// it stood before the place. In the fifth the piece is needed, 0.0033 mm^3, up to where a corner's edge has run out
/// through the ledge. In the sixth, as splines, two planes of one wall are parted by less than twice the resolution, and the shell's
/// own face lies between them: nothing is lacking there. In the last a corner's edge ends on the very plane that it is carried on
/// along, and is not ended by that. Flat faces and splines, sampled and proved.
#[test]
fn no_wall_is_added_beside_leaning_slots_that_is_not_lacking() {
    // with the wall and the volume by hand: the hollow is the block moved in, less each slot made larger by the wall
    let blocks = [
        (
            [
                Leaning([38.5, 27.5, 5.5], [25.0, 2.5], 121.0, [-0.03, 0.17]),
                Leaning([37.5, 25.0, 6.5], [25.0, 5.5], 132.0, [-0.11, 0.1]),
            ],
            1.0,
            8_453.422_352,
        ),
        (
            [
                Leaning([39.0, 26.0, 5.5], [23.5, 2.5], 119.0, [0.0, 0.14]),
                Leaning([37.5, 23.0, 6.0], [24.5, 5.5], 132.0, [-0.06, 0.08]),
            ],
            1.0,
            8_522.105_401,
        ),
        (
            [
                Leaning([37.0, 25.5, 7.0], [23.5, 3.0], 118.0, [-0.04, 0.15]),
                Leaning([35.5, 22.5, 6.5], [24.5, 5.0], 133.0, [-0.09, 0.09]),
            ],
            1.0,
            8_465.009_321,
        ),
        (
            [
                Leaning([30.0, 30.0, 5.0], [50.0, 12.0], 75.0, [-0.1, 0.15]),
                Leaning([29.0, 19.0, 5.0], [20.0, 10.0], 60.0, [0.1, 0.15]),
            ],
            2.0,
            17_791.490_227,
        ),
        (
            [
                Leaning([32.0, 32.0, 10.0], [22.0, 4.5], 122.0, [0.15, 0.05]),
                Leaning([29.0, 28.0, 10.0], [25.0, 4.5], 4.0, [-0.05, -0.2]),
            ],
            1.0,
            8_360.581_141,
        ),
        (
            [
                Leaning([22.0, 33.0, 5.0], [50.0, 5.0], 45.0, [0.0, 0.1]),
                Leaning([22.0, 20.0, 5.0], [25.0, 8.0], 120.0, [0.0, 0.15]),
            ],
            1.0,
            9_635.070_509,
        ),
        (
            [
                Leaning([28.04, 25.2, -10.0], [14.4, 2.55], 113.6, [0.0, 0.0]),
                Leaning([24.13, 30.39, -10.0], [25.69, 5.01], 141.2, [-0.1, -0.07]),
            ],
            1.0,
            8_323.787_404,
        ),
    ];
    for (slots, wall, want) in &blocks {
        let body = with_cx(|cx| {
            let block = scx_make::block(&Frame::WORLD, WIDE.map(Length::from_mm), cx).unwrap();
            slots.iter().fold(block.body, |b, s| {
                let tool = s.tool(0.0, cx);
                boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body
            })
        });
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (body, proofs) in [&body, &twin]
            .into_iter()
            .flat_map(|b| [Proofs::Sample, Proofs::Prove].map(|p| (b, p)))
        {
            let top = |f: &scx_brep::Face<'_>| {
                scx_local::flat_face(*f, 1e-6)
                    .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-6)
            };
            let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
            let d = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let made = shell(body, &open, Length::from_mm(-wall), Join::Extend, cx).unwrap();
            let checked = scx_check::check(&made.body, cx, Scope::Full).unwrap();
            assert!(checked.is_clean() && checked.class == Class::Solid);
            let v = vol(&made.body);
            assert!((v - want).abs() < 2e-6, "{proofs:?}: {v}, wanted {want}");
        }
    }
}

/// The shell, 1 mm thick and open at the top, of a block with two slots: one through it, 9 by 22, whose side towards -x
/// leans by `lean` (in radians) from its foot, outwards going up, and one with a floor that crosses its corner at 60 degrees.
/// `swap` cuts them in the other order. A shell that is built passes the full check.
fn beside_a_leaning_side(lean: f64, swap: bool) -> Result<f64, OffsetError> {
    with_cx(|cx| {
        let block = |at: Point3, z: Vec3, x: Vec3, size: [f64; 3], cx: &mut Cx<'_>| {
            let on = Frame::new(at, z, x).unwrap();
            scx_make::block(&on, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let (s, c) = sin_cos(lean);
        // the stock beside the leaning side, from the side on
        let beside = block(
            Point3::new(11.5, 0.0, 0.0) + Vec3::new(-s, 0.0, c) * 35.0,
            Vec3::new(-c, 0.0, -s),
            Vec3::Y,
            [50.0, 45.0, 20.0],
            cx,
        );
        let wide = block(
            Point3::new(8.5, 14.0, -5.0),
            Vec3::Z,
            Vec3::X,
            [12.0, 22.0, 30.0],
            cx,
        );
        let a = boolean(&wide, &beside, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let (sn, cs) = sin_cos(f64::to_radians(60.0));
        let (u, v) = (Vec3::new(cs, sn, 0.0), Vec3::new(-sn, cs, 0.0));
        let b = block(
            Point3::new(18.0, 22.0, 8.0) - u * 13.0 - v * 1.5,
            Vec3::Z,
            u,
            [26.0, 3.0, 17.0],
            cx,
        );
        let tools = if swap { [b, a] } else { [a, b] };
        let whole = block(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X, WIDE, cx);
        let body = tools.iter().fold(whole, |w, t| {
            boolean(&w, t, BooleanOp::Subtract, cx).unwrap().body
        });
        let top = |f: &scx_brep::Face<'_>| {
            scx_local::flat_face(*f, 1e-6)
                .is_some_and(|(o, n)| n.dot(Vec3::Z) > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-6)
        };
        let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
        let made = shell(&body, &open, Length::from_mm(-1.0), Join::Extend, cx)?;
        let checked = scx_check::check(&made.body, cx, Scope::Full).unwrap();
        assert!(checked.is_clean() && checked.class == Class::Solid);
        Ok(vol(&made.body))
    })
}

/// The strip of wall between a slot's corner and the other slot's leaning side closes first at the floor where the slot
/// opens upwards, and first at the top where it narrows. The move is not split there: the shell is refused by name.
#[test]
fn a_strip_beside_a_leaning_side_is_refused() {
    for degrees in [0.1, -0.1] {
        for swap in [false, true] {
            let made = beside_a_leaning_side(f64::to_radians(degrees), swap);
            assert!(
                matches!(
                    made,
                    Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{degrees}: {made:?}"
            );
        }
    }
}

/// A hollow that ends on no wall is refused by name: in the first block a pocket beside the slots was filled up to the
/// plane of a face that only closed a slot off, 48 mm^3 with a wall of 2 and 101 with one of 2.5. With a wall of 1.3 it is made.
/// In the second a strip of floor that the body shows was missing under a wall of 0.95 where 1 was asked.
#[test]
fn a_hollow_that_ends_on_no_wall_is_refused() {
    let pair = [
        Leaning([64.0, 30.0, 22.0], [20.0, 5.0], 5.0, [0.2, 0.0]),
        Leaning([58.0, 35.0, 20.0], [20.0, 6.0], 90.0, [-0.2, 0.0]),
    ];
    let strip = [
        Leaning([38.0, 27.0, 6.5], [25.0, 3.0], 119.0, [-0.02, 0.16]),
        Leaning([35.5, 22.5, 7.0], [24.5, 5.5], 133.0, [-0.06, 0.12]),
    ];
    let long = [120.0, 60.0, 40.0];
    for (block, wall, mut slots, want) in [
        (long, 1.3, pair.clone(), Some(29_964.064_588)),
        (long, 2.0, pair.clone(), None),
        (long, 2.5, pair, None),
        (WIDE, 1.0, strip, None),
    ] {
        for _ in 0..2 {
            slots.reverse();
            let (hand, made) = leaning_shells(block, wall, &slots);
            for made in made {
                match (want, made) {
                    (Some(want), Ok(v)) => {
                        assert!((hand - want).abs() < 1e-5, "{hand}");
                        assert!((v - want).abs() < 1e-5, "{wall}: {v}, wanted {want}");
                    }
                    (None, Err(OffsetError::Unsupported(why))) => assert!(
                        matches!(why, OffsetUnsupported::TopologyChanges { .. }),
                        "{wall}: {why:?}"
                    ),
                    (_, made) => panic!("{wall}: {made:?}, by hand {hand}"),
                }
            }
        }
    }
}

/// A side that leans by more than 1e-9 rad is none that stands upright (`planar::upright`), and the strip beside it is not
/// read: the shell would be 3.825 mm^3 too thin, and is refused by name. By a little less than that the wall is whole.
#[test]
fn a_side_that_leans_just_too_much_is_refused() {
    for swap in [false, true] {
        let v = beside_a_leaning_side(0.9e-9, swap).unwrap();
        assert!((v - 8_429.879_260).abs() < 1e-5, "{v}");
        let made = beside_a_leaning_side(1.1e-9, swap);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(
                    OffsetUnsupported::TopologyChanges { .. }
                ))
            ),
            "{made:?}"
        );
    }
}
