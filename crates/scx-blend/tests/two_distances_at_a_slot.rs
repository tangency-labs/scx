// Written for solidcorex. Apache-2.0.
//! Blends of unlike reach at the open corner of a slot (row `PF13990`, issue #4706). At the corner of the
//! slot's floor the upright's blend reaches further along the slot's wall than the floor edge's does along
//! the floor, and ends on the floor's plane. Its rail was first cut where it meets the floor edge's blend
//! carried on, above the floor, and in a shallow slot the top edge's blend had cut it off below that
//! already: the corner was refused.
//!
//! And the same mouth with a groove beside it (row `PF12826`, issue #3553): a wedge past the groove was left
//! standing without a word, or the chamfers were refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;
use std::sync::Arc;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// Where the block ends in x and y and its height, and how far the slot goes in from the front.
const SIDE: f64 = 40.0;
const TOP: f64 = 36.0;
const IN: f64 = 20.0;
/// The slot's wall at the corner; the slot lies at smaller x.
const WALL: f64 = 23.0;

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut s, acc) = (Scratch::new(), RelAccuracy::new(1e-12).unwrap());
    volume(b, acc, &mut s, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .value
}

fn clean(b: &Brep, proofs: Proofs) -> bool {
    with(proofs, |cx| scx_check::check(b, cx, Scope::Full))
        .is_ok_and(|f| f.class == Class::Solid && f.list.is_empty() && f.undecided.is_empty())
}

/// A block open at the front, y = 0, and on top, with a slot `deep` and `wide`; the front leans back by
/// `lean` for each unit down.
#[derive(Clone, Copy, Debug)]
struct Slot {
    deep: f64,
    wide: f64,
    lean: f64,
    turned: bool,
}

/// The slot's mouth edges: along the top, upright and on the floor at the front, each on the slot's
/// right-hand wall, its left-hand one or between.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pick {
    Top,
    Upright,
    Floor,
    TopLeft,
    UprightLeft,
    Back,
}
use Pick::{Back, Floor, Top, TopLeft, Upright, UprightLeft};
const CORNER: [Pick; 3] = [Top, Upright, Floor];
const LEFT: [Pick; 3] = [TopLeft, UprightLeft, Floor];
const MOUTH: [Pick; 6] = [Top, Upright, Floor, TopLeft, UprightLeft, Back];

impl Slot {
    fn plain(deep: f64, wide: f64) -> Self {
        Self {
            deep,
            wide,
            lean: 0.0,
            turned: false,
        }
    }

    fn place(self) -> Frame {
        if self.turned {
            let z = Vec3::new(0.3, -0.5, 0.8);
            Frame::new(Point3::new(7.0, -11.0, 3.0), z, Vec3::new(0.6, 0.7, 0.2)).unwrap()
        } else {
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
        }
    }

    fn out(self, [x, y, z]: [f64; 3]) -> Point3 {
        let f = self.place();
        f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z
    }

    fn back(self, p: Point3) -> [f64; 3] {
        let f = self.place();
        let d = p - f.origin();
        [f.x(), f.y(), f.z()].map(|a| a.as_vec().dot(d))
    }

    /// The box from `a` to `b`, leaned by `lean` about the line y = 0, z = `TOP`.
    fn block(self, a: [f64; 3], b: [f64; 3], lean: f64) -> Brep {
        let o = Point3::new(0.0, 0.0, 0.0);
        let along = |v: [f64; 3]| self.out(v) - self.out([0.0; 3]);
        let n = 1.0 / (1.0 + lean * lean).sqrt();
        let (y, z) = (along([0.0, n, lean * n]), along([0.0, -lean * n, n]));
        let x = along([1.0, 0.0, 0.0]);
        let hinge = self.out([0.0, 0.0, TOP]) - o;
        let corner = o + hinge + x * a[0] + y * a[1] + z * (a[2] - TOP);
        let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(Length::from_mm);
        made::block(
            &Frame::new(corner, z, x).unwrap(),
            size,
            &Document::default(),
        )
        .unwrap()
        .body
    }

    fn body(self) -> Brep {
        let less = |a: &Brep, b: &Brep| {
            with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        };
        let mut b = self.block([-20.0, -20.0, 0.0], [SIDE, SIDE, TOP], 0.0);
        let front = self.block([-29.0, -60.0, -40.0], [60.0, 0.0, 70.0], self.lean);
        b = less(&b, &front);
        let slot = [WALL - self.wide, -30.0, TOP - self.deep];
        less(&b, &self.block(slot, [WALL, IN, 50.0], 0.0))
    }

    /// The edge at `pick` and its face away from the slot's inside: the top, the front, or for the floor's
    /// edge the floor.
    fn edge(self, b: &Brep, pick: Pick) -> (EdgeId, FaceId) {
        let all = self.pieces(b, pick);
        assert_eq!(all.len(), 1, "{pick:?}");
        all[0]
    }

    /// The edges that lie along [`Slot::edge`]'s place, from the front or the floor on, each with that face.
    fn pieces(self, b: &Brep, pick: Pick) -> Vec<(EdgeId, FaceId)> {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
        let (left, floor) = (WALL - self.wide, TOP - self.deep);
        let front = |p: [f64; 3]| near(p[1], self.lean * (TOP - p[2]));
        let on = |p: [f64; 3]| match pick {
            Top => near(p[0], WALL) && near(p[2], TOP),
            TopLeft => near(p[0], left) && near(p[2], TOP),
            Back => near(p[1], IN) && near(p[2], TOP),
            Upright => near(p[0], WALL) && front(p),
            UprightLeft => near(p[0], left) && front(p),
            Floor => near(p[2], floor) && front(p),
        };
        let mut found: Vec<([f64; 3], EdgeId)> = b
            .edges()
            .filter_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = [interval.min(), interval.max()].map(|t| self.back(curve.point(t)));
                let mid = [0, 1, 2].map(|k| 0.5 * (ends[0][k] + ends[1][k]));
                ends.iter().all(|p| on(*p)).then(|| (mid, e.id()))
            })
            .collect();
        found.sort_by(|(p, _), (q, _)| p.iter().sum::<f64>().total_cmp(&q.iter().sum()));
        let outer = |f: FaceId| {
            b.face(f).unwrap().uses().all(|u| {
                let p = self.back(u.edge().start().point());
                match pick {
                    Top | TopLeft | Back => near(p[2], TOP),
                    Upright | UprightLeft => front(p),
                    Floor => near(p[2], floor),
                }
            })
        };
        let side = |e: EdgeId| {
            let mut faces = b.edge(e).unwrap().fins().map(|x| x.face);
            faces.find(|f| outer(*f)).unwrap()
        };
        found.into_iter().map(|(_, e)| (e, side(e))).collect()
    }
}

/// How an edge is blended: `[on the top, front or floor, on the other face]`, one distance, or a radius.
#[derive(Clone, Copy, Debug)]
enum Cut {
    Two(f64, f64),
    One(f64),
    Round(f64),
}

/// One ask for `edges`, two distances measured from the first one's face.
fn ask_of(edges: &[(EdgeId, FaceId)], cut: Cut) -> BlendAsk {
    let mm = Length::from_mm;
    let (size, section) = match cut {
        Cut::Two(p, q) => (
            Size::Chamfer(Chamfer::Distances {
                first: mm(p),
                second: mm(q),
                along: edges[0].1,
            }),
            Section::Chord,
        ),
        Cut::One(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Cut::Round(r) => (Size::Radius(mm(r)), Section::Circle),
    };
    BlendAsk {
        edges: edges.iter().map(|e| e.0).collect(),
        size,
        section,
    }
}

fn blended(
    b: &Brep,
    slot: Slot,
    asks: &[(Pick, Cut)],
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(pick, cut)| ask_of(&[slot.edge(b, pick)], cut))
        .collect();
    with(proofs, |cx| blend(b, &asks, cx)).map(|d| d.done.body)
}

/// The integral of `a (1 - t / p) b (1 - t / r)` while both are positive: what two chamfers about one
/// corner share.
fn shared(a: f64, b: f64, p: f64, r: f64) -> f64 {
    let m = p.min(r);
    a * b * (m - m * m / 2.0 * (1.0 / p + 1.0 / r) + m * m * m / (3.0 * p * r))
}

/// What the chamfers take of an upright slot by hand, no wall shorter than the top's chamfer reaches: each
/// edge's wedge over its length, less what two share at the top, with what both take past an inner corner.
fn by_hand(slot: Slot, asks: &[(Pick, Cut)]) -> f64 {
    let size = |pick: Pick| {
        asks.iter().find(|a| a.0 == pick).map(|a| match a.1 {
            Cut::Two(p, q) => (p, q),
            Cut::One(d) => (d, d),
            Cut::Round(_) => panic!("no round"),
        })
    };
    let mut gone = 0.0;
    for (top, up) in [(Top, Upright), (TopLeft, UprightLeft)] {
        if let Some((p, q)) = size(top) {
            gone += IN * p * q / 2.0;
            if let Some((p1, q1)) = size(up) {
                gone -= shared(q, q1, p, p1);
            }
            if let Some((p1, q1)) = size(Back) {
                gone += shared(p, p1, q, q1);
            }
        }
        if let Some((p, q)) = size(up) {
            gone += slot.deep * p * q / 2.0;
            if let Some((f, g)) = size(Floor) {
                gone += shared(p, g, q, f);
            }
        }
    }
    for pick in [Floor, Back] {
        gone += size(pick).map_or(0.0, |(p, q)| slot.wide * p * q / 2.0);
    }
    gone
}

/// What the blends of `asks` take of `slot`, with the count of faces left; a body that is not clean is an
/// error.
fn taken(slot: Slot, asks: &[(Pick, Cut)], proofs: Proofs) -> Result<(f64, usize), String> {
    let part = slot.body();
    let made = blended(&part, slot, asks, proofs).map_err(|e| e.to_string())?;
    if !clean(&made, proofs) {
        return Err("not clean".to_string());
    }
    Ok((vol(&part) - vol(&made), made.faces().count()))
}

/// The sizes of the top's edges, the uprights and the floor's, the distance on the slot's wall at the top
/// (no slot here is shallower) and the depth below which the corner was refused. Where the floor's edge
/// reaches further than the upright it was the slot's width that told, and the depth here is any.
fn sizes() -> Vec<([Cut; 3], f64, f64)> {
    let two = |p: f64, q: f64| ([Cut::Two(p, q); 3], q, q * q / p);
    vec![
        two(3.0, 5.0),
        two(4.0, 5.0),
        two(2.0, 5.0),
        two(4.0, 6.0),
        two(2.0, 3.0),
        // the floor's edge reaches further than the upright does
        ([Cut::Two(5.0, 3.0); 3], 3.0, 6.0),
        // the sizes swapped at one edge
        (
            [Cut::Two(5.0, 3.0), Cut::Two(3.0, 5.0), Cut::Two(3.0, 5.0)],
            3.0,
            19.0 / 3.0,
        ),
        // one distance at each edge, not the same at all
        ([Cut::One(5.0), Cut::One(5.0), Cut::One(2.0)], 5.0, 8.0),
        ([Cut::One(4.0), Cut::One(2.0), Cut::One(5.0)], 4.0, 10.0),
    ]
}

/// The corner builds at every depth, with the volume by hand on both sides of the old limit and the faces
/// it has in a deep slot: at the slot's right, at its left, and round its whole mouth.
#[test]
fn the_corner_of_a_shallow_slot_builds_as_in_a_deep_one() {
    let mut wrong = Vec::new();
    for (k, (cuts, reach, limit)) in sizes().into_iter().enumerate() {
        for (j, picks) in [&CORNER[..], &LEFT[..], &MOUTH[..]].into_iter().enumerate() {
            let asks: Vec<(Pick, Cut)> = picks
                .iter()
                .map(|&p| match p {
                    Top | TopLeft | Back => (p, cuts[0]),
                    Upright | UprightLeft => (p, cuts[1]),
                    Floor => (p, cuts[2]),
                })
                .collect();
            let deep = Slot::plain(limit + 9.0, 6.0);
            let (_, faces) = taken(deep, &asks, Proofs::Sample).unwrap();
            let depths = [
                reach + 0.01,
                0.5 * (reach + limit),
                limit - 0.05,
                limit + 0.05,
            ];
            for (i, h) in depths.into_iter().filter(|h| *h > reach).enumerate() {
                let mut slot = Slot::plain(h, [6.0, 20.0, 1.0][(i + j) % 3]);
                slot.turned = (i + k) % 2 == 1;
                let proofs = BOTH[(i + j + k) % 2];
                let row = format!("{cuts:?}, {picks:?}, {slot:?}, {proofs:?}");
                match taken(slot, &asks, proofs) {
                    Ok((gone, n)) => {
                        let off = gone - by_hand(slot, &asks);
                        if off.abs() > 1e-6 || n != faces {
                            wrong.push(format!("{row}: off by {off:.7}, {n} faces for {faces}"));
                        }
                    }
                    Err(e) => wrong.push(format!("{row}: {e}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The reported slot, 6 by 6 with distances of 3 and 5: 233 at one corner and 496 round the mouth, by hand,
/// so 56647 and 56384 of the block 40 by 40 by 36.
#[test]
fn the_reported_slot_builds() {
    let slot = Slot::plain(6.0, 6.0);
    for (picks, want) in [(&CORNER[..], 233.0), (&MOUTH[..], 496.0)] {
        let asks: Vec<_> = picks.iter().map(|p| (*p, Cut::Two(3.0, 5.0))).collect();
        assert!((by_hand(slot, &asks) - want).abs() < 1e-9);
        for proofs in BOTH {
            let (gone, _) = taken(slot, &asks, proofs).unwrap();
            assert!((gone - want).abs() < 1e-6, "{picks:?}, {proofs:?}: {gone}");
        }
    }
}

/// One size at every edge, and the front leans: along the slot's floor and its wall the reach is not the
/// same then either. Past the chamfers' own depth what is taken grows by the same amount with each unit of
/// depth, so two deep slots tell it for a shallow one.
#[test]
fn one_size_under_a_leaning_front_builds_in_a_shallow_slot() {
    let mut wrong = Vec::new();
    for cut in [Cut::One(3.0), Cut::Round(3.0)] {
        let asks = CORNER.map(|p| (p, cut));
        for lean in [-0.5, -0.2, 0.2, 0.5] {
            for proofs in BOTH {
                let at = |deep: f64| {
                    let mut slot = Slot::plain(deep, 6.0);
                    slot.lean = lean;
                    taken(slot, &asks, proofs)
                };
                let (a, b) = (at(12.0).unwrap(), at(16.0).unwrap());
                for deep in [3.05, 3.3, 5.0] {
                    let want = a.0 + (b.0 - a.0) * (deep - 12.0) / 4.0;
                    let row = format!("{cut:?}, leaning {lean}, {deep} deep, {proofs:?}");
                    match at(deep) {
                        Ok((gone, n)) if (gone - want).abs() < 1e-5 && n == a.1 => {}
                        got => wrong.push(format!("{row}: {got:?} for {want}, {} faces", a.1)),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `a` less `b`.
fn less(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A groove beside the slot's wall: how far off it starts, its width and its depth, and whether it is
/// along the top or up the front, through the whole block either way.
#[derive(Clone, Copy, Debug)]
struct Groove {
    off: f64,
    wide: f64,
    deep: f64,
    on_top: bool,
}

impl Groove {
    fn block(self, slot: Slot) -> Brep {
        let x = [WALL + self.off, WALL + self.off + self.wide];
        if self.on_top {
            slot.block([x[0], -5.0, TOP - self.deep], [x[1], 50.0, 50.0], 0.0)
        } else {
            slot.block([x[0], -5.0, -5.0], [x[1], self.deep, 50.0], 0.0)
        }
    }
}

/// The volume of `slot` blended beside the groove, and of the same with the groove cut after: that is right.
fn both_orders(
    slot: Slot,
    groove: Groove,
    asks: &[(Pick, Cut)],
    proofs: Proofs,
) -> Result<(f64, f64), String> {
    let (plain, cut) = (slot.body(), groove.block(slot));
    let whole = blended(&plain, slot, asks, Proofs::Sample).unwrap();
    let made = blended(&less(&plain, &cut), slot, asks, proofs).map_err(|e| e.to_string())?;
    if !clean(&made, proofs) {
        return Err("not clean".to_string());
    }
    Ok((vol(&made), vol(&less(&whole, &cut))))
}

/// The reported slot and groove. The wedge left was 1.493333, 0.729167 and 1.44 at the first three sizes.
#[test]
fn no_wedge_stands_past_the_reported_groove() {
    let slot = Slot::plain(6.0, 6.0);
    let groove = Groove {
        off: 1.0,
        wide: 2.0,
        deep: 2.0,
        on_top: false,
    };
    // the reported block is 40 wide, this one 60
    let more = 20.0 * SIDE * TOP;
    for (p, q, want) in [
        (5.0, 4.0, 56526.24),
        (4.0, 5.0, 56532.320833333),
        (5.0, 3.0, 56577.582222222),
        (5.0, 5.0, 56476.666666667),
    ] {
        let mut asks = [Top, Upright].map(|k| (k, Cut::Two(p, q)));
        for proofs in BOTH {
            let (got, after) = both_orders(slot, groove, &asks, proofs).unwrap();
            assert!(
                (got - more - want).abs() < 1e-5,
                "{p}, {q}, {proofs:?}: {got}"
            );
            assert!((got - after).abs() < 1e-5, "{p}, {q}, {proofs:?}: {after}");
            asks.reverse();
        }
    }
}

/// Chamfers beside a groove take what they take where the groove is cut after, whatever the edges, the
/// sizes, their order and the way the groove runs.
#[test]
fn chamfers_beside_a_groove_are_those_the_groove_is_cut_after() {
    let two = |p, q| [Cut::Two(p, q); 3];
    let sizes = [
        two(5.0, 4.0),
        two(4.0, 5.0),
        two(5.0, 3.0),
        two(3.0, 5.0),
        [Cut::One(5.0); 3],
        [Cut::One(5.0), Cut::One(3.0), Cut::One(4.0)],
    ];
    let mut wrong = Vec::new();
    let mut n = 0;
    for cuts in sizes {
        for (off, wide, deep) in [(1.0, 2.0, 2.0), (1.0, 2.0, 4.0), (2.5, 7.0, 2.0)] {
            for on_top in [false, true] {
                let groove = Groove {
                    off,
                    wide,
                    deep,
                    on_top,
                };
                for picks in [&CORNER[..2], &CORNER[..], &MOUTH[..]] {
                    let mut asks: Vec<(Pick, Cut)> = picks
                        .iter()
                        .map(|&p| match p {
                            Top | TopLeft | Back => (p, cuts[0]),
                            Upright | UprightLeft => (p, cuts[1]),
                            Floor => (p, cuts[2]),
                        })
                        .collect();
                    n += 1;
                    if n % 3 == 0 {
                        asks.reverse();
                    }
                    let mut slot = Slot::plain(6.0, 6.0);
                    slot.turned = n % 5 < 2;
                    let proofs = BOTH[n / 2 % 2];
                    match both_orders(slot, groove, &asks, proofs) {
                        Ok((got, want)) if (got - want).abs() < 1e-5 => {}
                        got => wrong.push(format!(
                            "{asks:?}, {groove:?}, {slot:?}, {proofs:?}: {got:?}"
                        )),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The reported wide slot with a groove along the top: 5 and 5 is one distance of 5. It was refused, "the
/// face is not one of the edge's faces".
#[test]
fn two_like_distances_are_one_beside_a_groove() {
    let slot = Slot::plain(18.0, 20.0);
    let groove = Groove {
        off: 4.0,
        wide: 7.0,
        deep: 2.0,
        on_top: true,
    };
    for proofs in BOTH {
        let of = |cut| both_orders(slot, groove, &MOUTH.map(|p| (p, cut)), proofs).unwrap();
        let (one, two) = (of(Cut::One(5.0)), of(Cut::Two(5.0, 5.0)));
        assert!((one.0 - two.0).abs() < 1e-6, "{proofs:?}: {one:?}, {two:?}");
        assert!((two.0 - two.1).abs() < 1e-5, "{proofs:?}: {two:?}");
    }
}

/// `b` with the one edge at `pick` cut in two, at `t` of its length.
fn split(b: &Brep, slot: Slot, pick: Pick, t: f64) -> Brep {
    let (e, _) = slot.edge(b, pick);
    let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
        panic!("no curve")
    };
    let at = interval.min() + t * (interval.max() - interval.min());
    with(Proofs::Prove, |cx| scx_local::split_edge(b, e, at, cx))
        .unwrap()
        .done
        .body
}

/// `b` with every plane face as its spline image.
fn as_splines(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for face in b.faces() {
        let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let shorter = orders(n - 1);
    let put = |at: usize| {
        shorter.iter().map(move |o| {
            let mut o = o.clone();
            o.insert(at, n - 1);
            o
        })
    };
    (0..n).flat_map(put).collect()
}

/// The slot and groove of the report, `cuts` at the top's edge and the upright, one of them or both split:
/// the part, its plain volume blended, and the pieces of each.
struct Halves {
    slot: Slot,
    part: Brep,
    want: f64,
    cuts: [Cut; 2],
}

impl Halves {
    fn of(cuts: [Cut; 2], splits: &[(Pick, f64)], splines: bool) -> Self {
        let slot = Slot::plain(6.0, 6.0);
        let groove = Groove {
            off: 1.0,
            wide: 2.0,
            deep: 2.0,
            on_top: false,
        }
        .block(slot);
        let plain = slot.body();
        let asks = [(Top, cuts[0]), (Upright, cuts[1])];
        let whole = blended(&plain, slot, &asks, Proofs::Sample).unwrap();
        let mut part = less(&plain, &groove);
        for &(pick, t) in splits {
            part = split(&part, slot, pick, t);
        }
        if splines {
            part = as_splines(&part);
        }
        Self {
            slot,
            part,
            want: vol(&less(&whole, &groove)),
            cuts,
        }
    }

    /// An ask for each piece, or for each pick with its pieces together.
    fn asks(&self, apart: bool) -> Vec<BlendAsk> {
        let mut asks = Vec::new();
        for (pick, cut) in [Top, Upright].into_iter().zip(self.cuts) {
            let pieces = self.slot.pieces(&self.part, pick);
            if apart {
                asks.extend(pieces.iter().map(|p| ask_of(&[*p], cut)));
            } else {
                asks.push(ask_of(&pieces, cut));
            }
        }
        asks
    }

    /// Whether `asks` build the body with the groove cut after.
    fn is_right(&self, asks: &[BlendAsk], proofs: Proofs) -> Result<(), String> {
        let made = with(proofs, |cx| blend(&self.part, asks, cx)).map_err(|e| e.to_string())?;
        let (made, want) = (made.done.body, self.want);
        let got = vol(&made);
        if (got - want).abs() > 1e-5 {
            return Err(format!("{got} for {want}"));
        }
        if clean(&made, proofs) {
            Ok(())
        } else {
            Err("not clean".to_string())
        }
    }
}

/// An edge split in two is one edge to the picks: near half, far half and the other edge asked one by one, in
/// all their orders, build what one ask of both halves does. In three of the six orders the wedge came back
/// (85327.733333 for 85326.24, the check clean); in the other three the chamfers were refused.
#[test]
fn the_halves_of_a_split_edge_build_in_every_order() {
    let two = |p, q| [Cut::Two(p, q); 2];
    let mut wrong = Vec::new();
    for (k, cuts) in [two(5.0, 4.0), two(4.0, 5.0), [Cut::One(5.0), Cut::One(3.0)]]
        .into_iter()
        .enumerate()
    {
        for splits in [
            &[(Top, 0.5)][..],
            &[(Top, 0.2)],
            &[(Upright, 0.5)],
            &[(Top, 0.5), (Upright, 0.4)],
        ] {
            for splines in [false, true] {
                let h = Halves::of(cuts, splits, splines);
                if k == 0 {
                    assert!((h.want - 85326.24).abs() < 1e-5, "{}", h.want);
                }
                for proofs in BOTH {
                    for apart in [false, true] {
                        let asks = h.asks(apart);
                        for o in orders(asks.len()) {
                            let now: Vec<_> = o.iter().map(|&i| asks[i].clone()).collect();
                            if let Err(e) = h.is_right(&now, proofs) {
                                let row = format!("{cuts:?}, {splits:?}, splines {splines}");
                                wrong.push(format!("{row}, {proofs:?}, {apart}, {o:?}: {e}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// One half of the top's edge in one ask with the upright, the other half in an ask of its own.
#[test]
fn a_half_asked_with_the_other_edge_takes_the_far_half_along() {
    for splines in [false, true] {
        let cut = Cut::One(5.0);
        let h = Halves::of([cut; 2], &[(Top, 0.5)], splines);
        let halves = h.slot.pieces(&h.part, Top);
        let up = h.slot.edge(&h.part, Upright);
        for (with_it, alone) in [(0, 1), (1, 0)] {
            let mut asks = vec![
                ask_of(&[up, halves[with_it]], cut),
                ask_of(&[halves[alone]], cut),
            ];
            for proofs in BOTH {
                for _ in 0..2 {
                    h.is_right(&asks, proofs).unwrap();
                    asks.reverse();
                }
            }
        }
    }
}

/// How far past its top chamfer's foot a slot goes here: to the resolution that foot is the slot's
/// floor, and from two resolutions a strip of wall stays. Between them ([`between`]) it depends.
const HAIRS: [f64; 7] = [0.0, 2e-6, 8e-6, 1.1e-5, 1.5e-5, 2e-5, 3e-5];

/// Whether the strip of wall left is wider than the resolution and not wider than two: some corners are
/// refused there, and with unlike distances the full check finds the strip's two long sides lying on each
/// other at 1.1e-5.
fn between(hair: f64) -> bool {
    hair > 1e-5 && hair < 2.5e-5
}

/// Whether `b` has a vertex, to two resolutions, where the upright's blend and the floor's meet at the front.
fn has_front_corner(b: &Brep, slot: Slot, [upright, floor]: [f64; 2]) -> bool {
    let corner = [WALL + upright, 0.0, TOP - slot.deep - floor];
    b.vertices().any(|v| {
        let p = slot.back(v.point());
        (0..3).all(|k| (p[k] - corner[k]).abs() < 2e-5)
    })
}

/// Row `PF14020`, issue #4746: in a slot as deep as the top's chamfer reaches down, or a hair deeper, the
/// upright's chamfer stopped at the floor and the floor's ended on a slant, and 32 by 4 and 4 was left
/// without a word. The volume is the one by hand with no step where the depth passes the chamfer, and the
/// two meet at the front. So too with the upright not asked for, where the floor's alone goes on past the
/// corner, and with the top edges of unlike sizes, one of which takes its wall and the other does not.
#[test]
fn chamfers_that_end_on_the_slots_floor_meet_at_the_front() {
    let all = |c: Cut| [c; 4];
    let small = Cut::One(1.0);
    // the top's edge, the upright, the floor's and the top's left one
    let sizes = [
        all(Cut::Two(4.0, 4.0)),
        all(Cut::Two(3.0, 5.0)),
        all(Cut::Two(5.0, 3.0)),
        all(Cut::One(4.0)),
        [Cut::One(5.0), Cut::One(3.0), Cut::One(4.0), Cut::One(5.0)],
        [
            small,
            Cut::Two(3.0, 5.0),
            Cut::Two(3.0, 5.0),
            Cut::Two(3.0, 5.0),
        ],
    ];
    let picks: [&[Pick]; 5] = [
        &CORNER,
        &[Floor, Upright, Top],
        &[Top, Floor],
        &[Top, TopLeft, Upright, Floor],
        &MOUTH,
    ];
    let mut wrong = Vec::new();
    for (k, cuts) in sizes.into_iter().enumerate() {
        let (Cut::Two(_, reach) | Cut::One(reach) | Cut::Round(reach)) = cuts[3];
        for (j, picks) in picks.into_iter().enumerate() {
            let cut = |p: &Pick| match p {
                Top => (Top, cuts[0]),
                Upright | UprightLeft => (*p, cuts[1]),
                Floor => (Floor, cuts[2]),
                TopLeft | Back => (*p, cuts[3]),
            };
            let asks: Vec<(Pick, Cut)> = picks.iter().map(cut).collect();
            // (the small top chamfer's corner with the wide one of the back is not by this volume)
            if picks.contains(&Back) && k == 5 {
                continue;
            }
            for (i, hair) in HAIRS.into_iter().enumerate() {
                let mut slot = Slot::plain(reach + hair, 6.0);
                slot.turned = (i + j + k) % 2 == 1;
                let proofs = BOTH[(i / 2 + j) % 2];
                let row = format!("{cuts:?}, {picks:?}, {slot:?}, {proofs:?}");
                let part = slot.body();
                let made = match blended(&part, slot, &asks, proofs) {
                    Ok(made) => made,
                    Err(_) if between(hair) => continue,
                    // (refused as before: the second wall taken leaves a span the cut cannot read)
                    Err(InsertError::Swallowed { .. }) if k == 2 && j == 3 && i == 2 => continue,
                    Err(e) => {
                        wrong.push(format!("{row}: {e}"));
                        continue;
                    }
                };
                let off = vol(&part) - vol(&made) - by_hand(slot, &asks);
                let first = |c: Cut| match c {
                    Cut::Two(p, _) | Cut::One(p) | Cut::Round(p) => p,
                };
                let second = |c: Cut| match c {
                    Cut::Two(_, q) | Cut::One(q) | Cut::Round(q) => q,
                };
                let front = !picks.contains(&Upright)
                    || has_front_corner(&made, slot, [first(cuts[1]), second(cuts[2])]);
                let sound = between(hair) || clean(&made, proofs);
                if off.abs() > 1e-5 || !front || !sound {
                    wrong.push(format!(
                        "{row}: off by {off:.7}, front {front}, clean {sound}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// With the slot's faces as splines the corner of the upright and the floor is refused at any depth, and by
/// both top edges, where the slot is as deep as they reach, the two came out apart: 18 too much by 3 and 5.
#[test]
fn a_spline_slot_as_deep_as_its_chamfers_is_right_or_refused() {
    for cuts in [Cut::Two(3.0, 5.0), Cut::One(5.0), Cut::Two(5.0, 3.0)] {
        let (Cut::Two(_, reach) | Cut::One(reach) | Cut::Round(reach)) = cuts;
        let asks = [Top, TopLeft, Upright, Floor].map(|p| (p, cuts));
        for hair in HAIRS {
            let slot = Slot::plain(reach + hair, 6.0);
            let part = as_splines(&slot.body());
            for proofs in BOTH {
                if let Ok(made) = blended(&part, slot, &asks, proofs) {
                    let off = vol(&part) - vol(&made) - by_hand(slot, &asks);
                    assert!(
                        off.abs() < 1e-5,
                        "{cuts:?}, {hair:e}, {proofs:?}: off by {off}"
                    );
                    let sound = between(hair) || clean(&made, proofs);
                    assert!(sound, "{cuts:?}, {hair:e}, {proofs:?}");
                }
            }
        }
    }
}

/// Rounds of 4 at the same corner: past two resolutions they build at every depth, each bit deeper taking
/// what the upright's round takes over that length, 4 (4 - pi) a millimetre. Nearer, where 4.82
/// was left without a word, they are refused or right.
#[test]
fn rounds_that_end_a_hair_over_the_slots_floor_build() {
    let asks = CORNER.map(|p| (p, Cut::Round(4.0)));
    for proofs in BOTH {
        let (deep, _) = taken(Slot::plain(5.0, 6.0), &asks, proofs).unwrap();
        for hair in HAIRS {
            let (slot, at) = (
                Slot::plain(4.0 + hair, 6.0),
                format!("{hair:e}, {proofs:?}"),
            );
            let gone = match taken(slot, &asks, proofs) {
                Ok((gone, _)) => gone,
                Err(e) if hair > 2.5e-5 => panic!("{at}: {e}"),
                Err(e) => {
                    assert_ne!(e, "not clean", "{at}");
                    continue;
                }
            };
            let want = deep - (1.0 - hair) * 4.0 * (4.0 - std::f64::consts::PI);
            assert!((gone - want).abs() < 1e-5, "{at}: {gone}, by hand {want}");
        }
    }
}
