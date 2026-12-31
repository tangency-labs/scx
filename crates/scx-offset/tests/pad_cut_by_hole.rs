// Written for solidcorex. Apache-2.0.
//! Closed shells of a block with a small pad on top and a hole or slot that cuts the pad's side
//! (row `PF8975`; solidcore refuses some of them). Moved out by the wall, the hole's wall takes the thin
//! horns of the pad beside it, and at a thick wall the pad's whole column of the cavity.
//!
//! The truth is by hand. The cavity is the block moved in by the wall, less the hole grown by it,
//! with the pad's column on top: the pad's section moved in, less the grown hole's, three high
//! whatever the wall.
//!
//! At walls where the pad's side, moved out with the slot's material, passes the axis of a round
//! end, the shell was refused (row `PF9004`); that side stays now. So does the top beside a sharp
//! corner of a pocket, whose mitre took part of a boss's column above it (row `PF10155`).
//!
//! The slot leaves the pad's side in two pieces. With both open, the shell was refused at walls
//! where the slot's material is split off (row `PF10193`); with the left one open, the right one
//! lost its wall without a word (row `PF10232`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, offset_faces, shell};

use crate::sc_b12::{
    block, circle, common, cut, cylinder, extrude_in, extrude_xy, face_at, frame, mm, polygon,
    solid_shells, sound, union, vol, with_cx,
};

/// The hole's radius, and the slot's half width.
const R: f64 = 1.5;
/// The block's top, the pad's height on it, and how deep the blind hole goes.
const TOP: f64 = 20.0;
const HIGH: f64 = 3.0;
const DEEP: f64 = 8.0;

#[derive(Clone, Copy, Debug)]
enum Pad {
    /// 5 across and 4 deep, its cut side at y 22.
    Square,
    /// Radius 2, its near point at y 22.
    Round,
}

#[derive(Clone, Copy, Debug)]
enum Hole {
    Blind,
    Through,
    /// A blind slot with round ends, 5 long between their middles, that runs away from the pad.
    Slot,
    /// The same, through the block.
    SlotThrough,
}

/// The slot's material from `floor` up, its near end's axis at (25, 22 - d).
fn slot_tool(d: f64, floor: f64) -> Brep {
    let y = 22.0 - d;
    let ends = union(
        &extrude_xy(circle([25.0, y], R), floor, 42.0),
        &extrude_xy(circle([25.0, y - 5.0], R), floor, 42.0),
    );
    let straight = block([25.0 - R, y - 5.0, floor], [2.0 * R, 5.0, 42.0 - floor]);
    union(&ends, &straight)
}

/// The block and pad with the hole's axis at (25, 22 - d).
fn body(pad: Pad, hole: Hole, d: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let pad = match pad {
        Pad::Square => block([22.5, 22.0, TOP], [5.0, 4.0, HIGH]),
        Pad::Round => cylinder([25.0, 24.0, TOP], up, 2.0, HIGH),
    };
    let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
    let (y, floor) = (22.0 - d, TOP - DEEP);
    let tool = match hole {
        Hole::Blind => cylinder([25.0, y, floor], up, R, 30.0),
        Hole::Through => cylinder([25.0, y, -1.0], up, R, 40.0),
        Hole::Slot => slot_tool(d, floor),
        Hole::SlotThrough => slot_tool(d, -1.0),
    };
    cut(&b, &tool)
}

/// The integral of `sqrt(r^2 - s^2)` from 0 to `s`.
fn half(r: f64, s: f64) -> f64 {
    let s = s.clamp(-r, r);
    0.5 * (s * (r * r - s * s).max(0.0).sqrt() + r * r * fmath::asin(s / r))
}

/// The area common to a disc of radius `r` about the origin and the box `|x| <= a, p <= y <= q`.
fn disc_in_box(r: f64, a: f64, p: f64, q: f64) -> f64 {
    let (p, q) = (p.clamp(-r, r), q.clamp(-r, r));
    let flat = (r * r - a * a).max(0.0).sqrt();
    let (lo, hi) = (p.clamp(-flat, flat), q.clamp(-flat, flat));
    2.0 * (half(r, q) - half(r, p)) - 2.0 * (half(r, hi) - half(r, lo)) + 2.0 * a * (hi - lo)
}

/// The area common to discs of radii `r` and `s`, their middles `c` apart.
fn disc_in_disc(r: f64, s: f64, c: f64) -> f64 {
    if c >= r + s {
        return 0.0;
    }
    if c <= (r - s).abs() {
        let least = r.min(s);
        return PI * least * least;
    }
    // Where the common chord crosses the line of the middles, from the first middle.
    let x = (c * c + r * r - s * s) / (2.0 * c);
    let cap = |r: f64, x: f64| 2.0 * (half(r, r) - half(r, x));
    cap(r, x) + cap(s, c - x)
}

/// The area a grown round end of radius `r` about the origin and the straight part behind it
/// (`y < 0`, as wide) take of the box `|x| <= a, p <= y <= q`.
fn taken(r: f64, a: f64, p: f64, q: f64, straight: bool) -> f64 {
    if straight && p < 0.0 {
        2.0 * r.min(a) * (q.min(0.0) - p) + disc_in_box(r, a, 0.0, q.max(0.0))
    } else {
        disc_in_box(r, a, p, q)
    }
}

/// The section of the pad's column of the cavity, its cut side at `p` and its back at `q` from
/// the hole's axis and its half width `a`, all moved in.
fn column(r: f64, a: f64, p: f64, q: f64, straight: bool) -> f64 {
    if a <= 0.0 || q <= p {
        0.0
    } else {
        2.0 * a * (q - p) - taken(r, a, p, q, straight)
    }
}

/// The hole's section moved out by `t`.
fn section(hole: Hole, t: f64) -> f64 {
    let grown = R + t;
    match hole {
        Hole::Slot | Hole::SlotThrough => PI * grown * grown + 2.0 * grown * 5.0,
        _ => PI * grown * grown,
    }
}

/// The block's part of the cavity, `high` high.
fn inner(t: f64, high: f64) -> f64 {
    (50.0 - 2.0 * t) * (40.0 - 2.0 * t) * high
}

/// The cavity's volume by hand (module docs).
fn cavity(pad: Pad, hole: Hole, d: f64, t: f64) -> f64 {
    let deep = match hole {
        Hole::Through | Hole::SlotThrough => TOP - 2.0 * t,
        _ => DEEP,
    };
    let straight = matches!(hole, Hole::Slot | Hole::SlotThrough);
    let above = match pad {
        Pad::Square => column(R + t, 2.5 - t, d + t, d + 4.0 - t, straight),
        Pad::Round => {
            let r = 2.0 - t;
            if r <= 0.0 {
                0.0
            } else {
                PI * r * r - disc_in_disc(R + t, r, d + 2.0)
            }
        }
    };
    inner(t, TOP - 2.0 * t) - section(hole, t) * deep + above * HIGH
}

/// One shell: its name, body, open faces by a point on each, wall, how many skins it has and its
/// cavity by hand, and how far from that it may be.
struct Case {
    name: String,
    body: Brep,
    open: Vec<[f64; 3]>,
    wall: f64,
    skins: usize,
    want: f64,
    near: f64,
}

/// The shells of the table still refused (row `PF9004` stays open for them). A slot through the
/// block is not split off, and at a thick wall its grown end takes the pad's horns or its column.
/// With the pad's side 1e-5 from the hole's axis, the inset of the filled body is refused at a
/// thick wall.
fn still_refused(pad: Pad, hole: Hole, d: f64, t: f64) -> bool {
    let close = d.abs() == 1e-5;
    match (pad, hole) {
        (Pad::Square, Hole::SlotThrough) => d < 0.1 || (d < 0.9 && t > 0.7) || (d < 1.1 && t > 0.9),
        (Pad::Round, Hole::SlotThrough) => d < 0.5 && t > 1.3,
        (Pad::Square, Hole::Blind) => close && t > 1.1,
        (Pad::Square, Hole::Slot) => close && t > if d < 0.0 { 0.9 } else { 1.1 },
        _ => false,
    }
}

/// The holes and slots of the table, the pad's side on the hole's axis and 1e-5 to either side of
/// it among the distances.
fn table() -> Vec<Case> {
    let mut all = Vec::new();
    for pad in [Pad::Square, Pad::Round] {
        for hole in [Hole::Blind, Hole::Through, Hole::Slot, Hole::SlotThrough] {
            for d in [-1e-5, 0.0, 1e-5, 0.35, 0.7, 1.0, 1.4] {
                let body = body(pad, hole, d);
                for t in [0.1, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5] {
                    if still_refused(pad, hole, d, t) {
                        continue;
                    }
                    all.push(Case {
                        name: format!("{pad:?} {hole:?}, axis {d} off the pad, wall {t}"),
                        body: body.clone(),
                        open: Vec::new(),
                        wall: t,
                        skins: 2,
                        want: cavity(pad, hole, d, t),
                        near: 1e-6,
                    });
                }
            }
        }
    }
    all
}

fn placed(b: &Brep, [x, y, z]: [[f64; 3]; 3], at: [f64; 3]) -> Brep {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(&Affine::from_axes(v(x), v(y), v(z), at.into()), &doc)
        .unwrap();
    d.finish(&doc).unwrap().0
}

/// The slot in the square pad: turned, far out and as nets; run out of the block's side; two in
/// one pad; with faces open; and with the pad's cut side leaning.
fn others() -> Vec<Case> {
    let mut all = Vec::new();
    for d in [0.0, 0.7] {
        for t in [0.3, 0.8, 1.2, 1.5] {
            let mut add =
                |name: &str, body: Brep, (open, skins): Open<'_>, want: f64, near: f64| {
                    all.push(Case {
                        name: format!("{name}, axis {d} off the pad, wall {t}"),
                        body,
                        open: open.to_vec(),
                        wall: t,
                        skins,
                        want,
                        near,
                    });
                };
            elsewhere(d, t, &mut add);
            shaped(d, t, &mut add);
            opened(d, t, &mut add);
            leaning(d, t, &mut add);
        }
    }
    all
}

/// Points on the open faces, and how many skins the shell has.
type Open<'a> = (&'a [[f64; 3]], usize);
type Add<'a> = &'a mut dyn FnMut(&str, Brep, Open<'_>, f64, f64);
/// Closed: the outside and the cavity.
const CLOSED: Open<'static> = (&[], 2);

fn elsewhere(d: f64, t: f64, add: Add<'_>) {
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let flat = [[0.8, 0.6, 0.0], [-0.6, 0.8, 0.0], [0.0, 0.0, 1.0]];
    let space = [
        [0.6, 0.8, 0.0],
        [-0.224, 0.168, 0.96],
        [0.768, -0.576, 0.28],
    ];
    let slot = body(Pad::Square, Hole::Slot, d);
    let want = cavity(Pad::Square, Hole::Slot, d, t);
    for (name, turn, at, near) in [
        ("turned about z", flat, [0.0; 3], 1e-6),
        ("turned in space", space, [0.0; 3], 1e-6),
        ("far out", axes, [1e5, -1e5, 1e5], 1e-3),
        ("turned and far out", space, [1e5, 0.0, 0.0], 1e-3),
    ] {
        add(name, placed(&slot, turn, at), CLOSED, want, near);
    }
    let nets = scx_bodyq::nurbs_twin(&slot, &[]).unwrap().body;
    add("as nets", nets, CLOSED, want, 1e-6);
}

fn shaped(d: f64, t: f64, add: Add<'_>) {
    let up = [0.0, 0.0, 1.0];
    let (g, y, floor) = (R + t, 22.0 - d, TOP - DEEP);
    let above = column(g, 2.5 - t, d + t, d + 4.0 - t, true);
    let out = cut(
        &body(Pad::Square, Hole::Blind, d),
        &block([25.0 - R, -5.0, floor], [2.0 * R, y + 5.0, 30.0]),
    );
    let by_side = 0.5 * PI * g * g + 2.0 * g * (y - t);
    let want = inner(t, TOP - 2.0 * t) - by_side * DEEP + above * HIGH;
    // Refused at the others (row `PF9004` stays open for them), as with the cut side open.
    if d > 0.1 && t < 0.7 {
        add("run out of the side", out, CLOSED, want, 1e-6);
    }

    // The second slot is the first's mirror image in the pad's middle, y 24; their grown round
    // ends stand apart.
    if 2.0 * g < 4.0 + 2.0 * d {
        let tool = union(
            &union(
                &cylinder([25.0, 26.0 + d, floor], up, R, 30.0),
                &cylinder([25.0, 31.0 + d, floor], up, R, 30.0),
            ),
            &block([25.0 - R, 26.0 + d, floor], [2.0 * R, 5.0, 30.0]),
        );
        let slot = body(Pad::Square, Hole::Slot, d);
        let one = taken(g, 2.5 - t, d + t, d + 4.0 - t, true);
        let want =
            cavity(Pad::Square, Hole::Slot, d, t) - section(Hole::Slot, t) * DEEP - one * HIGH;
        add("two slots", cut(&slot, &tool), CLOSED, want, 1e-6);
    }
}

fn opened(d: f64, t: f64, add: Add<'_>) {
    let slot = || body(Pad::Square, Hole::Slot, d);
    let (g, off) = (R + t, section(Hole::Slot, t));
    let above = column(g, 2.5 - t, d + t, d + 4.0 - t, true);
    let closed = inner(t, TOP - 2.0 * t);
    add(
        "the bottom open",
        slot(),
        (&[[5.0, 5.0, 0.0]], 1),
        inner(t, TOP - t) - off * DEEP + above * HIGH,
        1e-6,
    );
    // Nothing holds the slot's walls and floor and the pad on them: a second piece.
    add(
        "the top open",
        slot(),
        (&[[5.0, 5.0, TOP]], 2),
        inner(t, TOP - t) - off * (DEEP + t) + above * (HIGH - t),
        1e-6,
    );
    // Where the slot takes the pad's whole column, the opening meets no cavity.
    let skins = if above > 1e-9 { 1 } else { 2 };
    add(
        "the pad's top open",
        slot(),
        (&[[25.0, 25.5, TOP + HIGH]], skins),
        closed - off * DEEP + above * (HIGH + t),
        1e-6,
    );
}

/// A pad 3 high on the block, `side` its span in x and `front` its cut side's y, 4 deep, cut by
/// blind slots whose near ends' axes lie at `ends`.
struct Sliced {
    side: [f64; 2],
    front: f64,
    ends: Vec<[f64; 2]>,
    deep: f64,
}

impl Sliced {
    fn body(&self) -> Brep {
        let [a, b] = self.side;
        let pad = block([a, self.front, TOP], [b - a, 4.0, HIGH]);
        let whole = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
        self.ends.iter().fold(whole, |b, &[x, y]| {
            let floor = TOP - self.deep;
            let ends = union(
                &extrude_xy(circle([x, y], R), floor, 42.0),
                &extrude_xy(circle([x, y - 5.0], R), floor, 42.0),
            );
            let straight = block([x - R, y - 5.0, floor], [2.0 * R, 5.0, 42.0 - floor]);
            cut(&b, &union(&ends, &straight))
        })
    }

    /// How far to either side of its middle slot `i` cuts the pad's side.
    fn half_gap(&self, i: usize) -> f64 {
        let ahead = (self.front - self.ends[i][1]).max(0.0);
        (R * R - ahead * ahead).sqrt()
    }

    /// A point on piece `k` of the side.
    fn on(&self, k: usize) -> [f64; 3] {
        let from = match k.checked_sub(1) {
            Some(i) => self.ends[i][0] + self.half_gap(i),
            None => self.side[0],
        };
        [from + 0.1, self.front, TOP + 1.5]
    }

    /// Whether the slots' and the pad's moved walls close every open piece at the side's plane.
    fn sealed(&self, open: &[usize], t: f64) -> bool {
        let r = R + t;
        open.iter().all(|&k| {
            let past = |i: usize| {
                let ahead = (self.front - self.ends[i][1]).max(0.0);
                (r * r - ahead * ahead).sqrt()
            };
            let from = (k.checked_sub(1)).map_or(self.side[0] + t, |i| self.ends[i][0] + past(i));
            let to = (self.ends.get(k)).map_or(self.side[1] - t, |e| e[0] - past(k));
            to <= from
        })
    }

    /// The cavity by hand, the pieces of the side numbered along x: the pad's column is integrated
    /// over x, each strip from the side (moved in where its piece is closed) or the last grown slot
    /// over it to the back. Pieces part at the slots' middles, which the grown slots cover.
    fn cavity(&self, open: &[usize], t: f64) -> f64 {
        let [a, b] = [self.side[0] + t, self.side[1] - t];
        let back = self.front + 4.0 - t;
        let r = R + t;
        let from = |x: f64| {
            let piece = self.ends.iter().filter(|e| e[0] < x).count();
            // a piece the moved walls cover stays closed, though picked (row PF11994)
            let opens = open.contains(&piece) && !self.sealed(&[piece], t);
            let side = self.front + if opens { 0.0 } else { t };
            (self.ends.iter())
                .filter(|e| (x - e[0]).abs() < r)
                .map(|e| e[1] + ((r - x + e[0]) * (r + x - e[0])).sqrt())
                .fold(side, f64::max)
        };
        // Cut where the section jumps: at each grown slot's walls and middle.
        let mut cuts = vec![a, b.max(a)];
        for e in &self.ends {
            cuts.extend([e[0] - r, e[0], e[0] + r].map(|x| x.clamp(a, b.max(a))));
        }
        cuts.sort_by(f64::total_cmp);
        let n = 100_000;
        let above: f64 = (cuts.windows(2))
            .map(|w| {
                let h = (w[1] - w[0]) / f64::from(n);
                (0..n)
                    .map(|i| h * (back - from(w[0] + h * (f64::from(i) + 0.5))).max(0.0))
                    .sum::<f64>()
            })
            .sum();
        let slots = (0..self.ends.len()).map(|_| section(Hole::Slot, t));
        inner(t, TOP - 2.0 * t) - slots.sum::<f64>() * self.deep + above * HIGH
    }
}

/// Some pieces of a cut side open and the others closed: one slot, its floor above and below the
/// wall and its end from deep in the pad to just across the side, and two slots that leave three
/// pieces. A piece is 1 to 2 wide beside one slot, 1.5 and 3 beside two; walls go to 2.4.
fn pieces() -> Vec<Case> {
    let mut all = Vec::new();
    let mut add = |s: &Sliced, opens: &[&[usize]], t: f64| {
        let body = s.body();
        for &open in opens {
            all.push(Case {
                name: format!(
                    "ends {:?}, {} deep, open {open:?}, wall {t}",
                    s.ends, s.deep
                ),
                body: body.clone(),
                open: open.iter().map(|&k| s.on(k)).collect(),
                wall: t,
                skins: if s.sealed(open, t) { 2 } else { 1 },
                want: s.cavity(open, t),
                near: 1e-6,
            });
        }
    };
    for (d, deep) in [
        (-2.0, DEEP),
        (0.0, DEEP),
        (0.7, DEEP),
        (0.7, 0.5),
        (1.4, DEEP),
    ] {
        let s = Sliced {
            side: [22.5, 27.5],
            front: 22.0,
            ends: vec![[25.0, 22.0 - d]],
            deep,
        };
        for t in [0.3, 0.6, 1.0, 1.5, 2.4] {
            add(&s, &[&[0], &[1], &[1, 0]], t);
        }
    }
    for d in [-1.0, 0.7] {
        let s = Sliced {
            side: [19.0, 31.0],
            front: 22.0,
            ends: vec![[22.0, 22.0 - d], [28.0, 22.0 - d]],
            deep: DEEP,
        };
        for t in [0.3, 0.6, 1.2] {
            add(&s, &[&[0], &[1], &[0, 2], &[2, 1], &[0, 1, 2]], t);
        }
    }
    all
}

/// The pad's cut side at 60 degrees from the block's top, over the slot (-1) or away from it.
fn leaning(d: f64, t: f64, add: Add<'_>) {
    let g = R + t;
    for lean in [-1.0, 1.0] {
        let run = lean / 3f64.sqrt();
        let (back, top) = (27.0, TOP + HIGH);
        let side = [
            [22.0, TOP],
            [back, TOP],
            [back, top],
            [22.0 + run * HIGH, top],
        ];
        let f = frame([22.5, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let pad = extrude_in(&f, polygon(&side), Vec::new(), 0.0, 5.0);
        let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
        let b = cut(&b, &slot_tool(d, TOP - DEEP));
        let n = 200_000;
        let h = HIGH / f64::from(n);
        let above: f64 = (0..n)
            .map(|i| {
                let k = h * (f64::from(i) + 0.5) - t;
                let p = d + run * k + t * 2.0 / 3f64.sqrt();
                h * column(g, 2.5 - t, p, d + 5.0 - t, true)
            })
            .sum();
        let want = inner(t, TOP - 2.0 * t) - section(Hole::Slot, t) * DEEP + above;
        add(
            &format!("the pad's side leaning {lean}"),
            b,
            CLOSED,
            want,
            1e-5,
        );
    }
}

/// A square pocket with a round boss past its corner, nearer than its corner's mitre reaches (row
/// `PF10155`). The mitre takes the boss's column up to the block's top, as deep as the wall, and
/// nothing above it.
fn bosses() -> Vec<Case> {
    let mut all = Vec::new();
    for t in [1.0, 1.2, 1.5] {
        for gap in [0.1, 0.2, 0.4, 0.5] {
            let (r, high) = (4.0, 5.0);
            let c = (gap * t + r) / 2f64.sqrt();
            let boss = cylinder([28.0 + c, 22.0 + c, TOP], [0.0, 0.0, 1.0], r, high);
            let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &boss);
            let body = cut(&b, &block([22.0, 14.0, TOP - DEEP], [6.0, 8.0, 30.0]));
            let pocket = (6.0 + 2.0 * t) * (8.0 + 2.0 * t) * DEEP;
            let r = r - t;
            all.push(Case {
                name: format!("a boss {gap} walls from a pocket's corner, wall {t}"),
                body,
                open: Vec::new(),
                wall: t,
                skins: 2,
                want: inner(t, TOP - 2.0 * t) - pocket + PI * r * r * high
                    - corner_bite(r, c, t) * t,
                near: 1e-6,
            });
        }
    }
    all
}

/// The [`bosses`] with a bar too thin for a cavity over the pocket's far side, 1 past its edge. Its
/// underside is a wall of the pocket's in the plane of the top, one face with the top's piece over
/// the pocket (row `PF11361`), and needs its thickness above itself alone: the boss keeps its column.
fn bosses_and_bar() -> Vec<Case> {
    let mut all = bosses();
    for case in &mut all {
        let bar = block([21.0, 16.0, TOP], [2.0, 4.0, HIGH]);
        case.body = union(&case.body, &bar);
        case.name = format!("{}, a bar over its far side", case.name);
    }
    all
}

/// The area of the disc of radius `r` about `(c, c)` in the quadrant `x <= t, y <= t`.
fn corner_bite(r: f64, c: f64, t: f64) -> f64 {
    let n = 400_000;
    let (lo, hi) = (c - r, t.min(c + r));
    let h = (hi - lo).max(0.0) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = lo + h * (f64::from(i) + 0.5) - c;
            let s = (r * r - x * x).max(0.0).sqrt();
            h * (t.min(c + s) - (c - s)).max(0.0)
        })
        .sum()
}

fn made(case: &Case, proofs: Proofs) -> Result<Brep, OffsetError> {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let open: Vec<_> = (case.open.iter())
        .map(|&q| face_at(&case.body, q))
        .collect();
    shell(&case.body, &open, mm(-case.wall), Join::Extend, &mut cx).map(|d| d.body)
}

fn shells(cases: &[Case], proofs: Proofs) {
    for case in cases {
        let name = &case.name;
        let b = made(case, proofs).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let (got, want) = (vol(&case.body) - vol(&b), case.want);
        assert!(
            (got - want).abs() < case.near,
            "{name}: {got}, by hand {want}"
        );
        sound(name, &b);
        assert_eq!(solid_shells(&b), case.skins, "{name}");
    }
}

#[test]
fn a_pad_a_hole_cuts_is_shelled_as_by_hand() {
    shells(&table(), Proofs::Prove);
}

#[test]
fn a_pad_a_hole_cuts_is_shelled_as_by_hand_sampled() {
    shells(&table(), Proofs::Sample);
}

#[test]
fn a_pad_a_slot_cuts_is_shelled_wherever_it_lies() {
    shells(&others(), Proofs::Prove);
    shells(&others(), Proofs::Sample);
}

/// Rows `PF10193` and `PF10232`.
#[test]
fn each_piece_of_a_cut_side_is_open_or_closed_as_picked() {
    shells(&pieces(), Proofs::Prove);
}

#[test]
fn each_piece_of_a_cut_side_is_open_or_closed_as_picked_sampled() {
    shells(&pieces(), Proofs::Sample);
}

/// A second pad across a gap from the pad a slot cuts, its side to that pad open, and the left
/// piece of the cut side: the closed right piece's wall is no wall of the other pad's. In front of
/// the piece, and beside it. The other column is 3 high and moves in on three sides.
#[test]
fn a_closed_pieces_wall_stays_out_of_an_opening_across_a_gap() {
    let t = 0.3;
    let one = Sliced {
        side: [22.5, 27.5],
        front: 22.0,
        ends: vec![[25.0, 24.0]],
        deep: DEEP,
    };
    let want = one.cavity(&[0], t) + (3.0 - 2.0 * t) * (4.0 - t) * HIGH;
    for gap in [0.4, 0.25, 0.1] {
        let front = block([27.4, 18.0 - gap, TOP], [3.0, 4.0, HIGH]);
        let beside = block([27.5 + gap, 21.9, TOP], [4.0, 3.0, HIGH]);
        for (at, other, pick, air) in [
            (
                "in front",
                front,
                [28.0, 22.0 - gap, 21.5],
                [27.75, 21.975 - gap, 21.5],
            ),
            (
                "beside",
                beside,
                [27.5 + gap, 23.0, 21.5],
                [27.525 + gap, 22.25, 21.5],
            ),
        ] {
            let mut case = Case {
                name: format!("{at}, gap {gap}"),
                body: union(&one.body(), &other),
                open: vec![one.on(0), pick],
                wall: t,
                skins: 1,
                want,
                near: 1e-6,
            };
            for proofs in [Proofs::Prove, Proofs::Sample] {
                shells(std::slice::from_ref(&case), proofs);
                let b = made(&case, proofs).unwrap();
                let budget = &mut Budget::unlimited();
                let class = classify_point(&b, air.into(), budget, &Stop::new()).unwrap();
                assert!(
                    matches!(class, PointClass::In(RegionId::OUTSIDE)),
                    "{}: {class:?}",
                    case.name
                );
            }
            case.open.reverse();
            shells(&[case], Proofs::Sample);
        }
    }
}

/// A pad whose back runs down to its cut side's right end, y = 22 + (38.5 - x) / 2, so that it is
/// thin there, and behind the thin end a second pad with its side to the first open. The closed
/// right piece's wall, 1 thick, would reach into the second pad where that begins nearer than the
/// wall behind the piece: refused by the piece's name. Farther off both are built, by hand.
#[test]
fn a_closed_piece_with_an_opening_behind_it_is_refused_by_name() {
    let t: f64 = 1.0;
    let f = frame([0.0, 0.0, TOP], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let wedge = polygon(&[[21.0, 22.0], [38.5, 22.0], [21.0, 30.75]]);
    let pad = extrude_in(&f, wedge, Vec::new(), 0.0, HIGH);
    let whole = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
    let cut_pad = cut(&whole, &slot_tool(-0.7, TOP - DEEP));
    // The pad's back moved in, over the moved side (y 23) and from the moved left side (x 22).
    let back = |x: f64| 22.0 + 0.5 * (38.5 - x) - t * 1.25f64.sqrt();
    let high = back(22.0) - 23.0;
    let g = R + t;
    // The grown slot over y 23, its round end about y 22.7, and left of it the open piece's strip.
    let slot = 2.0 * (half(g, g) - half(g, 0.3));
    let strip = (3.0 - g) * 0.7 + 3.0 * 0.3 - half(g, 0.3);
    let first = high * high - slot + strip;
    for front in [22.85, 23.2] {
        let second = block([37.0, front, TOP], [5.0, 27.0 - front, HIGH]);
        let body = union(&cut_pad, &second);
        let closed = face_at(&body, [30.0, 22.0, 21.5]);
        let above = first + (5.0 - 2.0 * t) * (27.0 - front - t);
        let case = Case {
            name: format!("the second pad from {front}"),
            open: vec![[22.0, 22.0, 21.5], [40.0, front, 21.5]],
            body,
            wall: t,
            skins: 1,
            want: inner(t, TOP - 2.0 * t) - section(Hole::Slot, t) * DEEP + above * HIGH,
            near: 1e-6,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if front > 23.0 {
                shells(std::slice::from_ref(&case), proofs);
                continue;
            }
            let made = made(&case, proofs);
            let named = matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face }
                ))) if face == closed
            );
            let got = made.map(|b| vol(&case.body) - vol(&b));
            assert!(named, "{got:?}, by hand {}", case.want);
        }
    }
}

/// The pad's column over the block's inset, a square millimetre a millimetre of height: its side
/// at y 22 open left of the slot at x 25 (its axis at y 22.7) and closed right of it, its back at
/// y 28, `left` its moved left side and `right` where its cavity ends, wall 1.
fn cut_column(left: f64, right: f64) -> f64 {
    let g = R + 1.0;
    let past = (g * g - 0.09).sqrt();
    let edge = 0.3 * (g - past) - (half(g, g) - half(g, past));
    let middle = 2.0 * g * (27.0 - 22.7) - 2.0 * half(g, g) - edge;
    (25.0 - g - left) * 5.0 + middle + (right - 25.0 - g) * 4.0
}

/// The closed piece's end leans back by four in one, so its wall under the block's top runs on 4
/// past the piece's foot. A post in a hole of the block there, open on top: where its cavity comes
/// into that corner the shell is refused by name, for 0.405 of the post would be lost, and where it
/// only stands beside the corner it is as by hand, as it is with no post.
#[test]
fn a_closed_piece_with_a_skew_end_keeps_out_of_an_opening_past_its_foot() {
    let f = frame([0.0, 28.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let side = [
        [15.0, TOP],
        [41.0, TOP],
        [29.0, TOP + HIGH],
        [15.0, TOP + HIGH],
    ];
    let pad = extrude_in(&f, polygon(&side), Vec::new(), 0.0, 6.0);
    let whole = union(&block([0.0; 3], [70.0, 40.0, TOP]), &pad);
    let plain = cut(&whole, &slot_tool(-0.7, TOP - DEEP));
    let closed_at = [32.0, 22.0, 21.0];
    // The leaning end moves in by `sqrt(17)` along x; the mean over the column is at z 20.5.
    let column = cut_column(16.0, 39.0 - 17f64.sqrt()) * HIGH;
    let want = 68.0 * 38.0 * 18.0 - section(Hole::Slot, 1.0) * DEEP + column;
    let mut cases = vec![(false, plain.clone(), vec![[20.0, 22.0, 21.0]], want)];
    for (from, lost) in [(42.2, true), (44.1, false)] {
        let hole = cut(&plain, &block([42.0, 15.0, 10.0], [12.0, 18.0, 30.0]));
        let body = union(&hole, &block([from, 18.0, 10.0], [5.0, 12.0, 9.6]));
        let want = want - 14.0 * 20.0 * 10.0 + 3.0 * 10.0 * 10.6;
        let open = vec![[20.0, 22.0, 21.0], [from + 2.0, 24.0, 19.6]];
        cases.push((lost, body, open, want));
    }
    for (lost, body, open, want) in cases {
        let closed = face_at(&body, closed_at);
        let case = Case {
            name: format!("skew end, open at {open:?}"),
            body,
            open,
            wall: 1.0,
            skins: 1,
            want,
            near: 1e-6,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if !lost {
                shells(std::slice::from_ref(&case), proofs);
                continue;
            }
            let made = made(&case, proofs);
            let named = matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face }
                ))) if face == closed
            );
            let got = made.map(|b| vol(&case.body) - vol(&b));
            assert!(named, "{got:?}, by hand {}", case.want);
        }
    }
}

/// The closed piece stands on the block and against a boss: its wall runs on past both and into the
/// corner between them, with the boss closed and with its top open.
#[test]
fn a_closed_piece_between_two_feet_keeps_its_wall_round_the_corner() {
    let pad = block([20.0, 22.0, TOP], [9.0, 6.0, HIGH]);
    let boss = block([29.0, 17.0, TOP], [7.0, 13.0, 6.0]);
    let whole = union(&union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad), &boss);
    let body = cut(&whole, &slot_tool(-0.7, TOP - DEEP));
    let below = inner(1.0, TOP - 2.0) - section(Hole::Slot, 1.0) * DEEP;
    let column = cut_column(21.0, 30.0) * HIGH;
    for (top, high) in [(false, 6.0), (true, 7.0)] {
        let mut open = vec![[21.0, 22.0, 21.0]];
        if top {
            open.push([32.0, 23.0, TOP + 6.0]);
        }
        let case = Case {
            name: format!("two feet, the boss's top open: {top}"),
            body: body.clone(),
            open,
            wall: 1.0,
            skins: 1,
            want: below + column + 5.0 * 11.0 * high,
            near: 1e-6,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            shells(std::slice::from_ref(&case), proofs);
        }
    }
}

/// A closed piece not square to the block's top: its wall there is not read, and the shell is
/// refused by name.
#[test]
fn a_closed_piece_that_leans_is_refused_by_name() {
    let (d, run) = (-1.0, 1.0 / 3f64.sqrt());
    let side = [
        [22.0, TOP],
        [27.0, TOP],
        [27.0, TOP + HIGH],
        [22.0 + run * HIGH, TOP + HIGH],
    ];
    let f = frame([22.5, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let pad = extrude_in(&f, polygon(&side), Vec::new(), 0.0, 5.0);
    let whole = union(&block([0.0; 3], [50.0, 40.0, TOP]), &pad);
    let body = cut(&whole, &slot_tool(d, TOP - DEEP));
    let y = 22.0 + run * 1.5;
    let closed = face_at(&body, [27.3, y, TOP + 1.5]);
    let case = Case {
        name: String::new(),
        body,
        open: vec![[22.7, y, TOP + 1.5]],
        wall: 0.6,
        skins: 1,
        want: 0.0,
        near: 0.0,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = made(&case, proofs);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                    ShellWhy::OpeningLost { face }
                ))) if face == closed
            ),
            "{made:?}"
        );
    }
}

#[test]
fn a_boss_past_a_pockets_corner_keeps_its_column_above_the_top() {
    shells(&bosses(), Proofs::Prove);
    shells(&bosses(), Proofs::Sample);
}

#[test]
fn a_boss_keeps_its_column_beside_a_bar_over_the_pocket() {
    shells(&bosses_and_bar(), Proofs::Prove);
    shells(&bosses_and_bar(), Proofs::Sample);
}

/// The slot's material alone, a step where the pad's side stood on its round end's axis, its walls
/// moved and its flat ends not: each corner on the axis stays on its own side of the round,
/// `R + t` from it (row `PF9004`; from a wall just over 1 the left one went to the right).
#[test]
fn a_round_ends_corners_keep_their_sides_as_it_grows_and_shrinks() {
    let low = common(
        &slot_tool(0.0, 12.0),
        &block([20.0, 10.0, 0.0], [10.0, 20.0, 20.0]),
    );
    let high = common(
        &slot_tool(0.0, 12.0),
        &block([20.0, 22.0, 0.0], [10.0, 10.0, 23.0]),
    );
    let b = union(&low, &high);
    let walls = [
        [23.5, 19.0, 15.0],
        [26.5, 19.0, 15.0],
        [25.0, 23.5, 15.0],
        [25.0, 15.5, 15.0],
    ];
    for t in [-1.0, -0.5, 0.5, 1.0, 1.1, 1.2, 3.0] {
        let asks = walls.map(|q| (face_at(&b, q), mm(t)));
        let grown = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap()
            .body;
        for x in [25.0 - R - t, 25.0 + R + t] {
            let at = Point3::new(x, 22.0, 20.0);
            let near = (grown.vertices()).map(|v| v.point().distance(at));
            assert!(
                near.fold(f64::MAX, f64::min) < 1e-9,
                "walls {t}: no corner at {at:?}"
            );
        }
        let r = R + t;
        let want = (PI * r * r + 10.0 * r) * 8.0 + 0.5 * PI * r * r * 3.0;
        let got = vol(&grown);
        assert!(
            (got - want).abs() < 1e-7,
            "walls {t}: {got}, by hand {want}"
        );
        sound(&format!("walls {t}"), &grown);
    }
}

/// Row PF11361: the pocket's wall under the bar leans by an eighth, away from under it or not, so that
/// no prism is made for the bar's underside. Its thickness comes off whatever of the bar's inside
/// is over the pocket (none in a bar 2 wide), and the boss at the pocket's far corner keeps its column.
#[test]
fn a_boss_keeps_its_column_where_the_wall_under_the_bar_leans() {
    let (t, r, high, lean) = (1.0, 4.0, 5.0, 0.125_f64);
    // the leaning wall moved in, at the height z
    let wall = |z: f64| 22.0 + lean * (TOP - z) - t * fmath::hypot(lean, 1.0);
    for gap in [0.1, 0.4] {
        let c = (gap * t + r) / 2f64.sqrt();
        let boss = cylinder([28.0 + c, 22.0 + c, TOP], [0.0, 0.0, 1.0], r, high);
        let b = union(&block([0.0; 3], [50.0, 40.0, TOP]), &boss);
        // the pocket's section, x along the frame's x and up along its y
        let up = 30.0;
        let section = polygon(&[
            [28.0, TOP - DEEP],
            [28.0, TOP + up],
            [22.0 - lean * up, TOP + up],
            [22.0 + lean * DEEP, TOP - DEEP],
        ]);
        let at = frame([0.0, 22.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let pocketed = cut(&b, &extrude_in(&at, section, Vec::new(), 0.0, 8.0));
        let r = r - t;
        let mid = TOP - DEEP / 2.0 - t;
        let pocket = (28.0 + t - wall(mid)) * (8.0 + 2.0 * t) * DEEP;
        let bare = inner(t, TOP - 2.0 * t) - pocket + PI * r * r * high - corner_bite(r, c, t) * t;
        let mut cases = vec![Case {
            name: format!("no bar, gap {gap}"),
            body: pocketed.clone(),
            open: Vec::new(),
            wall: t,
            skins: 2,
            want: bare,
            near: 1e-6,
        }];
        for wide in [2.0, 4.0] {
            let bar = block([23.0 - wide, 16.0, TOP], [wide, 4.0, HIGH]);
            // the bar's inside, 2 deep: beside the moved wall up to the wall over the top, and whole
            // above that
            let (from, to) = (23.0 - wide + t, 23.0 - t);
            let beside = 2.0 * (wall(TOP) - from).max(0.0) * 2.0 * t;
            let inside = beside + 2.0 * (to - from) * (HIGH - 2.0 * t);
            cases.push(Case {
                name: format!("a bar {wide} wide, gap {gap}"),
                body: union(&pocketed, &bar),
                open: Vec::new(),
                wall: t,
                skins: 2,
                want: bare + inside,
                near: 1e-6,
            });
        }
        shells(&cases, Proofs::Prove);
        shells(&cases, Proofs::Sample);
    }
}

/// Row `PF11361`: a boss that lies over a pocket but for a sliver at its foot. The pocket's ceiling
/// under it is in the top's plane, and no prism is made behind it: moved out by the wall, its straight
/// side passes the boss's round one. The boss's inside is all over the grown pocket, so it starts the
/// wall above the top, by itself.
#[test]
fn a_boss_all_but_over_a_pocket_keeps_its_own_cavity() {
    let (t, r, high) = (1.0, 3.0, 5.0);
    let pocketed = cut(
        &block([0.0; 3], [50.0, 40.0, TOP]),
        &block([22.0, 14.0, TOP - DEEP], [6.0, 8.0, DEEP + 1.0]),
    );
    let boss = cylinder([24.5, 18.0, TOP], [0.0, 0.0, 1.0], r, high);
    let pocket = (6.0 + 2.0 * t) * (8.0 + 2.0 * t) * DEEP;
    let case = Case {
        name: "a boss over a pocket".to_owned(),
        body: union(&pocketed, &boss),
        open: Vec::new(),
        wall: t,
        skins: 3,
        want: inner(t, TOP - 2.0 * t) - pocket + PI * (r - t) * (r - t) * (high - 2.0 * t),
        near: 1e-6,
    };
    shells(std::slice::from_ref(&case), Proofs::Prove);
    shells(&[case], Proofs::Sample);
}

/// Row `PF11361`: with rounded joins the pocket's material, a wall of the pocket in the top's plane
/// with it, grows by the wall on every side: that is the skin's distance, and over the top it takes no
/// more than that. The volume is that of the points at least the wall from the skin, integrated apart
/// from any body to 1e-8.
#[test]
fn a_bar_over_a_pockets_corner_has_its_rounded_wall() {
    let pocketed = cut(
        &block([0.0; 3], [60.0, 60.0, TOP]),
        &block([16.25, 18.5, TOP - 4.75], [9.5, 13.0, 5.75]),
    );
    let body = union(&pocketed, &block([12.25, 14.75, TOP], [5.75, 5.25, 2.5]));
    let want = 65_493.192_663_6;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&body, &[], mm(-0.5), Join::Round, &mut cx)
            .unwrap()
            .body;
        let got = vol(&body) - vol(&made);
        assert!((got - want).abs() < 1e-6, "{got}, by distance {want}");
        sound("a bar with rounded joins", &made);
    }
}
