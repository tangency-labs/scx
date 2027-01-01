// Written for solidcorex. Apache-2.0.
//! Shells of bodies in several pieces (row `PF11848`, issue #1741): each piece is hollowed as it
//! would be alone, and what the walls of two pieces both fill is one wall.
//!
//! The volumes of the boxes are counted by hand on the grid of their planes ([`Case::volume`]): a place
//! is wall where it is in a grown box and in no box given (a wall outward), or in a box and not in
//! its hollow (inward).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Changes, Document, Entity, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(at: [f64; 3]) -> Frame {
    Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (accuracy, budget) = (RelAccuracy::new(1e-10).unwrap(), &mut Budget::unlimited());
    volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .value
}

/// A box from its lowest corner to its highest.
#[derive(Clone, Copy, Debug)]
struct Cell([f64; 3], [f64; 3]);

/// A side of a box: the axis it is square to, and whether it is the upper one.
type Side = (usize, bool);
const TOP: Side = (2, true);
const EAST: Side = (0, true);
const WEST: Side = (0, false);

impl Cell {
    fn body(self) -> Brep {
        let size = [0, 1, 2].map(|i| mm(self.1[i] - self.0[i]));
        with(Proofs::Prove, |cx| {
            scx_make::block(&frame(self.0), size, cx)
        })
        .unwrap()
        .body
    }

    /// Each side but `open` moved out by `by`.
    fn grown(self, by: f64, open: &[Side]) -> Self {
        let mut c = self;
        for i in 0..3 {
            if !open.contains(&(i, false)) {
                c.0[i] -= by;
            }
            if !open.contains(&(i, true)) {
                c.1[i] += by;
            }
        }
        c
    }

    fn holds(self, p: [f64; 3]) -> bool {
        (0..3).all(|i| self.0[i] < p[i] && p[i] < self.1[i])
    }

    /// The place in `side` a third of the way along it.
    fn on(self, side: Side) -> Point3 {
        let mut p = [0, 1, 2].map(|i| self.0[i] + (self.1[i] - self.0[i]) / 3.0);
        p[side.0] = if side.1 { self.1 } else { self.0 }[side.0];
        Point3::new(p[0], p[1], p[2])
    }
}

/// The volume of what is in one of `add` and in none of `less`.
fn count(add: &[Cell], less: &[Cell]) -> f64 {
    let cuts = [0, 1, 2].map(|i| {
        let of = |c: &Cell| [c.0[i], c.1[i]];
        let mut at: Vec<f64> = add.iter().chain(less).flat_map(of).collect();
        at.sort_by(f64::total_cmp);
        at
    });
    let mut sum = 0.0;
    for x in cuts[0].windows(2) {
        for y in cuts[1].windows(2) {
            for z in cuts[2].windows(2) {
                let mid = [x, y, z].map(|w| f64::midpoint(w[0], w[1]));
                let within = |list: &[Cell]| list.iter().any(|c| c.holds(mid));
                if within(add) && !within(less) {
                    sum += (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]);
                }
            }
        }
    }
    sum
}

/// Boxes apart from each other, each with its open sides, and the wall: above zero outward.
#[derive(Clone)]
struct Case {
    boxes: Vec<(Cell, Vec<Side>)>,
    wall: f64,
}

impl Case {
    fn of(boxes: &[(Cell, &[Side])], wall: f64) -> Self {
        let boxes = boxes.iter().map(|&(c, s)| (c, s.to_vec())).collect();
        Self { boxes, wall }
    }

    fn volume(&self) -> f64 {
        let given: Vec<Cell> = self.boxes.iter().map(|b| b.0).collect();
        let moved = self.boxes.iter().map(|(c, open)| c.grown(self.wall, open));
        if self.wall > 0.0 {
            return count(&moved.collect::<Vec<_>>(), &given);
        }
        // a box thinner than its walls has no hollow
        let hollows: Vec<Cell> = moved.filter(|m| (0..3).all(|i| m.0[i] < m.1[i])).collect();
        count(&given, &hollows)
    }

    fn body(&self) -> Brep {
        let parts = self.boxes.iter().map(|b| b.0.body());
        parts.reduce(|a, b| union(&a, &b)).unwrap()
    }

    /// The faces of `body` that are the open sides.
    fn open(&self, body: &Brep) -> Vec<FaceId> {
        let sides = self.boxes.iter();
        sides
            .flat_map(|(c, open)| open.iter().map(|&s| face_at(body, c.on(s))))
            .collect()
    }
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The flat face of `b` with the place `p` in the box of its corners, which all lie in one plane with `p`.
fn face_at(b: &Brep, p: Point3) -> FaceId {
    let of = |p: Point3| [p.x, p.y, p.z];
    let found = b.faces().filter(|f| {
        let all: Vec<[f64; 3]> = (f.uses())
            .flat_map(|u| [0.0, 0.25, 0.5, 0.75].map(|s| along(u.edge(), s)))
            .map(of)
            .collect();
        let span = |i: usize| {
            let at = all.iter().map(|q| q[i]);
            (
                at.clone().fold(f64::INFINITY, f64::min),
                at.fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let flat = (0..3).any(|i| {
            let (lo, hi) = span(i);
            hi - lo < 1e-6 && (of(p)[i] - lo).abs() < 1e-6
        });
        flat && (0..3).all(|i| {
            let (lo, hi) = span(i);
            lo - 1e-6 <= of(p)[i] && of(p)[i] <= hi + 1e-6
        })
    });
    let ids: Vec<FaceId> = found.map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 1, "faces at {p:?}");
    ids[0]
}

/// The place a part `s` of the way along `e`.
fn along(e: scx_brep::Edge<'_>, s: f64) -> Point3 {
    match e.shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => {
            curve.point(interval.min() + s * (interval.max() - interval.min()))
        }
        _ => e.start().point(),
    }
}

/// The same body with every face a spline face.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

struct Made {
    body: Brep,
    changes: Changes,
    warnings: Vec<Warning>,
    work: u64,
}

fn shelled(b: &Brep, open: &[FaceId], wall: f64, proofs: Proofs) -> Result<Made, OffsetError> {
    with(proofs, |cx| shell(b, open, mm(wall), Join::Extend, cx)).map(|d| Made {
        body: d.body,
        changes: d.changes,
        warnings: d.report.warnings,
        work: d.report.work,
    })
}

/// The shell in both modes, of the body and of its spline copy: each of volume `want`, a solid and
/// clean under the full check. Gives the plain body's under `Prove`.
fn holds(what: &str, b: &Brep, open: &[FaceId], wall: f64, want: f64) -> Made {
    let mut first = None;
    for (copy, body) in [("plain", b.clone()), ("spline", nets(b))] {
        for proofs in MODES {
            let what = format!("{what}, wall {wall}, {copy}, {proofs:?}");
            let made =
                shelled(&body, open, wall, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = vol(&made.body);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got} for {want}");
            let full = with(proofs, |cx| {
                scx_check::check(&made.body, cx, Scope::Full).unwrap()
            });
            assert!(
                full.is_clean() && full.class == Class::Solid,
                "{what}: {full:?}"
            );
            first.get_or_insert(made);
        }
    }
    first.unwrap()
}

fn case_holds(what: &str, case: &Case) -> (Brep, Vec<FaceId>, Made) {
    let body = case.body();
    let open = case.open(&body);
    let made = holds(what, &body, &open, case.wall, case.volume());
    (body, open, made)
}

const A: Cell = Cell([0.0; 3], [20.0; 3]);

/// A box of 20 that stands `gap` past [`A`].
fn beside(gap: f64) -> Cell {
    Cell([20.0 + gap, 0.0, 0.0], [40.0 + gap, 20.0, 20.0])
}

#[test]
#[ignore = "look"]
fn look() {
    let mut cases: Vec<(String, Case)> = Vec::new();
    let opens: [(&str, &[Side], &[Side]); 6] = [
        ("both", &[TOP], &[TOP]),
        ("one", &[TOP], &[]),
        ("two", &[], &[TOP]),
        ("none", &[], &[]),
        ("face", &[EAST], &[WEST]),
        ("face1", &[EAST], &[]),
    ];
    for (n, a, b) in opens {
        for gap in [10.0, 4.5, 4.0, 3.0, 2.0, 1.5, 0.5] {
            for w in [-2.0, 2.0] {
                cases.push((
                    format!("bb{gap} {n} {w}"),
                    Case::of(&[(A, a), (beside(gap), b)], w),
                ));
            }
        }
        for gap in [3.0, 2.0, 1.5] {
            let c = Cell([20.0 + gap, 0.0, 0.0], [40.0 + gap, 12.0, 15.0]);
            cases.push((format!("step{gap} {n} 2"), Case::of(&[(A, a), (c, b)], 2.0)));
        }
    }
    for h in [1.5, 2.0, 3.0, 3.9, 4.0, 4.1] {
        let c = Cell([30.0, 0.0, 0.0], [50.0, 20.0, h]);
        for (n, a, b) in opens {
            cases.push((format!("thin{h} {n} -2"), Case::of(&[(A, a), (c, b)], -2.0)));
        }
    }
    for (n, c) in [
        ("edge", Cell([20.0, 20.0, 0.0], [40.0, 40.0, 20.0])),
        ("corner", Cell([20.0; 3], [40.0; 3])),
    ] {
        for w in [-2.0, 2.0] {
            cases.push((
                format!("{n} both {w}"),
                Case::of(&[(A, &[TOP]), (c, &[TOP])], w),
            ));
            cases.push((
                format!("{n} west {w}"),
                Case::of(&[(A, &[WEST]), (c, &[])], w),
            ));
            cases.push((format!("{n} none {w}"), Case::of(&[(A, &[]), (c, &[])], w)));
        }
    }
    for n in [2_usize, 8, 32] {
        let row: Vec<(Cell, &[Side])> = (0..n)
            .map(|i| {
                let x = i as f64 * 25.0;
                (Cell([x, 0.0, 0.0], [x + 20.0, 20.0, 20.0]), &[TOP][..])
            })
            .collect();
        cases.push((format!("row{n} -2"), Case::of(&row, -2.0)));
    }
    for (n, case) in cases {
        let body = case.body();
        let open = case.open(&body);
        let want = case.volume();
        for (copy, b) in [("plain", body.clone()), ("spline", nets(&body))] {
            for proofs in MODES {
                let t = std::time::Instant::now();
                let said = match shelled(&b, &open, case.wall, proofs) {
                    Ok(m) => {
                        let full = with(proofs, |cx| {
                            scx_check::check(&m.body, cx, Scope::Full).unwrap()
                        });
                        let v = vol(&m.body);
                        format!(
                            "{} {v:.6} {}f {:?} clean={} warn={:?} work={}",
                            if (v - want).abs() < 1e-4 {
                                "OK"
                            } else {
                                "WRONG"
                            },
                            m.body.faces().len(),
                            full.class,
                            full.is_clean(),
                            m.warnings,
                            m.work
                        )
                    }
                    Err(e) => format!("REFUSED {e:?}"),
                };
                let said: String = said.chars().take(330).collect();
                println!(
                    "@ {n} {copy} {proofs:?} want {want:.3} {:?}: {said}",
                    t.elapsed()
                );
            }
        }
    }
}

/// Two boxes 10 apart: inward each is 8000 less its hollow, 16 x 16 x 18 under an open top and 16^3
/// closed; outward 24 x 24 x 22 or 24^3 less the 8000.
#[test]
fn two_boxes_apart() {
    let rows: [([&[Side]; 2], f64, f64); 4] = [
        ([&[TOP][..], &[TOP][..]], 6784.0, 9344.0),
        ([&[TOP], &[]], 7296.0, 10_496.0),
        ([&[], &[TOP]], 7296.0, 10_496.0),
        ([&[], &[]], 7808.0, 11_648.0),
    ];
    for (open, inward, outward) in rows {
        for (wall, want) in [(-2.0, inward), (2.0, outward)] {
            let case = Case::of(&[(A, open[0]), (beside(10.0), open[1])], wall);
            assert!((case.volume() - want).abs() < 1e-9);
            let (_, _, made) = case_holds("two boxes", &case);
            assert!(made.warnings.is_empty(), "{:?}", made.warnings);
            assert_eq!(made.body.lumps().count(), 2);
        }
    }
}
