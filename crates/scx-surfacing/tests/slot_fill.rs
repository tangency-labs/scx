// Written for solidcorex. Apache-2.0.
//! [`patch_edges`] over a slot whose top a cylinder cut hollow (row PF9354, SolidCraft #38617,
//! the pin's `thicken_and_offset_a_patch_over_a_slot_in_a_hollow_top_to_either_side`): the
//! slot's half circles run on into its straight sides, so its rim has no corner.
//!
//! Truth: the rim bounds a height field over its plane, corners or none; the patch is one face
//! on the rim's four edges, Full-clean, and closes the cup to the cut slot's volume and the
//! patch's height over the cylinder integrated over the slot, read by rays (midpoint sums on two
//! grids, the bound twice their difference). At G0 the faces beside the rim say nothing of the
//! inside: the patch is the least-bending surface on the rim (the pin's `fill_loop`), and not
//! the cylinder that made it. Its area is the pin's (0b976da3bc, run on the same slots) within
//! 1e-3: scx takes the next grid where the pin's leaves the rim between its stations.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{nurbs_twin, pick};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EntityKind, FaceId};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_repair::Fill;
use scx_surfacing::fill::{Patch, PatchSpec, patch_edges};

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A slot cut from a hollow top, in plan.
#[derive(Clone, Copy, Debug)]
struct Slot {
    /// Half its width.
    w: f64,
    /// Half its straight length.
    l: f64,
    /// The radius of the cylinder (axis along y, 3 over the slot's floor at its lowest).
    r: f64,
    /// Its turn in plan (degrees): 0 along the cylinder's axis, 90 across it.
    phi: f64,
    /// How far (degrees) the rim turns where an end meets a side: 0 for half circles, more for
    /// shallower ends, less for ends wider than the slot.
    turn: f64,
}

impl Slot {
    /// An end's arc: its radius and its centre's distance from the slot's middle.
    fn end(self) -> (f64, f64) {
        let half = FRAC_PI_2 - self.turn.to_radians();
        let rho = self.w / half.sin();
        (rho, self.l - rho * half.cos())
    }

    fn at(self, x: f64, y: f64) -> Point2 {
        let (s, c) = self.phi.to_radians().sin_cos();
        Point2::new(c * x - s * y, s * x + c * y)
    }

    fn high(self) -> f64 {
        self.r + 3.0
    }

    /// The cylinder's underside over `x`.
    fn cut(self, x: f64) -> f64 {
        self.high() - (self.r * self.r - x * x).sqrt()
    }

    /// The hollow slot, the same less its hollow top, and a point on each rim edge.
    fn cup(self, twin: bool) -> (Brep, Brep, Vec<Point3>) {
        let d = Document::default();
        let (w, l) = (self.w, self.l);
        let (rho, c) = self.end();
        let at = |x, y| self.at(x, y);
        let outer = vec![
            Segment::line(at(w, -l), at(w, l)),
            Segment::arc(at(0.0, c), at(w, l), at(-w, l), Sense::Forward),
            Segment::line(at(-w, l), at(-w, -l)),
            Segment::arc(at(0.0, -c), at(-w, -l), at(w, -l), Sense::Forward),
        ];
        let region = Region::new(outer, vec![], d.resolution()).unwrap();
        let axis = Frame::new(Point3::new(0.0, -50.0, self.high()), Vec3::Y, Vec3::X).unwrap();
        let mut solid = with_cx(Proofs::Prove, |cx| {
            let span = scx_make::Span::new(mm(0.0), mm(self.high()));
            let block = scx_make::extrude(&region, &Frame::WORLD, span, cx).unwrap();
            let tool = scx_make::cylinder(&axis, mm(self.r), mm(100.0), cx).unwrap();
            boolean(&block.body, &tool.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        if twin {
            solid = nurbs_twin(&solid, &[]).unwrap().body;
        }
        // The hollow top is the one face with no corner on the floor.
        let top: Vec<FaceId> = solid
            .faces()
            .filter(|f| {
                f.record().loops.iter().flat_map(|l| &l.uses).all(|u| {
                    let ends = solid.edge(u.edge).unwrap().ends();
                    ends.iter()
                        .all(|&v| solid.vertex(v).unwrap().point().z > 1.0)
                })
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(top.len(), 1, "one hollow top");
        let open = with_cx(Proofs::Prove, |cx| {
            scx_local::remove_faces(&solid, &top, cx).unwrap().done.body
        });
        let tip = rho + c;
        let rim = [(w, 0.0), (0.0, tip), (-w, 0.0), (0.0, -tip)].map(|(x, y)| {
            let q = at(x, y);
            Point3::new(q.x, q.y, self.cut(q.x))
        });
        (solid, open, rim.to_vec())
    }

    /// Whether the slot holds `(x, y)` of its own plane.
    fn holds(self, x: f64, y: f64) -> bool {
        let (rho, c) = self.end();
        let in_end = x.hypot(y.abs() - c) < rho;
        if y.abs() < self.l {
            x.abs() < self.w || (self.turn < 0.0 && in_end)
        } else {
            in_end
        }
    }

    /// The top of `b` over the cylinder on an `n` x `n` midpoint grid: its least and greatest
    /// height, and their integral.
    fn over_cylinder(self, b: &Brep, n: usize) -> [f64; 3] {
        let (rho, c) = self.end();
        let half = [self.w.max(if self.turn < 0.0 { rho } else { 0.0 }), rho + c];
        let [dx, dy] = half.map(|h| 2.0 * h / n as f64);
        let mut got = [f64::MAX, f64::MIN, 0.0];
        for i in 0..n {
            for j in 0..n {
                let x = -half[0] + (i as f64 + 0.5) * dx;
                let y = -half[1] + (j as f64 + 0.5) * dy;
                if !self.holds(x, y) {
                    continue;
                }
                let q = self.at(x, y);
                let hits = pick(
                    b,
                    Point3::new(q.x, q.y, 100.0),
                    Vec3::new(0.0, 0.0, -1.0),
                    EntityKind::Face,
                    mm(0.0),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let h = 100.0 - hits.first().unwrap().depth - self.cut(q.x);
                got = [got[0].min(h), got[1].max(h), got[2] + h * dx * dy];
            }
        }
        got
    }
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn patch(name: &str, b: &Brep, rim: &[Point3], proofs: Proofs) -> Patch {
    let p = with_cx(proofs, |cx| patch_edges(b, rim, &PatchSpec::default(), cx))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_eq!(
        (p.hole.fill, p.hole.faces.len(), p.hole.edges.len()),
        (Fill::Matched, 1, 4),
        "{name}: one height field on the rim's own edges"
    );
    p
}

/// The slot's open cup closed by its patch: Full-clean, the volume the patch bounds, and the
/// patch near the cylinder the rim lies on.
fn closes(slot: Slot, twin: bool, proofs: Proofs) {
    let name = format!("{slot:?} twin {twin} {proofs:?}");
    let (solid, open, rim) = slot.cup(twin);
    let p = patch(&name, &open, &rim, proofs);
    let b = p.body.solid().expect("a solid").body.body();
    let r = with_cx(proofs, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full).unwrap()
    });
    assert_eq!(r.class, scx_check::Class::Solid, "{name}: {r:?}");
    assert!(r.list.is_empty(), "{name}: {r:?}");
    let [_, _, coarse] = slot.over_cylinder(b, 16);
    let [low, high, fine] = slot.over_cylinder(b, 32);
    let (got, want) = (vol(b), vol(&solid) + fine);
    let bound = 2.0 * (fine - coarse).abs() + 1e-3 * fine.abs() + 1e-6 * want;
    assert!(
        (got - want).abs() <= bound,
        "{name}: closed {got}, the cut slot and the gain {want} (bound {bound})"
    );
    // The patch bends less than the cylinder does, so it stands over it, by about the
    // cylinder's rise over the slot at most (a long slot's middle is nearly flat across, 1.1 of
    // it, as the pin's is); below it by no more than the pin's own dips (2.2e-3).
    let rise = [(slot.w, slot.l), (0.0, slot.end().0 + slot.end().1)]
        .map(|(x, y)| slot.cut(slot.at(x, y).x.abs().max(slot.at(-x, y).x.abs())) - 3.0)
        .into_iter()
        .fold(0.0, f64::max);
    assert!(
        low > -5e-3 && high < 1.2 * rise,
        "{name}: {low} to {high} over the cylinder, which rises {rise}"
    );
}

const fn slot([w, l, r]: [f64; 3], phi: f64, turn: f64) -> Slot {
    Slot { w, l, r, phi, turn }
}

/// SolidCraft's three slots (half the width, half the straight length, the radius).
const SLOTS: [[f64; 3]; 3] = [
    [3.5, 3.8, 20.5],
    [3.178_543_3, 2.921_806_3, 20.509_15],
    [
        5.126_315_738_991_209,
        7.724_663_731_574_385,
        21.892_059_637_610_437,
    ],
];

/// Every slot closes along the cylinder and across it, the first in Prove too.
#[test]
fn a_patch_over_a_slot_in_a_hollow_top_closes_it() {
    for s in SLOTS {
        for phi in [0.0, 90.0] {
            closes(slot(s, phi, 0.0), false, Proofs::Sample);
        }
    }
    for phi in [0.0, 90.0] {
        closes(slot(SLOTS[0], phi, 0.0), false, Proofs::Prove);
    }
}

/// The same on the solid's NURBS form, a long slot askew with cornered ends and a short one with
/// ends wider than it too.
#[test]
fn a_patch_over_a_nurbs_slot_closes_it() {
    for phi in [0.0, 90.0] {
        closes(slot(SLOTS[0], phi, 0.0), true, Proofs::Prove);
    }
    closes(slot([2.0, 15.0, 40.0], 30.0, 20.0), true, Proofs::Prove);
    closes(slot([3.0, 0.3, 20.5], 90.0, -20.0), true, Proofs::Prove);
}

/// The rule holds for a slot of any length, askew too: a near circle and a long one.
#[test]
fn short_and_long_slots_close() {
    for s in [[3.0, 0.3, 20.5], [2.0, 15.0, 40.0]] {
        for phi in [0.0, 30.0, 90.0] {
            closes(slot(s, phi, 0.0), false, Proofs::Sample);
        }
    }
}

/// Ends a hair off tangent either way, ends wider than the slot and ends that meet it at a
/// real corner are one height field as the half circles are: the patch does not change its
/// kind where the rim begins to turn.
#[test]
fn slots_off_tangent_either_way_close() {
    for phi in [0.0, 90.0] {
        for turn in [-20.0, -0.01, 0.4, 2.0, 45.0] {
            closes(slot(SLOTS[0], phi, turn), false, Proofs::Sample);
        }
    }
}

/// The rims of the solid's own hollow top, patched alone: a sheet of one face on the rim's
/// four edges, its area the pin's.
#[test]
fn the_patch_alone_has_the_pin_s_area() {
    let pin = [
        (SLOTS[0], 91.872_382_319, 93.312_747_167),
        (SLOTS[1], 69.089_924_143, 69.723_229_004),
        (SLOTS[2], 241.982_335_626, 254.533_653_257),
    ];
    for (s, along, across) in pin {
        for (phi, want) in [(0.0, along), (90.0, across)] {
            let slot = slot(s, phi, 0.0);
            let (solid, _, rim) = slot.cup(false);
            let p = patch(&format!("{slot:?}"), &solid, &rim, Proofs::Prove);
            let b = p.body.body();
            assert_eq!((b.faces().count(), b.edges().count()), (1, 4), "{slot:?}");
            let acc = RelAccuracy::new(1e-10).unwrap();
            let got = area(
                b,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (got - want).abs() <= 1e-3 * want,
                "{slot:?}: {got} against the pin's {want}"
            );
        }
    }
}
