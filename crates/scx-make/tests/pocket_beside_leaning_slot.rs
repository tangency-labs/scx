// Written for solidcorex. Apache-2.0.
//! The display mesh of a round pocket cut into the end of a slot whose floor leans a hair off the
//! pocket's. The pocket's wall keeps a strip between the two floors, some millimetres long and
//! at most a tenth of a micron wide, along two edges that leave one vertex together. Its first
//! points stood where the strip was narrower than the resolution, no point was put to face them,
//! and the body was refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan};
use scx_testkit::bodies::made::{block, cylinder};

/// A block with a pocket of radius `r` at the end of a slot of half width `half`, both 1 mm deep;
/// the slot leans by `lean` about its length.
fn body(r: f64, half: f64, lean: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let at = |x, y, z, up| Frame::new(Point3::new(x, y, z), up, Vec3::X).unwrap();
    let cut = |a: &Brep, b: &Brep| {
        boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let part = block(
        &at(-10.0, -6.0, -5.0, Vec3::Z),
        [30.0, 12.0, 5.0].map(mm),
        &doc,
    );
    let (s, c) = sin_cos(lean);
    let slot = block(
        &at(0.0, -half * c, -1.0 - half * s, Vec3::new(0.0, -s, c)),
        [25.0, 2.0 * half, 4.0].map(mm),
        &doc,
    );
    let pocket = cylinder(&at(0.0, 0.0, -1.0, Vec3::Z), mm(r), mm(4.0), &doc);
    let slotted = cut(&part.unwrap().body, &slot.unwrap().body);
    cut(&slotted, &pocket.unwrap().body)
}

/// The body is shown whole at every tolerance, each side of a triangle met by one other and no
/// two folded back on each other.
#[test]
fn a_pocket_beside_a_leaning_slot_is_shown() {
    for (r, half) in [(1.5, 1.504), (2.5, 2.51)] {
        for lean in [1e-5, 2e-5] {
            assert_shown(&body(r, half, lean), &format!("radius {r}, lean {lean}"));
        }
    }
}

/// A record is an upper limit. Edges that state more than the resolution do not make a strip
/// wider than it unresolved: here the strip is 0.15 and 1.5 microns wide at most, the resolution
/// is a hundredth of a micron, and the edges are true to rounding whatever they state.
#[test]
fn a_wide_record_does_not_hide_the_strip() {
    for lean in [1e-4, 1e-3] {
        let b = body(1.5, 1.504, lean);
        for acc in [1e-4, 1e-2] {
            assert_shown(&stating(&b, acc), &format!("lean {lean}, stated {acc}"));
        }
    }
}

/// `b` with every use of an edge stating `acc` millimetres.
fn stating(b: &Brep, acc: f64) -> Brep {
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for f in faces {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
                basis: Basis::Measured,
            }));
        }
    }
    d.finish(&Document::default()).unwrap().0
}

fn assert_shown(b: &Brep, name: &str) {
    for (chord, degrees) in [(0.1, 15.0), (0.05, 12.0), (0.02, 10.0), (0.01, 8.0_f64)] {
        let what = format!("{name}, at {chord} and {degrees}");
        let angle = Some(degrees.to_radians());
        let spec = MeshTolerance { chord, angle }
            .spec(35.0, b.resolution())
            .unwrap();
        let mut budget = Budget::new(1 << 28);
        let (plan, _) = display_plan(b, &spec, Proofs::Defer, &mut budget, &Stop::new())
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(plan.is_whole(), "{what}");
        let m = plan.mesh();
        let shown: BTreeSet<_> = m.face_of.iter().map(|f| f.index()).collect();
        assert_eq!(shown.len(), b.faces().count(), "{what}");
        let mut sides = BTreeMap::<_, Vec<_>>::new();
        for t in &m.triangles {
            let [a, b, c] = t.map(|i| m.positions[i as usize]);
            let n = (b - a).cross(c - a);
            let n = n / n.length();
            for [p, q] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
                sides.entry([p.min(q), p.max(q)]).or_default().push(n);
            }
        }
        for (side, on) in &sides {
            let [n, o] = on[..] else {
                panic!("{what}: {} triangles at {side:?}", on.len());
            };
            assert!(n.dot(o) > -0.99, "{what}: a fold at {side:?}");
        }
    }
}
