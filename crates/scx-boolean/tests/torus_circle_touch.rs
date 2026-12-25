// Written for solidcorex. Apache-2.0.
//! A torus touching another body along a whole circle that crosses the torus's meridian seam
//! (`PF3797`): a ring torus lying on a slab (its lowest circle on the slab's top), and a ring
//! torus round a cylinder (its inner equator on the wall). The touch circle is a parallel of
//! the torus, so it leaves the torus one face (cut along a parallel, a torus is still one
//! band); the circle is an edge of four fins, the torus's two uses a period apart in `v`.
//!
//! Before `PF3805` (12-13) the union with the torus first, and the torus less the other body,
//! left the torus face using a piece of its seam twice at one place (a `Slit`) with
//! `VertexNotManifold` at its free end, in every frame, at the touch and up to 1e-6 off it
//! (the volumes right): the face's two loops either side of the touch circle, joined at a
//! shared vertex by whole periods, brought one shared seam piece's two uses together. Since
//! `PF3805` that piece is taken out after the join. The Full check then left the touch circle
//! undecided (`RadialOrder`, `Tangent`): its tie was read on line edges only. It now reads a
//! circle edge whose faces are all turned about its axis in the plane through the axis.
//!
//! The pin builds every exact case here valid in both orders, with the same volumes (slab:
//! union 109869.604401; ring: union 16826.981262), and refuses the unions overlapping by 1e-6
//! (`Status(1001)`), which scx builds.
//!
//! Each case in all four operations (union, either less the other, intersection in both
//! orders), the torus's
//! seam turned about its axis by 0, 0.3 and a quarter turn, in place, turned about (1, 2, 3)
//! by 0.7 and moved far off, at the touch and with the torus moved off by 1e-6 and 1e-4 and
//! into the other body by 1e-6. Every result and each of its solids taken apart is Full
//! clean, and its volume is the closed form's: the slab `100 x 100 x 10`, the cylinder
//! `pi 10^2 30`, the torus `2 pi^2 R r^2`, union the sum (an overlap of 1e-6 moves it by
//! under 1e-6, far inside the bound).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rigid placement: turned about the unit `axis` by `angle`, then moved by `to`.
#[derive(Clone, Copy)]
struct Place {
    name: &'static str,
    axis: Vec3,
    angle: f64,
    to: Vec3,
}

impl Place {
    fn v(&self, v: Vec3) -> Vec3 {
        let (s, c) = (self.angle.sin(), self.angle.cos());
        let u = self.axis;
        v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c))
    }

    fn frame(&self, o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
        let p = self.v(Vec3::new(o[0], o[1], o[2])) + self.to;
        Frame::new(Point3::new(p.x, p.y, p.z), self.v(z), self.v(x)).unwrap()
    }
}

fn places() -> [Place; 3] {
    let axis = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let zero = Vec3::new(0.0, 0.0, 0.0);
    [
        Place {
            name: "world",
            axis: Vec3::new(0.0, 0.0, 1.0),
            angle: 0.0,
            to: zero,
        },
        Place {
            name: "turned",
            axis,
            angle: 0.7,
            to: zero,
        },
        Place {
            name: "far",
            axis,
            angle: 0.7,
            to: Vec3::new(1234.5, -876.25, 432.125),
        },
    ]
}

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);

/// The ring torus about `z` through `o`, its seam meridian turned by `spin` from `x`.
fn ring(pl: &Place, o: [f64; 3], spin: f64, big: f64, small: f64, doc: Document) -> Brep {
    let x = Vec3::new(spin.cos(), spin.sin(), 0.0);
    torus(&pl.frame(o, Z, x), mm(big), mm(small), &doc)
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    if b.faces().count() == 0 {
        return 0.0;
    }
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` and each of its solids taken apart pass the Full check with nothing undecided.
fn full_clean(b: &Brep, doc: Document, tag: &str) {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{tag}: {r:?}");
    for lump in b.lumps() {
        let (part, _) = b.part(&[lump], &doc).unwrap();
        let r = scx_check::check(&part, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(
            r.list.is_empty() && r.undecided.is_empty(),
            "{tag}: part {lump:?}: {r:?}"
        );
    }
}

/// The four operations on `a` (not the torus) and the torus `t` (union, either less the
/// other, intersection in both orders), each Full clean with the closed form's volume.
fn four(a: &Brep, t: &Brep, va: f64, vt: f64, doc: Document, tag: &str) {
    let ops = [
        (a, t, BooleanOp::Union, va + vt, "a+t"),
        (t, a, BooleanOp::Union, va + vt, "t+a"),
        (a, t, BooleanOp::Subtract, va, "a-t"),
        (t, a, BooleanOp::Subtract, vt, "t-a"),
        (a, t, BooleanOp::Intersect, 0.0, "a*t"),
        (t, a, BooleanOp::Intersect, 0.0, "t*a"),
    ];
    for (x, y, op, want, name) in ops {
        let tag = format!("{tag} {name}");
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(x, y, op, &mut cx)
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
            .body;
        full_clean(&body, doc, &tag);
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * (va + vt),
            "{tag}: {got} against {want}"
        );
    }
}

/// The torus off the touch by these (negative: into the other body).
const OFFS: [f64; 4] = [0.0, 1e-6, -1e-6, 1e-4];
const SPINS: [f64; 3] = [0.0, 0.3, FRAC_PI_2];

#[test]
fn a_torus_lying_on_a_slab_along_a_circle_is_clean_in_every_operation() {
    // R 20, r 5 about z at height 15 + off: its lowest circle (radius 20) on the top z = 10.
    let doc = Document::default();
    let (va, vt) = (100.0 * 100.0 * 10.0, 2.0 * PI * PI * 20.0 * 25.0);
    for pl in places() {
        let slab = block(
            &pl.frame([-50.0, -50.0, 0.0], Z, X),
            [mm(100.0), mm(100.0), mm(10.0)],
            &doc,
        )
        .unwrap()
        .body;
        for spin in SPINS {
            for off in OFFS {
                let t = ring(&pl, [0.0, 0.0, 15.0 + off], spin, 20.0, 5.0, doc);
                let tag = format!("slab {} spin {spin} off {off:e}", pl.name);
                four(&slab, &t, va, vt, doc, &tag);
            }
        }
    }
}

#[test]
fn a_torus_ringed_round_a_cylinder_along_its_inner_equator_is_clean_in_every_operation() {
    // The cylinder r 10 from z = 0 to 30; the torus r 5 about its axis at height 15, R 15 +
    // off: its inner equator (radius 10 + off) on the wall.
    let doc = Document::default();
    let va = PI * 100.0 * 30.0;
    for pl in places() {
        let c = cylinder(&pl.frame([0.0; 3], Z, X), mm(10.0), mm(30.0), &doc)
            .unwrap()
            .body;
        for spin in SPINS {
            for off in OFFS {
                let big = 15.0 + off;
                let t = ring(&pl, [0.0, 0.0, 15.0], spin, big, 5.0, doc);
                let tag = format!("ring {} spin {spin} off {off:e}", pl.name);
                four(&c, &t, va, 2.0 * PI * PI * big * 25.0, doc, &tag);
            }
        }
    }
}

#[test]
fn a_sphere_tangent_to_the_inner_equator_builds_through_the_crossing_node() {
    // PF3963: the ring torus R 0.6 r 0.03 and a sphere of radius r + d centred d out from its
    // centre circle at angle 0.7 (d 1e-4): the sphere touches the inner equator from outside
    // the tube there, and the two intersection loops cross at that point. The general method
    // cannot isolate the crossing at the resolution; the Sample arm takes it as a crossing
    // node (`Owed::SampledNode`). The pin builds all three: intersection 1.1415693819001e-4,
    // union 1.0659247897971e-2, torus less sphere 1.0545015814987e-2. The torus less the
    // sphere is two lobes that meet at that one point: the Full check reports the vertex there
    // as not manifold (the pin's check does not), its only finding.
    //
    // PF4347, d 1e-5: the branches part by 0.036 rad; a march step solved on the sphere's seam
    // by its pole once landed on the other branch (rejected now, as the pin's span test
    // rejects it), and the refitted branch beside the node, joined at that seam to the next,
    // kinked there by 2 degrees (the joint is now the end with the shorter leg). The pin
    // builds all three at d 1e-5 with the whole sphere as the intersection (1.1321047057e-4,
    // its band 1e-5 outside the tube lost); scx keeps it.
    fn builds_through_the_crossing_node(d: f64, and: f64) {
        use scx_testkit::bodies::made::sphere;
        let doc = Document::default();
        let (big, r, at) = (0.6f64, 0.03f64, 0.7f64);
        let vt = 2.0 * PI * PI * big * r * r;
        let vs = 4.0 / 3.0 * PI * (r + d).powi(3);
        let pl = places()[0];
        let t = ring(&pl, [0.0; 3], 0.0, big, r, doc);
        let c = [(big + d) * at.cos(), (big + d) * at.sin(), 0.0];
        let s = sphere(&pl.frame(c, Z, X), mm(r + d), &doc).unwrap().body;
        for (op, want) in [
            (BooleanOp::Intersect, and),
            (BooleanOp::Union, vt + vs - and),
            (BooleanOp::Subtract, vt - and),
        ] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let b = boolean(&t, &s, op, &mut cx).unwrap().body;
            let v = volume(&b);
            assert!((v - want).abs() <= 1e-9 * want, "{op:?} {d}: {v} vs {want}");
            // PF8202: no graph is shown of the node's arms, and the body says that they were read
            // (`Owed::NodeArmRead`) beside what else it owes.
            let owes: Vec<_> = (b.noted().iter()).flat_map(|n| n.debts().iter()).collect();
            let read = Basis::Sampled {
                owed: Owed::NodeArmRead,
            };
            assert!(
                owes.contains(&read) && owes.iter().any(|o| *o != read),
                "{op:?} {d}: {owes:?}"
            );
            let ck = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            if op == BooleanOp::Subtract {
                assert!(
                    ck.list.len() == 1
                        && matches!(ck.list[0], scx_check::Finding::VertexNotManifold { .. }),
                    "{op:?} {d}: {:?}",
                    ck.list
                );
            } else {
                assert!(ck.list.is_empty(), "{op:?} {d}: {:?}", ck.list);
            }
        }
    }

    // The intersection's volume by quadrature of the circles' lens areas per height (1e-12).
    for (d, and) in [(1e-4, 1.141_569_381_85e-4), (1e-5, 1.132_080_984_77e-4)] {
        builds_through_the_crossing_node(d, and);
    }
}
