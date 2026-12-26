// Written for solidcorex. Apache-2.0.
//! Two bodies whose plane faces stand a hair apart, the rim of one recorded looser than the gap
//! (PF8400). A record says how far a vertex or an edge may be from where it is stored; it does not
//! move the plane the edge lies in. So a post `gap` over a plate is `gap` over it whatever its
//! corners record, in either order of the operands: past the resolution the two are two bodies,
//! within it they are one, as with exact records. Every volume is a closed form of the stored
//! geometry.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{PlainCx, Removal, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// Which entities of a body are recorded loose.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Loose {
    None,
    Vertices,
    Edges,
    Both,
}

const LOOSE: [Loose; 3] = [Loose::Vertices, Loose::Edges, Loose::Both];

/// How the bodies are placed and what their faces are.
#[derive(Debug, Clone, Copy)]
struct Setting {
    /// Turned about two axes and moved, both bodies alike.
    turned: bool,
    /// Each body as its NURBS twin.
    nets: bool,
}

const SETTINGS: [Setting; 4] = [
    Setting {
        turned: false,
        nets: false,
    },
    Setting {
        turned: true,
        nets: false,
    },
    Setting {
        turned: false,
        nets: true,
    },
    Setting {
        turned: true,
        nets: true,
    },
];

impl Setting {
    /// The frame at `c` whose z axis leans by `tilt` towards -y, placed as this setting has it.
    fn frame(self, c: [f64; 3], tilt: f64) -> Frame {
        let (s, k) = tilt.sin_cos();
        let place = |[x, y, z]: [f64; 3]| {
            if !self.turned {
                return [x, y, z];
            }
            let ((s, k), (p, q)) = (0.4_f64.sin_cos(), 0.7_f64.sin_cos());
            let [x, y] = [k * x - s * y, s * x + k * y];
            [q * x + p * z, y, q * z - p * x]
        };
        let (o, z, x) = (place(c), place([0.0, -s, k]), place([1.0, 0.0, 0.0]));
        let by = if self.turned {
            [31.0, -17.0, 8.0]
        } else {
            [0.0; 3]
        };
        Frame::new(
            Point3::new(o[0] + by[0], o[1] + by[1], o[2] + by[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    fn made(self, body: Brep) -> Brep {
        if self.nets {
            scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
        } else {
            body
        }
    }

    fn block(self, c: [f64; 3], size: [f64; 3], tilt: f64) -> Brep {
        let doc = Document::default();
        let made = block(&self.frame(c, tilt), size.map(Length::from_mm), &doc);
        self.made(made.unwrap().body)
    }

    /// 40 x 40 x 3, its top at z = 0.
    fn plate(self) -> Brep {
        self.block([-20.0, -20.0, -3.0], [40.0, 40.0, 3.0], 0.0)
    }

    /// 10 x 10 x 3, its bottom at `z`.
    fn post(self, z: f64) -> Brep {
        self.block([-5.0, -5.0, z], [10.0, 10.0, 3.0], 0.0)
    }

    /// Radius 5, 3 high, its bottom at `z`.
    fn round_post(self, z: f64) -> Brep {
        let (r, h) = (Length::from_mm(5.0), Length::from_mm(3.0));
        let made = cylinder(&self.frame([0.0, 0.0, z], 0.0), r, h, &Document::default());
        self.made(made.unwrap().body)
    }
}

/// `body` with the entities `which` names recorded to `held` mm.
fn recorded(body: &Brep, which: Loose, held: f64) -> Brep {
    let mut d = body.edit();
    let record = || {
        Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(held)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    if matches!(which, Loose::Edges | Loose::Both) {
        for e in body.edges().map(scx_brep::Edge::id).collect::<Vec<_>>() {
            d.edge_mut(e).unwrap().accuracy = record();
        }
    }
    if matches!(which, Loose::Vertices | Loose::Both) {
        for v in body
            .vertices()
            .map(scx_brep::Vertex::id)
            .collect::<Vec<_>>()
        {
            d.vertex_mut(v).unwrap().accuracy = record();
        }
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn volume(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `a op b`, held to the contract: its volume, its lumps and the gaps it closed.
fn run(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> (f64, usize, usize) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let done = boolean(a, b, op, cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    if done.body.faces().count() == 0 {
        return (0.0, 0, done.body.removed().len());
    }
    scx_check::contract(&done.body, cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    for r in done.body.removed() {
        assert_eq!(r.how, Removal::Closed, "{tag}");
    }
    let lumps = done.body.lumps().count();
    (volume(&done.body), lumps, done.body.removed().len())
}

/// The union of `a` and `b` in both orders is the two bodies as they are.
fn stay_two(a: &Brep, b: &Brep, tag: &str) {
    let both = volume(a) + volume(b);
    for (x, y, order) in [(a, b, "ab"), (b, a, "ba")] {
        let (v, lumps, closed) = run(x, y, BooleanOp::Union, &format!("{tag} {order}"));
        assert_eq!((lumps, closed), (2, 0), "{tag} {order}");
        assert!((v - both).abs() < 1e-7, "{tag} {order}: {v} against {both}");
    }
}

/// The row's body and its kin: gaps from just past the resolution to past the record.
#[test]
fn a_post_a_hair_off_a_plate_stays_apart_in_either_order_however_loose_its_rim() {
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for (held, gap) in [
                (3e-5, 1.2e-5),
                (3e-5, 2.5e-5),
                // the record just short of the gap, at it and just past it
                (7.9e-5, 8e-5),
                (8e-5, 8e-5),
                (8.1e-5, 8e-5),
                (1e-4, 8e-5),
                (1e-4, 1.2e-4),
            ] {
                let tag = format!("{at:?} {which:?} held {held} gap {gap}");
                stay_two(&plate, &recorded(&at.post(gap), which, held), &tag);
                // loose on the plate's side, and on both
                let loose = recorded(&plate, which, held);
                stay_two(&loose, &at.post(gap), &format!("{tag} plate loose"));
            }
            let round = recorded(&at.round_post(8e-5), which, 1e-4);
            stay_two(&plate, &round, &format!("{at:?} {which:?} round"));
        }
    }
}

/// The other side of the switch: a gap of the resolution or less is closed whatever the records,
/// and the volume gained is the gap's.
#[test]
fn a_gap_within_the_resolution_is_closed_in_either_order() {
    let zone = Document::default().resolution().zone().mm();
    for at in SETTINGS {
        let plate = at.plate();
        for which in [Loose::None, Loose::Vertices, Loose::Edges, Loose::Both] {
            for gap in [0.5 * zone, 0.9 * zone] {
                let post = recorded(&at.post(gap), which, 3e-5);
                for (a, b, order) in [(&plate, &post, "ab"), (&post, &plate, "ba")] {
                    let tag = format!("{at:?} {which:?} gap {gap} {order}");
                    let (v, lumps, closed) = run(a, b, BooleanOp::Union, &tag);
                    assert_eq!((lumps, closed), (1, 1), "{tag}");
                    let gained = v - 5100.0;
                    assert!(
                        gained > -1e-7 && gained <= 100.0 * gap + 1e-7,
                        "{tag}: gained {gained}"
                    );
                }
            }
        }
    }
}

/// The post's corners or the plate's rims meet near the post's: flush all round, and at a corner.
#[test]
fn rims_over_rims_stay_apart_too() {
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for (held, gap) in [(3e-5, 1.2e-5), (1e-4, 8e-5)] {
                for size in [[40.0, 40.0, 3.0], [10.0, 10.0, 3.0]] {
                    let post = at.block([-20.0, -20.0, gap], size, 0.0);
                    let tag = format!("{at:?} {which:?} gap {gap} size {size:?}");
                    stay_two(&plate, &recorded(&post, which, held), &tag);
                }
            }
        }
    }
}

/// Planes not quite parallel part by no less than their nearest corners.
#[test]
fn a_post_leaning_a_hair_stays_apart() {
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for tilt in [1e-9, 1e-7, 1e-6] {
                let post = at.block([-5.0, -5.0, 8e-5], [10.0, 10.0, 3.0], tilt);
                let tag = format!("{at:?} {which:?} tilt {tilt}");
                stay_two(&plate, &recorded(&post, which, 1e-4), &tag);
            }
        }
    }
}

/// Nothing is shared, so a cut takes nothing and the common part is empty.
#[test]
fn a_cut_by_a_post_a_hair_off_takes_nothing() {
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for (held, gap) in [(3e-5, 1.2e-5), (1e-4, 8e-5)] {
                let post = recorded(&at.post(gap), which, held);
                for (a, b, whole) in [(&plate, &post, 4800.0), (&post, &plate, 300.0)] {
                    let tag = format!("{at:?} {which:?} gap {gap} whole {whole}");
                    let (v, lumps, removed) = run(a, b, BooleanOp::Subtract, &tag);
                    assert_eq!((lumps, removed), (1, 0), "{tag}");
                    assert!((v - whole).abs() < 1e-7, "{tag}: {v}");
                    assert_eq!(run(a, b, BooleanOp::Intersect, &tag), (0.0, 0, 0), "{tag}");
                }
            }
        }
    }
}

/// A pocket whose floor is a web `gap` thick: over the resolution it is material and stays.
#[test]
fn a_web_thinner_than_the_tool_s_records_stays() {
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for (held, gap) in [(3e-5, 1.2e-5), (1e-4, 8e-5)] {
                let tool = at.block([-5.0, -5.0, gap - 3.0], [10.0, 10.0, 6.0], 0.0);
                let tool = recorded(&tool, which, held);
                let tag = format!("{at:?} {which:?} web {gap}");
                let (v, lumps, removed) = run(&plate, &tool, BooleanOp::Subtract, &tag);
                assert_eq!((lumps, removed), (1, 0), "{tag}");
                let want = 4500.0 + 100.0 * gap;
                assert!((v - want).abs() < 1e-7, "{tag}: {v} against {want}");
            }
        }
    }
}

/// A post sunk past the resolution but within its records is as far from the plate's top as one
/// standing off it, yet its sides pass through that top: the two share a slab as thick as the
/// post is sunk, and every operation answers as with exact records (PF8878, PF8879).
#[test]
fn a_post_sunk_within_its_records_shares_what_it_is_sunk_by() {
    let round = 25.0 * core::f64::consts::PI;
    for at in SETTINGS {
        let plate = at.plate();
        for which in LOOSE {
            for (held, deep) in [(3e-5, 1.2e-5), (1e-4, 8e-5)] {
                for (post, area) in [(at.post(-deep), 100.0), (at.round_post(-deep), round)] {
                    let post = recorded(&post, which, held);
                    let shared = area * deep;
                    for (op, a, b, want) in [
                        (
                            BooleanOp::Union,
                            &plate,
                            &post,
                            4800.0 + 3.0 * area - shared,
                        ),
                        (
                            BooleanOp::Union,
                            &post,
                            &plate,
                            4800.0 + 3.0 * area - shared,
                        ),
                        (BooleanOp::Intersect, &plate, &post, shared),
                        (BooleanOp::Intersect, &post, &plate, shared),
                        (BooleanOp::Subtract, &plate, &post, 4800.0 - shared),
                        (BooleanOp::Subtract, &post, &plate, 3.0 * area - shared),
                    ] {
                        let tag = format!("{at:?} {which:?} sunk {deep} area {area} {op:?}");
                        let (v, lumps, removed) = run(a, b, op, &tag);
                        assert_eq!((lumps, removed), (1, 0), "{tag}");
                        assert!((v - want).abs() < 1e-7, "{tag}: {v} against {want}");
                    }
                }
            }
        }
    }
}

/// A plug a hair smaller than its hole, its rims loose: the sleeve between them is a gap past the
/// resolution, so the two stay two bodies (PF8880).
#[test]
fn a_plug_a_hair_off_its_hole_stays_apart_in_either_order() {
    for at in SETTINGS {
        let (r, h) = (Length::from_mm(5.0), Length::from_mm(12.0));
        let doc = Document::default();
        let drill = cylinder(&at.frame([0.0, 0.0, -4.0], 0.0), r, h, &doc);
        let mut plain = PlainCx::new();
        let block = Setting { nets: false, ..at }.plate();
        let holed = boolean(
            &block,
            &drill.unwrap().body,
            BooleanOp::Subtract,
            &mut plain.cx(&doc),
        );
        let holed = at.made(holed.unwrap().body);
        for which in LOOSE {
            for (held, gap) in [(3e-5, 1.2e-5), (1e-4, 8e-5)] {
                let (r, h) = (Length::from_mm(5.0 - gap), Length::from_mm(3.0));
                let plug = cylinder(&at.frame([0.0, 0.0, -3.0], 0.0), r, h, &doc);
                let plug = at.made(plug.unwrap().body);
                let tag = format!("{at:?} {which:?} plug {gap}");
                stay_two(&holed, &recorded(&plug, which, held), &tag);
                stay_two(
                    &recorded(&holed, which, held),
                    &plug,
                    &format!("{tag} hole loose"),
                );
            }
        }
    }
}

/// Corners really stored off their edges need their records, and those still reach over the
/// slab: the crossing beside such a corner may be read as the corner. The answer is then right or
/// refused by name; it was two lumps one inside the other for the NURBS twins, with no word.
#[test]
fn a_sunk_post_with_corners_stored_off_it_is_never_two_lumps_one_in_the_other() {
    let mut refused = 0;
    for nets in [false, true] {
        let at = Setting {
            turned: false,
            nets,
        };
        let plate = at.plate();
        for deep in [1.2e-5, 8e-5] {
            for off in [-9e-5, -5e-5, 5e-5, 9e-5] {
                let post = at.post(-deep);
                let mut d = post.edit();
                for v in post.vertices().filter(|v| v.point().z < 1.0) {
                    let p = v.point();
                    let corner = d.vertex_mut(v.id()).unwrap();
                    corner.point = Point3::new(p.x, p.y, p.z + off);
                    corner.accuracy = Some(Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(1e-4)).unwrap(),
                        basis: Basis::Measured,
                    }));
                }
                let (post, _) = d.finish(&Document::default()).map_err(|u| u.cause).unwrap();
                for (a, b) in [(&plate, &post), (&post, &plate)] {
                    let tag = format!("nets {nets} deep {deep} off {off}");
                    let doc = Document::default();
                    match boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)) {
                        Ok(done) => {
                            assert_eq!(done.body.lumps().count(), 1, "{tag}");
                            let (v, want) = (volume(&done.body), 5100.0 - 100.0 * deep);
                            assert!((v - want).abs() < 1e-7, "{tag}: {v} against {want}");
                        }
                        Err(e) => {
                            let thin = matches!(
                                e,
                                BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
                            );
                            assert!(thin, "{tag}: {e:?}");
                            refused += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(refused <= 10, "{refused} refused");
}
