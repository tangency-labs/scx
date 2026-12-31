// Written for solidcorex. Apache-2.0.
//! A ring lying against a rod (PF5039): a ring of radii 20 and 5 about `z` and a rod of radius 3,
//! 80 long, along `x`, whose lowest line lies in the plane of the ring's top circle, `z = 5`. The
//! line is tangent to the circle, the figure no second-order reading of the walls tells from a
//! crossing, or stands beside that.
//!
//! By hand: the ring is `2 pi^2 20 5^2 = 9869.604401`, the rod `pi 3^2 80 = 2261.946711`. They
//! only touch, so the join is their sum, two solids sharing the touch's vertex and saying so
//! (`Pinched`), as a ball resting on a plate is told; a cut leaves its body whole and the common
//! part is empty. solidcore 97225bb2a3 gives the same volumes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

const RING: f64 = 2.0 * PI * PI * 20.0 * 25.0;
const ROD: f64 = PI * 9.0 * 80.0;

fn bodies(y: f64, up: f64) -> [Brep; 2] {
    placed([0.0, y, up], [-40.0, 40.0])
}

/// The ring about the point `out` along `x` and the rod beside it, over `run` along its line from there.
fn placed([out, y, up]: [f64; 3], run: [f64; 2]) -> [Brep; 2] {
    let doc = Document::default();
    let mm = Length::from_mm;
    // Neither seam at the touch.
    let ring = Frame::new(
        Point3::new(out, 0.0, 0.0),
        Vec3::Z,
        Vec3::new(0.8, 0.6, 0.0),
    )
    .unwrap();
    let rod = Frame::new(
        Point3::new(out + run[0], y, 8.0 + up),
        Vec3::X,
        Vec3::new(0.0, 0.8, 0.6),
    )
    .unwrap();
    [
        torus(&ring, mm(20.0), mm(5.0), &doc).unwrap().body,
        cylinder(&rod, mm(3.0), mm(run[1] - run[0]), &doc)
            .unwrap()
            .body,
    ]
}

fn net(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The result, held to its volume and the Full check.
fn made([a, b]: [&Brep; 2], op: BooleanOp, proofs: Proofs, want: f64, tag: &str) -> Done<NoItems> {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e}"));
    if want == 0.0 {
        assert_eq!(done.body.faces().count(), 0, "{tag}");
        return done;
    }
    let v = scx_mass::volume(
        &done.body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-7, "{tag}: {v} for {want}");
    let report = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{tag}: {:?}", report.list);
    done
}

/// The union is refused, and by the pair's name.
fn refused([a, b]: [&Brep; 2], proofs: Proofs, tag: &str) {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match boolean(a, b, BooleanOp::Union, &mut cx) {
        Ok(d) => panic!("{tag}: built, {} vertices", d.body.vertices().count()),
        Err(e) => assert!(e.to_string().contains("were not intersected"), "{tag}: {e}"),
    }
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// Exact faces and nets, both orders and both modes: at the tangent line, 1e-5 and 1e-3 to either
/// side of it, and 1e-3 clear.
#[test]
fn a_ring_against_a_rod_is_joined_at_its_touches_and_cut_nowhere() {
    // where the rod's line runs, how far over the ring's top, and at how many places it touches
    for (y, up, n) in [
        (20.0, 0.0, 1),
        (20.0 + 1e-5, 0.0, 1),
        (20.0 - 1e-5, 0.0, 2),
        (20.0 + 1e-3, 0.0, 1),
        (20.0 - 1e-3, 0.0, 2),
        (20.0, 1e-3, 0),
    ] {
        let [ring, rod] = bodies(y, up);
        let [ring_net, rod_net] = [&ring, &rod].map(net);
        for (kind, ring, rod) in [("exact", &ring, &rod), ("nets", &ring_net, &rod_net)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{kind} {proofs:?} y {y} up {up}");
                for pair in [[ring, rod], [rod, ring]] {
                    made(pair, BooleanOp::Intersect, proofs, 0.0, &tag);
                    // Where along the tangent line two nets touch their rounding decides: no union.
                    if kind == "nets" && y == 20.0 && n > 0 {
                        refused(pair, proofs, &tag);
                        continue;
                    }
                    let join = made(pair, BooleanOp::Union, proofs, RING + ROD, &tag);
                    let pinched = |k: &WarningKind| matches!(k, WarningKind::Pinched { .. });
                    let said = join.report.warnings.iter().any(|w| pinched(&w.kind));
                    assert_eq!((solids(&join.body), said), (2, n > 0), "{tag}");
                    // That the nets' own contact is there is sampled, in both modes; an exact one is proved.
                    let owes = owes(&join, Owed::RingRodNet);
                    assert_eq!(owes, kind == "nets" && n > 0, "{tag}");
                    // Two rims of the rod, a seam and its two ends, the ring's one corner; each touch
                    // is a vertex of both.
                    assert_eq!(join.body.vertices().count(), 3 + n, "{tag}");
                }
                for (pair, want) in [([ring, rod], RING), ([rod, ring], ROD)] {
                    let cut = made(pair, BooleanOp::Subtract, proofs, want, &tag);
                    // A cut leaves the touch out wherever it is.
                    assert!(!owes(&cut, Owed::RingRodNet), "{tag}");
                }
            }
        }
    }
}

fn owes(d: &Done<NoItems>, owed: Owed) -> bool {
    d.body.noted().contains(&Basis::Sampled { owed })
}

/// Whether the result owes that no side of a face runs through the lens.
fn owes_side(d: &Done<NoItems>) -> bool {
    owes(d, Owed::RingRodSide)
}

/// The rod sunk by less than the resolution, exact faces and nets: the lens between them is not cut
/// from either body, and the common part and both cuts name it as gone. Each owes that no side cuts the lens; at
/// the contact itself there is no lens and nothing is owed.
#[test]
fn a_dent_thinner_than_the_resolution_is_not_cut() {
    for up in [-1e-7, -5e-6, 0.0] {
        let [ring, rod] = bodies(20.0, up);
        let [ring_net, rod_net] = [&ring, &rod].map(net);
        for (kind, ring, rod) in [("exact", &ring, &rod), ("nets", &ring_net, &rod_net)] {
            let tag = format!("{kind} up {up}");
            let cut = |pair, op, want| made(pair, op, Proofs::Prove, want, &tag);
            let less_rod = cut([ring, rod], BooleanOp::Subtract, RING);
            let less_ring = cut([rod, ring], BooleanOp::Subtract, ROD);
            let none = cut([ring, rod], BooleanOp::Intersect, 0.0);
            for d in [&less_rod, &less_ring, &none] {
                assert_eq!(owes_side(d), up < 0.0, "{tag}");
            }
            // The one lens is named on the ring's piece and on the rod's, as every other dent is.
            let named = if up < 0.0 { 2 } else { 0 };
            assert_eq!(crate::x::removed_named(&none), named, "{tag}");
            // A cut names the dent it leaves unmade the same way.
            for d in [&less_rod, &less_ring] {
                assert_eq!(crate::x::removed_named(d), named, "{tag}");
            }
        }
    }
}

/// A rod whose line crosses the ring's top circle at two places `0.0126` apart, whole and cut off
/// between them: each half touches at the contact it holds, and the join shares that vertex.
#[test]
fn a_rod_that_ends_between_two_near_contacts_keeps_its_own() {
    let y: f64 = 20.0 - 1e-6;
    let x = ((20.0 - y) * (20.0 + y)).sqrt();
    for (run, at) in [
        ([-40.0, 40.0], &[-x, x][..]),
        ([-40.0, -0.001], &[-x]),
        ([0.001, 40.0], &[x]),
    ] {
        let [ring, rod] = placed([0.0, y, 0.0], run);
        let long = PI * 9.0 * (run[1] - run[0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("{proofs:?} {run:?}");
            for pair in [[&ring, &rod], [&rod, &ring]] {
                let join = made(pair, BooleanOp::Union, proofs, RING + long, &tag);
                for x in at {
                    let on: Point3 = Point3::new(*x, y, 5.0);
                    let there = (join.body.vertices())
                        .filter(|v| (v.point() - on).length() < 1e-6)
                        .count();
                    assert_eq!(there, 1, "{tag}: at {x}");
                }
                // A half's end rim stands 0.001 off the middle, where the walls part by `6e-14`: it
                // lies on the ring too, and shares its own place there.
                let rim = usize::from(at.len() == 1);
                assert_eq!(join.body.vertices().count(), 3 + at.len() + rim, "{tag}");
            }
            made([&ring, &rod], BooleanOp::Subtract, proofs, RING, &tag);
            made([&rod, &ring], BooleanOp::Subtract, proofs, long, &tag);
        }
    }
}

/// Two nets along the tangent line: the ring and the rod read off them touch `5.5e-5` from the middle,
/// where the exact pair touches. No union tells that place, also of a rod whose end parts the two.
/// The exact ones hold it to the root of a rounding (`2e-7`), or the rod's end beside it.
#[test]
fn a_contact_of_nets_that_their_rounding_moves_is_refused() {
    for (run, at) in [
        ([-40.0, 40.0], 0.0),
        ([-0.02, 40.0], 0.0),
        ([3e-5, 40.0], 3e-5),
    ] {
        let [ring, rod] = placed([0.0, 20.0, 0.0], run);
        let nets = [&ring, &rod].map(net);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("{proofs:?} {run:?}");
            refused([&nets[0], &nets[1]], proofs, &tag);
            refused([&nets[1], &nets[0]], proofs, &tag);
            let want = RING + PI * 9.0 * (run[1] - run[0]);
            for pair in [[&ring, &rod], [&rod, &ring]] {
                let join = made(pair, BooleanOp::Union, proofs, want, &tag);
                let on = Point3::new(at, 20.0, 5.0);
                let there = (join.body.vertices())
                    .filter(|v| (v.point() - on).length() < 1e-6)
                    .count();
                assert_eq!(there, 1, "{tag}");
            }
        }
    }
}

/// A union keeps the crossing of a real dip wherever the pair stands: moved along the rod by `2^30` it
/// is refused as at the origin, and the contact itself is built at both.
#[test]
fn a_union_far_out_keeps_a_dip_as_at_the_origin() {
    for out in [0.0, 1_073_741_824.0] {
        let tag = format!("out {out}");
        let [ring, rod] = placed([out, 20.0, -1e-6], [-40.0, 40.0]);
        refused([&ring, &rod], Proofs::Prove, &tag);
        refused([&rod, &ring], Proofs::Prove, &tag);
        let [ring, rod] = placed([out, 20.0, 0.0], [-40.0, 40.0]);
        for pair in [[&ring, &rod], [&rod, &ring]] {
            let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let join = boolean(pair[0], pair[1], BooleanOp::Union, &mut cx).unwrap();
            assert_eq!(join.body.vertices().count(), 4, "{tag}");
            assert!(!owes_side(&join), "{tag}");
        }
    }
}

/// The union under Prove: whether it is built with the one shared contact, and whether it owes that no side
/// cuts the lens; `None` where it is refused. Both orders tell the same.
fn contact(ring: &Brep, rod: &Brep, tag: &str) -> Option<bool> {
    let [one, two] = [[ring, rod], [rod, ring]].map(|[a, b]| {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let join = boolean(a, b, BooleanOp::Union, &mut cx).ok()?;
        assert_eq!(join.body.vertices().count(), 4, "{tag}");
        assert_eq!(solids(&join.body), 2, "{tag}");
        Some(owes_side(&join))
    });
    assert_eq!(one, two, "{tag}");
    one
}

/// A ring about `at` and a rod of radius 3, 80 long, from `from` along `d`, its seam off the touch.
fn pair(at: Point3, from: Point3, d: Vec3) -> [Brep; 2] {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let ring = Frame::new(at, Vec3::Z, Vec3::new(0.0, -0.8, 0.6)).unwrap();
    let rod = Frame::new(from, d, d.cross(Vec3::new(0.3, 0.2, 1.0))).unwrap();
    [
        torus(&ring, mm(20.0), mm(5.0), &doc).unwrap().body,
        cylinder(&rod, mm(3.0), mm(80.0), &doc).unwrap().body,
    ]
}

/// Moved along the ring's axis, which is the way between the walls, along the rod, across both or askew,
/// a dip of four steps of the doubles at `2^30` stays a crossing, and the contact is built.
#[test]
fn a_union_keeps_a_dip_whichever_way_the_pair_is_moved() {
    for k in [0.0, 1_048_576.0, 1_073_741_824.0] {
        for to in [
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, -1.0, 1.0],
        ] {
            let [x, y, z] = to.map(|t| t * k);
            let told = |dip: f64| {
                let from = Point3::new(x - 40.0, y + 20.0, z + 8.0 - dip);
                let [ring, rod] = pair(Point3::new(x, y, z), from, Vec3::X);
                contact(&ring, &rod, &format!("{k} {to:?} {dip}"))
            };
            assert_eq!(told(0.0), Some(false), "{k} {to:?}");
            assert_eq!(told(1.0 / 1_048_576.0), None, "{k} {to:?}");
        }
    }
}

/// A rod on the diagonal beside the ring's equator, `s` steps of `2^-22` out on both axes: in the ring by
/// `28 - sqrt(2) s`, `4.19e-6` at 83042970, and off it by `2e-7` at 83042983. The dip is no part of the numbers'
/// rounding, so the walls are traced, and their lens is found to be thinner than the resolution all over: the two
/// share a vertex there, as at a contact, which stands off each wall by half the dip. The same wherever the pair is moved along the rod.
#[test]
fn a_union_of_a_diagonal_rod_moved_along_itself_is_told_alike() {
    let step = |s: f64| s / 4_194_304.0;
    // Forty along the rod, to the step.
    let back = step(118_632_828.0);
    for k in [0.0, 1_048_576.0, 536_870_912.0, 1_073_741_824.0] {
        let told = |s: f64| {
            let from = Point3::new(k + step(s) + back, -k + step(s) - back, 0.0);
            let [ring, rod] = pair(Point3::new(k, -k, 0.0), from, Vec3::new(-1.0, 1.0, 0.0));
            contact(&ring, &rod, &format!("{k} {s}"))
        };
        for s in [83_042_966.0, 83_042_970.0, 83_042_974.0] {
            assert_eq!(told(s), Some(false), "{k} {s}");
        }
        assert_eq!(told(83_042_983.0), Some(false), "{k}");
    }
}

/// A thousand metres out a dip is told as at the origin: thinner than the resolution it is left out of a cut, named
/// and owed; the contact itself owes nothing and names nothing.
#[test]
fn a_dent_far_out_is_told_as_at_the_origin() {
    for (up, dents) in [(0.0, 0), (-5e-6, 2)] {
        let [ring, rod] = placed([1e6, 20.0, up], [-40.0, 40.0]);
        let tag = format!("up {up}");
        for (pair, want) in [([&ring, &rod], RING), ([&rod, &ring], ROD)] {
            let cut = made(pair, BooleanOp::Subtract, Proofs::Prove, want, &tag);
            assert_eq!(owes_side(&cut), dents > 0, "{tag}");
            assert_eq!(crate::x::removed_named(&cut), dents, "{tag}");
        }
    }
}

/// A rod of the tube's own radius, or a rounding off it, up a ring's hole of radius 1.5, `2e-6` and `2e-5` short of the
/// ring's inside, turned and not: the curves they cross in turn sharply where the two all but touch and nowhere else. Written that fine all
/// along they held spans within `1e-6`, or bent too tightly at them, a definite finding (PF12570).
/// The volumes are the common part's areas at each height, integrated.
#[test]
fn a_rod_a_hair_off_the_inside_of_a_ring_leaves_no_short_spans() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let turned = Vec3::new(0.8, 0.6, 0.0);
    let hair = 0.499_999_999_999_999_8;
    let (both, exact) = (&[Proofs::Prove, Proofs::Sample][..], &[Proofs::Prove][..]);
    for (r, small, gap, x, modes, want) in [
        (0.5, 0.5, 2e-6, turned, both, 1.618_205_157_715),
        (0.5, hair, 2e-6, Vec3::X, both, 1.618_205_157_715),
        (0.5, 0.5, 2e-5, Vec3::X, exact, 1.618_189_130_397),
        (1.0, 1.0, 2e-6, Vec3::X, exact, 11.346_503_053_052),
        (2.0, 2.0, 2e-6, Vec3::X, exact, 93.870_656_051_621),
    ] {
        let y = Vec3::Z.cross(x);
        let ring = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = Point3::ORIGIN + x * (1.5 - gap - r) - y * 25.0;
        let rod = Frame::new(rod, y, Vec3::Z).unwrap();
        let ring = torus(&ring, mm(1.5 + r), mm(small), &doc).unwrap().body;
        let rod = cylinder(&rod, mm(r), mm(50.0), &doc).unwrap().body;
        for &proofs in modes {
            let tag = format!("{r} {small} {gap:e} {x:?} {proofs:?}");
            made([&ring, &rod], BooleanOp::Intersect, proofs, want, &tag);
        }
    }
}
