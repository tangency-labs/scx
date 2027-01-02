// Written for solidcorex. Apache-2.0.
//! A plane cut that stops exactly where a cone's or a ball's rim reaches it (row PF8475): the
//! wall ends in two points that meet. Joined elsewhere, each is taken back to a vertex of its
//! own, recorded and warned; where the contact alone holds the two parts, it stays.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_testkit::bodies::made;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    made::block(&at(lo[0], lo[1], lo[2]), size, cx.doc)
        .unwrap()
        .body
}

/// The two holes about the upright line through `(22, 10)`: a cone of radius 1 at the plate's
/// bottom and 2 at its top, a ball of radius 3 at half its height.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Hole {
    Cone,
    Ball,
}

impl Hole {
    fn tool(self, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        match self {
            Self::Cone => {
                made::cone(&at(22., 10., -1.), [mm(0.8), mm(2.2)], mm(7.), cx.doc).map(|m| m.body)
            }
            Self::Ball => made::sphere(&at(22., 10., 2.5), mm(3.), cx.doc).map(|m| m.body),
        }
        .unwrap()
    }

    fn radius_squared(self, z: f64) -> f64 {
        match self {
            Self::Cone => (1. + 0.2 * z) * (1. + 0.2 * z),
            Self::Ball => 9. - (z - 2.5) * (z - 2.5),
        }
    }

    /// Its least radius in the plate, and at how many rims it is reached.
    fn rim(self) -> (f64, usize) {
        match self {
            Self::Cone => (1., 1),
            Self::Ball => (sqrt(2.75), 2),
        }
    }

    /// The hole's volume in the plate between the planes `u = a` and `u = b` off its axis: each
    /// level's strip of the disc in closed form, Simpson's rule over the height, taken in
    /// `z = 5 (3 w^2 - 2 w^3)` so the strip's ends at the rims are smooth.
    fn between(self, a: f64, b: f64) -> f64 {
        let strip = |r2: f64, u: f64| {
            let r = sqrt(r2);
            let u = u.clamp(-r, r);
            u * sqrt((r2 - u * u).max(0.)) + r2 * scx_num::fmath::asin((u / r).clamp(-1., 1.))
        };
        let n = 4000;
        let level = |i: i32| {
            let w = f64::from(i) / f64::from(n);
            let r2 = self.radius_squared(5. * w * w * (3. - 2. * w));
            (strip(r2, b) - strip(r2, a)) * 30. * w * (1. - w)
        };
        let sum: f64 = (0..=n)
            .map(|i| {
                level(i)
                    * if i == 0 || i == n {
                        1.
                    } else if i % 2 == 1 {
                        4.
                    } else {
                        2.
                    }
            })
            .sum();
        sum / (3. * f64::from(n))
    }
}

struct Cut {
    body: Brep,
    warned: usize,
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Cut {
    let done = boolean(a, b, op, cx).unwrap();
    let opened = |w: &&Warning| {
        matches!(
            w.kind,
            WarningKind::FeatureRemoved {
                how: Removal::Opened
            }
        )
    };
    Cut {
        warned: done.report.warnings.iter().filter(opened).count(),
        body: done.body,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The vertices the full check finds pinched; nothing else may be found or left undecided.
fn pinches(b: &Brep, what: &str, cx: &mut Cx<'_>) -> usize {
    pinches_beside(b, 0, what, cx)
}

/// [`pinches`] of a body with `necks` places where two loops of a wall stand nearer than the resolution, each of
/// which the check names as a doubt.
fn pinches_beside(b: &Brep, necks: usize, what: &str, cx: &mut Cx<'_>) -> usize {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        c.undecided.len() == necks
            && c.undecided
                .iter()
                .all(|u| matches!(u, Undecided::LoopContact { .. })),
        "{what}: {c:?}"
    );
    assert!(
        c.list
            .iter()
            .all(|f| matches!(f, Finding::VertexNotManifold { pieces: 2, .. })),
        "{what}: {c:?}"
    );
    c.list.len()
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn each(ask: impl Fn(Hole, Proofs, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for hole in [Hole::Cone, Hole::Ball] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            ask(hole, proofs, &mut cx);
        }
    }
}

/// The largest record of a vertex or an edge of `b`, in mm; zero for none.
fn widest(b: &Brep) -> f64 {
    let v = b.vertices().filter_map(|v| v.accuracy());
    let e = b.edges().filter_map(|e| e.accuracy());
    v.chain(e).map(|r| r.acc.length().mm()).fold(0., f64::max)
}

/// The wall stops at the rim, or anywhere within the coincidence of it on either side: past the rim it
/// meets it at two points up to 0.012 apart, short of it a film thinner than the resolution is left.
/// One answer over all of that: a proper solid of the closed form's volume, in every order of the cuts. The
/// ball's hole cut into the pocket is read as two crossings as soon as the wall is past its rim, and the contact
/// a little further short of it: there the two ends have their own vertices already, or are opened too.
#[test]
fn a_wall_ending_in_two_points_at_a_rim_is_opened_over_the_whole_resolution() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let stock = block([0., 0., 0.], [30., 20., 5.], cx);
        let tool = hole.tool(cx);
        // The cone's wall leans: `t` short of the rim it meets the plane `5 t` above it, so
        // the ends are one place only while that is under two zones.
        let short = match hole {
            Hole::Cone => -3.9e-6,
            Hole::Ball => -9.9e-6,
        };
        let bored = cut(&stock, &tool, BooleanOp::Subtract, cx).body;
        let over = [1.5e-5, 1.1e-5, 9.9e-6, 6e-6, 4e-6, 3e-6, 1e-6, 1e-9];
        let under = [-1e-9, -1e-6, -3e-6, short, -1.1e-5, -1.5e-5];
        for off in over.into_iter().chain([0.]).chain(under) {
            let one_place = (short..1e-5).contains(&off);
            let end = 22. - rim + off;
            let truth = 3000. - (end - 8.) * 30. - hole.between(off - rim, 4.);
            let pocket = block([8., 7., -1.], [end, 13., 6.], cx);
            let pocketed = cut(&stock, &pocket, BooleanOp::Subtract, cx).body;
            let around = block([-1., -1., -2.], [31., 21., 7.], cx);
            let around = cut(&around, &pocket, BooleanOp::Subtract, cx).body;
            for (name, a, b, op) in [
                ("hole first", &bored, &pocket, BooleanOp::Subtract),
                ("pocket first", &pocketed, &tool, BooleanOp::Subtract),
                ("intersected", &bored, &around, BooleanOp::Intersect),
                ("intersected, turned", &around, &bored, BooleanOp::Intersect),
            ] {
                let what = format!("{hole:?} {proofs:?} {off:e} {name}");
                let out = cut(a, b, op, cx);
                // The wall `t` short of the ball's rim has a round opening of radius
                // `sqrt(9 - (rim + t)^2)` about half the height, so `2.5` less that is left under and over it:
                // 7.30e-6 for 1.1e-5, 9.95e-6 for 1.5e-5. Thinner than the resolution, and still there.
                let necks = if hole == Hole::Ball && off < short && out.warned == 0 {
                    let left = 2.5 - sqrt(9. - (rim - off) * (rim - off));
                    assert!(left > 7.2e-6 && left < 1e-5, "{what}: {left:e}");
                    2
                } else {
                    0
                };
                assert_eq!(pinches_beside(&out.body, necks, &what, cx), 0, "{what}");
                scx_check::contract(&out.body, cx, scx_check::Contacts::Manifold).unwrap();
                assert_eq!(solids(&out.body), 1, "{what}");
                let own = hole == Hole::Ball && name == "pocket first" && off != 0.;
                let opened = if one_place { rims } else { 0 };
                assert!(
                    out.warned == opened || own && [0, rims].contains(&out.warned),
                    "{what}: {} opened",
                    out.warned
                );
                let opened = out.warned;
                let v = volume(&out.body);
                assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
                let removed: Vec<_> = out
                    .body
                    .removed()
                    .iter()
                    .filter(|r| r.how == Removal::Opened)
                    .collect();
                assert_eq!(removed.len(), opened, "{what}");
                // each end taken back by `s`, nowhere wider there than three zones; the
                // least bend is the ball's rim in the wall, a circle of 2.5
                let s = sqrt(2.5 * (2. * 1e-5 * (2.5 / rim).max(1.) + 1e-5));
                assert!(
                    removed.iter().all(|r| r.bound < 8. * s * 3e-10),
                    "{what}: {removed:?}"
                );
                // no vertex or edge says more than the two zones two ends of one place stand apart
                if opened > 0 {
                    assert!(widest(&out.body) < 2e-5, "{what}: {}", widest(&out.body));
                }
            }
        }
    });
}

#[test]
fn two_posts_held_by_the_contact_alone_keep_it() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let (near, far) = (22. - rim, 22.5);
        let truth = (far - near) * 50. - hole.between(-rim, 0.5);
        let tool = hole.tool(cx);
        let slab = block([near, 5., 0.], [far, 15., 5.], cx);
        // The far side is cut first, so the contact comes when nothing else joins the posts.
        let wide = block([10., 5., 0.], [far, 15., 5.], cx);
        let wide = cut(&wide, &tool, BooleanOp::Subtract, cx).body;
        let rest = block([9., 4., -1.], [near, 16., 6.], cx);
        for (name, a, b, op) in [
            ("hole last", &slab, &tool, BooleanOp::Subtract),
            ("plane last", &wide, &rest, BooleanOp::Subtract),
            ("intersected", &wide, &slab, BooleanOp::Intersect),
            ("intersected, turned", &slab, &wide, BooleanOp::Intersect),
        ] {
            let what = format!("{hole:?} {:?} {name}", proofs);
            let out = cut(a, b, op, cx);
            assert_eq!(pinches(&out.body, &what, cx), rims, "{what}");
            assert_eq!((out.warned, solids(&out.body)), (0, 2), "{what}");
            let v = volume(&out.body);
            assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
        }
    });
}

/// The posts as a hollow: two spaces that meet at a point inside material. Nothing there is thin
/// material, and nothing is taken away.
#[test]
fn two_hollows_that_meet_at_a_point_are_left() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let (near, far) = (22. - rim, 22.5);
        let slab = block([near, 5., 0.], [far, 15., 5.], cx);
        let tool = hole.tool(cx);
        let posts = cut(&slab, &tool, BooleanOp::Subtract, cx).body;
        let around = block([15., 0., -5.], [30., 20., 10.], cx);
        let what = format!("{hole:?} {:?} hollow", proofs);
        let out = cut(&around, &posts, BooleanOp::Subtract, cx);
        assert_eq!(pinches(&out.body, &what, cx), rims, "{what}");
        assert_eq!(out.warned, 0, "{what}");
        let truth = 4500. - (far - near) * 50. + hole.between(-rim, 0.5);
        let v = volume(&out.body);
        assert!((v - truth).abs() < 1e-6, "{what}: {v} for {truth}");
    });
}

/// The same bar inside a hollow box, grown from one of the hollow's walls or from two that face each other,
/// the hole cut last. From one, the far post is left standing free in the hollow, on a shell of its own: the
/// contact is its only link and stays. From two, both posts are the box's, on its inner shell: opened.
#[test]
fn a_bar_in_a_hollow_is_opened_where_both_its_posts_hold_to_the_box() {
    each(|hole, proofs, cx| {
        let (rim, rims) = hole.rim();
        let (near, far) = (22. - rim, 22.5);
        let bar = block([near, 5., 0.], [far, 15., 5.], cx);
        let tool = hole.tool(cx);
        for (wall, parts) in [(18., 2), (14., 1)] {
            let outer = block([0., 0., -15.], [40., 25., 20.], cx);
            let hollow = block([10., 6., -8.], [34., wall, 13.], cx);
            let hollow = cut(&hollow, &bar, BooleanOp::Subtract, cx).body;
            let boxed = cut(&outer, &hollow, BooleanOp::Subtract, cx).body;
            let what = format!("{hole:?} {proofs:?} {wall}");
            let out = cut(&boxed, &tool, BooleanOp::Subtract, cx);
            let (pinched, opened) = if parts == 2 { (rims, 0) } else { (0, rims) };
            assert_eq!(pinches(&out.body, &what, cx), pinched, "{what}");
            assert_eq!((out.warned, solids(&out.body)), (opened, parts), "{what}");
            let long = wall.min(15.) - 6.;
            let truth = 35000. - 24. * 21. * (wall - 6.) + (far - near) * 5. * long
                - hole.between(-rim, 0.5);
            let v = volume(&out.body);
            assert!((v - truth).abs() < 1e-5, "{what}: {v} for {truth}");
        }
    });
}
