// Written for solidcorex. Apache-2.0.
//! Row `PF7881`: a lone round on a straight edge beside a side face that is a curved net, wider than
//! that face. The far edge is kept by default and that round is not built beside a curved face:
//! refused by name, never the ball rolled past it. Asked by name, the ball rolls past.
//!
//! The body is a block 40 x 20 x 10, its section in y and z: the top at z = 10, the round's edge at
//! y = 0 there, the side from it down to the far edge at y = 0, z = 0, drawn out by a profile of z.
//! The truth uses no kernel code: a disc on the top pushed against that profile.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods // the quadrature is the test's own reference
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, RollWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{Net, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const PROOFS: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

struct Block {
    doc: Document,
    body: Brep,
    edge: EdgeId,
    /// The side's far edge, at y = 0, z = 0.
    far: EdgeId,
}

/// The block, its side bowed out by `out` half way down: `y = -4 out s (1 - s)`, `s = z / 10`.
fn bowed(out: f64) -> Block {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let q = Point2::new;
    let c = -4.0 / 3.0 * out;
    let segs = vec![
        Segment::cubic(
            q(0.0, 10.0),
            q(c, 20.0 / 3.0),
            q(c, 10.0 / 3.0),
            q(0.0, 0.0),
        ),
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 10.0)),
        Segment::line(q(20.0, 10.0), q(0.0, 10.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
    let body = extrude(&region, &frame, span, cx).unwrap().body;
    block(doc, body)
}

/// `body` with its edge from (0, 0, 10) along x and the one below it.
fn block(doc: Document, body: Brep) -> Block {
    let along = |z: f64| {
        let mid = Point3::new(20.0, 0.0, z);
        body.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - mid).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let (edge, far) = (along(10.0), along(0.0));
    Block {
        doc,
        body,
        edge,
        far,
    }
}

/// [`bowed`] with a pocket in its side, 4 deep from y = 0, x from 10 to 30, z from 3 to 7.
fn slotted(out: f64) -> Block {
    let b = bowed(out);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&b.doc, &settings, &mut scratch, &stop, &NoTrace);
    let q = [(-1.0, 3.0), (4.0, 3.0), (4.0, 7.0), (-1.0, 7.0)].map(|(y, z)| Point2::new(y, z));
    let segs = q
        .iter()
        .zip(q.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let region = Region::new(segs, vec![], b.doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(10.0), Length::from_mm(30.0));
    let tool = extrude(&region, &frame, span, cx).unwrap().body;
    let body = boolean(&b.body, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    block(b.doc, body)
}

/// How far the crease of [`creased`] draws the `k`-th of a cubic's 7 control points out, of 1 at
/// the crease: the points of the straight rise to it and fall from it.
fn tent(k: usize) -> f64 {
    let k = f64::from(u32::try_from(k).unwrap());
    1.0 - (k / 3.0 - 1.0).abs()
}

/// `c`, one cubic piece, in two that meet at its middle, that point drawn out by `by`.
fn folded<const D: usize>(c: &NurbsCurve<D>, by: [f64; D]) -> NurbsCurve<D> {
    let c = c.insert_knot(c.domain().mid(), 3).unwrap();
    assert_eq!(c.points().len(), 7);
    let points = c.points().iter().enumerate().map(|(k, q)| {
        let mut q = *q;
        for (x, d) in q.iter_mut().zip(by) {
            *x += tent(k) * d;
        }
        q
    });
    NurbsCurve::new(c.knot_vector().clone(), points.collect(), None).unwrap()
}

/// The block, its side one cubic net in two pieces that meet half way down
/// on a line along the edge, drawn out of the body there by `out`: a crease 22.6 degrees sharp for
/// `out` 1 or -1, 1.1 for 0.05. (The side is bowed out
/// by 1e-6 all the same, so that it is written as a cubic.)
fn creased(out: f64) -> Block {
    let p = bowed(1e-6);
    let by = Vec3::new(0.0, -out, 0.0);
    let (side, net) = p
        .body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), n.clone())),
            _ => None,
        })
        .expect("the bowed side is a net");
    let axis = if net.degree(ParamAxis::U) == 3 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let mid = net.knot_vector(axis).domain().mid();
    let cut = net.insert_knot(axis, mid, 3).unwrap();
    let old = cut.points();
    let points = old
        .rows()
        .enumerate()
        .flat_map(|(i, row)| {
            row.iter().enumerate().map(move |(j, q)| {
                let k = if axis == ParamAxis::U { i } else { j };
                [q[0], q[1] - tent(k) * out, q[2]]
            })
        })
        .collect();
    let points = Net::new(old.nrows(), old.ncols(), points).unwrap();
    let new = Surface::Nurbs(Arc::new(cut.with_points(points).unwrap()));
    let mut draft = p.body.edit();
    draft.face_mut(side).unwrap().surface = new;
    // the side's two curved edges, and their images on the end faces
    let mut bent = 0;
    for e in p.body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } = e.shape()
        else {
            continue;
        };
        bent += 1;
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(folded(c, [by.x, by.y, by.z]))),
            interval: *interval,
        };
    }
    assert_eq!(bent, 2, "the side's ends");
    for f in p.body.faces() {
        let Surface::Plane(on) = f.surface() else {
            continue;
        };
        let (x, y) = (Vec3::from(on.frame().x()), Vec3::from(on.frame().y()));
        for l in &mut draft.face_mut(f.id()).unwrap().loops {
            for u in &mut l.uses {
                if let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(c),
                    ..
                } = &mut u.geom
                {
                    let new = folded(c, [by.dot(x), by.dot(y)]);
                    *c = Arc::new(new);
                }
            }
        }
    }
    let body = draft.finish(&p.doc).unwrap().0;
    let body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    block(p.doc, body)
}

impl Block {
    /// The volume left by a round of `r`, the body checked whole. A crease in the side the block
    /// came with is its own, not the round's.
    fn rounded(&self, r: f64, proofs: Proofs, over: EdgeOverflow) -> Result<f64, InsertError> {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let cx = &mut Cx::new(&self.doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![self.edge],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            edge_overflow: over,
            ..BlendOptions::default()
        };
        let body = blend_with(&self.body, &[ask], &opts, cx)?.done.body;
        let check = scx_check::check(&body, cx, Scope::Full).unwrap();
        assert_eq!(check.class, Class::Solid, "{:?}", check.list);
        let said: Vec<String> = check.list.iter().map(|x| format!("{x:?}")).collect();
        let own = |x: &String| x.contains("flaw: Crease") || x.contains("test: Kink");
        assert!(said.iter().all(own), "{said:?}");
        let accuracy = RelAccuracy::new(1e-10).unwrap();
        let budget = &mut Budget::unlimited();
        let v = volume(&body, accuracy, &mut Scratch::new(), budget, &Stop::new()).unwrap();
        Ok(v.value)
    }
}

/// What a disc of `r` tangent to the top leaves of the block, pushed against the side `y = side(z)`
/// down to z = `low`: 0, the face alone, or lower, the side carried on past the far edge. Below
/// where the two touch the side stays as it is.
fn pushed(side: impl Fn(f64) -> f64, r: f64, low: f64) -> f64 {
    let n = 100_000;
    let cz = 10.0 - r;
    let half = |z: f64| (r * r - (z - cz).powi(2)).max(0.0).sqrt();
    let (c, touch) = (0..=n)
        .map(|k| low + (10.0 - low) * f64::from(k) / f64::from(n))
        .filter(|z| (z - cz).abs() <= r)
        .map(|z| (side(z) + half(z), z))
        .fold((f64::MIN, 0.0), |m, x| if x.0 > m.0 { x } else { m });
    let area: f64 = (0..n)
        .map(|k| 10.0 * (f64::from(k) + 0.5) / f64::from(n))
        .map(|z| {
            let arc = if z > touch { c - half(z) } else { f64::MIN };
            20.0 - side(z).max(arc)
        })
        .sum();
    40.0 * area * 10.0 / f64::from(n)
}

fn bow(out: f64) -> impl Fn(f64) -> f64 {
    move |z| -4.0 * out * (z / 10.0) * (1.0 - z / 10.0)
}

/// The lower half's plane carried on below the far edge.
fn crease(out: f64) -> impl Fn(f64) -> f64 {
    move |z| -out * (if z >= 5.0 { 10.0 - z } else { z }) / 5.0
}

/// The far edge is never passed unasked: the refusal names it, or the size that fits, smaller than
/// the one asked. The size named, where it is.
fn refused(b: &Block, r: f64, what: &str) -> Option<f64> {
    let mut fit = None;
    for proofs in PROOFS {
        let got = b.rounded(r, proofs, EdgeOverflow::KeepEdges);
        println!("{what} r {r} {proofs:?}: {got:?}");
        match got.expect_err(what) {
            InsertError::TooLarge { fits, .. } => {
                assert!(
                    0.0 < fits && fits < r,
                    "{what} r {r} {proofs:?}: fits {fits}"
                );
                fit = Some(fits);
            }
            InsertError::Unrolled {
                why: RollWhy::FarEdge { edge },
                ..
            } => assert_eq!(edge, b.far, "{what} r {r} {proofs:?}"),
            e => panic!("{what} r {r} {proofs:?}: {e:?}"),
        }
    }
    fit
}

/// A refusal that is an answer, not a stop or a spent budget.
fn an_answer(_: Proofs, e: &InsertError) -> bool {
    !matches!(e, InsertError::Exhausted(_) | InsertError::Stopped)
}

/// The traced region is not made.
fn traced_wall(_: Proofs, e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::Unrolled {
            why: RollWhy::TracedWall { .. },
            ..
        }
    )
}

/// `r` built as `truth` leaves it, or refused where `may_refuse` takes the refusal.
fn builds(
    b: &Block,
    r: f64,
    over: EdgeOverflow,
    truth: f64,
    may_refuse: fn(Proofs, &InsertError) -> bool,
    what: &str,
) {
    for proofs in PROOFS {
        let got = b.rounded(r, proofs, over);
        println!("{what} r {r} {over:?} {proofs:?}: {got:?} against {truth}");
        match got {
            Ok(v) => assert!(
                (v - truth).abs() < 2e-3,
                "{what} r {r} {over:?} {proofs:?}: {v} against {truth}"
            ),
            Err(e) => assert!(
                may_refuse(proofs, &e) && an_answer(proofs, &e),
                "{what} r {r} {over:?} {proofs:?}: {e:?}"
            ),
        }
    }
}

/// Bowed out by 0.05 and in by 0.3, a round of 12 is wider than the side: built rolled past both
/// ways before (6747.180549 and 6831.138122, the kept edge leaving 6835.492745).
#[test]
fn a_round_wider_than_a_bowed_side_does_not_pass_the_far_edge_unasked() {
    for out in [0.05, -0.3] {
        let b = bowed(out);
        if let Some(fits) = refused(&b, 12.0, &format!("bow {out}")) {
            let truth = pushed(bow(out), fits, 0.0);
            let what = format!("bow {out}, the size named");
            builds(
                &b,
                fits,
                EdgeOverflow::KeepEdges,
                truth,
                |_, _| false,
                &what,
            );
        }
        let past = pushed(bow(out), 12.0, -20.0);
        let what = format!("bow {out} past");
        // out by 0.05 the traced region is not always made (`TracedWall`)
        let may: fn(Proofs, &InsertError) -> bool =
            if out > 0.0 { traced_wall } else { |_, _| false };
        builds(&b, 12.0, EdgeOverflow::RollPast, past, may, &what);
    }
}

/// A round whose foot is on the bowed side is the same under both settings.
#[test]
fn a_round_that_fits_a_bowed_side_is_built_under_both_settings() {
    for out in [0.05, -0.3] {
        let b = bowed(out);
        for r in [4.0, 8.0] {
            let truth = pushed(bow(out), r, 0.0);
            for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                builds(&b, r, over, truth, |_, _| false, &format!("bow {out}"));
            }
        }
    }
}

/// The ball's foot is on the far edge at `r = 10 / (1 + s / sqrt(1 + s^2))`, `s` the bow's slope
/// there: a hair under it is built, a hair over it is past the edge.
#[test]
fn a_round_a_hair_wider_than_a_bowed_side_is_past_the_far_edge() {
    for out in [0.05, -0.3] {
        let (b, s) = (bowed(out), 0.4 * out);
        let limit = 10.0 / (1.0 + s / (1.0 + s * s).sqrt());
        let r = limit * (1.0 - 1e-4);
        let truth = pushed(bow(out), r, 0.0);
        let what = format!("bow {out} under {limit}");
        builds(&b, r, EdgeOverflow::KeepEdges, truth, |_, _| false, &what);
        refused(&b, limit * (1.0 + 1e-4), &format!("bow {out} over {limit}"));
    }
}

/// A pocket in the bowed side takes the ball's foot, 5 above the far edge: that edge is not passed,
/// and the side is what it is without the pocket.
#[test]
fn a_foot_in_a_pocket_of_a_bowed_side_is_not_past_the_far_edge() {
    let r = 5.0;
    for out in [0.05, -0.3] {
        let b = slotted(out);
        let n = 4000;
        let c = (0..=n)
            .map(|k| 10.0 * f64::from(k) / f64::from(n))
            .map(|z| bow(out)(z) + (r * r - (z - 5.0).powi(2)).max(0.0).sqrt())
            .fold(f64::MIN, f64::max);
        // the pocket takes what the round has left of it
        let pocket: f64 = (0..n)
            .map(|k| 3.0 + 4.0 * (f64::from(k) + 0.5) / f64::from(n))
            .map(|z| {
                let arc = c - (r * r - (z - 5.0).powi(2)).sqrt();
                let left = if z > 5.0 {
                    arc.max(bow(out)(z))
                } else {
                    bow(out)(z)
                };
                4.0 - left
            })
            .sum();
        let truth = pushed(bow(out), r, 0.0) - 20.0 * pocket * 4.0 / f64::from(n);
        // bowed in, the traced region is not proved made (`TracedWall`)
        let may: fn(Proofs, &InsertError) -> bool = if out < 0.0 {
            |proofs, e| proofs == Proofs::Prove && traced_wall(proofs, e)
        } else {
            |_, _| false
        };
        for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
            builds(&b, r, over, truth, may, &format!("bow {out} pocket"));
        }
        // and past it all the same where the ball is wider than the whole side
        refused(&b, 12.0, &format!("bow {out} pocket"));
    }
}

/// The side creased along its middle, out of the body by 1, 0.2 and 0.05 and into it by 0.2: past the
/// far edge refused, or by name rolled past on the lower half carried on.
#[test]
fn a_round_wider_than_a_creased_side_does_not_pass_the_far_edge_unasked() {
    for out in [1.0, 0.2, 0.05, -0.2] {
        let b = creased(out);
        let what = format!("crease {out}");
        for r in [11.0, 12.0] {
            refused(&b, r, &what);
            let past = pushed(crease(out), r, -30.0);
            builds(&b, r, EdgeOverflow::RollPast, past, an_answer, &what);
        }
    }
}

/// Widths whose foot comes before the crease and past it on the lower half: the ball the whole side
/// lets in, or refused. (Drawn out, widths just over 5 have a foot on the upper half while the ball
/// stands out past the lower one: [`a_round_short_of_a_crease_is_tangent_to_the_half_beside_the_edge`].)
#[test]
fn a_round_over_a_crease_is_the_ball_the_whole_side_lets_in() {
    for (out, widths) in [
        (1.0, &[2.0, 4.0, 4.9, 7.0, 8.0][..]),
        (0.2, &[2.0, 4.9, 5.5, 6.0, 8.0]),
        (-0.2, &[2.0, 4.5, 5.0, 5.5, 8.0]),
    ] {
        let b = creased(out);
        for &r in widths {
            let truth = pushed(crease(out), r, 0.0);
            for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                // the ball that rides the crease drawn in is not built
                let rides = out < 0.0 && (r - 5.0_f64).abs() < 0.1;
                let may: fn(Proofs, &InsertError) -> bool =
                    if rides { an_answer } else { |_, _| false };
                builds(&b, r, over, truth, may, &format!("crease {out}"));
            }
        }
    }
}

/// [`creased`] with its side as two flat faces that meet at the crease.
fn two_faced(out: f64) -> Block {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let q = [
        (0.0, 10.0),
        (-out, 5.0),
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
    ]
    .map(|(y, z)| Point2::new(y, z));
    let segs = q
        .iter()
        .zip(q.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
    let body = extrude(&region, &frame, span, cx).unwrap().body;
    block(doc, body)
}

/// A round whose foot is on the half beside the edge, short of the crease, is tangent to that half and
/// ends there, though its ball stands out past the lower half. With `w` the top's angle with the upper
/// half, 101.31 degrees, what is left is
/// `8200 - 40 r^2 (cot(w / 2) - (pi - w) / 2)`.
/// The same whether the side is one creased face or two (row `PF7920`).
#[test]
fn a_round_short_of_a_crease_is_tangent_to_the_half_beside_the_edge() {
    for (r, truth) in [(5.5, 8038.944742), (6.0, 8008.330932)] {
        for (b, what) in [(creased(1.0), "one face"), (two_faced(1.0), "two faces")] {
            for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                builds(&b, r, over, truth, |_, _| false, what);
            }
        }
    }
}
