// Written for solidcorex. Apache-2.0.
//! Row `PF12055`: the whole rim of a cylinder whose faces are nets is chamfered on the plane and the
//! cylinder the nets are proved to be. The solid is the exact cylinder's, at a small part of the work
//! the nets took, and the history is told of the body given.
//!
//! The volumes are by Pappus: a chamfer `a` back along the plane and `b` along the wall takes off, or
//! fills, a triangle of area `a b / 2` whose middle is `a / 3` from the rim, turned about the axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::Scope;
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Proofs, Reads, Recorded};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// The rod's radius and height.
const R: f64 = 12.0;
const H: f64 = 9.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A cylinder about z from `low`, its seam at `seam` degrees.
fn rod(x: f64, low: f64, [r, h]: [f64; 2], seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let f = Frame::new(Point3::new(x, 0.0, low), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    with(Settings::new(), |cx| {
        scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body
    })
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with(Settings::new(), |cx| boolean(a, b, op, cx).unwrap().body)
}

/// `body` with every face written as the net it is.
fn twin(body: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(body, &[]).unwrap().body
}

/// The edges on the circle of radius [`R`] at the height `z`.
fn rim(body: &Brep, z: f64) -> Vec<EdgeId> {
    let on = |c: &scx_curve::Circle| {
        (c.radius().mm() - R).abs() < 1e-9 && (c.frame().origin().z - z).abs() < 1e-9
    };
    let edges = body
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. } if on(c)));
    edges.map(scx_brep::Edge::id).collect()
}

fn chamfer(edges: Vec<EdgeId>, size: Chamfer) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(size),
        section: Section::Chord,
    }
}

fn equal(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    chamfer(edges, Chamfer::Equal(mm(d)))
}

fn blended(body: &Brep, asks: &[BlendAsk], settings: Settings) -> Result<Blended, InsertError> {
    with(settings, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The ring a chamfer `a` along the plane and `b` along the wall takes, the plane on the side of the
/// axis or, `out`, away from it.
fn ring(a: f64, b: f64, out: bool) -> f64 {
    PI * a * b * if out { R + a / 3.0 } else { R - a / 3.0 }
}

/// How many planes, cylinders, cones and nets `body` has.
fn kinds(body: &Brep) -> [usize; 4] {
    let mut n = [0; 4];
    for f in body.faces() {
        n[match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Cone(_) => 2,
            _ => 3,
        }] += 1;
    }
    n
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn near(name: &str, got: f64, want: f64) {
    assert!((got - want).abs() < 1e-9 * want, "{name}: {got} for {want}");
}

/// The solid is whole and `want` in volume.
fn proper(name: &str, body: &Brep, want: f64) {
    let check = with(Settings::new(), |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(check.list.is_empty(), "{name}: {:?}", check.list);
    near(name, vol(body), want);
}

/// `body`, exact, and its twin give one solid for `asks`, with one history, the twin's rim on a plane, a
/// cylinder and a cone; and what the twin's was.
fn as_the_exact(name: &str, body: &Brep, asks: &[BlendAsk], want: f64) -> Blended {
    let nets = twin(body);
    let mut last = None;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let name = format!("{name}, {proofs:?}");
        let run = |b: &Brep| {
            blended(b, asks, Settings::new().with_proofs(proofs))
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
        };
        let (exact, of_nets) = (run(body), run(&nets));
        let out = &of_nets.done.body;
        proper(&name, out, want);
        assert_eq!(counts(out), counts(&exact.done.body), "{name}");
        // the bands' supports are the forms read of the nets, off the exact ones by rounding
        let made = |b: &Blended| -> Vec<_> {
            (b.made.iter())
                .map(|m| (m.face(), m.edge(), m.chain(), m.ask()))
                .collect()
        };
        assert_eq!(made(&of_nets), made(&exact), "{name}");
        let (a, b) = (&of_nets.done.changes, &exact.done.changes);
        assert_eq!(a.faces.created, b.faces.created, "{name}");
        assert_eq!(a.edges.created, b.edges.created, "{name}");
        assert_eq!(a.vertices.created, b.vertices.created, "{name}");
        assert_eq!(a.edges.removed, b.edges.removed, "{name}");
        assert_eq!(
            of_nets.done.report.warnings, exact.done.report.warnings,
            "{name}"
        );
        last = Some(of_nets);
    }
    last.unwrap()
}

#[test]
fn a_rim_of_nets_is_the_rods_wherever_its_seam_stands() {
    let whole = PI * R * R * H;
    for seam in [0.0, 0.6131_f64.to_degrees(), 90.0, 180.0] {
        let b = rod(0.0, 0.0, [R, H], seam);
        let top = rim(&b, H);
        let name = format!("seam at {seam}");
        let out = as_the_exact(
            &name,
            &b,
            &[equal(top.clone(), 2.5)],
            whole - ring(2.5, 2.5, false),
        );
        // the bottom is not the chamfer's: it stays the net it was
        assert_eq!(kinds(&out.done.body), [1, 1, 1, 1], "{name}");
        let wall = wall_at(&b);
        let two = Chamfer::Distances {
            first: mm(3.0),
            second: mm(1.5),
            along: wall,
        };
        as_the_exact(
            &name,
            &b,
            &[chamfer(top, two)],
            whole - ring(1.5, 3.0, false),
        );
    }
}

/// The face on the cylinder of radius [`R`].
fn wall_at(b: &Brep) -> FaceId {
    let on = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9);
    b.faces().find(|f| on(f.surface())).unwrap().id()
}

/// Two rims of one wall in one request: the wall is put on its cylinder once.
#[test]
fn both_rims_of_a_rod_of_nets_share_the_wall() {
    let b = rod(0.0, 0.0, [R, H], 40.0);
    let asks = [equal(rim(&b, H), 2.0), equal(rim(&b, 0.0), 3.0)];
    let want = PI * R * R * H - ring(2.0, 2.0, false) - ring(3.0, 3.0, false);
    let out = as_the_exact("both rims", &b, &asks, want);
    assert_eq!(kinds(&out.done.body), [2, 1, 2, 0]);
}

/// The rim in three pieces, each picked; and the rim of a plate's hole, of a boss's foot, and of a tube
/// with a second opening beside the chamfer.
#[test]
fn a_split_rim_a_hole_a_foot_and_a_second_opening() {
    let mut b = rod(0.0, 0.0, [R, H], 0.0);
    for t in [0.3, 0.6] {
        let e = rim(&b, H).remove(0);
        let Some(EdgeShape::Curve { interval, .. }) = b.edge(e).map(|e| e.shape().clone()) else {
            panic!("no curve");
        };
        let mut d = b.edit();
        d.split_edge(e, interval.min() + t * interval.length())
            .unwrap();
        b = d.finish(&Document::default()).unwrap().0;
    }
    let top = rim(&b, H);
    assert_eq!(top.len(), 3);
    let whole = PI * R * R * H;
    as_the_exact(
        "split",
        &b,
        &[equal(top, 2.5)],
        whole - ring(2.5, 2.5, false),
    );

    let plate = rod(0.0, 0.0, [30.0, H], 0.0);
    let bored = joined(
        &plate,
        &rod(0.0, -1.0, [R, 11.0], 70.0),
        BooleanOp::Subtract,
    );
    let want = PI * (900.0 - R * R) * H - ring(2.5, 2.5, true);
    as_the_exact("hole", &bored, &[equal(rim(&bored, H), 2.5)], want);

    let boss = joined(&plate, &rod(0.0, H, [R, 8.0], 70.0), BooleanOp::Union);
    let want = PI * (900.0 * H + R * R * 8.0) + ring(2.5, 2.5, true);
    as_the_exact("foot", &boss, &[equal(rim(&boss, H), 2.5)], want);

    let tube = joined(
        &rod(0.0, 0.0, [R, H], 0.0),
        &rod(2.0, -1.0, [4.0, 11.0], 10.0),
        BooleanOp::Subtract,
    );
    let want = whole - PI * 16.0 * H - ring(2.5, 2.5, false);
    as_the_exact("tube", &tube, &[equal(rim(&tube, H), 2.5)], want);
}

/// `body` with its plane at the height `z` cut in two along x.
fn halved(body: &Brep, z: f64) -> Brep {
    let on = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
    };
    let face = body.faces().find(on).unwrap().id();
    let cut = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let cut = Surface::Plane(Plane::new(cut));
    with(Settings::new(), |cx| {
        split_faces(body, &[face], &[Tool::Surface(&cut)], cx)
            .unwrap()
            .body
    })
}

/// The nets of `body`, a face of it in halves, give the solid of volume `want` for a chamfer `d` round the
/// rim at `z`, on a cone; and both halves stay, as they do with promotion off (exact halves lie on one
/// plane, and the blend makes them one face).
fn halves_on_forms(name: &str, body: &Brep, z: f64, d: f64, want: f64) {
    let nets = twin(body);
    let ask = [equal(rim(&nets, z), d)];
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let as_nets = blended(&nets, &ask, off).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let name = format!("{name}, {d}, {proofs:?}");
        let made = blended(&nets, &ask, Settings::new().with_proofs(proofs)).unwrap();
        let out = &made.done.body;
        proper(&name, out, want);
        assert!(kinds(out)[2] > 0, "{name}: no cone");
        assert_eq!(counts(out), counts(&as_nets.done.body), "{name}");
        let (a, b) = (&made.done.changes, &as_nets.done.changes);
        assert_eq!(a.faces.created, b.faces.created, "{name}");
        assert_eq!(a.edges.created, b.edges.created, "{name}");
        assert_eq!(a.edges.removed, b.edges.removed, "{name}");
    }
}

/// A ring in two halves, one with another hole. Each half lies on its own side of a rim: round the inner
/// one a chamfer longer than that rim's radius has room, as neither half reaches its middle; round the
/// outer one, and a disc's in two halves, the middle counts. A size that reaches the other hole is left
/// to the nets.
#[test]
fn a_ring_in_halves_is_told_by_each_half() {
    let (wide, h) = (40.0, 20.0);
    let off = |r: f64, y: f64| {
        let f = Frame::new(Point3::new(0.0, y, -1.0), Vec3::Z, Vec3::X).unwrap();
        with(Settings::new(), |cx| {
            scx_make::cylinder(&f, mm(r), mm(h + 2.0), cx).unwrap().body
        })
    };
    let less = |a: &Brep, b: &Brep| joined(a, b, BooleanOp::Subtract);

    let plate = less(&rod(0.0, 0.0, [wide, h], 0.0), &off(R, 0.0));
    let inner = halved(&less(&plate, &off(3.0, 32.0)), h);
    let whole = PI * h * (wide * wide - R * R - 9.0);
    for d in [2.5, 13.0] {
        halves_on_forms("inner rim", &inner, h, d, whole - ring(d, d, true));
    }

    let ring_of = less(&rod(0.0, 0.0, [R, h], 0.0), &off(3.0, 0.0));
    let outer = halved(&less(&ring_of, &off(1.5, 7.0)), h);
    let whole = PI * h * (R * R - 9.0 - 2.25);
    halves_on_forms("outer rim", &outer, h, 2.5, whole - ring(2.5, 2.5, false));

    // the hole starts 3.5 from the outer rim: at that and past it no form is taken
    let nets = twin(&outer);
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let ask = |d| [equal(rim(&nets, h), d)];
    // which refusal is not this row's: other readings of the nets come after it
    let what = |s: Settings| {
        blended(&nets, &ask(3.5), s).map_or_else(
            |_| "refused".to_owned(),
            |m| format!("{:?} {:?}", counts(&m.done.body), kinds(&m.done.body)),
        )
    };
    assert_eq!(what(Settings::new()), what(off), "outer rim, 3.5");
    // into the hole, the halves read as planes keep the line between them (#4597): what the cone takes, less
    // its part over the hole, ring by ring about the axis
    let n = 100_000;
    let step = 0.5 / f64::from(n);
    let over: f64 = (0..n)
        .map(|k| {
            let r = 8.0 + step * (f64::from(k) + 0.5);
            let half = fmath::acos((r * r + 49.0 - 2.25) / (14.0 * r));
            (r - 8.0) * 2.0 * half * r * step
        })
        .sum();
    let out = blended(&nets, &ask(4.0), Settings::new()).unwrap();
    let want = whole - ring(4.0, 4.0, false) + over;
    proper("outer rim, 4", &out.done.body, want);

    let disc = halved(&rod(0.0, 0.0, [R, h], 0.0), h);
    let whole = PI * R * R * h;
    halves_on_forms("disc", &disc, h, 2.5, whole - ring(2.5, 2.5, false));
}

/// Sizes at the end of the wall and at the strip the resolution keeps before it: whether the
/// chamfer is made, and as what, is what the nets say, as with promotion off.
#[test]
fn near_the_end_of_the_wall_the_nets_decide() {
    let b = twin(&rod(0.0, 0.0, [R, 4.0], 0.0));
    let off = Settings::new().with_geometry_promotion_disabled(true);
    for short in [1.1e-5, 0.0] {
        let ask = [equal(rim(&b, 4.0), 4.0 - short)];
        let what = |s: Settings| match blended(&b, &ask, s) {
            Ok(m) => format!("{:?} {:?}", counts(&m.done.body), kinds(&m.done.body)),
            Err(e) => format!("{e:?}"),
        };
        assert_eq!(what(Settings::new()), what(off), "{short} short of the end");
    }
    // clear of it the forms are taken
    let made = blended(&b, &[equal(rim(&b, 4.0), 3.99)], Settings::new()).unwrap();
    assert_eq!(kinds(&made.done.body), [1, 1, 1, 1]);
}

/// The twin of a rod with one pole of its wall, opposite the seam, moved `by` outward half way up: a
/// bulge three quarters as high. The rims and the seam lie on the net as they did, so only the wall
/// far from every edge shows it.
fn bulged(by: f64) -> Brep {
    let b = twin(&rod(0.0, 0.0, [R, H], 0.0));
    let wall = wall_at(&rod(0.0, 0.0, [R, H], 0.0));
    let Surface::Nurbs(n) = b.face(wall).unwrap().surface().clone() else {
        panic!("no net");
    };
    let (p, w) = (n.points(), n.weights().unwrap());
    let (mut poles, mut weights, mut moved) = (Vec::new(), Vec::new(), 0);
    let count = p.rows().len();
    for (i, row) in p.rows().enumerate() {
        let [a, z] = [row[0], row[1]];
        assert_eq!(row.len(), 2);
        let out = if (a[0] + R).abs() < 1e-9 && a[1].abs() < 1e-9 {
            moved += 1;
            by
        } else {
            0.0
        };
        for (k, out) in [0.0, out, out, 0.0].into_iter().enumerate() {
            let t = k as f64 / 3.0;
            poles.push([
                a[0] - out,
                a[1] + t * (z[1] - a[1]),
                a[2] + t * (z[2] - a[2]),
            ]);
            weights.push(*w.get(i, 0).unwrap());
        }
    }
    assert_eq!(moved, 1);
    let v = n.knots(ParamAxis::V);
    let (lo, hi) = (v[0], v[v.len() - 1]);
    let net = NurbsSurface::new(
        KnotVector::new(n.degree(ParamAxis::U), n.knots(ParamAxis::U).to_vec()).unwrap(),
        KnotVector::new(3, vec![lo, lo, lo, lo, hi, hi, hi, hi]).unwrap(),
        Net::new(count, 4, poles).unwrap(),
        Some(Net::new(count, 4, weights).unwrap()),
    )
    .unwrap();
    let mut d = b.edit();
    d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A wall that is the cylinder at every edge of it and none between them is asked whole: a bulge of a
/// tenth of the approximation limit is the cylinder, one of twenty times it stays the net it is.
#[test]
fn a_wall_that_bulges_far_below_the_rim_keeps_its_net() {
    for (by, walls) in [(5e-7, 1), (1e-4, 0)] {
        let b = bulged(by);
        let made = blended(&b, &[equal(rim(&b, H), 2.5)], Settings::new()).unwrap();
        assert_eq!(kinds(&made.done.body)[1], walls, "bulge {by}");
        // what the bulge holds is lost at most, and the band of the net is fitted to the march
        let (got, want) = (vol(&made.done.body), vol(&b) - ring(2.5, 2.5, false));
        assert!(
            (got - want).abs() < 2.0 * PI * R * H * by + 1e-3,
            "bulge {by}: {got} for {want}"
        );
    }
}

/// `body` with the edge `e` recording `acc` mm on `basis`.
fn recorded(body: &Brep, e: EdgeId, acc: f64, basis: Basis) -> Brep {
    let mut d = body.edit();
    d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(acc)).unwrap(),
        basis,
    }));
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// What an edge far from the pick records decides too, here the wall's other rim: a length it was
/// measured at keeps the wall on its net; one a turn left of a proof is stated again for the
/// cylinder, and the raise is said.
#[test]
fn a_record_at_the_other_end_of_the_wall_counts() {
    let b = twin(&rod(0.0, 0.0, [R, H], 0.0));
    let foot = rim(&b, 0.0)[0];
    let ask = |b: &Brep| [equal(rim(b, H), 2.5)];
    let measured = recorded(&b, foot, 1e-6, Basis::Measured);
    let made = blended(&measured, &ask(&measured), Settings::new()).unwrap();
    assert_eq!(kinds(&made.done.body)[1], 0);
    let kept = made.done.body.edge(foot).unwrap().accuracy().copied();
    assert_eq!(kept.unwrap().acc, Accuracy::new(mm(1e-6)).unwrap());

    let left = Basis::Unproven(Cert {
        claim: Claim::CurveToIntersection,
        bound: mm(1e-6),
        method: Method::Interval,
        reads: Reads::NONE,
    });
    let turned = recorded(&b, foot, 1e-6, left);
    let made = blended(&turned, &ask(&turned), Settings::new()).unwrap();
    assert_eq!(kinds(&made.done.body), [1, 1, 1, 1]);
    let now = made
        .done
        .body
        .edge(foot)
        .unwrap()
        .accuracy()
        .copied()
        .unwrap();
    assert!(matches!(now.basis, Basis::Unproven(c) if c.claim == Claim::CurveOnSurfaces));
    let raised = &made.done.report.raised;
    assert!(
        raised
            .iter()
            .all(|r| r.entity == Entity::Edge(foot) && r.before < r.after)
    );
}

/// Every unit is on the caller's budget and every stop is heard, the reading of the nets included; and
/// what is asked of nets costs no more than some of what the nets took.
#[test]
fn the_reading_is_paid_for_and_stopped() {
    let b = twin(&rod(0.0, 0.0, [R, H], 0.0));
    let ask = [equal(rim(&b, H), 2.5)];
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let nets = blended(&b, &ask, off).unwrap().done.report.work;
    let work = blended(&b, &ask, Settings::new()).unwrap().done.report.work;
    assert!(2 * work < nets, "{work} units for {nets}");
    for grant in (0..40).map(|n| work * n / 40).chain([work - 1]) {
        // the plan of the edge names its own end
        let got = blended(&b, &ask, Settings::new().with_budget(grant)).err();
        assert_eq!(
            got.as_ref().map(InsertError::kind),
            Some(ErrorKind::Exhausted),
            "{grant} of {work}: {got:?}"
        );
    }
    let (doc, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(&b, &ask, &BlendOptions::default(), &mut cx);
    assert!(matches!(got, Err(InsertError::Stopped)), "{:?}", got.err());
}

#[test]
fn with_promotion_off_the_nets_stay() {
    let b = twin(&rod(0.0, 0.0, [R, H], 0.0));
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let made = blended(&b, &[equal(rim(&b, H), 2.5)], off).unwrap();
    assert_eq!(kinds(&made.done.body), [0, 0, 0, 4]);
    // the band is a net fitted to the march, within the approximation limit of the cone
    let (got, want) = (vol(&made.done.body), PI * R * R * H - ring(2.5, 2.5, false));
    assert!((got - want).abs() < 1e-3, "{got} for {want}");
}
