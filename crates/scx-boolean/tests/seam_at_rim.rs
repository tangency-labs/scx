// Written for solidcorex. Apache-2.0.
//! A ball less one flat whose rim comes near the ball's seam and turns back there (PF8530). The
//! ball is smooth across its seam, so between the seam and the rim lies a piece of the ball as
//! wide as the rim runs past the seam: where that is over the resolution the seam crosses the
//! rim twice, or not at all where the rim stops short, though the seam comes no farther than the
//! resolution from the flat's plane. The same of a ring and its two seams (PF8672).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere, torus};

/// The ball's radius, and how far from its centre the flat is.
const R: f64 = 11.0;
const FLAT: f64 = 9.5;

/// The ball about `o`, its seam at `+x`; as a net where `net`.
fn ball(o: Point3, net: bool) -> Brep {
    let doc = Document::default();
    let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, Length::from_mm(R), &doc).unwrap().body;
    if !net {
        return ball;
    }
    netted(&ball)
}

/// `body`, of one face, with that face as a net.
fn netted(body: &Brep) -> Brep {
    let doc = Document::default();
    let f = body.faces().next().unwrap();
    let whole = Extent2d::from_corners(Point2::ORIGIN, Point2::new(1.0, 1.0)).unwrap();
    let image = f.surface().to_nurbs(&whole).unwrap();
    let f = f.id();
    let mut d = body.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// What lies past the plane square to `n`, `far` from `o`, as far as any body here reaches.
fn beyond(o: Point3, n: Vec3, far: f64) -> Brep {
    let mm = Length::from_mm;
    let x = *n.cross(Vec3::Y).normalized().unwrap();
    let corner = o + n * far - x * 20.0 - n.cross(x) * 20.0;
    let at = Frame::new(corner, n, x).unwrap();
    block(&at, [mm(40.0), mm(40.0), mm(20.0)], &Document::default())
        .unwrap()
        .body
}

/// `a` and `b` in one operation, held to the contract and the Full check, and the volume; a refusal
/// as it is.
fn built(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    (proofs, promotes): (Proofs, bool),
    of: &str,
) -> Result<(Brep, f64), BooleanError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{of}: contract {e:?}"));
    let full = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{of}: {:?}", full.list);
    // two faces that meet beside a third in a union turned off the axes: the check's own
    // intersector is left undecided there, as it is where the seam is well clear
    let open = |u: &scx_check::Undecided| matches!(u, scx_check::Undecided::SsiRefused { .. });
    let known = op == BooleanOp::Union && full.undecided.iter().all(open);
    assert!(
        known || full.undecided.is_empty(),
        "{of}: {:?}",
        full.undecided
    );
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let volume = scx_mass::volume(
        &done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    Ok((done.body, volume.unwrap().value))
}

/// `ball` less what lies past the plane square to `n`, [`FLAT`] from its centre `o`: its volume
/// and how many edges it has ([`built`]).
fn cut(
    ball: &Brep,
    o: Point3,
    n: Vec3,
    how: (Proofs, bool),
    of: &str,
) -> Result<(f64, usize), BooleanError> {
    let tool = beyond(o, n, FLAT);
    let (body, volume) = built(ball, &tool, BooleanOp::Subtract, how, of)?;
    assert_eq!(body.faces().count(), 2, "{of}");
    Ok((volume, body.edges().count()))
}

/// `k` is how far the rim runs past the seam, in half resolutions; below 0 it stops short of it.
/// From 2 on to 3.97 the seam dips through the flat's plane by less than the resolution, and the
/// one vertex made there stood farther than the resolution from the rim: the cut was refused.
#[test]
fn a_flat_whose_rim_passes_the_seam_a_little_cuts_it_twice_or_not_at_all() {
    // the angle at the centre from the flat's axis to its rim
    let half = (FLAT / R).acos();
    let depth = R - FLAT;
    let want = 4.0 / 3.0 * PI * R * R * R - PI * depth * depth * (3.0 * R - depth) / 3.0;
    let all = [
        -10.0, -3.0, -2.1, -2.0, 0.0, 2.0, 2.1, 3.0, 3.9, 4.0, 10.0_f64,
    ];
    let few = [-3.0, 0.0, 2.5];
    for (o, net, ks, tilts) in [
        (Point3::ORIGIN, false, &all[..], &[0.0, 0.6][..]),
        (Point3::new(300.0, -200.0, 100.0), false, &few, &[0.6]),
        (Point3::ORIGIN, true, &few, &[0.0]),
    ] {
        let whole = ball(o, net);
        for &k in ks {
            let (sn, cs) = (half - k * 1e-5 / (2.0 * R)).sin_cos();
            for side in [1.0, -1.0] {
                // turned about y, the place is higher up the seam
                for tilt in tilts {
                    let (st, ct) = f64::sin_cos(*tilt);
                    let n = Vec3::new(cs * ct, side * sn, cs * st);
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let of = format!("{o:?} net {net} k {k} side {side} {tilt} {proofs:?}");
                        let (volume, edges) = cut(&whole, o, n, (proofs, true), &of)
                            .unwrap_or_else(|e| panic!("{of}: {e:?}"));
                        assert!((volume - want).abs() <= 1e-8, "{of}: {volume} not {want}");
                        // The seam's parts, the rim's, and a point at each pole.
                        let parts = if k > 2.0 {
                            6
                        } else if k < -2.0 {
                            4
                        } else {
                            5
                        };
                        assert_eq!(edges, parts, "{of}");
                    }
                }
            }
        }
    }
}

/// With geometry promotion off (PF6194) a net is not asked as the ball it is: the general
/// intersector's one touch stands, and the cut is right or refused by name. An analytic ball is no
/// promotion and is cut as ever.
#[test]
fn a_net_ball_is_not_read_as_a_ball_where_nothing_is_promoted() {
    let o = Point3::ORIGIN;
    let depth = R - FLAT;
    let want = 4.0 / 3.0 * PI * R * R * R - PI * depth * depth * (3.0 * R - depth) / 3.0;
    for k in [-3.0, 0.0, 2.5] {
        let (sn, cs) = ((FLAT / R).acos() - k * 1e-5 / (2.0 * R)).sin_cos();
        let n = Vec3::new(cs, sn, 0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for net in [false, true] {
                let of = format!("net {net} k {k} {proofs:?}");
                match cut(&ball(o, net), o, n, (proofs, false), &of) {
                    Ok((volume, edges)) => {
                        assert!((volume - want).abs() <= 1e-8, "{of}: {volume}");
                        // short of the seam the touch is the general intersector's
                        let short = if net { 5 } else { 4 };
                        let parts = [short, 5, 6][usize::from(k >= 0.0) + usize::from(k > 2.0)];
                        assert!(k > 2.0 && net || edges == parts, "{of}: {edges}");
                    }
                    Err(BooleanError::Unsupported(_)) if net && k > 2.0 => {}
                    Err(e) => panic!("{of}: {e:?}"),
                }
            }
        }
    }
}

/// The ring's two radii.
const RING: (f64, f64) = (8.0, 3.0);

/// What of the ring lies past a plane `far` from its centre, whose normal leans `sin` out of the
/// plane square to the ring's axis: the arcs it cuts of the circles round the axis, summed over the tube.
fn past_plane(far: f64, sin: f64) -> f64 {
    let ((major, minor), cos, n) = (RING, (1.0 - sin * sin).sqrt(), 400_u32);
    let mut sum = 0.0;
    for i in 0..n {
        let rho = minor * (f64::from(i) + 0.5) / f64::from(n);
        for j in 0..n {
            let (s, c) = (2.0 * PI * (f64::from(j) + 0.5) / f64::from(n)).sin_cos();
            let (out, up) = (major + rho * c, rho * s);
            sum += rho * out * 2.0 * ((far - up * sin) / (out * cos)).clamp(-1.0, 1.0).acos();
        }
    }
    sum * (minor / f64::from(n)) * (2.0 * PI / f64::from(n))
}

/// A plane whose section of the ring in `f` passes a seam by `past` at its farthest, below 0 where it
/// stops short: the seam round the axis (`round`) or the one round the tube, at the place `at`
/// along it, the plane along the seam there and leaning `lean` from the ring's normal, less than a
/// right angle. Its normal, and how far it is from the ring's centre.
fn beside_seam(f: &Frame, round: bool, at: f64, lean: f64, past: f64) -> (Vec3, f64) {
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let off = -past * lean.signum();
    let (u, v) = if round {
        (at, off / RING.1)
    } else {
        (off / (RING.0 + RING.1 * at.cos()), at)
    };
    let (out, on) = (x * u.cos() + y * u.sin(), y * u.cos() - x * u.sin());
    let (normal, up) = (out * v.cos() + z * v.sin(), z * v.cos() - out * v.sin());
    let n = normal * lean.cos() + if round { up } else { on } * lean.sin();
    let far = out * (RING.0 + RING.1 * v.cos()) + z * (RING.1 * v.sin());
    (n, far.dot(n))
}

/// A ring's seams, the one round its tube and the one round its axis, as a ball's (PF8672): a flat
/// whose section of the ring passes the seam by `k` half resolutions at most, all three operations.
/// At the place 0 the two seams meet in a vertex, which stands as near the flat as the seam does
/// and is no more on it. A ring 8/3 with a flat 9.5 from its axis was refused from 2 on.
#[test]
fn a_flat_whose_section_passes_a_ring_s_seam_a_little_cuts_it_twice_or_not_at_all() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let lean = (FLAT / R).acos();
    let home = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let away = Point3::new(300.0, -200.0, 100.0);
    let away = Frame::new(away, Vec3::new(0.3, -0.5, 0.8), Vec3::X).unwrap();
    let all = [-3.0, -2.05, 0.0, 2.05, 3.0_f64];
    let few = [-2.5, 2.05];
    // a hair past the resolution, by less than the section's curve is known to
    let tie = [2.000_001];
    // with how many edges the ring less the flat has where the section stops short of the seam and
    // where it passes: the seams' parts and the rim's
    for (f, round, at, lean, ks, parts) in [
        (home, false, 0.0, lean, &all[..], [5, 6]),
        (home, false, 0.0, -lean, &few, [5, 6]),
        (home, false, 0.7, lean, &few, [5, 7]),
        (home, false, 0.0, lean, &tie, [5, 6]),
        (home, false, 0.7, lean, &tie, [5, 7]),
        (home, true, 0.0, -lean, &few, [5, 6]),
        (home, true, 0.9, -lean, &few, [3, 5]),
        (away, false, 0.0, lean, &few, [5, 6]),
        (away, true, 0.9, -lean, &few, [3, 5]),
    ] {
        let ring = torus(&f, mm(RING.0), mm(RING.1), &doc).unwrap().body;
        let whole = 2.0 * PI * PI * RING.0 * RING.1 * RING.1;
        for &k in ks {
            let (n, far) = beside_seam(&f, round, at, lean, k * 5e-6);
            let sin = n.dot(f.z().as_vec());
            let past = past_plane(far, sin);
            let tool = beyond(f.origin(), n, far);
            let size = 40.0_f64.powi(2) * 20.0;
            // each place under both modes would take minutes
            let modes: &[Proofs] = if ks == all {
                &[Proofs::Prove, Proofs::Sample]
            } else {
                &[Proofs::Prove]
            };
            for &proofs in modes {
                for (op, want) in [
                    (BooleanOp::Subtract, whole - past),
                    (BooleanOp::Intersect, past),
                    (BooleanOp::Union, whole + size - past),
                ] {
                    let of = format!("round {round} at {at} lean {lean} k {k} {op:?} {proofs:?}");
                    let (body, volume) = built(&ring, &tool, op, (proofs, true), &of)
                        .unwrap_or_else(|e| panic!("{of}: {e:?}"));
                    assert!((volume - want).abs() <= 1e-3, "{of}: {volume} not {want}");
                    if op == BooleanOp::Subtract {
                        // a touch at the vertex leaves the seams as they are
                        let edges = if k == 0.0 {
                            4
                        } else {
                            parts[usize::from(k > 0.0)]
                        };
                        assert_eq!(body.edges().count(), edges, "{of}");
                    }
                }
            }
        }
    }
}

/// The same ring as a net: the vertex its two seams meet in is held apart from the flat as well.
#[test]
fn a_net_ring_s_seam_and_its_corner_are_read_as_the_ring_s() {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&f, mm(RING.0), mm(RING.1), &Document::default());
    let ring = netted(&ring.unwrap().body);
    for k in [-2.5, 2.05, 3.0] {
        let (n, far) = beside_seam(&f, false, 0.0, (FLAT / R).acos(), k * 5e-6);
        let past = past_plane(far, 0.0);
        let tool = beyond(f.origin(), n, far);
        for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
            let of = format!("k {k} {op:?}");
            let (_, volume) = built(&ring, &tool, op, (Proofs::Prove, true), &of)
                .unwrap_or_else(|e| panic!("{of}: {e:?}"));
            let whole = 2.0 * PI * PI * RING.0 * RING.1 * RING.1;
            let want = if op == BooleanOp::Subtract {
                whole - past
            } else {
                past
            };
            assert!((volume - want).abs() <= 1e-3, "{of}: {volume} not {want}");
        }
    }
}

/// Beside the vertex the two seams share (PF8672): the section passes the one seam by a hair over the
/// resolution at most, `1e-4` rad from the vertex along it, and stands within the resolution of the vertex,
/// so the vertex is on the flat between that seam's two crossings. The section leaves it on the
/// one side in a direction that crosses the seam's, though the two meet again only at the crossing.
/// All three operations, either seam.
#[test]
fn a_flat_that_passes_a_ring_s_seam_beside_the_other_seam_holds_their_vertex() {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&f, mm(RING.0), mm(RING.1), &Document::default());
    let ring = ring.unwrap().body;
    let whole = 2.0 * PI * PI * RING.0 * RING.1 * RING.1;
    let lean = (FLAT / R).acos();
    // round the axis the vertex is within the resolution up to a pass of about 1.009, round the tube
    // up to about 1.0025: below and above
    for (round, lean, k) in [
        (true, lean, 2.000_1),
        (true, -lean, 2.01),
        (true, lean, 2.05),
        (false, -lean, 2.000_1),
        (false, lean, 2.02),
    ] {
        let (n, far) = beside_seam(&f, round, 1e-4, lean, k * 5e-6);
        let past = past_plane(far, n.z);
        let tool = beyond(f.origin(), n, far);
        let size = 40.0_f64.powi(2) * 20.0;
        for (op, want) in [
            (BooleanOp::Subtract, whole - past),
            (BooleanOp::Intersect, past),
            (BooleanOp::Union, whole + size - past),
        ] {
            let of = format!("round {round} lean {lean} k {k} {op:?}");
            let (body, volume) = built(&ring, &tool, op, (Proofs::Prove, true), &of)
                .unwrap_or_else(|e| panic!("{of}: {e:?}"));
            assert!((volume - want).abs() <= 1e-3, "{of}: {volume} not {want}");
            if op == BooleanOp::Subtract {
                assert_eq!(body.edges().count(), 6, "{of}");
            }
        }
    }
}

/// A ring whose seam round the axis is cut in two where it meets a slanted plane, exactly: the new
/// vertex is an end of the one part and the start of the other, and it is on the plane, though the seam
/// is told to cross it there and a long way off. Either operand first.
#[test]
fn a_vertex_where_a_ring_s_split_seam_crosses_a_flat_is_on_it() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&f, mm(RING.0), mm(RING.1), &doc).unwrap().body;
    let round = ring
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.radius().mm() - R).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let whole = 2.0 * PI * PI * RING.0 * RING.1 * RING.1;
    let (half, sin) = ((10.99 / R).acos(), 0.5_f64.sqrt());
    let past = past_plane(10.99 * sin, sin);
    let tool = beyond(Point3::ORIGIN, Vec3::new(sin, 0.0, sin), 10.99 * sin);
    let size = 40.0_f64.powi(2) * 20.0;
    for t in [half, 2.0 * PI - half] {
        let mut d = ring.edit();
        let (v, _) = d.split_edge(round, t).unwrap();
        let split = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let place = split.vertex(v).unwrap().point();
        for (a, b, op, want) in [
            (&split, &tool, BooleanOp::Subtract, whole - past),
            (&tool, &split, BooleanOp::Subtract, size - past),
            (&split, &tool, BooleanOp::Intersect, past),
            (&tool, &split, BooleanOp::Intersect, past),
            (&split, &tool, BooleanOp::Union, whole + size - past),
            (&tool, &split, BooleanOp::Union, whole + size - past),
        ] {
            let of = format!("split at {t} {op:?}");
            let (body, volume) = built(a, b, op, (Proofs::Prove, true), &of)
                .unwrap_or_else(|e| panic!("{of}: {e:?}"));
            assert!((volume - want).abs() <= 1e-3, "{of}: {volume} not {want}");
            // on the cut's rim: one vertex there, that the rim passes
            let there = body.vertices().filter(|v| v.point().distance(place) < 1e-4);
            let edges: Vec<usize> = there.map(|v| v.edges().count()).collect();
            assert!(matches!(edges[..], [n] if n >= 2), "{of}: {edges:?}");
        }
    }
}

/// Four unions the Full check does not decide (PF8969): the section stops short of the seam round the axis,
/// `1e-4` rad beside the vertex the two seams share, and the check's own intersector leaves the ring
/// against a side of the block unresolved. The bodies are right by volume; before PF8672 the check
/// passed them. When it does again, this test is to say so.
#[test]
fn a_union_short_of_a_ring_s_seam_beside_its_vertex_is_left_undecided_by_the_check() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&f, mm(RING.0), mm(RING.1), &doc).unwrap().body;
    let whole = 2.0 * PI * PI * RING.0 * RING.1 * RING.1;
    for k in [-2.5, -3.0, -3.5, -3.9] {
        let (n, far) = beside_seam(&f, true, 1e-4, -0.528, k * 5e-6);
        // the block's sides as the sweep had them, 27.5 along the seam and across it
        let along = Vec3::new(-1e-4_f64.sin(), 1e-4_f64.cos(), 0.0);
        let side = 2.5 * (RING.0 + RING.1);
        let corner =
            Point3::ORIGIN + n * far - along * (side / 2.0) - n.cross(along) * (side / 2.0);
        let at = Frame::new(corner, n, along).unwrap();
        let tool = block(&at, [mm(side); 3], &doc).unwrap().body;
        let of = format!("k {k}");
        let how = (Proofs::Prove, true);
        let (body, volume) = built(&ring, &tool, BooleanOp::Union, how, &of).unwrap();
        let want = whole + side.powi(3) - past_plane(far, n.z);
        assert!((volume - want).abs() <= 1e-3, "{of}: {volume} not {want}");
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        let left = matches!(
            full.undecided[..],
            [scx_check::Undecided::SsiRefused { .. }]
        );
        assert!(full.list.is_empty() && left, "{of}: {:?}", full.undecided);
    }
}
