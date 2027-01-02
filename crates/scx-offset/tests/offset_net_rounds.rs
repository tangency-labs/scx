// Written for solidcorex. Apache-2.0.
//! `offset_faces` on a round stored as a NURBS net and asked itself (row `PF9872`): it goes back
//! between its faces at the radius it is dragged to, as the same round stored as a cylinder does
//! and as the pin's `picked_rounds` takes it. Moved as a plain face it kept its axis, and with a
//! face beside it some moves gave a clean body of the wrong volume.
//!
//! Each body is a block whose rounds were made on it and every face then written as a net. The
//! volumes are this file's own integral over level sections of the finished shape.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan, cos, sin, tan};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

const SIZE: [f64; 3] = [40.0, 30.0, 20.0];
const R: f64 = 3.0;

fn with_cx<R>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, settings, &mut scratch, &stop, &NoTrace))
}

/// Prove and Sample, each with geometry promotion on and off.
fn ways() -> [Settings; 4] {
    let sample = Settings::new().with_proofs(Proofs::Sample);
    let bare = |s: Settings| s.with_geometry_promotion_disabled(true);
    [Settings::new(), sample, bare(Settings::new()), bare(sample)]
}

fn edge(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The solid on `profile` (y, z) from x 0 to `SIZE[0]`.
fn prism(profile: &[[f64; 2]]) -> Brep {
    let n = profile.len();
    let at = |x: f64| profile.iter().map(move |q| Point3::new(x, q[0], q[1]));
    let corners: Vec<Point3> = at(0.0).chain(at(SIZE[0])).collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let made = with_cx(&Settings::new(), |cx| {
        scx_make::polyhedron(&corners, &rings, cx)
    });
    made.unwrap().body
}

/// `body` with each edge through one of `mids` rounded at the radius beside it.
fn with_rounds(body: &Brep, mids: &[(Point3, f64)]) -> Brep {
    let ask = |&(q, r): &(Point3, f64)| BlendAsk {
        edges: vec![edge(body, q)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let asks: Vec<_> = mids.iter().map(ask).collect();
    with_cx(&Settings::new(), |cx| blend(body, &asks, cx))
        .unwrap()
        .done
        .body
}

/// The solid on `profile` (y, z) from x 0 to `SIZE[0]`, its edges through `mids` rounded at `R`.
fn rounded(profile: &[[f64; 2]], mids: &[Point3]) -> Brep {
    let body = prism(profile);
    with_cx(&Settings::new(), |cx| {
        let ask = BlendAsk {
            edges: mids.iter().map(|&q| edge(&body, q)).collect(),
            size: Size::Radius(Length::from_mm(R)),
            section: Section::Circle,
        };
        blend(&body, &[ask], cx).unwrap().done.body
    })
}

/// The block `SIZE`, its front leaning so that the floor starts `lean` in from the top's edge,
/// the top's front edge rounded and, with `pair`, the top's right one.
fn block(lean: f64, pair: bool) -> Brep {
    let [x, y, z] = SIZE;
    let mids = [Point3::new(x / 2.0, 0.0, z), Point3::new(x, y / 2.0, z)];
    let profile = [[lean, 0.0], [y, 0.0], [y, z], [0.0, z]];
    rounded(&profile, &mids[..=usize::from(pair)])
}

/// The face whose plane has the outward normal `n` and lies furthest along it.
fn flat(b: &Brep, n: Vec3) -> FaceId {
    let far = b.vertices().map(|v| v.point().to_vec().dot(n));
    let far = far.fold(f64::NEG_INFINITY, f64::max);
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses()
                    .all(|u| (u.start().point().to_vec().dot(n) - far).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The rounds, the one along x first.
fn rounds(b: &Brep) -> Vec<FaceId> {
    let along_x = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Cylinder(c) => Some(c.frame().z().as_vec().x.abs() > 0.5),
        _ => None,
    };
    let mut found: Vec<(bool, FaceId)> = b
        .faces()
        .filter_map(|f| Some((!along_x(&f)?, f.id())))
        .collect();
    found.sort();
    found.into_iter().map(|(_, f)| f).collect()
}

/// `b` with its rounds alone written as nets.
fn net_rounds(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin_of(b, &rounds(b)).unwrap().body
}

/// `b` with every face written as a net.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The volume of `b` with `faces` moved by `d`, checked in full, and its face count.
fn moved(b: &Brep, faces: &[FaceId], d: f64, settings: &Settings) -> (f64, usize) {
    let asks: Vec<_> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
    let body = with_cx(settings, |cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
        .body;
    let clean = with_cx(&Settings::new(), |cx| {
        scx_check::check(&body, cx, Scope::Full).unwrap().is_clean()
    });
    assert!(clean, "d {d}");
    let (to, stop) = (RelAccuracy::new(1e-11).unwrap(), Stop::new());
    let v = volume(
        &body,
        to,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    (v.unwrap().value, body.faces().count())
}

fn close(v: f64, want: f64, what: &str) {
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
}

/// The volume of the block `size`, its front leaning in by `slope` for each mm down, with the
/// top's front edge rounded at `front` and its right one at `right`: the integral of its level
/// sections, `t` down from the top, each a rectangle.
fn integral(size: [f64; 3], slope: f64, [front, right]: [f64; 2]) -> f64 {
    let tilt = atan(slope);
    // how far in from the top's edge a round of radius `r` on a wall that tilt runs at `t`
    let inset = |r: f64, tilt: f64, t: f64| {
        if t < r * (1.0 + sin(tilt)) {
            r * tan(tilt) + r / cos(tilt) - (r * r - (r - t) * (r - t)).max(0.0).sqrt()
        } else {
            t * tan(tilt)
        }
    };
    let area = |t: f64| (size[0] - inset(right, 0.0, t)) * (size[1] - inset(front, tilt, t));
    let mut cuts = [0.0, front * (1.0 + sin(tilt)), right, size[2]];
    cuts.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        // t = a + (b - a) u^2 takes the root's end off; Simpson
        let f = |u: f64| 2.0 * u * (w[1] - w[0]) * area(w[0] + (w[1] - w[0]) * u * u);
        let n = 4000_u32;
        for k in 0..n {
            let [a, b] = [k, k + 1].map(|k| f64::from(k) / f64::from(n));
            sum += (b - a) / 6.0 * (f(a) + 4.0 * f(0.5 * (a + b)) + f(b));
        }
    }
    sum
}

#[test]
fn a_mitred_pair_of_nets_moves_with_the_top_and_the_front() {
    let b = block(0.0, true);
    let (net, [front, right]) = (nets(&b), rounds(&b)[..].try_into().unwrap());
    let asked = [front, right, flat(&b, Vec3::Z), flat(&b, -Vec3::Y)];
    for d in [4.0, 3.0, 2.0, 0.5, -1.0] {
        // the front round has both its faces with it, the right one only the top
        let size = [SIZE[0], SIZE[1] + d, SIZE[2] + d];
        let want = integral(size, 0.0, [R + d, (R - d).max(0.0)]);
        for s in ways() {
            let (v, faces) = moved(&net, &asked, d, &s);
            close(v, want, &format!("d {d}"));
            assert_eq!(faces, if d < R { 8 } else { 7 }, "d {d}");
        }
    }
}

/// The work that move says is the least limit that makes it: whether the rounds' ends are by choice is
/// read from it too, and is no answer where it ran out.
#[test]
fn a_mitred_pair_of_nets_moves_on_the_work_it_says() {
    let b = block(0.0, true);
    let net = nets(&b);
    let [front, right] = rounds(&b)[..].try_into().unwrap();
    let asks =
        [front, right, flat(&b, Vec3::Z), flat(&b, -Vec3::Y)].map(|f| (f, Length::from_mm(0.5)));
    let run = |grant: u64| {
        let made = with_cx(&Settings::new().with_budget(grant), |cx| {
            offset_faces(&net, &asks, Join::Extend, cx)
        });
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (body.faces().count(), report.warnings, report.work))
            .map_err(|e| e.kind())
    };
    let whole = run(u64::MAX).unwrap();
    let work = whole.2;
    assert_eq!(run(work), Ok(whole));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

#[test]
fn a_mitred_pair_of_nets_beside_a_leaning_front_moves_with_the_top() {
    // the floor's edge 3.5 in under the top's
    let b = block(3.5, true);
    let (net, slope) = (nets(&b), 3.5 / SIZE[2]);
    let asked = [&rounds(&b)[..], &[flat(&b, Vec3::Z)]].concat();
    for d in [3.0, 2.0, 0.5, -1.0] {
        // the front runs on up to the moved top
        let size = [SIZE[0], SIZE[1] + d * slope, SIZE[2] + d];
        let want = integral(size, slope, [(R - d).max(0.0); 2]);
        for s in ways() {
            let (v, faces) = moved(&net, &asked, d, &s);
            close(v, want, &format!("d {d}"));
            assert_eq!(faces, if d < R { 8 } else { 6 }, "d {d}");
        }
    }
}

/// The top or a wall moved alone takes a mitred pair of nets with it, each at its own radius: the
/// rounds ride up with the top, which has no step beside them.
#[test]
fn a_mitred_pair_of_nets_rides_with_a_moved_face() {
    let b = block(0.0, true);
    let net = net_rounds(&b);
    let (top, front) = (flat(&b, Vec3::Z), flat(&b, -Vec3::Y));
    for asked in [&[top][..], &[front], &[top, front]] {
        for d in [2.0, 0.3, -0.3, -2.0] {
            let by = |f: FaceId| if asked.contains(&f) { d } else { 0.0 };
            let size = [SIZE[0], SIZE[1] + by(front), SIZE[2] + by(top)];
            let want = integral(size, 0.0, [R; 2]);
            for s in ways() {
                let (v, faces) = moved(&net, asked, d, &s);
                close(v, want, &format!("{asked:?} d {d}"));
                assert_eq!(faces, 8, "{asked:?} d {d}");
            }
        }
    }
}

/// The block `SIZE` with rounds of 3 and 2 on the edges of its top through `mids`.
fn three_and_two(mids: [Point3; 2]) -> Brep {
    let [_, y, z] = SIZE;
    let body = prism(&[[0.0, 0.0], [y, 0.0], [y, z], [0.0, z]]);
    with_rounds(&body, &[(mids[0], 3.0), (mids[1], 2.0)])
}

/// Two rounds of 3 and 2 on opposite edges of the top, all on nets, moved with the top and the
/// front: the walls grown for the first are not grown again by a rounding for the second, which
/// left a span of 1e-14 on them that the check reads as a pole.
#[test]
fn opposite_net_rounds_of_two_sizes_leave_no_sliver_on_a_wall() {
    let [x, y, z] = SIZE;
    let b = three_and_two([Point3::new(x / 2.0, 0.0, z), Point3::new(x / 2.0, y, z)]);
    let (net, both) = (nets(&b), rounds(&b));
    let (top, front) = (flat(&b, Vec3::Z), flat(&b, -Vec3::Y));
    let first = |f: &&FaceId| {
        b.face(**f)
            .unwrap()
            .uses()
            .any(|u| u.edge().fins().any(|n| n.face == front))
    };
    let one = *both.iter().find(first).unwrap();
    for (asked, back) in [
        (vec![one, top, front], 0.0),
        (vec![both[0], both[1], top, front], 1.0),
    ] {
        for d in [2.0, 0.5, -1.0] {
            let (r3, r2) = (3.0 + d, 2.0 - back * d);
            let lost = (1.0 - PI / 4.0) * (r3 * r3 + r2 * r2);
            let want = x * ((y + d) * (z + d) - lost);
            for s in ways() {
                let (v, _) = moved(&net, &asked, d, &s);
                close(v, want, &format!("{} asked, d {d}", asked.len()));
            }
        }
    }
}

/// Rounds of 3 and 2 that meet at a corner, the first moved with both its faces: its mitre with
/// the other stays decided in every way, with promotion off too.
#[test]
fn a_mitred_pair_of_two_sizes_stays_clean() {
    let [x, y, z] = SIZE;
    let b = three_and_two([Point3::new(x / 2.0, 0.0, z), Point3::new(x, y / 2.0, z)]);
    let (net, one) = (nets(&b), rounds(&b)[0]);
    let asked = [one, flat(&b, Vec3::Z), flat(&b, -Vec3::Y)];
    let want = integral([x, y - 1.0, z - 1.0], 0.0, [2.0, 2.0]);
    for s in ways() {
        close(moved(&net, &asked, -1.0, &s).0, want, "3 and 2");
    }
}

/// Alone, with one face beside it and with both, as made and turned in space.
#[test]
fn a_net_round_goes_the_way_it_is_dragged() {
    let b = block(0.0, false);
    let doc = Document::default();
    let mut draft = b.edit();
    let turn = Affine::rotation(Point3::new(7.0, -3.0, 11.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    draft.transform(&turn.unwrap(), &doc).unwrap();
    let turned = nets(&draft.finish(&doc).unwrap().0);
    let (top, front) = (flat(&b, Vec3::Z), flat(&b, -Vec3::Y));
    for net in [nets(&b), turned] {
        for with in [&[][..], &[top], &[front], &[top, front]] {
            let asked = [&rounds(&b)[..], with].concat();
            for d in [3.0, 2.0, -2.0] {
                let by = |f: FaceId| if with.contains(&f) { d } else { 0.0 };
                let r = if with.len() == 2 { R + d } else { R - d };
                let size = [SIZE[0], SIZE[1] + by(front), SIZE[2] + by(top)];
                let lost = (1.0 - PI / 4.0) * r * r * SIZE[0];
                let want = size.iter().product::<f64>() - lost;
                for s in ways() {
                    let (v, faces) = moved(&net, &asked, d, &s);
                    close(v, want, &format!("{} beside, d {d}", with.len()));
                    assert_eq!(faces, if r > 0.0 { 7 } else { 6 }, "d {d}");
                }
            }
        }
    }
}

/// In an inside corner the face goes out of the material into the corner: the radius grows.
#[test]
fn a_net_round_in_an_inside_corner_grows() {
    let step = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [12.0, 10.0],
        [12.0, 25.0],
        [0.0, 25.0],
    ];
    let b = rounded(&step, &[Point3::new(20.0, 12.0, 10.0)]);
    let (net, round) = (nets(&b), rounds(&b));
    for d in [2.0, -2.0, -3.0] {
        let filled = (1.0 - PI / 4.0) * (R + d) * (R + d);
        let want = SIZE[0] * (30.0 * 10.0 + 12.0 * 15.0 + filled);
        for s in ways() {
            close(moved(&net, &round, d, &s).0, want, &format!("d {d}"));
        }
    }
}

/// A face the round rolls on asked by another distance leaves no round to read: refused as the
/// cylinder is.
#[test]
fn a_net_round_and_its_face_by_two_distances_are_refused() {
    let b = block(0.0, false);
    let asks = [(rounds(&b)[0], 1.0), (flat(&b, Vec3::Z), 2.0)];
    let asks = asks.map(|(f, d)| (f, Length::from_mm(d)));
    for body in [nets(&b), b] {
        let got = with_cx(&Settings::new(), |cx| {
            offset_faces(&body, &asks, Join::Extend, cx)
        });
        assert!(
            matches!(
                got,
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    why: BlendWhy::Distance,
                    ..
                }))
            ),
            "{:?}",
            got.err()
        );
    }
}
