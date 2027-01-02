// Written for solidcorex. Apache-2.0.
//! The chamfer round the head of a bolt, a cone cut into a prism, deleted face by face or all at
//! once (row `PF11985`).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_check::Scope;
use scx_local::{LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Where a head stands and how large it is.
#[derive(Clone, Copy, Debug)]
struct At {
    frame: Frame,
    scale: f64,
    /// Where the cone's seam stands, in degrees from the first corner.
    seam: f64,
}

const HERE: At = At {
    frame: Frame::WORLD,
    scale: 1.0,
    seam: 0.0,
};

/// `(radius, height)` outline turned about the place's axis.
fn turned(outline: &[[f64; 2]], at: At) -> Brep {
    let (f, a) = (at.frame, at.seam.to_radians());
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let away = x * a.cos() + y * a.sin();
    let frame = Frame::new(f.origin(), away.cross(z), away).unwrap();
    let n = outline.len();
    let p = |i: usize| {
        let q = outline[i % n];
        Point2::new(q[0] * at.scale, q[1] * at.scale)
    };
    let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let mut cx = PlainCx::new();
    scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut cx.cx(&doc()))
        .unwrap()
        .body
}

/// A prism of `n` sides with its corners `r` from the axis, from 0 to `h`.
fn prism(n: usize, r: f64, h: f64, at: At) -> Brep {
    let p = |i: usize| {
        let a = 2.0 * PI * (i % n) as f64 / n as f64;
        Point2::new(r * a.cos() * at.scale, r * a.sin() * at.scale)
    };
    let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let span = scx_make::Span {
        start: mm(0.0),
        end: mm(h * at.scale),
    };
    let mut cx = PlainCx::new();
    scx_make::prism(&[region], &at.frame, span, &mut cx.cx(&doc()))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// A head: `n` sides, its corners `r` from the axis, `h` high, a cone falling `slope` a
/// millimetre cut into it from a circle `off` wider than the one that touches the sides.
#[derive(Clone, Copy, Debug)]
struct Head {
    n: usize,
    r: f64,
    h: f64,
    slope: f64,
    off: f64,
    ends: bool,
}

impl Head {
    fn half(&self) -> f64 {
        PI / self.n as f64
    }

    /// From the axis to a side.
    fn side(&self) -> f64 {
        self.r * self.half().cos()
    }

    fn made(&self, at: At) -> Brep {
        let mut b = prism(self.n, self.r, self.h, at);
        let top = self.side() + self.off;
        let out = 1.02 * self.r;
        let low = self.h - (out - top) * self.slope;
        let up = [
            [0.0, -1.0],
            [out, -1.0],
            [out, low],
            [top, self.h],
            [0.0, self.h],
        ];
        b = both(&b, &turned(&up, at), BooleanOp::Intersect);
        if self.ends {
            let down = up.map(|[x, z]| [x, self.h - z]);
            b = both(&b, &turned(&down, at), BooleanOp::Intersect);
        }
        b
    }

    fn whole(&self) -> f64 {
        self.n as f64 * self.r * self.r * (2.0 * self.half()).sin() / 2.0 * self.h
    }

    /// What the cone takes of one corner: over the angle `t` from a side's middle the prism
    /// reaches from the circle, `a`, to `a sec t`, and the cone lies `slope (x - a)` under the top.
    fn corner(&self) -> f64 {
        let (t, a) = (self.half(), self.side());
        let (sec, tan) = (1.0 / t.cos(), t.tan());
        let part = (sec * tan + (sec + tan).ln()) / 6.0 - tan / 2.0 + t / 6.0;
        2.0 * self.slope * a.powi(3) * part
    }
}

/// The chamfer's faces by corner, those of the top first.
fn cones(b: &Brep, head: Head, at: At) -> Vec<Vec<FaceId>> {
    let mut out = vec![Vec::new(); if head.ends { 2 * head.n } else { head.n }];
    for f in b.faces() {
        if matches!(f.surface(), Surface::Plane(_)) || f.uses().count() > 6 {
            continue;
        }
        // The one corner some vertex of the face stands at.
        let corner = f.uses().find_map(|u| {
            let p = at.frame.to_local(u.start().point());
            let k = p.y.atan2(p.x) / (2.0 * head.half());
            ((k - k.round()).abs() < 1e-3 && p.x.hypot(p.y) > at.scale * (head.r - 1e-3))
                .then(|| (k.round().rem_euclid(head.n as f64) as usize, p.z / at.scale))
        });
        if let Some((k, z)) = corner {
            let low = usize::from(head.ends && z < head.h / 2.0) * head.n;
            out[k + low].push(f.id());
        }
    }
    out
}

/// Runs `f` with a context under `proofs`.
fn under<X>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> X) -> X {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn del(b: &Brep, gone: &[FaceId]) -> Result<Brep, LocalError> {
    with_cx(|cx| delete_faces(b, gone, cx)).map(|d| d.body)
}

fn holds(b: &Brep, want: f64, near: f64, why: &str) {
    let v = vol(b);
    assert!((v - want).abs() < near * want, "{why}: {v} against {want}");
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{why}: {report:?}");
}

const HEAD: Head = Head {
    n: 6,
    r: 13.0,
    h: 9.5,
    slope: 0.55,
    off: 0.0,
    ends: false,
};

/// Deletes the corners `picks` of the chamfer: every picked one comes back sharp, every other one
/// stays as it was, under both ways of proving.
fn comes_off(b: &Brep, head: Head, at: At, picks: &[usize], why: &str) {
    let c = cones(b, head, at);
    let gone: Vec<FaceId> = picks.iter().flat_map(|&k| c[k].clone()).collect();
    let left = (c.len() - picks.len()) as f64;
    let want = (head.whole() - left * head.corner()) * at.scale.powi(3);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = under(proofs, |cx| delete_faces(b, &gone, cx));
        let made = made.unwrap_or_else(|e| panic!("{why} {picks:?} {proofs:?}: {e:?}"));
        holds(
            &made.body,
            want,
            1e-9,
            &format!("{why} {picks:?} {proofs:?}"),
        );
        let cone = made.body.faces().filter(|f| gone.contains(&f.id())).count();
        assert_eq!(cone, 0, "{why} {picks:?}");
        if left == 0.0 {
            // The prism and nothing else.
            let (faces, edges) = (made.body.faces().len(), made.body.edges().len());
            assert_eq!((faces, edges), (head.n + 2, 3 * head.n), "{why} {picks:?}");
        }
    }
}

/// The cone's circle touches each side in one point, so the corners' chamfers meet only there.
#[test]
fn every_corner_of_a_hexagon_s_chamfer_comes_off_in_any_company() {
    let b = HEAD.made(HERE);
    holds(&b, HEAD.whole() - 6.0 * HEAD.corner(), 1e-9, "as made");
    for set in 1_u32..64 {
        let picks: Vec<usize> = (0..6).filter(|k| set >> k & 1 == 1).collect();
        comes_off(&b, HEAD, HERE, &picks, "hexagon");
    }
}

#[test]
fn a_head_of_three_to_twelve_sides_gets_its_corners_back() {
    for n in 3..=12 {
        for ends in [false, true] {
            // Flat enough for the triangle's corner, three times as far out as its sides.
            let head = Head {
                n,
                ends,
                slope: 0.3,
                ..HEAD
            };
            let b = head.made(HERE);
            let all: Vec<usize> = (0..if ends { 2 * n } else { n }).collect();
            comes_off(
                &b,
                head,
                HERE,
                &all,
                &format!("{n} sides, both ends {ends}"),
            );
            if ends {
                comes_off(&b, head, HERE, &all[..n], &format!("{n} sides, the top"));
                // One corner of the top and the one under it.
                comes_off(&b, head, HERE, &[1, n + 1], &format!("{n} sides, two"));
            }
        }
    }
}

#[test]
fn heads_of_other_sizes_and_slopes_get_their_corners_back() {
    for (r, h, slope) in [
        (4.0, 2.5, 0.2),
        (7.0, 5.0, 0.577),
        (13.0, 9.5, 1.0),
        (13.0, 9.5, 4.0),
        (30.0, 19.0, 0.05),
    ] {
        let head = Head {
            r,
            h,
            slope,
            ..HEAD
        };
        let b = head.made(HERE);
        for picks in [&[0, 1, 2, 3, 4, 5][..], &[2], &[0, 1, 4]] {
            comes_off(&b, head, HERE, picks, &format!("{r} {h} {slope}"));
        }
    }
}

/// The cone's seam in a corner, in a side's middle and between, and the head tilted, far out,
/// small and large.
#[test]
fn it_does_not_matter_where_the_seam_or_the_head_is() {
    let tilt = Frame::new(
        Point3::new(3.0, -7.0, 2.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    );
    let far = Frame::new(Point3::new(1e5, -1e5, 1e5), Vec3::Z, Vec3::X);
    let mut places: Vec<At> = [0.0, 0.6131, 30.0, 90.0, 180.0]
        .map(|seam| At { seam, ..HERE })
        .to_vec();
    for (frame, scale) in [
        (tilt.unwrap(), 1.0),
        (far.unwrap(), 1.0),
        (Frame::WORLD, 0.01),
        (Frame::WORLD, 1000.0),
    ] {
        places.push(At {
            frame,
            scale,
            seam: 0.6131,
        });
    }
    for at in places {
        let b = HEAD.made(at);
        for picks in [&[0, 1, 2, 3, 4, 5][..], &[0], &[0, 2, 3]] {
            comes_off(&b, HEAD, at, picks, &format!("{at:?}"));
        }
    }
}

/// The head on its shank, bored through: neither is touched.
#[test]
fn a_head_on_a_shank_with_a_bore_gets_its_corners_back() {
    let b = HEAD.made(HERE);
    let rod = |r: f64, lo: f64, hi: f64| turned(&[[0.0, lo], [r, lo], [r, hi], [0.0, hi]], HERE);
    let b = both(&b, &rod(6.0, -20.0, 1.0), BooleanOp::Union);
    let b = both(&b, &rod(2.0, -21.0, 11.0), BooleanOp::Subtract);
    let c = cones(&b, HEAD, HERE);
    let more = PI * (36.0 - 4.0) * 20.0 - PI * 4.0 * HEAD.h;
    for picks in [&[0, 1, 2, 3, 4, 5][..], &[3], &[1, 2, 5]] {
        let gone: Vec<FaceId> = picks.iter().flat_map(|&k: &usize| c[k].clone()).collect();
        let want = HEAD.whole() - (6 - picks.len()) as f64 * HEAD.corner() + more;
        holds(&del(&b, &gone).unwrap(), want, 1e-9, &format!("{picks:?}"));
    }
}

/// With exact NURBS images of its faces the head heals to the same body.
#[test]
fn nurbs_twins_of_a_head_heal_the_same() {
    let b = HEAD.made(HERE);
    let c = cones(&b, HEAD, HERE);
    let of = |keep: fn(&Surface) -> bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| keep(f.surface()))
            .map(scx_brep::Face::id)
            .collect()
    };
    for (name, nets) in [
        ("planes", of(|s| matches!(s, Surface::Plane(_)))),
        ("cones", of(|s| matches!(s, Surface::Cone(_)))),
        ("all", of(|_| true)),
    ] {
        let twin = nurbs_twin_of(&b, &nets).unwrap().body;
        for picks in [&[0, 1, 2, 3, 4, 5][..], &[2]] {
            let gone: Vec<FaceId> = picks.iter().flat_map(|&k: &usize| c[k].clone()).collect();
            let want = HEAD.whole() - (6 - picks.len()) as f64 * HEAD.corner();
            let made = del(&twin, &gone).unwrap_or_else(|e| panic!("{name} {picks:?}: {e:?}"));
            holds(&made, want, 1e-9, name);
        }
    }
}

/// A circle a hair wider or narrower than the one that touches the sides.
#[test]
fn a_circle_that_nearly_touches_heals() {
    for off in [1e-7, 1e-6, 5e-6, 1.1e-5, 1e-4, 1e-2] {
        for off in [off, -off] {
            let head = Head { off, ..HEAD };
            let b = head.made(HERE);
            let gone: Vec<FaceId> = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                .map(scx_brep::Face::id)
                .collect();
            // Six corners apart or touching, or one face all round.
            assert!(matches!(gone.len(), 1 | 6), "{off}: {}", gone.len());
            let made = del(&b, &gone).unwrap_or_else(|e| panic!("{off}: {e:?}"));
            holds(&made, head.whole(), 1e-9, &format!("{off}"));
        }
    }
}

/// Every grant shorter than the whole work ends exhausted, and a stop ends it.
#[test]
fn a_short_grant_or_a_stop_ends_a_head_s_deletion() {
    let b = HEAD.made(HERE);
    let gone: Vec<FaceId> = cones(&b, HEAD, HERE).concat();
    let run = |limit: u64| {
        let mut budget = Budget::new(limit);
        let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
        (out.map(|d| d.body), budget.used())
    };
    let (out, full) = run(u64::MAX);
    holds(&out.unwrap(), HEAD.whole(), 1e-9, "unlimited");
    for limit in (0..full).step_by(usize::try_from(full / 200 + 1).unwrap()) {
        let e = run(limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
    }
    let (doc, settings, mut scratch, stop) = (doc(), Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = delete_faces(&b, &gone, &mut cx).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e}");
}

/// Every other corner of a head, each a closure of its own beside those before it: the work grows
/// with their number, and by a sixteenth at most with the depth of the tree their boxes are looked up
/// in; all of it is asked of the grant, and one short of it is no body.
#[test]
fn every_other_corner_costs_the_same_however_many_there_are() {
    let used = [6, 12, 24].map(|n| {
        let head = Head {
            n,
            slope: 0.3,
            ..HEAD
        };
        let b = head.made(HERE);
        // The seam stands in corner 0, which stays: the picked ones are alike.
        let picks: Vec<usize> = (1..n).step_by(2).collect();
        comes_off(&b, head, HERE, &picks, &format!("{n} sides, every other"));
        let gone: Vec<FaceId> = {
            let c = cones(&b, head, HERE);
            picks.iter().flat_map(|&k| c[k].clone()).collect()
        };
        assert_eq!(gone.len(), n / 2);
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
            (out.map(|d| d.body), budget.used())
        };
        let (out, full) = run(u64::MAX);
        let left = (n - picks.len()) as f64;
        let want = head.whole() - left * head.corner();
        holds(&out.unwrap(), want, 1e-9, "unlimited");
        let (out, used) = run(full);
        holds(&out.unwrap(), want, 1e-9, "exactly its work");
        assert_eq!(used, full);
        for limit in [full / 2, full - full / n as u64, full - 1] {
            let e = run(limit).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
        }
        full
    });
    for (one, two) in used.iter().zip(&used[1..]) {
        assert!(*two <= 2 * one + one / 16, "{used:?}");
    }
}

/// Half of a corner's chamfer, cut along a straight line of its cone as a seam in an imported file
/// cuts it, picked alone: its neighbour across the cut is the same cone, so there is nothing to take
/// off. The head stays as it is, or the pick is refused, which today it always is.
#[test]
fn half_of_a_corner_leaves_the_head_as_it_is_or_is_refused() {
    for n in [3, 4, 6, 12] {
        for seam in [90.0, 0.0] {
            for cut in [0.0, 0.6131, -7.0] {
                let head = Head {
                    n,
                    slope: 0.3,
                    ..HEAD
                };
                let b = head.made(At { seam, ..HERE });
                let a = f64::to_radians(cut);
                let f = Frame::new(Point3::ORIGIN, Vec3::new(-a.sin(), a.cos(), 0.0), Vec3::Z);
                let across = Surface::Plane(scx_surface::Plane::new(f.unwrap()));
                let first = cones(&b, head, HERE)[0].clone();
                let tools = [scx_boolean::Tool::Surface(&across)];
                let b = with_cx(|cx| scx_boolean::split_faces(&b, &first, &tools, cx))
                    .unwrap()
                    .body;
                // The cone's faces between the middles of the two sides at the first corner.
                let near = |f: &scx_brep::Face<'_>| {
                    matches!(f.surface(), Surface::Cone(_))
                        && f.uses().all(|u| {
                            let p = u.start().point();
                            p.y.atan2(p.x).abs() < head.half() + 1e-6
                        })
                };
                let halves: Vec<FaceId> = b.faces().filter(near).map(scx_brep::Face::id).collect();
                assert_eq!(halves.len(), 2, "{n} {seam} {cut}");
                let was = head.whole() - n as f64 * head.corner();
                for f in &halves {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let why = format!("{n} {seam} {cut} {f:?} {proofs:?}");
                        match under(proofs, |cx| delete_faces(&b, &[*f], cx)) {
                            Ok(m) => {
                                holds(&m.body, was, 1e-9, &why);
                                assert_eq!(m.body.faces().len(), b.faces().len() - 1, "{why}");
                            }
                            Err(e) => {
                                let kind = e.kind();
                                let refused =
                                    matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported);
                                assert!(refused, "{why}: {e:?}");
                            }
                        }
                    }
                }
            }
        }
    }
}
