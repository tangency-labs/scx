// Written for solidcorex. Apache-2.0.
//! Rounds along an open arc of a cylinder's rim that ends at a corner each side, the wall a NURBS
//! net and its seam's vertex on the arc (row `PF6007`): the arc's two edges are one round, whichever
//! turn of its parameter the wall lies on. A post, and a hole through a block, each cut away over
//! x > 3 above z 6, so the wall is whole below and its seam ends on the arc. The volumes are the
//! solids' own: at each height the round leaves the section moved in by the ball's offset there.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::pcurve::shifted;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const R: f64 = 0.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let ask = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, ask, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Sample, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The post, or the block about the hole, the wall's seam at `seam` degrees and its face `turn`
/// turns of the parameter on.
fn part(hole: bool, seam: f64, turn: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let round = made::cylinder(&f, mm(5.0), mm(12.0), &Document::default())
        .unwrap()
        .body;
    let whole = if hole {
        less(&block([-10.0, -10.0, 0.0], [20.0, 20.0, 12.0]), &round)
    } else {
        round
    };
    let cut = less(&whole, &block([3.0, -20.0, 6.0], [20.0, 40.0, 20.0]));
    let mut draft = cut.edit();
    for face in cut.faces() {
        if !matches!(face.surface(), Surface::Cylinder(_)) {
            continue;
        }
        let period = face.surface().domain().u.period();
        let rec = draft.face_mut(face.id()).unwrap();
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if let UseGeom::Pcurve { curve, .. } = &mut u.geom {
                *curve = shifted(curve, [turn, 0.0], [period, None]).unwrap();
            }
        }
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The top edges on the arc and on the cut's wall x 3.
fn rim(b: &Brep) -> Vec<EdgeId> {
    let on = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            return false;
        };
        let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        at.iter().all(|p| (p.z - 12.0).abs() < 1e-9)
            && (at.iter().all(|p| (p.x - 3.0).abs() < 1e-9)
                || at
                    .iter()
                    .all(|p| (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-9))
    };
    b.edges().filter(on).map(scx_brep::Edge::id).collect()
}

fn rounded(b: &Brep, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: rim(b),
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .map(|out| out.done.body)
        .map_err(|e| format!("{e:?}").chars().take(90).collect())
}

/// The part's volume with its rim rounded.
fn truth(hole: bool) -> f64 {
    // the disc of radius `r` where x <= `c`
    let disc = |r: f64, c: f64| r * r * (PI - fmath::acos(c / r)) + c * (r * r - c * c).sqrt();
    let area = |d: f64| {
        if hole {
            20.0 * (13.0 - d) - disc(5.0 + d, 3.0 - d)
        } else {
            disc(5.0 - d, 3.0 - d)
        }
    };
    let below = if hole { 400.0 - 25.0 * PI } else { 25.0 * PI };
    // Simpson's rule over the ball's quarter turn
    let n = 400_i32;
    let step = FRAC_PI_2 / f64::from(n);
    let band: f64 = (0..=n)
        .map(|k| {
            let weight = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let (_, c) = fmath::sin_cos(step * f64::from(k));
            weight * area(R * (1.0 - c)) * R * c * step / 3.0
        })
        .sum();
    6.0 * below + (6.0 - R) * area(0.0) + band
}

/// The seam off the arc (0), beside the corner and in the arc's middle; the wall on the turn from 0
/// and on the next, whose net's copy past it ends at no double and was not unrolled: the round then
/// stayed two faces. The net's body is the plain one's. Under Prove a net's round is still parted at
/// the seam (PF9138): its joined trace would be sampled, and a piece at a corner is not given one for its own.
#[test]
fn a_round_over_a_net_s_seam_is_one_face_on_any_turn() {
    for (hole, faces) in [(false, 7), (true, 13)] {
        let want = truth(hole);
        for (seam, turn) in [(0.0, 1.0), (120.0, 0.0), (120.0, 1.0), (180.0, 1.0)] {
            let plain = part(hole, seam, turn);
            let net = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
            for (is_net, b) in [(false, &plain), (true, &net)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let at = format!("hole {hole} seam {seam} turn {turn} net {is_net} {proofs:?}");
                    let out = rounded(b, proofs).unwrap_or_else(|e| panic!("{at}: {e}"));
                    let full = with_cx(Proofs::Prove, |cx| scx_check::check(&out, cx, Scope::Full))
                        .unwrap();
                    assert!(full.list.is_empty() && full.undecided.is_empty(), "{at}");
                    let parted = is_net && proofs.proves() && seam != 0.0;
                    assert_eq!(out.faces().count(), faces + usize::from(parted), "{at}");
                    // a sampled net's fit, else the masses' own accuracy
                    let near = if is_net && !proofs.proves() {
                        1e-4
                    } else {
                        1e-7
                    };
                    let off = vol(&out) - want;
                    assert!(off.abs() < near, "{at}: off {off}");
                }
            }
        }
    }
}
