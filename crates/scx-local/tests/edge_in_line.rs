// Written for solidcorex. Apache-2.0.
//! Row PF11966: a block's underside moved up in two steps, past where a leaning bar goes out through the block's
//! side. Where the first step stops within the resolution of that place the underside borders on the bar along the
//! side's own line. The second step takes the block's slab and leaves the bar outside the block alone, as one move
//! does; it does not run the underside on along the bar. Where the step would stop short of the place by the
//! resolution, the first or the second may be refused by name, as may one beside a bar that leans little: none may
//! cut the block along the bar.
#![allow(clippy::unwrap_used)]

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, move_faces};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The outline `at`, as (x, z), over y from `from` to `to`.
fn prism(at: &[[f64; 2]], from: f64, to: f64) -> Brep {
    tilted(at, from, to, 0.0)
}

/// [`prism`], going up by `tilt` along y.
fn tilted(at: &[[f64; 2]], from: f64, to: f64, tilt: f64) -> Brep {
    let corner = |i: usize| {
        let [x, z] = at.get(i % at.len()).copied().unwrap();
        Point2::new(x, z)
    };
    let segments = (0..at.len()).map(|i| Segment::Line {
        start: corner(i),
        end: corner(i + 1),
    });
    let on = Frame::new(Point3::ORIGIN, -Vec3::Y - Vec3::Z * tilt, Vec3::X).unwrap();
    with_cx(|cx| {
        let region = Region::new(segments.collect(), vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(-to), mm(-from));
        scx_make::extrude(&region, &on, span, cx).unwrap().body
    })
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let mut own = PlainCx::new();
    boolean(a, b, op, &mut own.cx(&doc())).unwrap().body
}

/// The volume of `b`, its full check clean.
fn size(b: &Brep) -> f64 {
    with_cx(|cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
        let to = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let mut budget = scx_num::budget::Budget::unlimited();
        scx_mass::volume(b, to, cx.scratch, &mut budget, cx.stop)
            .unwrap()
            .value
    })
}

/// The flat face at the height `z` that looks down (`out` -1) or up, moved up by `by`.
fn up(b: &Brep, out: f64, z: f64, by: f64) -> Brep {
    tried(b, out, z, by).unwrap()
}

fn tried(b: &Brep, out: f64, z: f64, by: f64) -> Result<Brep, LocalError> {
    let at = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(p, n)| n.z * out > 0.999_999_9 && (p.z - z).abs() < 1e-7)
    };
    let f = b.faces().find(at).unwrap().id();
    with_cx(|cx| move_faces(b, &[f], Motion::Translate(Vec3::Z * by), cx)).map(|m| m.body)
}

/// A little past the place the first step leaves a strip of the bar's end below the underside; the second goes on
/// past the end of the bar inside the block. The bar goes out through two sides, and the block's side is upright.
#[test]
fn an_underside_goes_on_past_the_end_of_a_bar_in_the_block() {
    let (s, c) = (fmath::sin(0.2), fmath::cos(0.2));
    let p = |u: f64, v: f64| [6.0 + u * c - v * s, 0.5 + u * s + v * c];
    let bar = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 2.0), p(0.0, 2.0)];
    let square = [[0.0, 0.0], [13.0, 0.0], [13.0, 13.0], [0.0, 13.0]];
    let block = both(
        &prism(&square, 0.0, 13.0),
        &prism(&bar, 6.0, 15.0),
        BooleanOp::Union,
    );
    let first = 0.5 + 7.0 * fmath::tan(0.2) + 1e-4;
    let got = size(&up(&up(&block, -1.0, 0.0, first), -1.0, first, 0.7));
    let want = size(&block) - 169.0 * (first + 0.7);
    assert!((got - want).abs() < 1e-6, "{got} for {want}");
}

#[test]
fn an_underside_goes_on_past_where_a_leaning_bar_leaves_the_block() {
    let mut bad: Vec<String> = Vec::new();
    let mut stopped = 0;
    for slope in [0.05, 0.4] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let bar = prism(&bar, 4.0, 15.0);
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let block = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        // The same shape as a hollow, its floor moved up into it.
        let stock = [[-5.0, -5.0], [25.0, -5.0], [25.0, 25.0], [-5.0, 25.0]];
        let hollow = both(&prism(&stock, -5.0, 20.0), &block, BooleanOp::Subtract);
        let leaves = 1.0 + 7.0 * fmath::tan(slope);
        for stop in [-1e-4, -1e-5, -4e-6, 0.0, 4e-6, 1e-5, 1e-4] {
            for by in [0.02, 0.3, -0.02] {
                let first = leaves + stop;
                let slab = 144.0 * (first + by);
                for (b, out, more) in [(&block, -1.0, -slab), (&hollow, 1.0, slab)] {
                    let of = format!("{slope} {stop} {by} {out}");
                    // Within the resolution of the place the first step may be refused; farther off it is made.
                    let near = stop.abs() <= 1e-5;
                    let there = match tried(b, out, 0.0, first) {
                        Err(LocalError::Refused(_)) if near => continue,
                        there => there.unwrap(),
                    };
                    stopped += usize::from(!near);
                    match tried(&there, out, first, by) {
                        Ok(made) => {
                            let off = size(&made) - size(b) - more;
                            if off.abs() > 1e-6 {
                                bad.push(format!("{of}: {off}"));
                            }
                        }
                        // Beside the steep bar the step goes on from the place and from past it.
                        Err(LocalError::Refused(_)) if slope < 0.1 || stop < 0.0 || by < 0.0 => {}
                        Err(e) => bad.push(format!("{of}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert_eq!(stopped, 24);
}

/// The bar goes out over both ends of the block's side. Where the underside would stop short of it by the resolution,
/// all along or at one end of a bar that is tilted as little, no wall is left there that a next step could go along:
/// that first step is refused by name, or every step after it is right.
#[test]
fn an_underside_does_not_stop_a_hair_short_of_a_bar_as_wide_as_the_block() {
    const GAP: &str = "Refused(Replace(GapDoesNotClose { faces: [FaceId(4), FaceId(3)], cause: \
                       FaceCloses { face: FaceId(4) } }))";
    let mut bad: Vec<String> = Vec::new();
    let least = 1e-5 / 12.0;
    for (slope, tilt, short, refused) in [
        (0.05, 0.0, 1e-5, true),
        (0.2, 0.0, 1e-5, true),
        (0.4, 0.0, 1e-5, true),
        (0.2, 0.0, 3e-6, true),
        (0.2, 5e-7, 4e-6, true),
        (0.2, -5e-7, 1e-5, true),
        (0.2, least, 0.0, true),
        (0.2, -least, 1e-5, true),
        // Past the bar's higher end: only a strip of its own end is left upright there.
        (0.4, -2e-6, -5e-6, true),
        (0.2, least, 2e-6, false),
        (0.2, -least, 1.2e-5, false),
    ] {
        let (s, c) = (fmath::sin(slope), fmath::cos(slope));
        let p = |u: f64, v: f64| [5.0 + u * c - v * s, 1.0 + u * s + v * c];
        let bar = [p(0.0, 0.0), p(9.0, 0.0), p(9.0, 2.0), p(0.0, 2.0)];
        let square = [[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]];
        let bar = tilted(&bar, -3.0, 15.0, tilt);
        let block = both(&prism(&square, 0.0, 12.0), &bar, BooleanOp::Union);
        // The height at which the bar's underside leaves the side at y = 0.
        let leaves = (1.0 + 7.0 * fmath::tan(slope)) * (1.0 + tilt * tilt).sqrt();
        let first = leaves - short;
        let of = format!("{slope} {tilt} {short}");
        let there = match tried(&block, -1.0, 0.0, first) {
            Ok(there) => there,
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { .. }))) => continue,
            // This one the replacement refuses, by the same two faces.
            Err(e) if (slope, tilt, short) == (0.2, 0.0, 3e-6) && format!("{e:?}") == GAP => {
                continue;
            }
            Err(e) => {
                bad.push(format!("{of}: {e:?}"));
                continue;
            }
        };
        if refused {
            bad.push(format!("{of}: made"));
        }
        for by in [0.02, 0.3, -0.02, -0.3] {
            match tried(&there, -1.0, first, by) {
                Ok(made) => {
                    let off = size(&made) - size(&block) + 144.0 * (first + by);
                    if off.abs() > 1e-6 {
                        bad.push(format!("{of} {by}: {off}"));
                    }
                }
                Err(LocalError::Refused(_)) => {}
                Err(e) => bad.push(format!("{of} {by}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
