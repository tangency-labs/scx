// Written for solidcorex. Apache-2.0.
//! Shells of the pin's repin-c44 range (1cc827a823), held to their closed forms: solidcore #39666
//! and #39949 (bosses no thicker than the wall under them) and #41090 (a pipe with a sharp
//! corner). This kernel built them before the pin moved: tests alone.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Intersect, Union};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

use crate::repin_c34::{frame, holds, mm, op, region, rod, slab, up};

/// The plane face of `b` through `at` that looks along `side`.
fn plane_at(b: &Brep, at: [f64; 3], side: [f64; 3]) -> FaceId {
    let at = Point3::new(at[0], at[1], at[2]);
    let side = Vec3::new(side[0], side[1], side[2]);
    b.faces()
        .find(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            let f = s.frame();
            f.z().as_vec().dot(side).abs() > 1.0 - 1e-12 && (at - f.origin()).dot(side).abs() < 1e-9
        })
        .unwrap()
        .id()
}

/// A block 44 by 32 by 13, open below, with walls of 2.5 and two or three bosses of radius 2.5 in
/// a row on its top, each running into the next. No room is left inside a boss, so they stay whole.
#[test]
fn bosses_as_thick_as_the_wall_stay_whole_in_a_shell() {
    let (r, wall, up_to, pitch) = (2.5_f64, 2.5, 7.0, 3.4_f64);
    let half = 0.5 * pitch;
    let lens = 2.0 * (r * r * fmath::acos(half / r) - half * (r * r - half * half).sqrt());
    for (n, faces) in [(2_u32, 14), (3, 16)] {
        let mut body = slab([0.0; 3], [44.0, 32.0, 13.0]);
        for i in 0..n {
            // sunk 2 into the block
            let boss = rod(
                &up([12.0 + f64::from(i) * pitch, 16.0, 11.0]),
                r,
                up_to + 2.0,
            );
            body = op(&body, &boss, Union);
        }
        let below = plane_at(&body, [22.0, 16.0, 0.0], [0.0, 0.0, 1.0]);
        let made = shell(
            &body,
            &[below],
            mm(-wall),
            Join::Extend,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let hollow = (44.0 - 2.0 * wall) * (32.0 - 2.0 * wall) * (13.0 - wall);
        let discs = f64::from(n) * PI * r * r - f64::from(n - 1) * lens;
        let want = 44.0 * 32.0 * 13.0 - hollow + discs * up_to;
        holds(&format!("{n} bosses"), &made, faces, want, 1e-8 * want);
    }
}

/// A round bar along x and one along z that meet in a mitre, shelled from both ends: a pipe whose
/// corner stays sharp inside and outside. Each half is as long on the mean as its axis.
#[test]
fn a_pipe_with_a_sharp_corner_shells_from_both_ends() {
    let long = 37.0;
    let doc = Document::default();
    // the plane x = -z parts the halves: each lies in one of these wedges
    let stands = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wedge = |corners: &[[f64; 2]]| {
        let span = Span::new(mm(-30.0), mm(30.0));
        extrude(
            &region(corners),
            &stands,
            span,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let far = 70.0;
    for (r, wall) in [(3.5_f64, 1.5_f64), (6.0, 2.0), (11.0, 3.0)] {
        let flat = rod(
            &frame([-long, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            r,
            2.0 * long,
        );
        let tall = rod(&up([0.0, 0.0, -long]), r, 2.0 * long);
        // the arm along -x lies below that plane, the one along +z above it
        let left = wedge(&[[-far, -far], [far, -far], [-far, far]]);
        let above = wedge(&[[far, -far], [far, far], [-far, far]]);
        let body = op(
            &op(&flat, &left, Intersect),
            &op(&tall, &above, Intersect),
            Union,
        );
        let ends = [
            plane_at(&body, [-long, 0.0, 0.0], [1.0, 0.0, 0.0]),
            plane_at(&body, [0.0, 0.0, long], [0.0, 0.0, 1.0]),
        ];
        let made = shell(
            &body,
            &ends,
            mm(-wall),
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let want = PI * (r * r - (r - wall) * (r - wall)) * 2.0 * long;
        holds(
            &format!("radius {r}, wall {wall}"),
            &made,
            6,
            want,
            1e-6 * want,
        );
    }
}
