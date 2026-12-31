// Written for solidcorex. Apache-2.0.
//! A cut whose front plane stands on, or a hair off, the edge where a twisted leg leaves its
//! block (the pin's #36755): a block with a loft on top, from a rectangle to the same rectangle
//! turned 5 degrees about its centre, cut by a box standing on the block's top. The leg's wall
//! runs through the plane along a line up from that edge; with the plane off the edge by less
//! than the resolution the two meet along a hyperbola that turns beside the edge.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Findings, Scope, Undecided, Why};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{sin_cos, tan};
use scx_surface::Surface;

use crate::sc_b12::{at, extrude_xy, frame, mm, polygon};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// What the box takes of the leg: at height `30 s` the leg's back wall is the line
/// `y - 21 = s sin(5) (c - (x - 47.25 - 10.5 s sin(5)) / k)`, `k = 1 - s + s cos(5)`,
/// `c = -10.5 tan(2.5)`, and what stands behind the plane `y = 21 + off` over the box's `x` is a
/// triangle or a trapezium. Summed by the midpoint rule, finest at the foot.
fn behind(off: f64) -> f64 {
    let a = 5f64.to_radians();
    let (sa, ca) = sin_cos(a);
    let c = -10.5 * tan(a / 2.0);
    let area = |s: f64| {
        let k = 1.0 - s + s * ca;
        let out = |x: f64| s * sa * (c - (x - 47.25 - 10.5 * s * sa) / k) - off;
        let (l, r) = (out(37.25), out(57.25));
        if l <= 0.0 {
            0.0
        } else if r >= 0.0 {
            0.5 * (l + r) * 20.0
        } else {
            0.5 * l * l * k / (s * sa)
        }
    };
    let n = 200_000;
    let to = |i: i32| {
        let t = f64::from(i) / f64::from(n);
        t * t * t
    };
    30.0 * (0..n)
        .map(|i| area(0.5 * (to(i) + to(i + 1))) * (to(i + 1) - to(i)))
        .sum::<f64>()
}

/// Whether all the check leaves open is one question, at its allowance: whether the leg's back wall
/// crosses the cut's front. The front stands within the resolution of the block's side `y = 21` below
/// it, and is one face with it: that plane, or the tool's, from under the block's top to over it.
fn open_at_front(body: &Brep, report: &Findings, off: f64) -> bool {
    let [
        Undecided::FacesCross {
            a,
            b,
            why: Why::AtAllowance,
            ..
        },
    ] = report.undecided.as_slice()
    else {
        return false;
    };
    let is_front = |f| {
        body.face(f).is_some_and(|f| {
            let on = match f.surface() {
                Surface::Plane(p) => {
                    let at = p.frame();
                    let y = at.origin().y - 21.0;
                    at.z().as_vec().y.abs() > 0.999_999 && y.abs() <= off.abs() + 1e-9
                }
                _ => false,
            };
            let z = f.uses().map(|u| u.start().point().z);
            on && z.fold(0.0, f64::max) > 79.0
        })
    };
    // Of the leg's four twisted walls the back one alone has its middle by `y = 21`.
    let is_wall = |f| {
        body.face(f).is_some_and(|f| match f.surface() {
            s @ Surface::Nurbs(n) => (s.point(n.domain().mid()).y - 21.0).abs() < 0.1,
            _ => false,
        })
    };
    report.list.is_empty() && (is_front(*a) && is_wall(*b) || is_front(*b) && is_wall(*a))
}

#[test]
fn a_cut_a_hair_off_a_body_edge_below_a_twisted_wall() {
    let block = [
        [0.0, 0.0],
        [94.5, 0.0],
        [94.5, 20.0],
        [57.25, 21.0],
        [37.25, 21.0],
        [0.0, 20.0],
    ];
    let block = extrude_xy(polygon(&block), 0.0, 50.0);
    let (sa, ca) = sin_cos(5f64.to_radians());
    let corners = [[-23.5, -10.5], [23.5, -10.5], [23.5, 10.5], [-23.5, 10.5]];
    let low = corners.map(|[u, v]| [47.25 + u, 10.5 + v]);
    let high = corners.map(|[u, v]| [47.25 + u * ca + v * sa, 10.5 - u * sa + v * ca]);
    let body = under(Proofs::Prove, |cx| {
        let sections = [
            Section::new(at([0.0, 0.0, 50.0]), polygon(&low)),
            Section::new(at([0.0, 0.0, 80.0]), polygon(&high)),
        ];
        let leg = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        boolean(&block, &leg, BooleanOp::Union, cx).unwrap().body
    });
    let before = 1947.25 * 50.0 + 47.0 * 21.0 * 30.0 * (2.0 + ca) / 3.0;
    let mut wrong = Vec::new();
    let offs = [
        0.0, 1e-9, 1e-7, 5e-7, 9e-7, 2e-6, 5e-6, 9e-6, 1.1e-5, 1.5e-5, -1e-7, -5e-7, -9e-7, -5e-6,
        -9e-6, -1.5e-5,
    ];
    // Under Sample the surfaces' contact beside the edge is a corner of the crossing, or the curve goes
    // by it, by the radius it turns on against the smaller face: these stand below, between and above
    // that limit for a front 35 high and for one 75 high, which leaves the crossing where it is.
    let near = [2e-8, 4e-8, 5e-8, -2.4e-8, -4.8e-8, -5.4e-8];
    let near = near.iter().flat_map(|&off| [(off, 35.0), (off, 75.0)]);
    for (off, high) in offs.map(|off| (off, 35.0)).into_iter().chain(near) {
        let tool = under(Proofs::Prove, |cx| {
            let foot = frame([37.25, 21.0 + off, 50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let size = [20.0, 9.0 - off, high].map(mm);
            scx_make::block(&foot, size, cx).unwrap().body
        });
        let want = before - behind(off);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = under(proofs, |cx| boolean(&body, &tool, BooleanOp::Subtract, cx));
            let made = match made {
                Ok(d) => d.body,
                Err(e) => {
                    wrong.push(format!("{off:e} {high} {proofs:?}: {e:?}"));
                    continue;
                }
            };
            let report = under(Proofs::Prove, |cx| {
                scx_check::check(&made, cx, Scope::Full).unwrap()
            });
            let got = volume(
                &made,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            // Prove's own contact, a corner at each of these, under the high front: the body is right,
            // but the check cannot decide on the leg's wall against the front (docs/88, PF7890, open).
            let left = proofs == Proofs::Prove && high > 35.0 && off < 0.0;
            let clean = report.is_clean() || left && open_at_front(&made, &report, off);
            // A plane within the resolution of the edge may take the edge's place: the cut's
            // front is 20 wide and 30 high.
            if !clean || (got - want).abs() > 600.0 * off.abs() + 1e-4 {
                wrong.push(format!(
                    "{off:e} {high} {proofs:?}: volume off by {:e}, {report:?}",
                    got - want
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
