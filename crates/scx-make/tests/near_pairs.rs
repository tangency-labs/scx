// Written for solidcorex. Apache-2.0.
//! The certified least distance of two bodies whose nearest points run along a whole line or
//! edge (row PF6170): a tube coped round another with a gap, a rod along a plate, two parallel
//! rods. Every pair of parts along the line is as near as every other, so a bound that closes
//! only as parts shrink, or a point off the line, leaves the search splitting the whole line to
//! the asked width: SolidCraft's `a_coped_t_with_a_gap_stands_off`, `a_rod_along_a_plate_...`
//! and `parallel_rods_...` each ran past 300 s. Each distance is derived from the makers'
//! values, and each search is held to a work limit (SolidCraft's is 2^28 units, which most of these
//! ran out).
//!
//! The rods are SolidCraft's own, their seam turned off the frame's axes: with the seam where
//! the rod touches, the middle of a cell falls on the line by luck and nothing is searched.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_bodyq::{BoundaryGap, faces_contact};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin_cos;
use scx_num::vector3d::Vec3;
use scx_surface::Aim;

use crate::sc_b26::{cuboid, cut, frame, mm, res, with_cx};

const GAPS: [f64; 6] = [0.0, 1e-5, 2e-5, 1e-4, 1e-2, 0.5];

/// Where SolidCraft starts a cylinder's circles, radians from its frame's x axis.
const SEAM: f64 = 0.6131;

/// A cylinder with its seam at [`SEAM`].
fn cyl(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let z = Vec3::new(axis[0], axis[1], axis[2]);
    let hint = if axis[0].abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let y = z.cross(hint).normalized().unwrap().as_vec();
    let (s, c) = sin_cos(SEAM);
    let x = y.cross(z) * c + y * s;
    with_cx(|cx| scx_make::cylinder(&frame(base, axis, [x.x, x.y, x.z]), mm(r), mm(h), cx))
        .unwrap()
        .body
}

/// The certified gap from `a` to `b` to a 64th of the resolution, as SolidCraft asks it, in at
/// most `work` units: its bracket holds `want` to within `off`, and its witness points are as
/// far apart as its upper end says.
fn certified(a: &Brep, b: &Brep, want: f64, off: f64, work: u64, what: &str) -> BoundaryGap {
    let ids = |b: &Brep| -> Vec<FaceId> { b.faces().map(scx_brep::Face::id).collect() };
    let width = res().zone().mm() / 64.0;
    let mut budget = Budget::new(work);
    let aim = Aim::Width(width);
    let g = faces_contact(a, &ids(a), b, &ids(b), aim, &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let (lo, hi) = (g.gap.lower(), g.gap.upper());
    assert!(
        lo <= want + off && want - off <= hi && hi - lo <= width,
        "{what}: {want} against [{lo}, {hi}]"
    );
    let w = g.witness.unwrap();
    let apart = w.a.point.distance(w.b.point);
    assert!(apart <= hi && hi - apart <= width, "{what}: {w:?}");
    g
}

/// [`certified`] either way round.
fn both(a: &Brep, b: &Brep, want: f64, off: f64, work: u64, what: &str) {
    certified(a, b, want, off, work, &format!("{what}, a to b"));
    certified(b, a, want, off, work, &format!("{what}, b to a"));
}

/// A tube of radii 20 and 17 from `base` along `axis`, `len` long.
fn tube(base: [f64; 3], axis: [f64; 3], len: f64) -> Brep {
    let before = [0, 1, 2].map(|i| base[i] - axis[i]);
    cut(
        &cyl(base, axis, 20.0, len),
        &cyl(before, axis, 17.0, len + 2.0),
    )
}

/// A tube H along x and a tube V square to it from its middle, V's end cut by the cylinder of
/// radius 20 + `gap` about H's axis turned by the slope `lean` in the plane of the two axes
/// about their meeting point; H starts at `x`.
fn tee(x: f64, gap: f64, lean: f64) -> (Brep, Brep) {
    let h = tube([x, 0.0, 0.0], [1.0, 0.0, 0.0], 400.0);
    let v = tube([x + 200.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100.0);
    let long = (1.0 + lean * lean).sqrt();
    let along = [1.0 / long, lean / long, 0.0];
    let cutter = cyl([x + 150.0, -50.0 * lean, 0.0], along, 20.0 + gap, 100.0);
    (h, cut(&v, &cutter))
}

/// The coped tubes took at most 56 000 units when this was written, the rods 122.
const TEE_WORK: u64 = 200_000;

/// The cope is 2 from the tube over its whole end. Its rims are splines fitted to the curves V's
/// walls and the cope meet in, so the stored bodies may come nearer by the fit (1e-6 at most
/// here).
#[test]
fn a_tube_coped_round_another_is_its_gap_away() {
    for x in [0.0, 1800.0] {
        let (h, v) = tee(x, 2.0, 0.0);
        both(
            &v,
            &h,
            2.0,
            1e-6,
            TEE_WORK,
            &format!("coped 2 off, from {x}"),
        );
    }
}

/// A tube of radius 20 or 12 coped round one of radius 20 with a gap of 2 or 0.01 (row PF8277): its walls reach past
/// the rim into the other tube, and at the small gap their cells there took more than SolidCraft's whole work limit. In
/// the frame's axes and in ones square to none. They took at most 4 300 units in the frame's when this was written.
#[test]
fn a_tube_coped_close_round_another_is_its_gap_away() {
    let sevenths = |p: [f64; 3]| p.map(|x| x / 7.0);
    let tube = |base: [f64; 3], axis: [f64; 3], r: f64, len: f64| {
        let before = [0, 1, 2].map(|i| base[i] - axis[i]);
        let bore = cyl(before, axis, r - 3.0, len + 2.0);
        cut(&cyl(base, axis, r, len), &bore)
    };
    for (x, y) in [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (sevenths([2.0, 3.0, 6.0]), sevenths([3.0, -6.0, 2.0])),
    ] {
        let across = tube(x.map(|c| -200.0 * c), x, 20.0, 400.0);
        for r in [20.0, 12.0] {
            let into = tube([0.0; 3], y, r, 100.0);
            for gap in [2.0, 0.01] {
                let coped = cut(&into, &cyl(x.map(|c| -100.0 * c), x, 20.0 + gap, 200.0));
                let what = format!("a tube of radius {r} coped {gap} off, across {x:?}");
                both(&across, &coped, gap, 1e-6, 20_000, &what);
            }
        }
    }
}

/// A rod of radius 5 square to a bore of radius 20 and inside it, from 2 to 10 off the bore's axis: nearest where the far
/// end's rim is 5 aside of the axis, `sqrt(10^2 + 5^2)` from it.
#[test]
fn a_rod_across_a_bore_is_nearest_at_its_rim() {
    let hub = cut(
        &cyl([-50.0, 0.0, 0.0], [1.0, 0.0, 0.0], 30.0, 100.0),
        &cyl([-51.0, 0.0, 0.0], [1.0, 0.0, 0.0], 20.0, 102.0),
    );
    let rod = cyl([0.0, 2.0, 0.0], [0.0, 1.0, 0.0], 5.0, 8.0);
    let want = 20.0 - 125.0_f64.sqrt();
    both(&hub, &rod, want, 1e-12, TEE_WORK, "a rod across a bore");
}

/// Coped with no gap: the end lies on the tube.
#[test]
fn a_tube_coped_onto_another_touches_it() {
    for x in [0.0, 1800.0] {
        let (h, v) = tee(x, 0.0, 0.0);
        both(&v, &h, 0.0, 0.0, TEE_WORK, &format!("coped onto, from {x}"));
    }
}

/// The cope's axis leans, so the gap runs from 2 - 5e-4 to 2 + 5e-4 along the end (40 long):
/// least where V's outer wall meets the plane of the axes on the near side, 20 from V's axis. The
/// leaning cylinder stands `22 sqrt(1 + lean^2) - 20 lean` over H's axis there.
#[test]
fn a_cope_that_leans_is_nearest_at_its_low_end() {
    let lean = 2.5e-5_f64;
    let want = 22.0 * (1.0 + lean * lean).sqrt() - 20.0 * lean - 20.0;
    for x in [0.0, 1800.0] {
        let (h, v) = tee(x, 2.0, lean);
        let what = format!("leaning, from {x}");
        both(&v, &h, want, 1e-6, TEE_WORK, &what);
        // the place, not only the distance: the gap grows by `lean` a unit along x, so a pair
        // within 2e-6 of the least is within 0.08 of the end's low side
        let w = certified(&v, &h, want, 1e-6, TEE_WORK, &what)
            .witness
            .unwrap();
        assert!((w.a.point.x - (x + 180.0)).abs() < 0.08, "{what}: {w:?}");
    }
}

const ROD_WORK: u64 = 2_000;

/// A rod lying a gap above a plate, at three sizes.
#[test]
fn a_rod_along_a_plate_is_its_gap_away() {
    for k in [0.01, 1.0, 1000.0] {
        let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0].map(|x| x * k));
        for gap in GAPS {
            let base = [15.0 * k, 20.0 * k, 30.0 * k + gap];
            let rod = cyl(base, [1.0, 0.0, 0.0], 5.0 * k, 30.0 * k);
            let what = format!("a rod {gap} above a plate, {k} times the size");
            both(&plate, &rod, gap, 1e-14 * 60.0 * k, ROD_WORK, &what);
        }
    }
}

/// Two parallel rods side by side, along z and along a line square to no axis, the second turned
/// round the first, at three sizes, at the origin and, the two smaller, 4600 radii from it. Those
/// of radius 5000 there, 2.3e7 from the origin, run out of work at every gap above 0 (row PF7349).
#[test]
fn parallel_rods_are_their_gap_apart() {
    let sevenths = |p: [f64; 3]| p.map(|x| x / 7.0);
    let round = [
        (1.0, 0.0),
        (0.6, 0.8),
        (-0.8, 0.6),
        (0.28, -0.96),
        (-0.96, -0.28),
        (0.0, 1.0),
    ];
    for (axis, side, up) in [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (
            sevenths([2.0, 3.0, 6.0]),
            sevenths([3.0, -6.0, 2.0]),
            sevenths([6.0, 2.0, -3.0]),
        ),
    ] {
        for r in [0.05, 5.0, 5000.0] {
            for far in [[0.0; 3], [100.0, -200.0, 50.0].map(|x| x * 20.0 * r)] {
                if r > 1000.0 && far != [0.0; 3] {
                    continue;
                }
                // and as SolidCraft's test has them, both seams on the side `side`
                let seamed = |at: [f64; 3]| {
                    let f = frame(at, axis, side);
                    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(4.0 * r), cx))
                        .unwrap()
                        .body
                };
                let (rod, rod_seamed) = (cyl(far, axis, r, 4.0 * r), seamed(far));
                for (gap, (c, s)) in GAPS.into_iter().zip(round) {
                    let reach = 2.0 * r + gap;
                    let base =
                        [0, 1, 2].map(|i| far[i] + (side[i] * c + up[i] * s) * reach + axis[i] * r);
                    let other = cyl(base, axis, r, 4.0 * r);
                    // the second base is rounded where it is, a few ulps a coordinate
                    let size = far.iter().fold(10.0 * r, |m, x| x.abs().max(m));
                    let what = format!("rods of radius {r}, gap {gap}, along {axis:?} at {far:?}");
                    both(&rod, &other, gap, 1e-15 * size, ROD_WORK, &what);
                    let what = format!("{what}, seams on one side");
                    both(
                        &rod_seamed,
                        &seamed(base),
                        gap,
                        1e-15 * size,
                        ROD_WORK,
                        &what,
                    );
                }
            }
        }
    }
}

/// A rod of radius 14 in a hub's bore of radius 14.3 about the same axis, both 20 long: every
/// point of the rod's side is as near the bore (row PF4795, with the coped tube above).
#[test]
fn a_rod_in_a_coaxial_bore_is_its_clearance_away() {
    for x in [0.0, 1800.0] {
        let z = [0.0, 0.0, 1.0];
        let rod = cyl([x, 0.0, 0.0], z, 14.0, 20.0);
        let hub = cut(
            &cyl([x, 0.0, 0.0], z, 25.0, 20.0),
            &cyl([x, 0.0, -1.0], z, 14.3, 22.0),
        );
        let what = format!("a rod in its bore, from {x}");
        both(&rod, &hub, 0.3, 1e-12, TEE_WORK, &what);
    }
}
