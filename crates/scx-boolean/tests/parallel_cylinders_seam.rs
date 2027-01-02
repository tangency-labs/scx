// Written for solidcorex. Apache-2.0.
//! Two parallel cylinders touching along a line, the second's seam beside it (PF3885, the
//! cylinder-against-cylinder half of PF3445).
//!
//! `A`: radius `r1` 12.5 on the z axis over z 0..10, its seam turned to `sa` (0: on the ruling
//! the two touch at; a quarter turn: away from it; half the lens's half angle `alpha` on `A`,
//! or `+-alpha`, a chord end: beside the ruling, where with `B`'s seam at `f = -1/2`, `-1`,
//! `+1` the two seams stand at the same depth, neither on the ruling, and neither is the line). `B`: radius `r2` (12.5 or 5) over z 2..8,
//! its axis at `(d, 0)` with `d = r1 + r2 - depth`, so the two overlap in a lens `depth` deep
//! whose chord `B` sees at the half angle `beta` from its axis; `B`'s seam turned to
//! `pi + f beta`: `f = 0` on the ruling, `+-1/2` inside the lens, `+-1` on a chord end, 1.5 and 2
//! just outside it (still within coincidence of `A`'s wall at the thin depths), 3 past that.
//!
//! A depth under the coincidence (1e-5) is a line touch (the 12-12 depth ruling): the union is
//! two solids at an edge of four fins (D5, PF3356), the lens is gone from the common part
//! (Brett 12-12, PF3173: empty, named and recorded over the lens's closed form), and the
//! differences are the operands, wherever either seam stands. Before PF3885 the seam inside
//! the lens or on a chord end gave one solid (its lying piece and the rim stretches split the
//! touch), just outside it `Defect(Build)`, and the common part refused
//! `ThinnerThanResolution` where other seams gave empty. Before PF3978 the same held with
//! `A`'s seam inside the lens and `B`'s elsewhere (only one side's seam was dropped): the union
//! one solid up to the crevice's volume over the operands, or `NonManifold`. At 2e-5 the lens
//! is real: every op builds its closed form.
//!
//! The closed forms: the lens is the circles' overlap (two circular segments) times the
//! common height 6; the union, each difference and the common part follow from it.
//!
//! `B` leaning a hair (PF4035, [`leaned`]) keeps the touch a line where the overlap stays under
//! the coincidence all along its height.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R1: f64 = 12.5;
const HIGH: f64 = 6.0;
/// The coincidence of the made cylinders (the resolution's default zone).
const COINCIDENCE: f64 = 1e-5;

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

/// `t - sin t cos t`: a circular segment's area over the radius squared, `t` its half angle.
/// Under half a radian it is summed as its series, `sum (-1)^(k+1) 4^k t^(2k+1) / (2k+1)!`
/// (from `2/3 t^3`), whose terms fall by at least `t^2 / 5` each: the direct difference
/// cancels all but `2/3 t^2` of `t`, which at the thin depths here (`t` near 1e-5) leaves
/// nothing of the segment.
fn segment(t: f64) -> f64 {
    if t > 0.5 {
        return t - fmath::sin(t) * fmath::cos(t);
    }
    let (mut sum, mut term, mut k) = (0.0_f64, 2.0 / 3.0 * t * t * t, 1.0);
    while term.abs() > f64::EPSILON * sum.abs() {
        sum += term;
        term *= -4.0 * t * t / ((2.0 * k + 2.0) * (2.0 * k + 3.0));
        k += 1.0;
    }
    sum
}

/// The area two circles of radii `r1`, `r2` with centres `d` apart share (each centre on its
/// own side of the common chord, as for every pair here): two segments of half width `w`,
/// `w^2 = h (d + r1 - r2) (d - r1 + r2) (d + r1 + r2) / (2d)^2` with `h = r1 + r2 - d` the
/// lens's depth, each half angle `asin(w / r)`. Read from `h` and the segments' series, not
/// as the difference of the sectors and the kite: at r 50/3 and depth 1e-7 that difference
/// (two terms near 0.04 for a lens of 1e-10) kept only rounding, 2.3e-7 for a lens volume of
/// 6.0e-10 (lens-bound-1, PF4011).
fn lens(r1: f64, r2: f64, d: f64) -> f64 {
    let h = r1 + r2 - d;
    if h <= 0.0 {
        return 0.0;
    }
    let w = (h * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt() / (2.0 * d);
    r1 * r1 * segment(fmath::asin(w / r1)) + r2 * r2 * segment(fmath::asin(w / r2))
}

/// `A`, `B` and the lens's volume.
fn operands(r1: f64, r2: f64, depth: f64, sa: f64, f: f64) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let d = r1 + r2 - depth;
    let beta = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).min(1.0));
    let s = PI + f * beta;
    let za = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(sa), fmath::sin(sa), 0.0),
    )
    .unwrap();
    let zb = Frame::new(
        Point3::new(d, 0.0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(s), fmath::sin(s), 0.0),
    )
    .unwrap();
    let a = made::cylinder(&za, Length::from_mm(r1), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let b = made::cylinder(&zb, Length::from_mm(r2), Length::from_mm(HIGH), &doc)
        .unwrap()
        .body;
    (a, b, lens(r1, r2, d) * HIGH)
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    contacts: Contacts,
) -> Result<Result<Done<NoItems>, String>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    // An empty result has no body to hold to the contract ([`crate::x::gone`] checks it).
    if done.body.faces().next().is_none() {
        return Ok(Ok(done));
    }
    Ok(scx_check::contract(&done.body, &mut cx, contacts)
        .map(|_| done)
        .map_err(|e| format!("{e:?}")))
}

#[test]
fn parallel_cylinders_touching_beside_a_seam_read_alike_wherever_the_seams_stand() {
    // A's seam on the ruling or a quarter turn off it, with B's anywhere
    let everywhere: &'static [f64] = &[0.0, 0.5, -0.5, 1.0, -1.0, 1.5, 2.0, 3.0];
    read_alike(|_| vec![(0.0, everywhere), (FRAC_PI_2, everywhere)]);
}

/// PF3978: A's seam beside the ruling inside the lens (half its half angle `alpha` off, or on
/// a chord end either side), with B's anywhere: on the ruling, inside the lens on either side
/// (at the mirror point both seams stand off the ruling at the same depth, neither the line;
/// on the same side the farther one's rim stretches run through the nearer's end), on a chord
/// end, or past the lens. One test for each of A's seams, so they run side by side.
const BESIDE: &[f64] = &[0.0, 0.25, 0.5, -0.5, 1.0, -1.0, 1.5, -1.5, 2.0, 3.0];

#[test]
fn parallel_cylinders_touching_with_a_seam_half_way_inside_the_lens_read_alike() {
    read_alike(|alpha| vec![(0.5 * alpha, BESIDE)]);
}

#[test]
fn parallel_cylinders_touching_with_a_seam_on_a_chord_end_read_alike() {
    read_alike(|alpha| vec![(alpha, BESIDE)]);
}

#[test]
fn parallel_cylinders_touching_with_a_seam_on_the_other_chord_end_read_alike() {
    read_alike(|alpha| vec![(-alpha, BESIDE)]);
}

/// A touch beside a seam pays for its look at the joined points (#4894): the work reported is what
/// the union needs, and every smaller grant ends as spent, never as another answer.
#[test]
fn a_touch_beside_a_seam_needs_the_work_it_reports() {
    let depth = 6e-6;
    let d = R1 + R1 - depth;
    let alpha = fmath::acos((d / (2.0 * R1)).min(1.0));
    for (sa, f) in [(alpha, 2.0), (0.5 * alpha, 2.0), (FRAC_PI_2, 0.5)] {
        let (a, b, _) = operands(R1, R1, depth, sa, f);
        let run = |mut cx: PlainCx| {
            let doc = Document::default();
            boolean(&a, &b, BooleanOp::Union, &mut cx.cx(&doc)).map(|d| d.report.work)
        };
        let work = run(PlainCx::new()).unwrap();
        assert_eq!(run(PlainCx::with_budget(work)).unwrap(), work);
        for grant in 0..work {
            let short = run(PlainCx::with_budget(grant));
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{grant} of {work}: {short:?}"
            );
        }
    }
}

/// Every op on A and B at radii 12.5/12.5 and 12.5/5, depths 2e-6, 6e-6, 9e-6 (a touch) and
/// 2e-5 (a real lens), A's seam at each `sa` and B's at each `f beta` that `seams` gives for
/// the lens's half angle `alpha` on A.
fn read_alike(seams: impl Fn(f64) -> Vec<(f64, &'static [f64])>) {
    let mut bad = Vec::new();
    for r2 in [12.5, 5.0] {
        for depth in [2e-6, 6e-6, 9e-6, 2e-5] {
            let thin = depth < COINCIDENCE;
            let d = R1 + r2 - depth;
            let alpha = fmath::acos(((d * d + R1 * R1 - r2 * r2) / (2.0 * d * R1)).min(1.0));
            for (sa, fs) in seams(alpha) {
                for &f in fs {
                    let (a, b, cap) = operands(R1, r2, depth, sa, f);
                    let (va, vb) = (vol(&a), vol(&b));
                    // a lens thinner than the coincidence is a touch: the union holds the line
                    // as an edge of four fins (strict radial order), and every volume stands
                    // off by up to the lens
                    let (contacts, slack) = if thin {
                        (Contacts::Radial, cap + 1e-7)
                    } else {
                        (Contacts::Refused, 1e-7)
                    };
                    let cases = [
                        (&a, &b, BooleanOp::Union, va + vb - cap, "union"),
                        (&b, &a, BooleanOp::Union, va + vb - cap, "union flipped"),
                        (&a, &b, BooleanOp::Subtract, va - cap, "a less b"),
                        (&b, &a, BooleanOp::Subtract, vb - cap, "b less a"),
                        (&a, &b, BooleanOp::Intersect, cap, "common"),
                        (&b, &a, BooleanOp::Intersect, cap, "common flipped"),
                    ];
                    for (x, y, op, want, what) in cases {
                        let tag = format!("r2 {r2} depth {depth:e} sa {sa} f {f} {what}");
                        match run(x, y, op, contacts) {
                            Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                            Ok(Ok(done)) if done.body.faces().next().is_none() => {
                                // Only the thin lens alone may be gone.
                                if !thin || op != BooleanOp::Intersect {
                                    bad.push(format!("{tag}: empty"));
                                }
                                crate::x::gone(&done, want, &tag);
                            }
                            Ok(Ok(done)) => {
                                let body = done.body;
                                let got = vol(&body);
                                let solids = body.regions().filter(|r| r.is_solid()).count();
                                let fours = body.edges().filter(|e| e.fins().len() == 4).count();
                                println!(
                                    "{tag}: built {got} (want {want}), {solids} solids, {fours} four-fin"
                                );
                                if thin && op == BooleanOp::Union && (solids, fours) != (2, 1) {
                                    bad.push(format!(
                                        "{tag}: {solids} solids, {fours} four-fin edges"
                                    ));
                                }
                                if thin && op == BooleanOp::Intersect {
                                    bad.push(format!("{tag}: built a lens under the resolution"));
                                }
                                if (got - want).abs() > slack {
                                    bad.push(format!("{tag}: {got}, want {want}"));
                                }
                            }
                            Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// PF4011: a wide cylinder (r 50) and a narrow one (r 3) overlapping 1e-7 deep, either seam
/// anywhere on the reviewer's grid (A's on the ruling, a quarter turn off, at half the lens's
/// half angle or on a chord end; B's on the ruling, inside the lens, on a chord end or past
/// it): the common part is the lens alone, gone, named, and recorded with a bound no less
/// than its closed form, 6.0e-10 (in both orders). The fix round read 28 of these records as
/// short of 2.3e-7: that figure was the sectors-less-kite difference's rounding, not the lens
/// ([`lens`]); the records (area times the zone, about 1.0e-7..1.4e-7 with A's seam a quarter
/// turn off, 3.5e-3 with it on the ruling) hold it.
#[test]
fn a_thin_lens_between_a_wide_and_a_narrow_cylinder_is_recorded_over_its_volume() {
    let (r1, r2, depth): (f64, f64, f64) = (50.0, 3.0, 1e-7);
    let d = r1 + r2 - depth;
    let alpha = fmath::acos(((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).min(1.0));
    let mut bad = Vec::new();
    for sa in [0.0, FRAC_PI_2, 0.5 * alpha, alpha, -alpha] {
        for f in [0.0, 0.25, 0.5, -0.5, 1.0, -1.0, 1.5, -1.5, 2.0, 3.0] {
            let (a, b, cap) = operands(r1, r2, depth, sa, f);
            assert!(cap > 5.9e-10 && cap < 6.1e-10, "lens {cap}");
            for (x, y, what) in [(&a, &b, "common"), (&b, &a, "common flipped")] {
                let tag = format!("r 50/3 depth 1e-7 sa {sa} f {f} {what}");
                match run(x, y, BooleanOp::Intersect, Contacts::Radial) {
                    Ok(Ok(done)) if done.body.faces().next().is_none() => {
                        let bound = crate::x::removed_bound(&done);
                        if crate::x::removed_named(&done) == 0 || bound < cap {
                            bad.push(format!("{tag}: bound {bound:e} < {cap:e}"));
                        }
                    }
                    Ok(Ok(_)) => bad.push(format!("{tag}: built a lens under the resolution")),
                    Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                    Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// `A`, and `B` leaning by `t` about the y axis (its axis `(sin t, 0, cos t)`, its middle
/// height on `(d, 0, 5)`), with the lens's volume: the overlap's depth runs `depth - s sin t`
/// a height `s` along `B`'s axis from its middle, each section's lens read as the parallel
/// pair's ([`lens`]) and summed over the height (the midpoint rule, 600 slices; where the
/// depth reaches 0 inside the height the lens ends there).
fn leaned(r1: f64, r2: f64, depth: f64, sa: f64, f: f64, t: f64) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let d = r1 + r2 - depth;
    let beta = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).min(1.0));
    let s = PI + f * beta;
    let za = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(sa), fmath::sin(sa), 0.0),
    )
    .unwrap();
    let z = Vec3::new(fmath::sin(t), 0.0, fmath::cos(t));
    let x0 = Vec3::new(fmath::cos(s), fmath::sin(s), 0.0);
    let zb = Frame::new(
        Point3::new(d, 0.0, 5.0) - z * (0.5 * HIGH),
        z,
        x0 - z * x0.dot(z),
    )
    .unwrap();
    let a = made::cylinder(&za, Length::from_mm(r1), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let b = made::cylinder(&zb, Length::from_mm(r2), Length::from_mm(HIGH), &doc)
        .unwrap()
        .body;
    let n = 600;
    let cap = (0..n)
        .map(|i| {
            let h = HIGH * ((f64::from(i) + 0.5) / f64::from(n) - 0.5);
            lens(r1, r2, d + h * fmath::sin(t))
        })
        .sum::<f64>()
        * HIGH
        / f64::from(n);
    (a, b, cap)
}

/// PF4035: two cylinders as above, `B` leaning `+-1e-6`, overlapping `1e-6` or `5e-6` deep
/// at its middle height, so `3e-6` more or less at its ends and under the coincidence all
/// along, either seam on the reviewer's grid (A's on the ruling, a quarter turn off, at half
/// the lens's half angle or on a chord end; B's on the ruling, inside the lens, on a chord
/// end or past it). The lens is a touch along a line, as the parallel pair's: the common
/// part is gone, named and recorded with a bound no less than its closed form in both
/// orders, and each difference is its operand within the lens. Before PF4035 the
/// Miller-Goldman planes of so slight a lean were rounding (their ellipses 0.2 mm off the
/// walls): `A` first refused `Defect(LooseSection)` every time, `B` first came back empty
/// unnamed, short, refused `ThinnerThanResolution` or built.
#[test]
fn cylinders_leaning_a_hair_touch_along_a_line_in_either_order() {
    let mut bad = Vec::new();
    for r2 in [12.5, 5.0] {
        for depth in [1e-6, 5e-6] {
            let d = R1 + r2 - depth;
            let alpha = fmath::acos(((d * d + R1 * R1 - r2 * r2) / (2.0 * d * R1)).min(1.0));
            let seams = [
                (0.0, [0.0, 0.5, -0.5, 1.0, 2.0, 3.0].as_slice()),
                (FRAC_PI_2, [0.0, 1.0, 2.0, 3.0].as_slice()),
                (0.5 * alpha, [0.0, -0.5].as_slice()),
                (alpha, [0.0, -1.0].as_slice()),
            ];
            for t in [1e-6, -1e-6] {
                for (sa, fs) in seams {
                    for &f in fs {
                        let (a, b, cap) = leaned(R1, r2, depth, sa, f, t);
                        let (va, vb) = (vol(&a), vol(&b));
                        let cases = [
                            (&a, &b, BooleanOp::Subtract, va - cap, "a less b"),
                            (&b, &a, BooleanOp::Subtract, vb - cap, "b less a"),
                            (&a, &b, BooleanOp::Intersect, cap, "common"),
                            (&b, &a, BooleanOp::Intersect, cap, "common flipped"),
                        ];
                        for (x, y, op, want, what) in cases {
                            let tag =
                                format!("r2 {r2} depth {depth:e} lean {t:e} sa {sa} f {f} {what}");
                            match run(x, y, op, Contacts::Radial) {
                                Ok(Ok(done)) if done.body.faces().next().is_none() => {
                                    if op != BooleanOp::Intersect {
                                        bad.push(format!("{tag}: empty"));
                                    }
                                    let bound = crate::x::removed_bound(&done);
                                    if crate::x::removed_named(&done) == 0 || bound < cap {
                                        bad.push(format!("{tag}: bound {bound:e} < {cap:e}"));
                                    }
                                }
                                Ok(Ok(_)) if op == BooleanOp::Intersect => {
                                    bad.push(format!("{tag}: built a lens under the resolution"));
                                }
                                Ok(Ok(done)) => {
                                    let got = vol(&done.body);
                                    if (got - want).abs() > cap + 1e-7 {
                                        bad.push(format!("{tag}: {got}, want {want}"));
                                    }
                                }
                                Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                                Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// `A` (radius `r1`, height `ha`) and `B` (radius `r2`, height `hb`) leaning `t` towards
/// `phi` from `A`'s axis (`phi` 0: in the plane of the axes; a quarter turn: across the line
/// of centres), overlapping `depth` at `B`'s middle, with the lens's volume summed over `B`'s
/// height as in [`leaned`] (2000 slices).
fn tilted(
    radii: [f64; 2],
    depth: f64,
    t: f64,
    phi: f64,
    heights: [f64; 2],
    sa: f64,
    f: f64,
) -> (Brep, Brep, f64) {
    tilted_at(Point3::ORIGIN, radii, depth, t, phi, heights, sa, f)
}

/// [`tilted`], `A`'s base centre at `o` (a far frame rounds the same pair differently).
#[expect(clippy::too_many_arguments, reason = "the pair's parameters")]
fn tilted_at(
    o: Point3,
    [r1, r2]: [f64; 2],
    depth: f64,
    t: f64,
    phi: f64,
    [ha, hb]: [f64; 2],
    sa: f64,
    f: f64,
) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let d = r1 + r2 - depth;
    let beta = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).min(1.0));
    let s = PI + f * beta;
    let za = Frame::new(
        o,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(sa), fmath::sin(sa), 0.0),
    )
    .unwrap();
    let st = fmath::sin(t);
    let z = Vec3::new(st * fmath::cos(phi), st * fmath::sin(phi), fmath::cos(t));
    let x0 = Vec3::new(fmath::cos(s), fmath::sin(s), 0.0);
    let mid = o + Vec3::new(d, 0.0, 0.5 * ha);
    let zb = Frame::new(mid - z * (0.5 * hb), z, x0 - z * x0.dot(z)).unwrap();
    let a = made::cylinder(&za, Length::from_mm(r1), Length::from_mm(ha), &doc)
        .unwrap()
        .body;
    let b = made::cylinder(&zb, Length::from_mm(r2), Length::from_mm(hb), &doc)
        .unwrap()
        .body;
    let n = 2000;
    let cap = (0..n)
        .map(|i| {
            let h = hb * ((f64::from(i) + 0.5) / f64::from(n) - 0.5);
            let q = Vec3::new(d, 0.0, 0.0) + z * h;
            lens(r1, r2, (q.x * q.x + q.y * q.y).sqrt())
        })
        .sum::<f64>()
        * hb
        / f64::from(n);
    (a, b, cap)
}

/// PF4035 (lean-lens-fix-2): cylinders leaning a hair in the plane of their axes (1e-6 over a
/// height of 6, 1e-7 over 60), radii 12.5/5, 3/50 and 50/3, overlapping 3e-6 at `B`'s middle,
/// `A`'s seam on the touch line or a quarter turn off it. Each difference is its operand within
/// the lens's bound and the lens is named: where `A`'s seam lies on the touch line no section
/// is left to read it from, and the seam stands for it (`removed::seam_lines`); a difference
/// keeps one side of the lens and not the other, a dent whose void is filled
/// (`Removal::Closed`). The common part is gone, named, with a bound no less than the lens.
/// Before, those differences came back unnamed, or named over a strip of the lens alone (a
/// bound of 2.0e-6 for a lens of 3.6e-6).
#[test]
fn a_hair_leaning_lens_is_named_by_every_difference() {
    let mut bad = Vec::new();
    for (t, [ha, hb]) in [(1e-6, [10.0, 6.0]), (1e-7, [100.0, 60.0])] {
        for radii in [[12.5, 5.0], [3.0, 50.0], [50.0, 3.0]] {
            for sa in [0.0, FRAC_PI_2] {
                let (a, b, cap) = tilted(radii, 3e-6, t, 0.0, [ha, hb], sa, 0.5);
                let (va, vb) = (vol(&a), vol(&b));
                let cases = [
                    (&a, &b, BooleanOp::Subtract, va - cap, "a less b"),
                    (&b, &a, BooleanOp::Subtract, vb - cap, "b less a"),
                    (&a, &b, BooleanOp::Intersect, cap, "common"),
                    (&b, &a, BooleanOp::Intersect, cap, "common flipped"),
                ];
                for (x, y, op, want, what) in cases {
                    let tag = format!("lean {t:e} r {radii:?} sa {sa} {what}");
                    match run(x, y, op, Contacts::Radial) {
                        Ok(Ok(done)) => {
                            let bound = crate::x::removed_bound(&done);
                            let named = crate::x::removed_named(&done);
                            let got = if done.body.faces().next().is_none() {
                                0.0
                            } else {
                                vol(&done.body)
                            };
                            if named == 0 || (got - want).abs() > bound + 1e-7 {
                                bad.push(format!(
                                    "{tag}: {got}, want {want}, named {named} bound {bound:e}"
                                ));
                            }
                        }
                        Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                        Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// PF4035 (lean-lens-fix-2): cylinders crossed 1e-4 across the line of centres over a height
/// of 60, standing 0.95 of the coincidence apart at `B`'s middle. The touch points turn 4.3e-3
/// round the walls over the height, past the tolerance, so no touch line is read (the general
/// method's): the common part is empty and each difference its operand, in either order.
/// Read as one line it ran across both walls' rulings and through their seams at a grazing
/// angle: `LoopSense` and `Loops` refused.
#[test]
fn cylinders_crossed_past_a_ruling_are_no_touch_line() {
    let mut bad = Vec::new();
    for radii in [[12.5, 12.5], [12.5, 5.0], [3.0, 50.0]] {
        for (sa, f) in [(0.0, 0.0), (FRAC_PI_2, 0.5)] {
            let (a, b, _) = tilted(
                radii,
                -0.95 * COINCIDENCE,
                1e-4,
                FRAC_PI_2,
                [100.0, 60.0],
                sa,
                f,
            );
            let (va, vb) = (vol(&a), vol(&b));
            let cases = [
                (&a, &b, BooleanOp::Subtract, va, "a less b"),
                (&b, &a, BooleanOp::Subtract, vb, "b less a"),
                (&a, &b, BooleanOp::Intersect, 0.0, "common"),
                (&b, &a, BooleanOp::Intersect, 0.0, "common flipped"),
            ];
            for (x, y, op, want, what) in cases {
                let tag = format!("r {radii:?} sa {sa} f {f} {what}");
                match run(x, y, op, Contacts::Radial) {
                    Ok(Ok(done)) => {
                        let got = if done.body.faces().next().is_none() {
                            0.0
                        } else {
                            vol(&done.body)
                        };
                        if (got - want).abs() > 1e-7 {
                            bad.push(format!("{tag}: {got}, want {want}"));
                        }
                    }
                    Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                    Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// PF4183: cylinders 12.5 and 12.5 leaning a hair in the plane of their axes (1e-6 either way
/// over a height of 6, 1e-7 over 60), overlapping 0.95 of the coincidence at the deepest or
/// 3e-6 at `B`'s middle (so 6e-6 at one rim, closing to a touch at the other), `A`'s seam on
/// the touch line and `B`'s at twice the lens's half angle, at the origin and 5000 off. The
/// union keeps the lens as its crossing (PF4035): one solid, Full clean, its volume the
/// operands' less the lens, to within the lens's volume. Before, `B` first refused every one:
/// `Defect(Classify)` where the lens strip's middle lay on `A`'s seam and its box stood off
/// `A`'s wall by its sagitta, `Defect(Build)` where the walk round a crossing's tangent point
/// took the lens's far crossing first (the far frame); `A` first did too, for the shorter pair.
/// `A` first over the height of 60 still builds two solids, as main does (PF4087).
#[test]
fn a_union_keeps_a_hair_leaning_lens_on_a_seam_as_one_solid() {
    let mut bad = Vec::new();
    for o in [Point3::ORIGIN, Point3::new(5000.0, -5000.0, 4000.0)] {
        for (t, [ha, hb]) in [
            (1e-6, [10.0, 6.0]),
            (-1e-6, [10.0, 6.0]),
            (1e-7, [100.0, 60.0]),
        ] {
            let swing = 0.5 * hb * fmath::sin(t).abs();
            for depth in [0.95 * COINCIDENCE - swing, 3e-6] {
                let (a, b, cap) = tilted_at(o, [R1, R1], depth, t, 0.0, [ha, hb], 0.0, 2.0);
                let want = vol(&a) + vol(&b) - cap;
                let orders: &[_] = if hb > 10.0 {
                    &[(&b, &a, "b first")]
                } else {
                    &[(&b, &a, "b first"), (&a, &b, "a first")]
                };
                for &(x, y, what) in orders {
                    let tag = format!("at {o:?} lean {t:e} depth {depth:e} {what}");
                    match run(x, y, BooleanOp::Union, Contacts::Radial) {
                        Ok(Ok(done)) => {
                            let solids = done.body.regions().filter(|r| r.is_solid()).count();
                            let got = vol(&done.body);
                            if solids != 1 || (got - want).abs() > cap + 1e-7 {
                                bad.push(format!("{tag}: {solids} solids, {got}, want {want}"));
                            }
                        }
                        Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                        Err(e) => bad.push(format!("{tag}: refused {e:?}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} failures: {bad:#?}", bad.len());
}

/// The pin's #35326 (tangency-labs/solidcraft#35263,
/// `two_parallel_cylinders_overlapping_by_2e_5_join_and_intersect_across_scales`): two equal
/// cylinders with common caps whose axes stand `2 r - 2e-5` apart, at radii 5 to 5000, at the
/// origin and 100 m away, the seam of one in the lens (`x`) or neither's (`y`), in either
/// order. The lens is twice the coincidence deep, so both operations build it: the closed form
/// within 1e-5 of it, as the pin's test has (the axes' distance far out is rounded to 3e-11,
/// 2e-6 of the lens).
///
/// Left out, as in the pin's test: the common part at radius 5000 with the seam in the lens.
/// It builds, but the volume's enclosure keeps zero, so the contract cannot tell the shell's
/// sign (`SignUndecided`). The pin's own answer there is invalid at the origin.
#[test]
fn a_lens_twice_the_coincidence_deep_is_built_at_every_scale() {
    let doc = Document::default();
    let mut failed = Vec::new();
    for (r, h) in [(5.0, 20.0), (50.0, 200.0), (500.0, 2e3), (5e3, 2e4)] {
        let d = 2.0 * r - 2.0 * COINCIDENCE;
        let shared = lens(r, r, d) * h;
        for base in [[0.0; 3], [1e5, -2e5, 5e4]] {
            let base = Point3::from(base);
            let rod = |by: Vec3| {
                let f = Frame::new(base + by, Vec3::Z, Vec3::X).unwrap();
                made::cylinder(&f, Length::from_mm(r), Length::from_mm(h), &doc)
                    .unwrap()
                    .body
            };
            let a = rod(Vec3::ZERO);
            for along in [Vec3::X, Vec3::Y] {
                let b = rod(along * d);
                for (op, want) in [
                    (BooleanOp::Union, 2.0 * PI * r * r * h - shared),
                    (BooleanOp::Intersect, shared),
                ] {
                    if r > 1e3 && along == Vec3::X && op == BooleanOp::Intersect {
                        continue;
                    }
                    for (order, p, q) in [("a, b", &a, &b), ("b, a", &b, &a)] {
                        let at = format!("r {r}, base {base:?}, along {along:?}, {op:?} ({order})");
                        match run(p, q, op, Contacts::Refused) {
                            Ok(Ok(done)) => {
                                let got = vol(&done.body);
                                if (got - want).abs() > 1e-5 * want {
                                    failed.push(format!("{at}: volume {got}, want {want}"));
                                }
                            }
                            other => {
                                failed.push(format!("{at}: {other:?}").chars().take(400).collect());
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{}:\n{}",
        failed.len(),
        failed.join("\n")
    );
}
