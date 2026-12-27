// Written for solidcorex. Apache-2.0.
//! Closed shells of a block with a threaded bore, the thread's groove starting on the bore's seam
//! or beside it (row `PF9743`, the thin walls of the lab's `acid_3_padded_block`). The wall moves
//! the groove's blunt start past the seam, so the seam goes on to the next edge of the groove it
//! crosses. The walls are thinner than the 0.2157 at which the grown turns meet.
//!
//! The truth is worked out from the dimensions: each flank moved by the wall is a screw sweep of
//! the moved line, the groove's ends are flat faces through the axis moved by the wall. solidcore's
//! shells hold a little more (`bug:threaded-bore-shelled-heavy-at-the-groove-s-ends`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_6, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope, Undecided, check};
use scx_local::GapCause;
use scx_make::{Screw, ScrewAxis, Turn, revolve, screw};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, shell};
use scx_planar::Region;
use scx_surface::Surface;

use crate::sc_b11::{block, cut, cylinder, frame, mm, polygon, solid_shells, vol, with_cx};

/// The bore's radius, the groove's floor, half its floor's width, where its middle starts.
const BORE: f64 = 2.4585;
const FLOOR: f64 = 3.0;
const HALF: f64 = 0.0625;
const MID: f64 = 10.6;

/// The groove about the bore's axis: pitch 1, `turns` long, starting `deg` round from the seam.
fn groove(deg: f64, turns: f64) -> Brep {
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let half = HALF + 0.7 * fmath::tan(FRAC_PI_6);
    with_cx(|cx| {
        let section = polygon(&[
            [2.3, MID - half],
            [FLOOR, MID - HALF],
            [FLOOR, MID + HALF],
            [2.3, MID + half],
        ]);
        let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
        // the section's x runs out from the bore's axis, its y up along it: the axis of the screw
        let place = frame([0.0; 3], [sin, -cos, 0.0], [cos, sin, 0.0]);
        let axis = ScrewAxis::of(&place);
        let motion = Screw {
            pitch: 1.0,
            turns,
            law: vec![],
        };
        screw(&region, &place, axis, &motion, cx).unwrap().body
    })
}

/// The block 30 x 30 x 24 with a bore from z 5 up, its seam at +x, and the groove in it.
fn threaded(deg: f64, turns: f64) -> Brep {
    let b = block([-15.0, -15.0, 0.0], [30.0, 30.0, 24.0]);
    let b = cut(&b, &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], BORE, 21.0));
    cut(&b, &groove(deg, turns))
}

/// Half the height at radius `r` of the groove grown by `w`: the flank's line, moved along the
/// normal of its screw sweep.
fn half_height(r: f64, w: f64) -> f64 {
    let (t, k) = (fmath::tan(FRAC_PI_6), 1.0 / TAU);
    // the old flank's point at `q` moves to radius `to(q).0`, which grows with `q`
    let to = |q: f64| {
        let n = (1.0 + t * t + (k / q) * (k / q)).sqrt();
        let (a, b) = (q + w * t / n, w * k / (q * n));
        let up = HALF + (FLOOR - q) * t + w / n + k * fmath::atan2(b, a);
        (fmath::hypot(a, b), up)
    };
    let (mut lo, mut hi) = (1.0, 6.0);
    for _ in 0..60 {
        let q = 0.5 * (lo + hi);
        if to(q).0 < r { lo = q } else { hi = q }
    }
    to(lo).1
}

/// The body's volume with every face moved by `w` into the material (Simpson's rule).
fn solid(w: f64, turns: f64) -> f64 {
    let (r0, r1) = (BORE + w, FLOOR + w);
    let n = 200;
    let h = (r1 - r0) / f64::from(n);
    let grown: f64 = (0..=n)
        .map(|i| {
            let r = r0 + h * f64::from(i);
            let c = if i == 0 || i == n {
                1.0
            } else {
                2.0 + 2.0 * f64::from(i % 2)
            };
            let round = TAU * turns + 2.0 * fmath::asin(w / r);
            c * h / 3.0 * r * 2.0 * half_height(r, w) * round
        })
        .sum();
    let side = 30.0 - 2.0 * w;
    side * side * (24.0 - 2.0 * w) - PI * r0 * r0 * 19.0 - grown
}

/// `f` with its proofs taken as `proofs`.
fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// What is wrong with the closed shell of `body` of wall `w`, to have the volume `want`.
fn wrong(body: &Brep, w: f64, want: f64, proofs: Proofs) -> Option<String> {
    let made = with(proofs, |cx| {
        shell(body, &[], mm(-w), Join::Extend, cx).map(|d| d.body)
    });
    let made = match made {
        Ok(made) => made,
        Err(e) => return Some(format!("{e:?}")),
    };
    let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
    if !report.is_clean() || report.class != Class::Solid {
        return Some(format!("{report:?}"));
    }
    let (got, shells) = (vol(&made), solid_shells(&made));
    ((got - want).abs() >= 1e-4 || shells != 2)
        .then(|| format!("{shells} shells, volume {got} for {want}"))
}

/// Shells of threaded bodies, each by the groove's turns, its start in degrees from the seam and the
/// wall; what is wrong is listed together. A sample of the whole table, which is in docs/88.
fn table(cases: &[[f64; 3]]) {
    let mut found = Vec::new();
    for &[n, s, w] in cases {
        let body = threaded(s, n);
        let (got, whole) = (vol(&body), solid(0.0, n));
        assert!((got - whole).abs() < 1e-4, "{s} {n}: {got} for {whole}");
        let want = (whole - solid(w, n)).abs();
        if let Some(what) = wrong(&body, w, want, Proofs::Sample) {
            found.push(format!("start {s}, {n} turns, wall {w}: {what:.300}"));
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

#[test]
fn a_groove_of_a_turn_and_a_little_shells_wherever_it_starts() {
    table(&[
        [1.1, 0.0, 0.1],
        [1.1, 1e-6, 0.21],
        [1.1, -1e-6, 0.05],
        [1.1, 1.0, 0.21],
        [1.1, -1.0, 0.05],
        [1.1, 37.0, 0.1],
        [1.03, 0.0, 0.21],
        [1.03, 1.0, 0.05],
    ]);
}

#[test]
fn a_groove_of_whole_turns_shells_though_both_ends_stand_on_the_seam() {
    table(&[
        [1.0, 0.0, 0.05],
        [1.0, 1e-6, 0.21],
        [1.0, 1.0, 0.21],
        [1.0, -1.0, 0.05],
        [2.0, 0.0, 0.21],
    ]);
}

#[test]
fn a_long_groove_shells_from_the_seam() {
    table(&[[2.5, 0.0, 0.21]]);
}

/// Outward the groove shrinks and its start leaves the seam the other way.
#[test]
fn an_outward_shell_moves_the_start_the_other_way() {
    table(&[
        [1.1, 0.0, -0.1],
        [1.1, 1e-6, -0.05],
        [1.1, -1e-6, -0.05],
        [1.1, 1.0, -0.05],
        [1.5, 0.0, -0.05],
    ]);
}

/// Begun a degree before the seam, the shrunken groove's start passes the seam's own end along the
/// groove's edge, and the short arc between the two is used up. Only an arc of a circle is taken out
/// so; on the thread's edge the shell is refused by that arc's name.
#[test]
fn an_outward_shell_whose_start_passes_the_seams_end_is_refused() {
    let body = threaded(-1.0, 1.1);
    let e = with(Proofs::Sample, |cx| {
        shell(&body, &[], mm(0.05), Join::Extend, cx).map(|_| ())
    })
    .unwrap_err();
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        cause: Some(TopologyCause::Gap(GapCause::EdgeVanishes { edge })),
        ..
    }) = e
    else {
        panic!("{e:?}");
    };
    // the arc from the start, a degree before the seam, to the seam's end at y 0
    let mut at = body.edge(edge).unwrap().ends().map(|v| {
        let p = body.vertex(v).unwrap().point();
        assert!(p.x > 0.0, "{p:?}");
        p.y
    });
    at.sort_by(f64::total_cmp);
    assert!(
        at[1].abs() < 1e-9 && at[0] < -0.03 && at[0] > -0.06,
        "{at:?}"
    );
}

/// Under Prove the thread's blunt start keeps its own turn too (row `PF10145`), wherever the groove
/// starts: the shell by hand, clean in Sample. The full check under Prove finds nothing wrong and
/// may leave open whether the old floor's cylinder and a grown flank, 0.1 apart, meet (row
/// `PF9743`); no other pair.
#[test]
fn under_prove_a_thread_is_shelled_as_by_hand() {
    for deg in [0.0, 37.0] {
        let body = threaded(deg, 1.1);
        let made = with(Proofs::Prove, |cx| {
            shell(&body, &[], mm(-0.1), Join::Extend, cx).map(|d| d.body)
        })
        .unwrap_or_else(|e| panic!("start {deg}: {e:?}"));
        let want = solid(0.0, 1.1) - solid(0.1, 1.1);
        let (got, shells) = (vol(&made), solid_shells(&made));
        assert!(
            (got - want).abs() < 1e-4 && shells == 2,
            "start {deg}: {shells} shells, volume {got} for {want}"
        );
        let of = |proofs| with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
        assert!(of(Proofs::Sample).is_clean(), "start {deg}");
        let report = of(Proofs::Prove);
        assert!(report.list.is_empty(), "start {deg}: {:?}", report.list);
        // how far out the face's corners go: the old flanks end on the old floor, the grown ones on
        // the grown floor
        let out = |f: FaceId| {
            let edges = made.edges().filter(|e| e.fins().any(|x| x.face == f));
            edges
                .flat_map(scx_brep::Edge::ends)
                .map(|v| made.vertex(v).unwrap().point())
                .map(|p| fmath::hypot(p.x, p.y))
                .fold(0.0, f64::max)
        };
        let floor = |f| {
            matches!(made.face(f).unwrap().surface(),
                Surface::Cylinder(c) if (c.radius().mm() - FLOOR).abs() < 1e-9)
        };
        let flank = |f| {
            matches!(made.face(f).unwrap().surface(), Surface::Nurbs(_))
                && (out(f) - FLOOR - 0.1).abs() < 1e-4
        };
        assert!(
            report.undecided.iter().all(|u| matches!(
                *u,
                Undecided::SsiRefused { a, b, .. }
                    if (floor(a) && flank(b)) || (floor(b) && flank(a))
            )),
            "start {deg}: {:?}",
            report.undecided
        );
    }
}

/// The steps of a stair cut round the bore: where each starts and how far it runs, in degrees, and
/// the height of its foot. Each is 1 high, down to the radius `FLOOR`; 400 degrees in all, so the
/// last stands 0.6 above the first over 40.
const STEPS: [[f64; 3]; 3] = [
    [0.0, 150.0, 10.0],
    [130.0, 150.0, 10.8],
    [260.0, 140.0, 11.6],
];

/// The bored block with the stair, begun `deg` round from the bore's seam.
fn stair(deg: f64) -> Brep {
    let b = block([-15.0, -15.0, 0.0], [30.0, 30.0, 24.0]);
    let mut b = cut(&b, &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], BORE, 21.0));
    for [from, run, z] in STEPS {
        let (sin, cos) = fmath::sin_cos((deg + from).to_radians());
        let step = with_cx(|cx| {
            let section = polygon(&[[2.0, z], [FLOOR, z], [FLOOR, z + 1.0], [2.0, z + 1.0]]);
            let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
            // the region's y is the bore's axis
            let place = frame([0.0; 3], [sin, -cos, 0.0], [cos, sin, 0.0]);
            let turn = Turn::Partial {
                from: 0.0,
                to: run.to_radians(),
            };
            revolve(&region, &place, turn, cx).unwrap().body
        });
        b = cut(&b, &step);
    }
    b
}

/// The stair's body with every face moved by `w` into the material: the grown steps, less what each
/// two that follow share, over 20 degrees and 0.2 of height.
fn stair_solid(w: f64) -> f64 {
    let (r0, r1) = (BORE + w, FLOOR + w);
    // twice the integral of `r asin(w / r)`, the ends' flat faces moved by the wall
    let ends = |r: f64| r * r * fmath::asin(w / r) + w * (r * r - w * w).sqrt();
    let part = |deg: f64, high: f64| {
        let round = 0.5 * deg.to_radians() * (r1 * r1 - r0 * r0) + ends(r1) - ends(r0);
        round * (high + 2.0 * w)
    };
    let cut = STEPS.iter().map(|s| part(s[1], 1.0)).sum::<f64>() - 2.0 * part(20.0, 0.2);
    let side = 30.0 - 2.0 * w;
    side * side * (24.0 - 2.0 * w) - PI * r0 * r0 * 19.0 - cut
}

/// A groove that is no thread and has no spline in it: over one turn long, it leaves the bore one
/// seam below it and one above on one line, as a thread does, and is proved through.
#[test]
fn a_stair_round_the_bore_shells_wherever_it_starts_in_both_modes() {
    let mut found = Vec::new();
    for s in [0.0, 1e-6, -1e-6, 1.0, -1.0, 37.0] {
        let body = stair(s);
        let (got, want) = (vol(&body), stair_solid(0.0));
        assert!((got - want).abs() < 1e-6, "{s}: {got} for {want}");
        for w in [0.05, 0.1, 0.21, -0.05, -0.08] {
            let want = (stair_solid(0.0) - stair_solid(w)).abs();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                if let Some(what) = wrong(&body, w, want, proofs) {
                    found.push(format!("start {s}, wall {w}, {proofs:?}: {what:.300}"));
                }
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}
