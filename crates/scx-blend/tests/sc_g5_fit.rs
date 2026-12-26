// Written for solidcorex. Apache-2.0.
//! SolidCraft's G5 blend-fit tests (row PF4427, PF4725 slice 3): the sizes scx names when it
//! refuses a round or chamfer as too large, against the pin's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    blend, block, chain, chamfer, chamfer_ask, close, cut, fillet, full_clean, p3, vol, with_cx,
};
use core::f64::consts::FRAC_PI_4;
use scx_blend::InsertError;
use scx_num::fmath;
use scx_ssi::SsiError;
use scx_surface::Surface;

/// SolidCraft `chamfer_no_size_builds.rs` (solidcore#3328): a 20 mm cube with r 2 rounds on
/// two top edges meeting at its corner (20, 0, 20), and an equal chamfer on the upright edge
/// below that corner, which ends in the rounds' corner patch. The upright edge alone builds at
/// every size, as the pin does: the pin's removed volumes (pin a10f65bfd5, row PF4725), Full
/// clean.
#[test]
fn a_chamfer_into_a_rounded_corner_builds_as_the_pin() {
    let cube = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let rounded = fillet(&cube, &[p3(10.0, 0.0, 20.0), p3(20.0, 10.0, 20.0)], 2.0).unwrap();
    full_clean(&rounded, "rounded");
    let upright = p3(20.0, 0.0, 10.0);
    for (d, pin) in [
        (1.0, 9.366839339),
        (1.9, 34.267661828),
        (1.999, 37.976277562),
        (2.0, 38.014724436),
        (2.5, 59.715135944),
        (4.0, 154.666666667),
    ] {
        let b = chamfer(&rounded, &[upright], d).unwrap_or_else(|e| panic!("d = {d}: {e}"));
        close(vol(&rounded) - vol(&b), pin, 1e-9, &format!("d = {d}"));
        full_clean(&b, &format!("d = {d}"));
    }
}

/// SolidCraft `a_round_refused_into_a_hollow_searches_for_the_largest_radius_that_fits`: the
/// 104 x 64 x 42 case over a 100 x 60 x 40 hollow, its top front edge rounded 7. The round
/// breaks through the 2 mm wall from 4 + 2√2 on; the size named is that less the pin's fit
/// margin, a thousand zones (the pin names 6.818444, scx 6.818427: the pin's root is
/// sampled, row PF4725). The named size builds Full clean at the closed form.
#[test]
fn a_round_into_a_hollow_names_the_pin_fit_less_its_margin() {
    let outer = block([-52.0, -32.0, 0.0], [52.0, 32.0, 42.0]);
    let hollow = block([-50.0, -30.0, -1.0], [50.0, 30.0, 40.0]);
    let case = cut(&outer, &hollow);
    let edge = p3(0.0, 32.0, 42.0);
    let Err(InsertError::BreaksThrough(b)) = fillet(&case, &[edge], 7.0) else {
        panic!("r 7 not refused as breaking through");
    };
    let opens = 4.0 + 2.0 * 2f64.sqrt();
    let o = b.opens().expect("closed form").mm();
    assert!((o - opens).abs() < 1e-9, "{o}");
    let fit = b.fit().expect("named").mm();
    assert!((fit - (opens - 0.01)).abs() < 1e-12, "{fit}");
    assert!((fit - 6.818444).abs() < 1e-4, "{fit}");
    let built = fillet(&case, &[edge], fit).expect("the named size builds");
    full_clean(&built, "named");
    let want = 104.0 * 64.0 * 42.0 - 100.0 * 60.0 * 40.0 - (1.0 - FRAC_PI_4) * fit * fit * 104.0;
    close(vol(&built), want, 1e-9, "named");
}

/// [163] as SolidCraft asks it: the upright edge's tangent chain (2 edges) chamfered. The pin
/// builds no size (SolidCraft's "no distance tried builds"); scx builds up to near the rounds'
/// radius, Full clean, and from there on refuses it. Beyond the pin.
/// Where the upright edge runs into the rounds' crease, that ellipse (semi-axes 2 and 2 sqrt 2)
/// bends by `1 / sqrt 2` per mm, into the corner, and each foot stands `d / sqrt 2` that way: it
/// moves on at the rate `1 - d / 2`, none at 2, and past it the chamfer folds.
#[test]
fn a_chained_chamfer_into_a_rounded_corner_builds_below_the_radius() {
    let cube = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let rounded = fillet(&cube, &[p3(10.0, 0.0, 20.0), p3(20.0, 10.0, 20.0)], 2.0).unwrap();
    let edges = chain(&rounded, &[p3(20.0, 0.0, 10.0)]);
    assert_eq!(edges.len(), 2);
    // each foot `d` along its face in the plane square to the edge (D59), integrated apart from
    // both kernels
    for (d, want) in [(1.0, 10.360_116_108), (1.9, 37.125_577), (1.99, 40.672_591)] {
        let b = blend(&rounded, &[chamfer_ask(edges.clone(), d)])
            .unwrap_or_else(|e| panic!("d = {d}: {e}"));
        if d < 1.99 {
            full_clean(&b, &format!("d = {d}"));
        } else {
            // the upright edge's flat chamfer and the corner's band are left open against each
            // other (a debt, row `PF8738`): the feet move on at the rate 0.005 there, and the
            // crossing does not read the band
            let found = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
            let band = |f| matches!(b.face(f).unwrap().surface(), Surface::Procedural(_));
            let flat = |f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_));
            // the joint the two share: the section square to the upright edge at its upper end
            let share = |a, c| {
                let mut shared = (b.edges()).filter(|e| {
                    let on = |f| e.fins().any(|fin| fin.face == f);
                    on(a) && on(c)
                });
                let at = |e: scx_brep::Edge<'_>| {
                    [e.start().point(), e.end().point()].map(|p| (p.z - 18.0).abs())
                };
                matches!((shared.next(), shared.next()), (Some(e), None)
                    if at(e).iter().all(|off| *off < 1e-5))
            };
            let known = |u: &scx_check::Undecided| match u {
                scx_check::Undecided::SsiRefused {
                    a,
                    b,
                    cause: SsiError::Procedural { .. },
                } => band(*a) != band(*b) && [*a, *b].into_iter().any(flat) && share(*a, *b),
                _ => false,
            };
            let open = &found.undecided;
            assert_eq!(found.class, scx_check::Class::Solid);
            assert!(found.list.is_empty(), "{:?}", found.list);
            assert!(open.len() <= 1 && open.iter().all(known), "{open:?}");
        }
        let removed = vol(&rounded) - vol(&b);
        assert!((removed - want).abs() < 2e-5, "d = {d}: {removed}");
    }
    for (d, name) in [
        // under the fold, but the feet all but stand still at the corner: refused until the rail
        // there is fitted right (41.035667 by the integral)
        (1.999, "trace_stands_still"),
        (2.0, "blend_too_large"),
        (2.01, "blend_too_large"),
        // SolidCraft's call: each foot starts off its face
        (4.0, "blend_unrolled"),
    ] {
        let e = blend(&rounded, &[chamfer_ask(edges.clone(), d)]).expect_err("built");
        assert_eq!(e.name(), name, "d = {d}: {e}");
    }
}

/// PF4376 sweep (32 cases, pin numbers in the coordinator's sweep notes): torus(20, rt) ∩
/// {z <= h} ∩ cylinder((cx, 0), rc); the top's outer torus arc (r1) and the cylinder's top arc
/// (r2) meet at convex turns whose walls (torus, cylinder) no plane mirrors. Printed per turn
/// choice; where scx builds, its removed volume is the pin's.
#[test]
#[ignore = "sweep, run on demand"]
fn curved_wall_turn_sweep() {
    use crate::sc::b3::{edges_at, frame, mm, op, round_ask};
    use scx_boolean::BooleanOp;
    use scx_num::vector3d::Vec3;
    for rt in [8.0, 10.0] {
        for h in [3.0, 6.0] {
            for cx in [12.0, 18.0] {
                for rc in [22.0, 26.0] {
                    let f0 = frame(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
                    let torus = with_cx(|c| scx_make::torus(&f0, mm(20.0), mm(rt), c))
                        .unwrap()
                        .body;
                    let slab = block([-60.0, -60.0, -40.0], [60.0, 60.0, h]);
                    let fc = frame(p3(cx, 0.0, -40.0), Vec3::Z, Vec3::X);
                    let cyl = with_cx(|c| scx_make::cylinder(&fc, mm(rc), mm(80.0), c))
                        .unwrap()
                        .body;
                    let b = op(
                        &op(&torus, &slab, BooleanOp::Intersect),
                        &cyl,
                        BooleanOp::Intersect,
                    );
                    let ro = 20.0 + (rt * rt - h * h).sqrt();
                    let cv = (ro * ro - cx * cx - rc * rc) / (2.0 * cx * rc);
                    let (vx, vy) = (cx + rc * cv, rc * (1.0 - cv * cv).sqrt());
                    let tv = fmath::atan2(vy, vx) * 0.5;
                    let c = (400.0 - cx * cx - rc * rc) / (2.0 * cx * rc);
                    let p1 = p3(ro * fmath::cos(tv), ro * fmath::sin(tv), h);
                    let p2 = p3(cx + rc * c, rc * (1.0 - c * c).sqrt(), h);
                    for (r1, r2) in [(2.0, 2.0), (2.0, 1.5)] {
                        // both halves of each arc (the pin splits them at its seams)
                        let m = |q: scx_num::vector3d::Point3| p3(q.x, -q.y, q.z);
                        let mut one = edges_at(&b, &[p1, m(p1)]);
                        one.dedup();
                        let mut two = edges_at(&b, &[p2, m(p2)]);
                        two.dedup();
                        let asks = [round_ask(one, r1), round_ask(two, r2)];
                        let before = vol(&b);
                        for turn in [
                            scx_blend::TurnChoice::Auto,
                            scx_blend::TurnChoice::Mitre,
                            scx_blend::TurnChoice::Swept,
                        ] {
                            let opts = scx_blend::BlendOptions {
                                turn,
                                ..scx_blend::BlendOptions::default()
                            };
                            let out = match with_cx(|c| scx_blend::blend_with(&b, &asks, &opts, c))
                            {
                                Ok(o) => {
                                    let o = o.done.body;
                                    let found = with_cx(|c| {
                                        scx_check::check(&o, c, scx_check::Scope::Full)
                                    })
                                    .unwrap();
                                    format!(
                                        "built removed {:.9} faces {}->{} clean {}",
                                        before - vol(&o),
                                        b.faces().count(),
                                        o.faces().count(),
                                        found.is_clean()
                                    )
                                }
                                Err(e) => format!("refused {} {e}", e.name()),
                            };
                            eprintln!("SWEEP {rt} {h} {cx} {rc} {r1} {r2} {turn:?}: {out}");
                        }
                    }
                }
            }
        }
    }
}
