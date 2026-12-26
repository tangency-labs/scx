// Written for solidcorex. Apache-2.0.
//! The pin's #26204 (#26203): a round whose overflow runs past the edge of its face and
//! reaches a cylindrical end face is cut by that cylinder continued, not refused for an end
//! face that is not planar (the pin refused `CliffEndFaceNotPlanar` before). Each case
//! against the pin test's closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend, blend_with};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

/// The edge of `b` nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A block at the origin `size` large, less the upright cylinder of `radius` about
/// `(axis[0], axis[1])` through it.
fn block_less_cylinder(size: [f64; 3], axis: [f64; 2], radius: f64) -> Brep {
    let block = with_cx(|cx| {
        scx_make::block(
            &frame([0.0; 3]),
            [mm(size[0]), mm(size[1]), mm(size[2])],
            cx,
        )
    })
    .unwrap()
    .body;
    let cylinder = with_cx(|cx| {
        scx_make::cylinder(
            &frame([axis[0], axis[1], -1.0]),
            mm(radius),
            mm(size[2] + 2.0),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&block, &cylinder, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Rounds edge `at` of `body` by `r` under `overflow`: one solid, its volume `want` to 1e-10 relative,
/// and by `past` the warning that it goes past the edge it was asked to keep.
fn rounds_to(
    body: &Brep,
    overflow: EdgeOverflow,
    at: [f64; 3],
    r: f64,
    want: f64,
    past: bool,
) -> Result<(), String> {
    let ask = BlendAsk {
        edges: vec![edge_at(body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let made = with_cx(|cx| blend_with(body, &[ask], &opts, cx))
        .map_err(|e| format!("r {r}: {e:?}"))?
        .done;
    let rolled = WarningKind::PickNotHonoured {
        why: NotHonoured::EdgeRolledPast,
    };
    let said = made.report.warnings.iter().any(|w| w.kind == rolled);
    let made = made.body;
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap().class);
    let got = vol(&made);
    if class != Class::Solid || (got - want).abs() > 1e-10 * want || said != past {
        return Err(format!(
            "r {r}, {overflow:?}: {class:?}, volume {got}, want {want}, said past {said}"
        ));
    }
    Ok(())
}

/// Simpson's rule on `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The pin's `issue_2401_refusal_sizes` (and, with SolidCraft's arguments,
/// `round_past_its_wall_on_the_continued_wall`'s `a_round_ending_on_a_curved_face_is_cut_by_it_continued`):
/// a 10 x 20 x 30 box whose end y = 20 is cut by an upright cylinder of radius 12 about
/// (5, 30), its top edge x = 10, z = 30 rounded `r`. Past r = 10 the rail on the top runs off
/// its far edge x = 0 (a cliff overflow) and reaches the cylindrical end. The box less the
/// cylinder's cut less the round's corner section (`r - sqrt(r^2 - (x - 10 + r)^2)` high at
/// x, from x = 0 past r = 10) along y from 0 to the cylinder, `y = 30 - sqrt(144 - (x - 5)^2)`.
/// Asked to keep the far edge (row PF9129), the round touches the side x = 10 and passes through that
/// edge: the same arc `r - sqrt(r^2 - (r - 10)^2)` higher.
#[test]
fn an_overflow_past_a_cylindrical_end_is_cut_by_the_cylinder_continued() {
    let end_at = |x: f64| 30.0 - (144.0 - (x - 5.0) * (x - 5.0)).sqrt();
    let want = |r: f64, kept: bool| {
        let n = 4000;
        let foot = if kept && r > 10.0 {
            (r * r - (r - 10.0) * (r - 10.0)).sqrt()
        } else {
            r
        };
        let cut = simpson(|x| (20.0 - end_at(x)) * 30.0, 0.0, 10.0, n);
        let from = fmath::asin(((r - 10.0) / r).max(0.0));
        let removed = simpson(
            |t| {
                let x = 10.0 - r + r * fmath::sin(t);
                (foot - r * fmath::cos(t)) * end_at(x) * r * fmath::cos(t)
            },
            from,
            core::f64::consts::FRAC_PI_2,
            n,
        );
        6000.0 - cut - removed
    };
    let body = block_less_cylinder([10.0, 20.0, 30.0], [5.0, 30.0], 12.0);
    let failed: Vec<String> = [6.0, 9.9, 10.01, 12.0]
        .into_iter()
        .flat_map(|r| {
            [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges].map(|o| {
                let want = want(r, o == EdgeOverflow::KeepEdges);
                rounds_to(&body, o, [10.0, 9.0, 30.0], r, want, false).err()
            })
        })
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The pin's `wr631_cliff_overflow_construction`
/// `an_overflow_past_a_cylindrical_end_is_cut_by_the_cylinder_continued`: a 40 x 20 x 10 box
/// less an upright cylinder of radius 30 about (-25, 10), its top edge at y = 20 rounded 12,
/// past the 10 high side. Across the edge the round's section at y is the column above its
/// arc about (y, z) = (20 - r, 10 - r), from the cylinder's end `x = -25 + sqrt(900 - (y -
/// 10)^2)` to x = 40 (the pin's closed form, 6004.70440429 at R12). Asked to keep the side's far edge
/// (row PF9129), the round touches the top and passes through that edge: its arc is about `y = 20 -
/// sqrt(r^2 - (r - 10)^2)`.
#[test]
fn an_overflow_of_a_cliff_past_a_cylindrical_end_is_cut_by_the_cylinder_continued() {
    let want = |r: f64| {
        let n = 4000;
        let end = |y: f64| -25.0 + (900.0 - (y - 10.0) * (y - 10.0)).sqrt();
        let cut = simpson(|y| end(y) * 10.0, 0.0, 20.0, n);
        let height =
            |y: f64| 10.0 - (10.0 - r + (r * r - (y - 20.0 + r) * (y - 20.0 + r)).sqrt()).max(0.0);
        let column = |y: f64| height(y) * (40.0 - end(y));
        let bottom = 20.0 - r + (r * r - (r - 10.0) * (r - 10.0)).sqrt();
        let removed = simpson(column, 20.0 - r, bottom, n) + simpson(column, bottom, 20.0, n);
        8000.0 - cut - removed
    };
    assert!(
        (want(12.0) - 6_004.704_404_29).abs() < 1e-6,
        "{}",
        want(12.0)
    );
    let kept = |r: f64| {
        let n = 4000;
        let end = |y: f64| -25.0 + (900.0 - (y - 10.0) * (y - 10.0)).sqrt();
        let cut = simpson(|y| end(y) * 10.0, 0.0, 20.0, n);
        let foot = (r * r - (r - 10.0) * (r - 10.0)).sqrt();
        let column = |t: f64| {
            let y = 20.0 - foot + r * fmath::sin(t);
            (r - r * fmath::cos(t)) * (40.0 - end(y)) * r * fmath::cos(t)
        };
        8000.0 - cut - simpson(column, 0.0, fmath::asin(foot / r), n)
    };
    let body = block_less_cylinder([40.0, 20.0, 10.0], [-25.0, 10.0], 30.0);
    for (o, want) in [
        (EdgeOverflow::RollPast, want(12.0)),
        (EdgeOverflow::KeepEdges, kept(12.0)),
    ] {
        rounds_to(&body, o, [30.0, 20.0, 10.0], 12.0, want, false).unwrap();
    }
}

/// The pin's #26204 cut for a conical end face (`cut_fillet_at_open_end` with
/// `continued_surface`): the 10 x 20 x 30 box of the cylinder case above less an upright
/// cone about (5, 30) from z = -1 (radius 9) to z = 31 (radius 15), its top edge x = 10,
/// z = 30 rounded `r`. The end faces' edges with the box's sides are hyperbolas. Past r = 10
/// the rail on the top runs off its far edge x = 0 and the round ends on the cone continued.
/// The box less the cone's cut (`y` from `end(x, z) = 30 - sqrt(R(z)^2 - (x - 5)^2)`,
/// `R(z) = 9 + 6 (z + 1) / 32`, to 20, where that is below 20) less the round's corner
/// section (above `z = 30 - r + r cos t` at `x = 10 - r + r sin t`, from x = 0 past r = 10)
/// along y from 0 to the cone. Asked to keep the far edge (row PF9129), the arc is `r - sqrt(r^2 - (r - 10)^2)`
/// higher, as for the cylinder. The pin builds the same volumes (5119.5545225165 at r 10.01,
/// 4969.0346684076 at r 12, its `fillet_edges` with SolidCraft's arguments).
#[test]
fn an_overflow_past_a_conical_end_is_cut_by_the_cone_continued() {
    let n = 800;
    let radius = |z: f64| 9.0 + 6.0 * (z + 1.0) / 32.0;
    let end_at = |x: f64, z: f64| 30.0 - (radius(z) * radius(z) - (x - 5.0) * (x - 5.0)).sqrt();
    // the cone's cut: below 20 from the height where R(z)^2 = 100 + (x - 5)^2
    let from = |x: f64| ((100.0 + (x - 5.0) * (x - 5.0)).sqrt() - 9.0) * 32.0 / 6.0 - 1.0;
    let cut = simpson(
        |x| simpson(|z| 20.0 - end_at(x, z), from(x), 30.0, n),
        0.0,
        10.0,
        n,
    );
    let want = |r: f64, kept: bool| {
        let foot = if kept && r > 10.0 {
            (r * r - (r - 10.0) * (r - 10.0)).sqrt()
        } else {
            r
        };
        let lo = fmath::asin(((r - 10.0) / r).max(0.0));
        let removed = simpson(
            |t| {
                let x = 10.0 - r + r * fmath::sin(t);
                let z = 30.0 - foot + r * fmath::cos(t);
                simpson(|h| end_at(x, h).min(20.0), z, 30.0, n) * r * fmath::cos(t)
            },
            lo,
            core::f64::consts::FRAC_PI_2,
            n,
        );
        6000.0 - cut - removed
    };
    assert!(
        (want(12.0, false) - 4_969.034_668_407_6).abs() < 1e-6,
        "{}",
        want(12.0, false)
    );
    let block = with_cx(|cx| scx_make::block(&frame([0.0; 3]), [mm(10.0), mm(20.0), mm(30.0)], cx))
        .unwrap()
        .body;
    let cone =
        with_cx(|cx| scx_make::cone(&frame([5.0, 30.0, -1.0]), [mm(9.0), mm(15.0)], mm(32.0), cx))
            .unwrap()
            .body;
    let body = with_cx(|cx| boolean(&block, &cone, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let failed: Vec<String> = [6.0, 9.9, 10.01, 12.0]
        .into_iter()
        .flat_map(|r| {
            [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges].map(|o| {
                let want = want(r, o == EdgeOverflow::KeepEdges);
                rounds_to(&body, o, [10.0, 5.0, 30.0], r, want, false).err()
            })
        })
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The cone case above with a toroidal end face: the 10 x 20 x 30 box less the torus of
/// radii 25 and 20 about the upright axis through (5, 56.23), centred at z = 15, its top edge
/// x = 10, z = 30 rounded `r`. The end face's edges with the box's sides x = 0 and x = 10
/// are spiric sections (quartics, written as NURBS curves); with its top and bottom,
/// circles. Past r = 10 the rail on the top runs off its far edge x = 0, and the rail on the
/// side x = 10 meets the spiric edge. The box less the torus's cut (`y` from
/// `end(x, z) = 56.23 - sqrt(R(z)^2 - (x - 5)^2)`, `R(z) = 25 + sqrt(400 - (z - 15)^2)`, to
/// 20, where that is below 20) less the round's corner section, as for the cone, asked to keep the far edge too.
/// The pin builds r 6, 9.9 and 12 at the same volumes (3534.0718134059 at r 12) and refuses
/// r 10.01 (docs/12 `torus-end-overflow-moved-edge-refused`).
#[test]
fn an_overflow_past_a_toroidal_end_is_cut_by_the_torus_continued() {
    const YC: f64 = 56.23;
    let n = 800;
    let radius = |z: f64| 25.0 + (400.0 - (z - 15.0) * (z - 15.0)).sqrt();
    let end_at = |x: f64, z: f64| YC - (radius(z) * radius(z) - (x - 5.0) * (x - 5.0)).sqrt();
    // the torus's cut reaches y = 20 at no height: R(z) is at most 45, below 56.23 - 20
    // less nothing, so the cut runs the whole height at every x
    let cut = simpson(
        |x| simpson(|z| (20.0 - end_at(x, z)).max(0.0), 0.0, 30.0, n),
        0.0,
        10.0,
        n,
    );
    let want = |r: f64, kept: bool| {
        let foot = if kept && r > 10.0 {
            (r * r - (r - 10.0) * (r - 10.0)).sqrt()
        } else {
            r
        };
        let lo = fmath::asin(((r - 10.0) / r).max(0.0));
        let removed = simpson(
            |t| {
                let x = 10.0 - r + r * fmath::sin(t);
                let z = 30.0 - foot + r * fmath::cos(t);
                simpson(|h| end_at(x, h).min(20.0), z, 30.0, n) * r * fmath::cos(t)
            },
            lo,
            core::f64::consts::FRAC_PI_2,
            n,
        );
        6000.0 - cut - removed
    };
    let block = with_cx(|cx| scx_make::block(&frame([0.0; 3]), [mm(10.0), mm(20.0), mm(30.0)], cx))
        .unwrap()
        .body;
    let torus = with_cx(|cx| scx_make::torus(&frame([5.0, YC, 15.0]), mm(25.0), mm(20.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &torus, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let failed: Vec<String> = [6.0, 9.9, 10.01, 12.0]
        .into_iter()
        .flat_map(|r| {
            [EdgeOverflow::RollPast, EdgeOverflow::KeepEdges].map(|o| {
                let want = want(r, o == EdgeOverflow::KeepEdges);
                rounds_to(&body, o, [10.0, 5.0, 30.0], r, want, false).err()
            })
        })
        .flatten()
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The hole reaches into the chamfer and forces a crease trim. At
/// the front the top runs tangentially into a quarter cylinder. No
/// material may remain in front of the chamfer plane, even where a
/// line tangent to the round appears to have two roots in f64.
#[test]
fn a_chamfer_runs_out_over_a_tangent_round_beside_a_bore() {
    for x in [Vec3::X, Vec3::new(3.0, 4.0, 0.0)] {
        let axes = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
        let point = |x, y, z| axes.to_world(Point3::new(x, y, z));
        let coord = |x, y, z| {
            let p = point(x, y, z);
            [p.x, p.y, p.z]
        };
        let drill = |body: &Brep| {
            with_cx(|cx| {
                let hole = Frame::new(point(8.8, 5.0, -1.0), Vec3::Z, x).unwrap();
                let tool = scx_make::cylinder(&hole, mm(1.0), mm(6.0), cx).unwrap();
                boolean(body, &tool.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            })
        };
        let block = with_cx(|cx| scx_make::block(&axes, [mm(10.0), mm(10.0), mm(4.0)], cx))
            .unwrap()
            .body;
        let round = |body: &Brep| {
            let front = BlendAsk {
                edges: vec![edge_at(body, coord(5.0, 0.0, 4.0))],
                size: Size::Radius(mm(0.8)),
                section: Section::Circle,
            };
            with_cx(|cx| blend(body, &[front], cx)).unwrap().done.body
        };
        let rounded = round(&block);
        let drilled = round(&drill(&block));
        for width in [0.25, 0.75] {
            let bevel = |body: &Brep| {
                let ask = BlendAsk {
                    edges: vec![edge_at(body, coord(10.0, 5.0, 4.0))],
                    size: Size::Chamfer(Chamfer::Equal(mm(width))),
                    section: Section::Chord,
                };
                with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body
            };
            let cut = bevel(&drilled);
            let report = with_cx(|cx| scx_check::check(&cut, cx, Scope::Full)).unwrap();
            assert!(report.is_clean(), "{report:?}");
            for v in cut.vertices() {
                let p = axes.to_local(v.point());
                assert!(p.x + p.z <= 14.0 - width + 1e-10, "{width}: {p:?}");
            }
            // Cutting the same hole last avoids the crease trim.
            let want = vol(&drill(&bevel(&rounded)));
            let got = vol(&cut);
            assert!(
                (got - want).abs() <= 1e-10 * want,
                "{width}: {got} vs {want}"
            );
        }
    }
}

/// Row `PF9554`: the top edge x = 10 of a 10 x 10 x 4 block chamfered `a` back on the top and
/// `b` down the side, its front top edge rounded `r` before, an upright bore of radius `q`
/// about `(bx, 5)` reaching into the chamfer. The section at height z is a rectangle, from the
/// round at `y = r - sqrt(r^2 - (z - 4 + r)^2)` to y = 10 and from x = 0 to the chamfer's
/// plane, less the part of the bore's disc on this side of that plane. The chamfer's edge ends
/// along the round's ruling, touching it: read as a crossing, the chamfer stopped on the round
/// carried on as a whole cylinder, and stood off its own plane there. In the last case the
/// bore's circle on the bottom starts at another point after the cut, its ends a last digit
/// short of a turn.
#[test]
fn a_chamfer_ending_along_a_rounds_ruling_keeps_its_plane() {
    let turned = [
        (Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X),
        (
            Point3::new(1e5, -1e5, 1e5),
            Vec3::Z,
            Vec3::new(3.0, 4.0, 0.0),
        ),
        (
            Point3::new(3.1, -7.7, 2.3),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(0.3, -0.7, 0.2),
        ),
    ];
    for (place, r, [a, b], [bx, q]) in [
        (0, 0.8, [0.75, 0.75], [8.8, 1.0]),
        (1, 0.8, [0.75, 0.25], [8.8, 1.0]),
        (2, 2.0, [0.75, 0.75], [9.2, 0.5]),
        (2, 1.0, [1.2, 0.4], [8.0, 1.0]),
    ] {
        let plane = |z: f64| 10.0 - (a * (z - 4.0 + b) / b).max(0.0);
        let section = |z: f64| {
            let u = (z - 4.0 + r).max(0.0);
            let c = ((plane(z) - bx) / q).clamp(-1.0, 1.0);
            let disc = q * q * (std::f64::consts::PI - fmath::acos(c) + c * (1.0 - c * c).sqrt());
            plane(z) * (10.0 - r + (r * r - u * u).max(0.0).sqrt()) - disc
        };
        // z where the plane meets the bore's sides and the round begins
        let meets = |x: f64| (4.0 - b + (10.0 - x) * b / a).clamp(4.0 - b, 4.0);
        let mut at = [0.0, 4.0 - b, 4.0 - r, meets(bx + q), meets(bx - q), 4.0];
        at.sort_by(f64::total_cmp);
        // eased in at both ends of each piece, where the section has a root
        let want: f64 = at
            .windows(2)
            .map(|w| {
                let (lo, l) = (w[0], w[1] - w[0]);
                let eased =
                    |s: f64| section(lo + l * s * s * (3.0 - 2.0 * s)) * l * 6.0 * s * (1.0 - s);
                simpson(eased, 0.0, 1.0, 2000)
            })
            .sum();
        let (o, z, x) = turned[place];
        let axes = Frame::new(o, z, x).unwrap();
        let world = |x, y, z| axes.to_world(Point3::new(x, y, z));
        let edge = |body: &Brep, x, y| {
            let p = world(x, y, 4.0);
            edge_at(body, [p.x, p.y, p.z])
        };
        let made = with_cx(|cx| {
            let block = scx_make::block(&axes, [mm(10.0), mm(10.0), mm(4.0)], cx).unwrap();
            let round = BlendAsk {
                edges: vec![edge(&block.body, 5.0, 0.0)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let rounded = blend(&block.body, &[round], cx).unwrap().done.body;
            let hole = Frame::new(world(bx, 5.0, -1.0), z, axes.x().as_vec()).unwrap();
            let bore = scx_make::cylinder(&hole, mm(q), mm(6.0), cx).unwrap().body;
            let body = boolean(&rounded, &bore, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let edge = edge(&body, 10.0, 9.0);
            let up = Vec3::from(axes.z());
            let top = body
                .edge(edge)
                .unwrap()
                .fins()
                .map(|f| f.face)
                .find(|f| match body.face(*f).unwrap().surface() {
                    Surface::Plane(p) => p.frame().z().as_vec().dot(up).abs() > 0.5,
                    _ => false,
                })
                .unwrap();
            let chamfer = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(a),
                    second: mm(b),
                    along: top,
                }),
                section: Section::Chord,
            };
            blend(&body, &[chamfer], cx)
                .unwrap_or_else(|e| panic!("{place} {r} {a} {b}: {e:?}"))
                .done
                .body
        });
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{place} {r} {a} {b}: {report:?}");
        let got = vol(&made);
        // coordinates of 1e5 are kept to 1.5e-11, on faces of 100
        assert!(
            (got - want).abs() <= 1e-8,
            "{place} {r} {a} {b}: {got} for {want}"
        );
    }
}
