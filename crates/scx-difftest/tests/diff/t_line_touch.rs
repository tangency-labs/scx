// Written for solidcorex. Apache-2.0.
//! BO31b: a flat end touching a curved face along a line, with material on both sides of the
//! line, at four places round the curved face's seam (phases 0, 22.5, 90 and 180 degrees
//! from it), through `scx_boolean`, against closed-form truth.
//!
//! The scenes are BO31's drum siblings (a bored drum less a hole whose flat end lies on the
//! bore's tangent plane, through or blind; the drum joined to a boss whose flat end lies on
//! its tangent plane) and the shape of corpus case
//! `3665-join-extrude-column-on-floor-and-curved-walls#6` (a 60 × 60 × 20 housing less an
//! annular channel r 16..24, 10 deep, joined to a column r 4 on the channel's mid circle,
//! 6 tall, tangent to both walls). Each truth is closed form: the annulus less (or plus) one
//! hole's share, by the drum's periodic integral at 256 trapezoid nodes; `72000 - 3104 pi`.
//!
//! **Gate (scx, against truth).** Every scene builds wherever the line lies: one solid
//! region, its touching lines edges of four fins that `Contacts::Radial` proves, and the
//! closed-form volume to 1e-9. A hole's flat end on the bore is opened instead (PF2887,
//! Brett's sub-resolution ruling 12-10 (b); before, an edge of four fins, as the pin builds
//! it): a manifold solid, one `Opened` record, the volume within its bound. The boss joined to
//! the drum closes the crevice beside the line instead (PF2957, Brett's Q4-A; before, two
//! solids meeting at an edge of four fins, where the pin builds two sharing nothing): a
//! manifold solid, one `Closed` record, the volume the truth plus at most its bound. The pin's outcome on the same scenes was reported beside
//! scx's (never judged) until QK14; the gate is truth alone. `difftest t_line_touch: ...`
//! gives the count.

use core::f64::consts::{PI, TAU};
use std::fmt::Write as _;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const PHASES: [f64; 4] = [0.0, 22.5, 90.0, 180.0];
/// The drum: outer radius, height, bore and hole (boss) radius.
const R: f64 = 30.0;
const H: f64 = 20.0;
const BORE: f64 = 8.0;
const HOLE: f64 = 3.0;

/// A cylinder of `radius` and `height` from `base` along `axis`, its seam towards `x`.
#[derive(Clone, Copy)]
struct Cyl {
    base: [f64; 3],
    axis: [f64; 3],
    x: [f64; 3],
    radius: f64,
    height: f64,
}

/// An operand, built by each side.
#[derive(Clone, Copy)]
enum Part {
    Cyl(Cyl),
    /// A box from its low corner, axis-aligned.
    Block([f64; 3], [f64; 3]),
}

/// One Boolean step: the left operand (itself a chain of steps) op a part.
enum Body {
    Part(Part),
    Op(Box<Body>, BooleanOp, Part),
}

struct Scene {
    name: String,
    body: Body,
    truth: f64,
    /// The touching lines: edges of four fins the result has.
    lines: usize,
    /// Solid regions: one in every scene (a boss touching the drum along a line was a second
    /// solid before PF2957).
    solids: usize,
    /// Walls opened at the line (PF2887): each an `Opened` record, the volume within their
    /// bounds.
    opened: usize,
    /// Crevices closed at the line (PF2957): each a `Closed` record, the volume above the
    /// truth by at most their bounds.
    closed: usize,
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn scx_part(p: Part, doc: &Document) -> Brep {
    match p {
        Part::Cyl(c) => {
            cylinder(
                &frame(c.base, c.axis, c.x),
                Length::from_mm(c.radius),
                Length::from_mm(c.height),
                doc,
            )
            .unwrap()
            .body
        }
        Part::Block(lo, size) => {
            block(
                &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                size.map(Length::from_mm),
                doc,
            )
            .unwrap()
            .body
        }
    }
}

fn scx_body(b: &Body, doc: &Document) -> Result<Brep, String> {
    match b {
        Body::Part(p) => Ok(scx_part(*p, doc)),
        Body::Op(a, op, p) => {
            let a = scx_body(a, doc)?;
            let p = scx_part(*p, doc);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new();
            let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_boolean::boolean(&a, &p, *op, &mut cx)
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"))
        }
    }
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const EX: [f64; 3] = [1.0, 0.0, 0.0];

fn bored() -> Body {
    Body::Op(
        Box::new(Body::Part(Part::Cyl(Cyl {
            base: [0.0; 3],
            axis: UP,
            x: EX,
            radius: R,
            height: H,
        }))),
        BooleanOp::Subtract,
        Part::Cyl(Cyl {
            base: [0.0, 0.0, -1.0],
            axis: UP,
            x: EX,
            radius: BORE,
            height: H + 2.0,
        }),
    )
}

fn annulus() -> f64 {
    PI * (R * R - BORE * BORE) * H
}

/// A hole's share of the annulus from the bore's tangent plane out (the module note).
fn share() -> f64 {
    let n = 256_u32;
    (0..n)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(n);
            let y = HOLE * sin(t);
            2.0 * HOLE * HOLE * cos(t) * cos(t) * ((R * R - y * y).sqrt() - BORE)
        })
        .sum::<f64>()
        * PI
        / f64::from(n)
}

fn scenes() -> Vec<Scene> {
    let mut out = Vec::new();
    for phase in PHASES {
        let (s, c) = (sin(phase.to_radians()), cos(phase.to_radians()));
        let far = R + 5.0;
        let holes = [
            (
                "through",
                [BORE * c, BORE * s, 10.0],
                [c, s, 0.0],
                far - BORE,
            ),
            ("blind", [far * c, far * s, 10.0], [-c, -s, 0.0], far - BORE),
        ];
        for (what, base, axis, height) in holes {
            out.push(Scene {
                name: format!("drum {what} hole, phase {phase}"),
                body: Body::Op(
                    Box::new(bored()),
                    BooleanOp::Subtract,
                    Part::Cyl(Cyl {
                        base,
                        axis,
                        x: UP,
                        radius: HOLE,
                        height,
                    }),
                ),
                truth: annulus() - share(),
                lines: 0,
                solids: 1,
                opened: 1,
                closed: 0,
            });
        }
        out.push(Scene {
            name: format!("drum boss, phase {phase}"),
            body: Body::Op(
                Box::new(bored()),
                BooleanOp::Union,
                Part::Cyl(Cyl {
                    base: [R * c, R * s, 10.0],
                    axis: [c, s, 0.0],
                    x: UP,
                    radius: HOLE,
                    height: 5.0,
                }),
            ),
            truth: annulus() + PI * HOLE * HOLE * 5.0,
            lines: 0,
            solids: 1,
            opened: 0,
            closed: 1,
        });
        // 3665's shape: the channel's walls have their seams at +x.
        let wall = |radius: f64| {
            Part::Cyl(Cyl {
                base: [0.0, 0.0, 10.0],
                axis: UP,
                x: EX,
                radius,
                height: 11.0,
            })
        };
        let housing = Body::Op(
            Box::new(Body::Op(
                Box::new(Body::Part(Part::Block(
                    [-30.0, -30.0, 0.0],
                    [60.0, 60.0, 20.0],
                ))),
                BooleanOp::Subtract,
                wall(24.0),
            )),
            BooleanOp::Union,
            Part::Cyl(Cyl {
                base: [0.0, 0.0, 10.0],
                axis: UP,
                x: EX,
                radius: 16.0,
                height: 10.0,
            }),
        );
        out.push(Scene {
            name: format!("3665 column, phase {phase}"),
            body: Body::Op(
                Box::new(housing),
                BooleanOp::Union,
                Part::Cyl(Cyl {
                    base: [20.0 * c, 20.0 * s, 10.0],
                    axis: UP,
                    x: [c, s, 0.0],
                    radius: 4.0,
                    height: 6.0,
                }),
            ),
            truth: 72000.0 - 3104.0 * PI,
            lines: 2,
            solids: 1,
            opened: 0,
            closed: 0,
        });
    }
    out
}

fn scx_volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// scx's line for a scene, or its failure against the gate.
fn scx_side(sc: &Scene) -> Result<String, String> {
    let doc = Document::default();
    let body = scx_body(&sc.body, &doc)?;
    let four = body.edges().filter(|e| e.fins().len() == 4).count();
    if four != sc.lines || body.edges().any(|e| e.fins().len() > 4) {
        return Err(format!("{four} edges of four fins, {} wanted", sc.lines));
    }
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != sc.solids {
        return Err(format!("{solids} solids, {} wanted", sc.solids));
    }
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let contacts = if sc.lines == 0 {
        Contacts::Refused
    } else {
        Contacts::Radial
    };
    scx_check::contract(&body, &mut cx, contacts).map_err(|e| format!("contract {e:?}"))?;
    let removed = body.removed();
    let of = |how| removed.iter().filter(|r| r.how == how).count();
    if removed.len() != sc.opened + sc.closed
        || of(scx_brep::op::Removal::Opened) != sc.opened
        || of(scx_brep::op::Removal::Closed) != sc.closed
    {
        return Err(format!(
            "removed {removed:?}, {} opened and {} closed wanted",
            sc.opened, sc.closed
        ));
    }
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let v = scx_volume(&body);
    let rel = (v - sc.truth).abs() / sc.truth;
    // the volume's own accuracy, 1e-10 of itself, beside the removals' bound; a closed
    // crevice only adds
    let below = if sc.closed > 0 { 0.0 } else { bound };
    if v - sc.truth > bound + 1e-9 * sc.truth || sc.truth - v > below + 1e-9 * sc.truth {
        return Err(format!("volume {v} against {} (rel {rel:.1e})", sc.truth));
    }
    Ok(format!(
        "built, {four} x 4 fins, {} opened, {} closed, contract ok, rel {rel:.0e}",
        sc.opened, sc.closed
    ))
}

#[test]
fn a_flat_end_touching_a_curved_face_along_a_line_builds_wherever_the_seam_lies() {
    let mut table = String::new();
    let (mut ok, mut bad) = (0, Vec::new());
    let all = scenes();
    for sc in &all {
        let scx = scx_side(sc);
        match &scx {
            Ok(_) => ok += 1,
            Err(e) => bad.push(format!("{}: {e}", sc.name)),
        }
        let _ = writeln!(
            table,
            "{:<32} scx {}",
            sc.name,
            match &scx {
                Ok(s) | Err(s) => s.as_str(),
            }
        );
    }
    println!("{table}");
    println!(
        "difftest t_line_touch: {} scenes, scx {ok} built to truth",
        all.len()
    );
    assert!(bad.is_empty(), "{bad:#?}");
}
