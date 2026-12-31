// Written for solidcorex. Apache-2.0.
//! Trigger matrix (row EC3): the recurring edge-case triggers (a cut or corner a hair from a
//! seam, a pole or apex on a rim, far from the origin, flush or overlapping by the tolerance, a
//! tangent contact at one point, a feature past an edge's end) as small shapes run through the
//! boolean, blend, shell, `offset_faces` and sweep, each held to a closed form.
//!
//! Each test lists its cells; a cell is `TRUTH` (a valid solid whose volume is the closed form
//! to the stated tolerance), `REFUSED <name>`, `DEFECT <name>` (an unnamed failure on a valid
//! input), or `WRONG`/`INVALID`. `EXPECT` records what each does today, so a change in either
//! direction fails here. A defect has an `#[ignore]`d twin asserting the right answer.
//!
//! Two cells are `TRUTH` only within the tolerance zone, by decision of the code: a boolean tool
//! that ends within the zone of a face is snapped to it (volume off by at most zone x area), and a
//! shell whose cavity's full thickness is under the zone returns the body (the walls just meet,
//! research 74 section 93; volume off by at most cavity area x the zone), open or closed: the
//! cavity is thinner than the resolution and gone (the owner's 12-12 ruling, row PF3289; the
//! plate's `end 1e-7` shell, which the pin's room test refuses, PF1439, and scx refused
//! `WallTooThin` before). The plate's `end 1e-5` shell leaves a cavity exactly the zone thick,
//! which stays (the coordinator's 12-12 measure: a full thickness strictly under the zone is
//! gone) and is built (row PF3361: the replacement reads the cavity's edges, the zone long, as
//! two ends; it refused `TopologyChanges` before, row PF3362; the pin refuses it, `NoRoom`).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, Turn, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cyl_on(f: &Frame, r: f64, h: f64) -> Brep {
    scx_make::cylinder(f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    cyl_on(&at(base), r, h)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The check's class and whether the contract holds, as one line.
fn verdict(b: &Brep) -> String {
    with_cx(|cx| {
        let class = scx_check::check(b, cx, Scope::Import).map(|r| r.class);
        let contract = scx_check::contract(b, cx, Contacts::Refused);
        format!("{class:?} contract={}", contract.is_ok())
    })
}

fn valid(b: &Brep) -> bool {
    with_cx(|cx| {
        scx_check::check(b, cx, Scope::Import).is_ok_and(|r| r.class == Class::Solid)
            && scx_check::contract(b, cx, Contacts::Refused).is_ok()
    })
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| {
        boolean(a, b, op, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn prism(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    extrude(
        &region(outer, vec![]),
        &Frame::WORLD,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn tol() -> f64 {
    doc().resolution().zone().mm()
}

fn truth(r: &Result<Brep, String>, want: f64, rel: f64) {
    let b = r.as_ref().unwrap_or_else(|e| panic!("refused: {e}"));
    assert!(valid(b), "not a valid solid: {}", verdict(b));
    close(vol(b), want, rel);
}

fn is_empty(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).is_ok_and(|r| r.class == Class::Empty))
}

// ---------------------------------------------------------------------------------------------
// The matrix: each cell is one shape through one operation, named by shape, its outcome one of
// `TRUTH` (a valid solid whose volume is the closed form), `REFUSED <name>`, `DEFECT <name>`,
// `WRONG ...` or `INVALID ...`.

/// The first identifier of an error's debug text, past the wrappers that only carry it.
fn error_name(e: &str) -> String {
    let mut s = e;
    while let Some(rest) = ["Unsupported(", "Refused(", "Make(", "Boolean(", "Local("]
        .iter()
        .find_map(|w| s.strip_prefix(w))
    {
        s = rest;
    }
    s.chars()
        .take_while(|c| c.is_alphanumeric() || *c == '_')
        .collect()
}

/// A result's outcome against the volume `want` (`NAN`: any valid body; `0`: empty).
fn cls(r: &Result<Brep, String>, want: f64, rel: f64) -> String {
    match r {
        Ok(b) => {
            if want == 0.0 {
                return if is_empty(b) {
                    "TRUTH".into()
                } else {
                    format!("WRONG nonempty vol={}", vol(b))
                };
            }
            if !valid(b) {
                return format!("INVALID {} vol={:.9} want {:.9}", verdict(b), vol(b), want);
            }
            if want.is_nan() {
                return "BODY".into();
            }
            let v = vol(b);
            if (v - want).abs() <= rel * want.abs().max(1.0) {
                "TRUTH".into()
            } else {
                format!("WRONG vol={v:.9} want {want:.9}")
            }
        }
        Err(e) if e.contains("Defect(") => format!(
            "DEFECT {}",
            e.split("Defect(").nth(1).map_or(String::new(), error_name)
        ),
        Err(e) => format!("REFUSED {}", error_name(e)),
    }
}

/// What each cell does today, by label; a cell with no entry only prints.
const EXPECT: &[(&str, &str)] = &[
    ("thicken seamed cylinder sheet", "TRUTH"),
    ("apex half cone", "TRUTH"),
    ("apex shell", "TRUTH"),
    ("apex offset", "TRUTH"),
    ("gap 1x sweep", "TRUTH"),
    ("gap 2x sweep", "TRUTH"),
    ("draft four box sides", "TRUTH"),
    ("far 1e5 blend", "TRUTH"),
    ("far 1e7 blend", "TRUTH"),
    ("far 1e5 boolean", "TRUTH"),
    ("far 1e7 boolean", "TRUTH"),
    ("far 1e5 shell", "TRUTH"),
    ("far 1e5 offset", "TRUTH"),
    ("far 1e7 shell", "TRUTH"),
    ("far 1e7 offset", "TRUTH"),
    ("far 1e5 sweep", "TRUTH"),
    ("far 1e7 sweep", "TRUTH"),
    ("seam 0.0000001 blend", "TRUTH"),
    ("seam 0.00001 blend", "TRUTH"),
    ("seam 0.001 blend", "TRUTH"),
    ("seam 0.0000001 boolean", "TRUTH"),
    // PF1159: the block face one resolution off the seam line runs along the cylinder's
    // straight seam edge, so the cut is built.
    ("seam 0.00001 boolean", "TRUTH"),
    ("seam 0.001 boolean", "TRUTH"),
    ("seam 0.0000001 offset", "TRUTH"),
    ("seam 0.00001 offset", "TRUTH"),
    ("seam 0.001 offset", "TRUTH"),
    ("seam 0.0000001 shell", "TRUTH"),
    ("seam 0.00001 shell", "TRUTH"),
    ("seam 0.001 shell", "TRUTH"),
    ("seam 0.0000001 sweep", "TRUTH"),
    ("seam 0.00001 sweep", "TRUTH"),
    ("seam 0.001 sweep", "TRUTH"),
    ("overlap 0x boolean union", "TRUTH"),
    ("overlap 0x boolean side union", "TRUTH"),
    ("overlap 1x boolean union", "TRUTH"),
    ("overlap 1x boolean side union", "TRUTH"),
    ("overlap 2x boolean union", "TRUTH"),
    ("overlap 2x boolean side union", "TRUTH"),
    // A pocket ending a hair short of the far face leaves a film no thicker than the
    // resolution between the pocket's end and the far face, which lie within coincidence of
    // each other; the film joins the block's wall past the pocket's edges, so the pocket opens
    // through the face as the pin's does (PF1647; refused by name under PF506 before).
    ("end 0.0000001 boolean tool short", "TRUTH"),
    ("end 0.0000001 boolean tool past", "TRUTH"),
    ("end 0.00001 boolean tool short", "TRUTH"),
    ("end 0.00001 boolean tool past", "TRUTH"),
    ("end 0.001 boolean tool short", "TRUTH"),
    ("end 0.001 boolean tool past", "TRUTH"),
    ("end 0.0000001 shell", "TRUTH"),
    ("end 0.0000001 offset", "TRUTH"),
    ("end 0.0000001 sweep", "REFUSED Piece"),
    ("end 0.00001 shell", "TRUTH"),
    ("end 0.00001 offset", "TRUTH"),
    ("end 0.00001 sweep", "REFUSED ShortPiece"),
    ("end 0.001 shell", "TRUTH"),
    ("end 0.001 offset", "TRUTH"),
    ("end 0.001 sweep", "TRUTH"),
    ("pole boolean subtract", "TRUTH"),
    ("pole boolean intersect", "TRUTH"),
    ("apex boolean subtract", "TRUTH"),
    ("apex boolean intersect", "TRUTH"),
    ("cut ball with a hole near the rim", "BODY"),
    ("shell cut ball with a hole near the rim", "BODY"),
    ("dome on chamfered block", "TRUTH"),
    ("shell dome on chamfered block", "TRUTH"),
    // BO23k: the neck's NURBS edge foot is placed as the pin places it (Sampled), so the
    // union is built. PF1404/PF1486: the neck's offset keeps its period, and the shell matches
    // its closed form.
    ("neck on cylinder", "TRUTH"),
    ("shell neck on cylinder", "TRUTH"),
    ("shell loft neck alone", "REFUSED Replace"),
    ("stitch closed sheet solid", "TRUTH"),
    ("tangent boolean intersect", "TRUTH"),
    ("tangent boolean subtract", "TRUTH"),
    ("tangent boolean union", "TRUTH"),
    // PF5313: the rim chamfer runs into the post's wall and is cut off by it (the pin's
    // `round_into_wall`, #3466); its volume as ec1_probe derives it.
    ("tangent blend chamfer", "TRUTH"),
    ("tangent shell", "TRUTH"),
    ("tangent offset", "TRUTH"),
    ("tangent sweep", "TRUTH"),
    ("thicken closed sheet (normals out)", "TRUTH"),
    ("thicken closed sheet (normals in)", "TRUTH"),
    ("tolerance 1x shell wall", "REFUSED Thickness"),
    ("tolerance 1x offset", "TRUTH"),
    ("tolerance 2x shell wall", "TRUTH"),
    ("tolerance 2x offset", "TRUTH"),
];

/// The cells of one test: each is recorded against its expected outcome, and `done` fails the
/// test listing every cell that differs (a `?` expectation only prints).
#[derive(Default)]
struct Cells(Vec<String>);

impl Cells {
    fn cell(&mut self, label: &str, r: &Result<Brep, String>, want: f64, rel: f64) {
        let got = cls(r, want, rel);
        println!("CELL {label}: {got}");
        match EXPECT.iter().find(|(l, _)| *l == label) {
            Some((_, expect)) if got != *expect => self
                .0
                .push(format!("{label}: got {got}, expected {expect}")),
            Some(_) => {}
            None => self
                .0
                .push(format!("{label}: no expectation recorded (got {got})")),
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// `n` Simpson panels of `f` over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

fn plane_face(b: &Brep, n: [f64; 3], d: f64) -> scx_brep::FaceId {
    use scx_surface::Surface;
    b.faces()
        .find(|f| {
            let Surface::Plane(pl) = f.surface() else {
                return false;
            };
            let z = pl.frame().z().as_vec();
            let o = pl.frame().origin();
            let dot = z.x * n[0] + z.y * n[1] + z.z * n[2];
            dot.abs() > 1.0 - 1e-9 && (o.x * n[0] + o.y * n[1] + o.z * n[2] - d).abs() < 1e-6
        })
        .map(scx_brep::Face::id)
        .expect("no such plane face")
}

fn shelled(b: &Brep, t: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        shell(b, &[], mm(-t), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn moved(b: &Brep, asks: &[(scx_brep::FaceId, f64)]) -> Result<Brep, String> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| {
        scx_offset::offset_faces(b, &asks, Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn union(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Union).unwrap()
}

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{EdgeId, EdgeShape};
use scx_surface::blend::Section;

fn edges_where(b: &Brep, keep: impl Fn([f64; 3]) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let p = curve.point(*t);
                    keep([p.x, p.y, p.z])
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| {
        blend(b, &asks, cx)
            .map(|x| x.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn chamfer(b: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| {
        blend(b, &asks, cx)
            .map(|x| x.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_num::vector3d::UnitVec3;

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// A counter-clockwise rounded rectangle in the plane z = 0 shifted by `o`, from the middle of
/// its bottom side heading +x; the pieces and the path's length. Straight runs may be as short
/// as wanted (`a` and `b` at least twice the corner radius).
fn rounded_path(a: f64, b: f64, rho: f64, o: [f64; 3]) -> (Vec<Piece>, f64) {
    let (hx, y1) = (a / 2.0, b);
    let q = |x: f64, y: f64| p3(o[0] + x, o[1] + y, o[2]);
    let ln = |s: Point3, e: Point3| Piece::Line { from: s, to: e };
    let arc = |c: Point3, s: Point3| Piece::Arc {
        centre: c,
        axis: unit(0.0, 0.0, 1.0),
        start: s,
        angle: PI / 2.0,
    };
    let pieces = vec![
        ln(q(0.0, 0.0), q(hx - rho, 0.0)),
        arc(q(hx - rho, rho), q(hx - rho, 0.0)),
        ln(q(hx, rho), q(hx, y1 - rho)),
        arc(q(hx - rho, y1 - rho), q(hx, y1 - rho)),
        ln(q(hx - rho, y1), q(-hx + rho, y1)),
        arc(q(-hx + rho, y1 - rho), q(-hx + rho, y1)),
        ln(q(-hx, y1 - rho), q(-hx, rho)),
        arc(q(-hx + rho, rho), q(-hx, rho)),
        ln(q(-hx + rho, 0.0), q(0.0, 0.0)),
    ];
    let len = 2.0 * (a - 2.0 * rho) + 2.0 * (b - 2.0 * rho) + 2.0 * PI * rho;
    (pieces, len)
}

/// The profile plane at the path's start: z along +x, the profile's x along +y (inward).
fn start_plane(o: [f64; 3]) -> Frame {
    frame(o, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

fn swept_on(profile: &Region, plane: &Frame, pieces: &[Piece]) -> Result<Brep, String> {
    let path = Path::new(pieces, doc().resolution()).map_err(|e| format!("{e:?}"))?;
    sweep(
        profile,
        plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

fn rect_region(u0: f64, u1: f64, v0: f64, v1: f64) -> Region {
    region(polygon(&[[u0, v0], [u1, v0], [u1, v1], [u0, v1]]), vec![])
}

const SEAMS: [f64; 3] = [1e-7, 1e-5, 1e-3];

/// The area of the disk of radius `r` below the line `y = c`.
fn d_area(r: f64, c: f64) -> f64 {
    r * r * (PI - (c / r).acos()) + c * (r * r - c * c).sqrt()
}

/// The disk of radius 5 below the line `y = c` as a region: its arc crosses the cylinder's seam
/// (at angle zero) a distance `c` from where the flat meets it.
fn d_region(c: f64) -> Region {
    let r = 5.0;
    let x = (r * r - c * c).sqrt();
    let segs = vec![
        Segment::arc(p(0.0, 0.0), p(-x, c), p(x, c), Sense::Forward),
        Segment::line(p(x, c), p(-x, c)),
    ];
    region(segs, vec![])
}

fn d_prism(c: f64) -> Brep {
    extrude(
        &d_region(c),
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

// ---------------------------------------------------------------------------------------------
// Trigger: a cut, corner or feature a hair from a cylinder's seam (1e-7, 1e-5, 1e-3)

/// The area a fillet of radius `r` removes where the line `y = c` meets the circle of radius `rr`
/// (material below the line, inside the circle) at `x > 0`: the shoelace sum of the corner's
/// outline, sampled finely along the two arcs.
fn corner_removed(rr: f64, c: f64, r: f64) -> f64 {
    let xf = ((rr - r) * (rr - r) - (c - r) * (c - r)).sqrt();
    let t1 = [xf, c];
    let t2 = [xf * rr / (rr - r), (c - r) * rr / (rr - r)];
    let pc = [(rr * rr - c * c).sqrt(), c];
    let n = 40000;
    let mut pts = vec![t1, pc];
    let (a0, a1) = (c.atan2(pc[0]), t2[1].atan2(t2[0]));
    for i in 1..=n {
        let a = a0 + (a1 - a0) * f64::from(i) / f64::from(n);
        pts.push([rr * a.cos(), rr * a.sin()]);
    }
    let (b0, b1) = (
        (t2[1] - (c - r)).atan2(t2[0] - xf),
        core::f64::consts::FRAC_PI_2,
    );
    for i in 1..n {
        let a = b0 + (b1 - b0) * f64::from(i) / f64::from(n);
        pts.push([xf + r * a.cos(), c - r + r * a.sin()]);
    }
    let mut s = 0.0;
    for i in 0..pts.len() {
        let (p0, p1) = (pts[i], pts[(i + 1) % pts.len()]);
        s += p0[0] * p1[1] - p1[0] * p0[1];
    }
    s.abs() / 2.0
}

#[test]
fn near_seam_boolean_cut() {
    let mut c = Cells::default();
    for d in SEAMS {
        let cylb = cyl([0.0; 3], 5.0, 10.0);
        let tool = blk([-8.0, d, -1.0], [16.0, 8.0, 12.0]);
        c.cell(
            &format!("seam {d} boolean"),
            &run(&cylb, &tool, BooleanOp::Subtract),
            d_area(5.0, d) * 10.0,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn near_seam_blend_corners() {
    let mut c = Cells::default();
    for d in SEAMS {
        let body = d_prism(d);
        let x = (25.0 - d * d).sqrt();
        let e = edges_where(&body, |q| {
            (q[1] - d).abs() < 1e-9 && (q[0].abs() - x).abs() < 1e-9
        });
        assert_eq!(e.len(), 2, "{d}");
        let r = 0.4;
        c.cell(
            &format!("seam {d} blend"),
            &round(&body, e, r),
            (d_area(5.0, d) - 2.0 * corner_removed(5.0, d, r)) * 10.0,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn near_seam_shell() {
    let mut c = Cells::default();
    for d in SEAMS {
        let t = 0.5;
        let want = d_area(5.0, d) * 10.0 - d_area(5.0 - t, d - t) * (10.0 - 2.0 * t);
        c.cell(
            &format!("seam {d} shell"),
            &shelled(&d_prism(d), t),
            want,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn near_seam_offset_face() {
    let mut c = Cells::default();
    for d in SEAMS {
        let body = d_prism(d);
        let flat = plane_face(&body, [0.0, 1.0, 0.0], d);
        c.cell(
            &format!("seam {d} offset"),
            &moved(&body, &[(flat, 0.5)]),
            d_area(5.0, d + 0.5) * 10.0,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn near_seam_sweep() {
    let mut c = Cells::default();
    for d in SEAMS {
        let rho = 8.0;
        let arc = Piece::Arc {
            centre: p3(rho, 0.0, 0.0),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, 0.0),
            angle: PI / 2.0,
        };
        let plane = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        c.cell(
            &format!("seam {d} sweep"),
            &swept_on(&d_region(d), &plane, &[arc]),
            PI / 2.0 * d_area(5.0, d) * rho,
            1e-9,
        );
    }
    c.done();
}

// ---------------------------------------------------------------------------------------------
// Trigger: a pole or an apex on a rim

fn viviani(r: f64) -> f64 {
    // the ball of radius 5 and the vertical cylinder of radius r through its axis
    simpson(
        |f| 2.0 / 3.0 * (125.0 - (25.0 - (2.0 * r * f.cos()).powi(2)).powf(1.5)),
        -PI / 2.0,
        PI / 2.0,
        20000,
    )
}

#[test]
fn pole_on_a_cut_rim_boolean() {
    let mut c = Cells::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let tool = cyl([2.0, 0.0, -6.0], 2.0, 12.0);
    let v = viviani(2.0);
    c.cell(
        "pole boolean subtract",
        &run(&ball, &tool, BooleanOp::Subtract),
        4.0 / 3.0 * PI * 125.0 - v,
        1e-8,
    );
    c.cell(
        "pole boolean intersect",
        &run(&ball, &tool, BooleanOp::Intersect),
        v,
        1e-8,
    );
    let cone = scx_make::cone(
        &at([0.0; 3]),
        [mm(3.0), mm(0.0)],
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let tool = cyl([1.5, 0.0, -1.0], 1.5, 7.0);
    let v = 5.0 * (9.0 * PI / 4.0 - 4.0);
    c.cell(
        "apex boolean subtract",
        &run(&cone, &tool, BooleanOp::Subtract),
        15.0 * PI - v,
        1e-9,
    );
    c.cell(
        "apex boolean intersect",
        &run(&cone, &tool, BooleanOp::Intersect),
        v,
        1e-9,
    );
    c.done();
}

/// The area of the disk of radius `r` beyond the line `y = y0` (zero past the disk).
fn cap_area(r: f64, y0: f64) -> f64 {
    if r <= y0 {
        0.0
    } else {
        r * r * (y0 / r).acos() - y0 * (r * r - y0 * y0).sqrt()
    }
}

/// The half cone (apex on the cut plane's rim): the cone of base radius 3 and height 5 beyond
/// the plane y = `y0`.
fn half_cone_volume(slope_r0: f64, z_from: f64, y0: f64) -> f64 {
    // the radius at height z is `slope_r0 - 0.6 z`; integrate the cap area up to where it runs out
    let z_end = (slope_r0 - y0) / 0.6;
    simpson(|z| cap_area(slope_r0 - 0.6 * z, y0), z_from, z_end, 400_000)
}

fn half_cone() -> Brep {
    let cone = scx_make::cone(
        &at([0.0; 3]),
        [mm(3.0), mm(0.0)],
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    run(
        &cone,
        &blk([-4.0, -4.0, -1.0], [8.0, 4.0, 7.0]),
        BooleanOp::Subtract,
    )
    .unwrap()
}

#[test]
fn apex_on_a_cut_plane_rim_shell_and_offset() {
    let mut c = Cells::default();
    let half = half_cone();
    c.cell("apex half cone", &Ok(half.clone()), 7.5 * PI, 1e-9);
    let t = 0.3;
    let delta = t * (1.0f64 + 0.36).sqrt();
    let core = half_cone_volume(3.0 - delta, t, t);
    c.cell("apex shell", &shelled(&half, t), 7.5 * PI - core, 1e-6);
    let cut = plane_face(&half, [0.0, 1.0, 0.0], 0.0);
    c.cell(
        "apex offset",
        &moved(&half, &[(cut, -0.3)]),
        half_cone_volume(3.0, 0.0, 0.3),
        1e-6,
    );
    c.done();
}

// ---------------------------------------------------------------------------------------------
// Trigger: far from the origin (1e5, 1e7)

const FAR: [[f64; 3]; 2] = [[1e5, 1e5, 1e5], [1e7, -1e7, 1e6]];

fn shift(o: [f64; 3], v: [f64; 3]) -> [f64; 3] {
    [o[0] + v[0], o[1] + v[1], o[2] + v[2]]
}

#[test]
fn far_from_the_origin_boolean() {
    let mut c = Cells::default();
    for o in FAR {
        let plate = blk(o, [20.0, 20.0, 20.0]);
        let bore = cyl(shift(o, [10.0, 10.0, -1.0]), 3.0, 22.0);
        c.cell(
            &format!("far {:e} boolean", o[0]),
            &run(&plate, &bore, BooleanOp::Subtract),
            8000.0 - PI * 9.0 * 20.0,
            1e-6,
        );
    }
    c.done();
}

#[test]
fn far_from_the_origin_blend() {
    let mut c = Cells::default();
    let (r, h, rd) = (1.0, 4.0, 5.0);
    let area = r * r * (1.0 - PI / 4.0);
    let k = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = PI * rd * rd * h - area * (2.0 * PI * rd - 2.0 * PI * k);
    for o in FAR {
        let b = cyl(o, rd, h);
        let e = edges_where(&b, |q| (q[2] - o[2] - h).abs() < 1e-6);
        c.cell(
            &format!("far {:e} blend", o[0]),
            &round(&b, e, r),
            want,
            1e-6,
        );
    }
    c.done();
}

#[test]
fn far_from_the_origin_shell_and_offset() {
    let mut c = Cells::default();
    for o in FAR {
        let b = blk(o, [20.0, 12.0, 6.0]);
        let t = 0.8;
        c.cell(
            &format!("far {:e} shell", o[0]),
            &shelled(&b, t),
            1440.0 - 18.4 * 10.4 * 4.4,
            1e-6,
        );
        let top = plane_face(&b, [0.0, 0.0, 1.0], o[2] + 6.0);
        c.cell(
            &format!("far {:e} offset", o[0]),
            &moved(&b, &[(top, 1.0)]),
            20.0 * 12.0 * 7.0,
            1e-6,
        );
    }
    c.done();
}

#[test]
fn far_from_the_origin_sweep() {
    let mut c = Cells::default();
    for o in FAR {
        let (pieces, len) = rounded_path(10.0, 6.0, 1.0, o);
        let want = 0.5 * (len - 2.0 * PI * 0.55);
        c.cell(
            &format!("far {:e} sweep", o[0]),
            &swept_on(&rect_region(0.3, 0.8, -0.5, 0.5), &start_plane(o), &pieces),
            want,
            1e-6,
        );
    }
    c.done();
}

// ---------------------------------------------------------------------------------------------
// Trigger: flush or overlapping by 1 and 2 times the tolerance

#[test]
fn overlap_by_the_tolerance_boolean() {
    let mut c = Cells::default();
    let t = tol();
    let a = blk([0.0; 3], [4.0, 4.0, 4.0]);
    for k in [0.0, 1.0, 2.0] {
        let b = blk([0.0, 0.0, 4.0 - k * t], [4.0, 4.0, 4.0]);
        c.cell(
            &format!("overlap {k}x boolean union"),
            &run(&a, &b, BooleanOp::Union),
            128.0 - 16.0 * k * t,
            1e-9,
        );
        let side = blk([4.0 - k * t, 0.0, 0.0], [4.0, 4.0, 4.0]);
        c.cell(
            &format!("overlap {k}x boolean side union"),
            &run(&a, &side, BooleanOp::Union),
            128.0 - 16.0 * k * t,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn wall_or_offset_of_the_tolerance() {
    let mut c = Cells::default();
    let t = tol();
    for k in [1.0, 2.0] {
        let w = k * t;
        let b = blk([0.0; 3], [10.0, 10.0, 10.0]);
        c.cell(
            &format!("tolerance {k}x shell wall"),
            &shelled(&b, w),
            1000.0 - (10.0 - 2.0 * w).powi(3),
            1e-9,
        );
        let top = plane_face(&b, [0.0, 0.0, 1.0], 10.0);
        c.cell(
            &format!("tolerance {k}x offset"),
            &moved(&b, &[(top, w)]),
            1000.0 + 100.0 * w,
            1e-9,
        );
    }
    c.done();
}

#[test]
fn closing_gap_of_the_tolerance_sweep() {
    let mut c = Cells::default();
    let t = tol();
    for k in [1.0, 2.0] {
        let pieces = vec![
            Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(10.0, 0.0, 0.0),
            },
            Piece::Line {
                from: p3(10.0, 0.0, 0.0),
                to: p3(10.0, 10.0, 0.0),
            },
            Piece::Line {
                from: p3(10.0, 10.0, 0.0),
                to: p3(0.0, 10.0, 0.0),
            },
            Piece::Line {
                from: p3(0.0, 10.0, 0.0),
                to: p3(0.0, k * t, 0.0),
            },
        ];
        // a gap within the zone closes the path: a ring of four mitres, 17.8. A wider one leaves
        // it open with three, and the first and the last leg, each 0.5 wide and 0.3 inside the
        // path, run through each other in the corner the ring has there: a block 0.5 by 0.5 by
        // 1 that both hold and the body holds once (issue 638). The legs' sum, 0.5 * (40 - 6 *
        // 0.55) = 18.35, counts it twice; less it, 18.1, which is the ring and what each leg
        // runs on past it, 0.3 long: 17.8 + 2 * 0.15. The gap itself, 1e-5, is under 1e-4 of it.
        let want = if k <= 1.0 {
            0.5 * (40.0 - 8.0 * 0.55)
        } else {
            0.5 * (40.0 - 6.0 * 0.55) - 0.5 * 0.5
        };
        c.cell(
            &format!("gap {k}x sweep"),
            &swept_on(
                &rect_region(0.3, 0.8, -0.5, 0.5),
                &start_plane([0.0; 3]),
                &pieces,
            ),
            want,
            1e-4,
        );
    }
    c.done();
}

// ---------------------------------------------------------------------------------------------
// Trigger: tangent contact at one point

#[test]
fn tangent_contact_at_one_point() {
    let mut c = Cells::default();
    // boolean: a ball resting on a block's top face
    let block = blk([-5.0, -5.0, 0.0], [10.0, 10.0, 4.0]);
    let ball = scx_make::sphere(
        &at([0.0, 0.0, 7.0]),
        mm(3.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    c.cell(
        "tangent boolean intersect",
        &run(&block, &ball, BooleanOp::Intersect),
        0.0,
        1e-9,
    );
    c.cell(
        "tangent boolean subtract",
        &run(&block, &ball, BooleanOp::Subtract),
        400.0,
        1e-9,
    );
    c.cell(
        "tangent boolean union",
        &run(&block, &ball, BooleanOp::Union),
        400.0 + 36.0 * PI,
        1e-9,
    );
    // blend: a post whose foot circle touches the disk's rim circle
    let both = union(&cyl([0.0; 3], 10.0, 3.0), &cyl([6.0, 0.0, 3.0], 4.0, 5.0));
    let rim = edges_where(&both, |q| {
        (q[2] - 3.0).abs() < 1e-9 && ((q[0] * q[0] + q[1] * q[1]).sqrt() - 10.0).abs() < 1e-6
    });
    c.cell(
        "tangent blend chamfer",
        &chamfer(&both, rim, 0.5),
        PI * (300.0 + 80.0) - 7.386_721_839_869_9,
        1e-9,
    );
    // shell: a boss tangent to the plate's edge
    let (a, b, h, r, hb, t) = (20.0, 12.0, 4.0, 3.0, 5.0, 0.8);
    let plate = union(&blk([0.0; 3], [a, b, h]), &cyl([r, 6.0, h], r, hb));
    let cav = (a - 2.0 * t) * (b - 2.0 * t) * (h - 2.0 * t) + PI * (r - t) * (r - t) * hb;
    c.cell(
        "tangent shell",
        &shelled(&plate, t),
        vol(&plate) - cav,
        1e-9,
    );
    // offset_faces: the plate's side face moved out past the boss's tangent point
    let side = plane_face(&plate, [1.0, 0.0, 0.0], 0.0);
    c.cell(
        "tangent offset",
        &moved(&plate, &[(side, 1.0)]),
        vol(&plate) + 48.0,
        1e-9,
    );
    // sweep: a profile edge on a corner centre of a rounded path; that edge turns in place
    // at each corner (PF19-a1). Pappus: A (L - 2 pi c).
    let (pieces, len) = rounded_path(10.0, 6.0, 1.0, [0.0; 3]);
    c.cell(
        "tangent sweep",
        &swept_on(
            &rect_region(0.3, 1.0, -0.5, 0.5),
            &start_plane([0.0; 3]),
            &pieces,
        ),
        0.7 * (len - 1.3 * PI),
        1e-9,
    );
    c.done();
}

// ---------------------------------------------------------------------------------------------
// Trigger: a feature past an edge's end, or ending a hair short of it

#[test]
fn past_an_edges_end_boolean() {
    let mut c = Cells::default();
    let b = blk([0.0; 3], [20.0, 10.0, 10.0]);
    for e in SEAMS {
        let short = blk([10.0, 2.0, 2.0], [10.0 - e, 6.0, 6.0]);
        c.cell(
            &format!("end {e} boolean tool short"),
            &run(&b, &short, BooleanOp::Subtract),
            2000.0 - (10.0 - e) * 36.0,
            1.05e-5 * 36.0 / 1640.0,
        );
        let past = blk([10.0, 2.0, 2.0], [10.0 + e, 6.0, 6.0]);
        c.cell(
            &format!("end {e} boolean tool past"),
            &run(&b, &past, BooleanOp::Subtract),
            2000.0 - 10.0 * 36.0,
            1.05e-5 * 36.0 / 1640.0,
        );
    }
    c.done();
}

#[test]
fn past_an_edges_end_shell_offset_sweep() {
    let mut c = Cells::default();
    for e in SEAMS {
        let plate = blk([0.0; 3], [20.0, 20.0, 2.0 + e]);
        c.cell(
            &format!("end {e} shell"),
            &shelled(&plate, 1.0),
            400.0 * (2.0 + e) - 18.0 * 18.0 * e,
            6.5e-3 / 800.0,
        );
        let step = prism(
            polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 8.0], [0.0, 8.0]]),
            0.0,
            3.0,
        );
        let body = union(&step, &blk([10.0, 0.0, 3.0], [10.0, 8.0, 2.0]));
        let low = plane_face(&body, [0.0, 0.0, 1.0], 3.0);
        // the low floor (the one for x < 10 at z = 3) raised past the high floor by e
        c.cell(
            &format!("end {e} offset"),
            &moved(&body, &[(low, 2.0 + e)]),
            80.0 * (5.0 + e) + 400.0,
            1.05e-5 * 80.0 / 800.0,
        );
        let (pieces, len) = rounded_path(2.0 + 2.0 * e, 6.0, 1.0, [0.0; 3]);
        let want = 0.5 * (len - 2.0 * PI * 0.55);
        c.cell(
            &format!("end {e} sweep"),
            &swept_on(
                &rect_region(0.3, 0.8, -0.5, 0.5),
                &start_plane([0.0; 3]),
                &pieces,
            ),
            want,
            1e-9,
        );
    }
    c.done();
}

// ---------------------------------------------------------------------------------------------
// The EC1 Open shapes

#[test]
fn thicken_of_a_closed_turned_sheet() {
    let mut c = Cells::default();
    let reg = rect_region(2.0, 4.0, 0.0, 3.0);
    let sheet = scx_make::revolve_sheet(
        &reg,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let run = |how: scx_offset::Thicken| {
        with_cx(|cx| {
            scx_offset::thicken(&sheet, how, Join::Extend, cx)
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"))
        })
    };
    let t = 0.2;
    // normals out: the solid between the sheet and its outward offset
    let outward = PI * (4.2f64 * 4.2 - 1.8 * 1.8) * 3.4 - PI * 12.0 * 3.0;
    // normals in: the sheet less its inward offset
    let inward = PI * 12.0 * 3.0 - PI * (3.8f64 * 3.8 - 2.2 * 2.2) * 2.6;
    // PF2720: the closed creases (the rectangle's corners turned) end where the walls' seams
    // cross them, so both sides build; the sheet's natural normals point out.
    let r = run(scx_offset::Thicken::Out(mm(t)));
    c.cell("thicken closed sheet (normals out)", &r, outward, 1e-9);
    let r = run(scx_offset::Thicken::In(mm(t)));
    c.cell("thicken closed sheet (normals in)", &r, inward, 1e-9);
    c.done();
}

#[test]
fn stitch_of_a_closed_turned_sheet() {
    let mut c = Cells::default();
    let reg = rect_region(2.0, 4.0, 0.0, 3.0);
    let sheet = scx_make::revolve_sheet(
        &reg,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let r = with_cx(|cx| {
        scx_stitch::stitch(&[&sheet], scx_stitch::Want::Solid, cx)
            .map(|s| s.done.body)
            .map_err(|e| format!("{e:?}"))
    });
    c.cell("stitch closed sheet solid", &r, 36.0 * PI, 1e-9);
    c.done();
}

#[test]
fn drafted_block_sides() {
    use scx_surface::Plane;
    let mut c = Cells::default();
    let body = blk([0.0; 3], [10.0, 8.0, 6.0]);
    let sides: Vec<_> = [
        ([1.0, 0.0, 0.0], 10.0),
        ([1.0, 0.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 8.0),
        ([0.0, 1.0, 0.0], 0.0),
    ]
    .iter()
    .map(|&(n, d)| plane_face(&body, n, d))
    .collect();
    let neutral = Plane::new(at([0.0; 3]));
    let pull = unit(0.0, 0.0, 1.0);
    let ang = 0.05f64;
    let r = with_cx(|cx| {
        scx_local::draft_faces(
            &body,
            &sides,
            &neutral,
            pull,
            scx_local::DraftAngle::FromPull(ang),
            cx,
        )
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
    });
    let k = ang.tan();
    let (a, b, h) = (10.0, 8.0, 6.0);
    let want = a * b * h - (a + b) * h * h * k + 4.0 / 3.0 * h * h * h * k * k;
    c.cell("draft four box sides", &r, want, 1e-9);
    c.done();
}

#[test]
fn shell_of_a_dome_on_a_chamfered_block() {
    let mut c = Cells::default();
    let block = blk([0.0; 3], [20.0, 20.0, 10.0]);
    let top = edges_where(&block, |q| (q[2] - 10.0).abs() < 1e-9);
    let chamfered = chamfer(&block, top, 1.0).unwrap();
    let ball = scx_make::sphere(
        &at([10.0, 10.0, 10.0]),
        mm(4.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body = run(&chamfered, &ball, BooleanOp::Union);
    let v_body = 3600.0 + (8000.0 - 5832.0) / 6.0 + 2.0 / 3.0 * PI * 64.0;
    c.cell("dome on chamfered block", &body, v_body, 1e-9);
    let Ok(body) = body else { return c.done() };
    let t = 0.5;
    let r2 = 2.0f64.sqrt();
    let z0 = 9.0 + t - t * r2;
    let w0 = 20.0 - 2.0 * t;
    let u1 = 38.0 - 2.0 * t * r2 - 2.0 * (10.0 - t);
    let core = w0 * w0 * (z0 - t) + (19.0f64.powi(3) - u1.powi(3)) / 6.0;
    let (rho, hh) = (4.0 - t, 4.0 - 0.0);
    let cap = PI * hh * hh * (3.0 * rho - hh) / 3.0;
    c.cell(
        "shell dome on chamfered block",
        &shelled(&body, t),
        v_body - core - cap,
        1e-9,
    );
    c.done();
}

#[test]
fn shell_of_a_lofted_neck_on_a_cylinder() {
    use scx_make::loft::{Loft, LoftRules, Section as LSection, loft};
    let mut c = Cells::default();
    let secs: Vec<LSection> = [(10.0, 2.0), (13.0, 1.5)]
        .iter()
        .map(|&(z, r)| {
            LSection::new(
                at([0.0, 0.0, z]),
                vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)],
            )
        })
        .collect();
    let neck = loft(
        &secs,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let base = cyl([0.0; 3], 6.0, 10.0);
    let body = run(&base, &neck, BooleanOp::Union);
    let frustum = |h: f64, r1: f64, r2: f64| PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
    let v_body = PI * 36.0 * 10.0 + frustum(3.0, 2.0, 1.5);
    c.cell("neck on cylinder", &body, v_body, 1e-6);
    let t = 0.3;
    let Ok(body) = body else {
        // the neck alone: its core is the frustum pulled in by the wall on every face
        let d = t * (1.0f64 + 1.0 / 36.0).sqrt();
        let want =
            frustum(3.0, 2.0, 1.5) - frustum(3.0 - 2.0 * t, 2.0 - t / 6.0 - d, 1.5 + t / 6.0 - d);
        c.cell("shell loft neck alone", &shelled(&neck, t), want, 1e-6);
        return c.done();
    };
    let delta = t * (1.0f64 + 1.0 / 36.0).sqrt();
    let cav = PI * 5.7 * 5.7 * 9.4 + frustum(3.0, 2.05 - delta, 1.55 - delta);
    c.cell(
        "shell neck on cylinder",
        &shelled(&body, t),
        v_body - cav,
        1e-6,
    );
    c.done();
}

#[test]
fn shell_of_a_cut_ball_with_a_hole_near_the_rim() {
    let mut c = Cells::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cap = run(
        &ball,
        &blk([-8.0, -8.0, -8.0], [16.0, 16.0, 10.0]),
        BooleanOp::Intersect,
    )
    .unwrap();
    let rim = 21.0f64.sqrt();
    let hole = cyl([rim - 0.5 - 1e-4, 0.0, -8.0], 0.5, 12.0);
    let body = run(&cap, &hole, BooleanOp::Subtract);
    c.cell("cut ball with a hole near the rim", &body, f64::NAN, 1e-9);
    let Ok(body) = body else { return c.done() };
    c.cell(
        "shell cut ball with a hole near the rim",
        &shelled(&body, 0.3),
        f64::NAN,
        1e-9,
    );
    c.done();
}

#[test]
fn thicken_of_a_seamed_cylinder_sheet() {
    use scx_num::extent2d::Extent2d;
    use scx_surface::{Cylinder, Surface};
    let mut c = Cells::default();
    let surface = Surface::Cylinder(Cylinder::new(at([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let bound = scx_make::Bound::Box(Extent2d::from_bounds(0.0, 0.0, 2.0 * PI * 3.0, 5.0).unwrap());
    let sheet = scx_make::face(&surface, &bound, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let out = with_cx(|cx| {
        scx_offset::thicken(&sheet, scx_offset::Thicken::Out(mm(0.2)), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    });
    // the solid between the cylinder and its offset, outward or inward by the normal's side
    let outward = PI * (3.2f64 * 3.2 - 9.0) * 5.0;
    let inward = PI * (9.0 - 2.8f64 * 2.8) * 5.0;
    let want = match &out {
        Ok(b) if (vol(b) - inward).abs() < (vol(b) - outward).abs() => inward,
        _ => outward,
    };
    c.cell("thicken seamed cylinder sheet", &out, want, 1e-9);
    c.done();
}

#[test]
fn region_area_of_arc_segments() {
    for th in [0.1f64, 1.0, 3.0, 6.0, 2.0 * PI - 1e-3] {
        let r = 7.0;
        let (pa, pb) = (p(r, 0.0), p(r * th.cos(), r * th.sin()));
        let segs = vec![
            Segment::arc(p(0.0, 0.0), pa, pb, Sense::Forward),
            Segment::line(pb, pa),
        ];
        let reg = Region::new(segs, vec![], doc().resolution()).unwrap();
        close(reg.area(), r * r * (th - th.sin()) / 2.0, 1e-12);
    }
}

// ---------------------------------------------------------------------------------------------
// The defects of the matrix, as the right answers (each twin is ignored until the cause is fixed)

#[test]
#[ignore = "EC3: unnamed Defect (Trace) cutting a flat 1e-5 from a cylinder's seam line"]
fn flat_cut_one_tolerance_from_a_cylinder_seam_builds() {
    let d = 1e-5;
    let tool = blk([-8.0, d, -1.0], [16.0, 8.0, 12.0]);
    truth(
        &run(&cyl([0.0; 3], 5.0, 10.0), &tool, BooleanOp::Subtract),
        d_area(5.0, d) * 10.0,
        1e-9,
    );
}

#[test]
#[ignore = "EC3: unnamed Defect (Piece, Classify) joining two blocks that overlap by one or two tolerances"]
fn blocks_overlapping_by_the_tolerance_join() {
    let t = tol();
    let a = blk([0.0; 3], [4.0, 4.0, 4.0]);
    for k in [1.0, 2.0] {
        let up = blk([0.0, 0.0, 4.0 - k * t], [4.0, 4.0, 4.0]);
        truth(&run(&a, &up, BooleanOp::Union), 128.0 - 16.0 * k * t, 1e-9);
        let side = blk([4.0 - k * t, 0.0, 0.0], [4.0, 4.0, 4.0]);
        truth(
            &run(&a, &side, BooleanOp::Union),
            128.0 - 16.0 * k * t,
            1e-9,
        );
    }
}

/// SW1 (80 "SW1 as built"; found by EC3 from research by @N3MI): a straight piece exactly
/// one resolution long is refused by name, `ShortPiece`, since its rail edges are not
/// provably longer than the resolution (they were an unnamed `Defect(Finish)`).
#[test]
fn sweep_round_a_path_with_a_one_tolerance_straight_piece_is_refused_by_name() {
    let e = tol();
    let (pieces, _) = rounded_path(2.0 + 2.0 * e, 6.0, 1.0, [0.0; 3]);
    let r = swept_on(
        &rect_region(0.3, 0.8, -0.5, 0.5),
        &start_plane([0.0; 3]),
        &pieces,
    );
    assert_eq!(cls(&r, f64::NAN, 1e-9), "REFUSED ShortPiece", "{r:?}");
}

/// SW1: across the whole band 1e-7..1e-3 for the straight piece, and round the resolution
/// to the last bits, a rounded sweep path is truth or refused by name, never a defect; the
/// named refusal is only within a relative 1e-6 of the resolution. Likewise a tiny arc piece
/// whose inner rail is about the resolution long.
#[test]
fn sweep_round_a_path_with_a_short_piece_is_truth_or_named_across_the_band() {
    let zone = tol();
    let rect = rect_region(0.3, 0.8, -0.5, 0.5);
    let mut es: Vec<f64> = (0..=40)
        .map(|k| 1e-7 * 10f64.powf(f64::from(k) / 10.0))
        .collect();
    for k in 1..=15 {
        let d = 10f64.powi(-k);
        es.extend([zone * (1.0 + d), zone * (1.0 - d)]);
    }
    es.extend((0..=20).map(|k| f64::from_bits(zone.to_bits() - 10 + k)));
    for e in es {
        let (pieces, len) = rounded_path(2.0 + 2.0 * e, 6.0, 1.0, [0.0; 3]);
        let got = cls(
            &swept_on(&rect, &start_plane([0.0; 3]), &pieces),
            0.5 * (len - 2.0 * PI * 0.55),
            1e-9,
        );
        let near = (e / zone - 1.0).abs() <= 1e-6;
        let ok = match got.as_str() {
            "REFUSED Piece" => e <= zone,
            "REFUSED ShortPiece" => near,
            "TRUTH" => e > zone && (near || e > zone * (1.0 + 1e-6)),
            _ => false,
        };
        assert!(ok, "e = {e:e}: {got}");
    }
    // A tiny arc of radius 5 about (1, 5, 0) between two unit lines; the profile's rails
    // run at radius 4.2..4.7, the inner one `4.2 th` long.
    for k in 0..=40 {
        let th = zone / 4.2 * (0.5 + 0.05 * f64::from(k));
        let (c, s) = (th.cos(), th.sin());
        let end = p3(1.0 + 5.0 * s, 5.0 - 5.0 * c, 0.0);
        let pieces = [
            Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(1.0, 0.0, 0.0),
            },
            Piece::Arc {
                centre: p3(1.0, 5.0, 0.0),
                axis: unit(0.0, 0.0, 1.0),
                start: p3(1.0, 0.0, 0.0),
                angle: th,
            },
            Piece::Line {
                from: end,
                to: p3(end.x + c, end.y + s, 0.0),
            },
        ];
        let got = cls(
            &swept_on(&rect, &start_plane([0.0; 3]), &pieces),
            0.5 * (2.0 + 4.45 * th),
            1e-9,
        );
        let inner = 4.2 * th;
        let ok = match got.as_str() {
            "REFUSED ShortPiece" => inner <= zone * (1.0 + 1e-6),
            "TRUTH" => inner > zone,
            _ => false,
        };
        assert!(ok, "inner rail {inner:e}: {got}");
    }
}

// SW1b (80 "SW1b as built", changed by CO31b): the shaped and railed sweeps (a twist, an
// end scale, the parallel and direction orientations, one line rail) over the same
// short-piece band as SW1, the floats round the resolution and tiny arc pieces, are never a
// defect. A path whose shortest piece is at most the zone is refused by name. Above the zone
// a sweep may be refused by name or build, and a body it builds is correct: the contract and
// one solid, no faces crossing (a pair with a procedural face is undecided by that name: the
// intersector has none yet), and the volume of its closed form to 1e-7
// relative plus the walls' net's certified bound (below). The procedural path sweep builds
// a twist and an end scale since CO31; this test asked for a refusal across the whole band.
#[test]
fn shaped_and_railed_sweeps_with_a_short_piece_are_named_or_true_across_the_band() {
    use scx_make::{Orientation, Rail, RailFit, Rails};
    let zone = tol();
    let rect = rect_region(0.3, 0.8, -0.5, 0.5);
    let shape = |orientation, twist, end_scale| {
        PathFrame::Shaped(Shape {
            orientation,
            twist,
            end_scale,
        })
    };
    let rail = |from, to| PathFrame::Railed {
        rails: Rails::One(Rail::Line { from, to }),
        fit: RailFit::Scale,
    };
    let frames = [
        shape(Orientation::Perpendicular, 0.5, 1.0),
        shape(Orientation::Perpendicular, 0.0, 1.5),
        shape(
            Orientation::Parallel {
                least_crossing: 0.0,
            },
            0.0,
            1.0,
        ),
        shape(
            Orientation::Direction {
                along: unit(0.0, 0.0, 1.0),
                least_sine: 1e-3,
            },
            0.0,
            1.0,
        ),
        rail(p3(0.0, 0.0, 1.0), p3(3.0, 0.0, 1.0)),
    ];
    let mut paths: Vec<Vec<Piece>> = Vec::new();
    let mut es: Vec<f64> = (0..=40)
        .map(|k| 1e-7 * 10f64.powf(f64::from(k) / 10.0))
        .collect();
    for k in 1..=15 {
        let d = 10f64.powi(-k);
        es.extend([zone * (1.0 + d), zone * (1.0 - d)]);
    }
    es.extend((0..=20).map(|k| f64::from_bits(zone.to_bits() - 10 + k)));
    for e in es {
        paths.push(rounded_path(2.0 + 2.0 * e, 6.0, 1.0, [0.0; 3]).0);
        // An open path: a line one long, then one e long.
        paths.push(vec![
            Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(1.0, 0.0, 0.0),
            },
            Piece::Line {
                from: p3(1.0, 0.0, 0.0),
                to: p3(1.0 + e, 0.0, 0.0),
            },
        ]);
    }
    for k in 0..=40 {
        let th = zone / 4.2 * (0.5 + 0.05 * f64::from(k));
        let (c, s) = (th.cos(), th.sin());
        let end = p3(1.0 + 5.0 * s, 5.0 - 5.0 * c, 0.0);
        paths.push(vec![
            Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(1.0, 0.0, 0.0),
            },
            Piece::Arc {
                centre: p3(1.0, 5.0, 0.0),
                axis: unit(0.0, 0.0, 1.0),
                start: p3(1.0, 0.0, 0.0),
                angle: th,
            },
            Piece::Line {
                from: end,
                to: p3(end.x + c, end.y + s, 0.0),
            },
        ]);
    }
    // A piece's length, and the closed form of a built body: the profile's area times
    // `int k(a)^2 da` with `k(a) = 1 + (end_scale - 1) a / L` (`L (1 + k + k^2 / 3)`), less
    // Pappus's term on an arc. Only the paths above build (lines and arcs about z, each arc
    // turning left): the profile's centroid starts 0.55 off the path along +y, the arc's
    // inside, and on the arc is `k(a)` times that turned by `twist a / L`.
    let length = |p: &Piece| match *p {
        Piece::Line { from, to } => from.distance(to),
        Piece::Arc {
            centre,
            start,
            angle,
            ..
        } => start.distance(centre) * angle.abs(),
        ref other @ Piece::Helix { .. } => panic!("{other:?}"),
    };
    let area = 0.5;
    let closed_form = |pieces: &[Piece], twist: f64, end_scale: f64| {
        let l: f64 = pieces.iter().map(length).sum();
        let k = end_scale - 1.0;
        let v = area * l * (1.0 + k + k * k / 3.0);
        let (mut a0, mut pappus) = (0.0, 0.0);
        for p in pieces {
            let len = length(p);
            if let Piece::Arc {
                centre,
                start,
                axis,
                ..
            } = *p
            {
                // every arc turns left about +z, towards the profile's centroid
                assert!(axis.as_vec().z == 1.0, "{p:?}");
                let curvature = 1.0 / start.distance(centre);
                let g = |a: f64| {
                    let s = 1.0 + k * a / l;
                    s * s * s * (twist * a / l).cos()
                };
                let simpson = len / 6.0 * (g(a0) + 4.0 * g(a0 + len / 2.0) + g(a0 + len));
                pappus += area * curvature * 0.55 * simpson;
            }
            a0 += len;
        }
        v - pappus
    };
    let mut built = 0;
    for pieces in &paths {
        let Ok(path) = Path::new(pieces, doc().resolution()) else {
            continue;
        };
        let shortest = pieces.iter().map(length).fold(f64::INFINITY, f64::min);
        for frame in &frames {
            let r = sweep(
                &rect,
                &start_plane([0.0; 3]),
                &path,
                frame,
                &mut PlainCx::new().cx(&doc()),
            )
            .map(|m| m.body)
            .map_err(|e| format!("{e:?}"));
            let got = cls(&r, f64::NAN, 1e-9);
            assert!(
                !got.starts_with("DEFECT"),
                "{frame:?} on {pieces:?}: {got} {r:?}"
            );
            let Ok(b) = &r else { continue };
            assert!(
                shortest > zone,
                "{frame:?} on {pieces:?}: built with a piece {shortest:e} long"
            );
            // Kept upright about z along these paths in z = 0 is the perpendicular sweep
            // (`upright_square`, the pin's `segments_square_to`): it builds too. A parallel
            // profile (in x = 0, no twist or scale) moves through the planes x = c along an
            // open path that keeps crossing them (PF1044): Cavalieri's volume, its area
            // times how far the path runs in x.
            let (want, end_scale) = match *frame {
                PathFrame::Shaped(Shape {
                    orientation,
                    twist,
                    end_scale,
                }) if orientation == Orientation::Perpendicular
                    || matches!(orientation, Orientation::Direction { along, .. } if along == UnitVec3::Z) =>
                {
                    (closed_form(pieces, twist, end_scale), end_scale)
                }
                PathFrame::Shaped(Shape {
                    orientation: Orientation::Parallel { .. },
                    ..
                }) => {
                    let (Some(Piece::Line { from, .. }), Some(Piece::Line { to, .. })) =
                        (pieces.first(), pieces.last())
                    else {
                        panic!("{frame:?} on {pieces:?}: built")
                    };
                    (area * (to.x - from.x), 1.0)
                }
                // One rail parallel to the first line, one above the path's plane: on the
                // skin since PF1044 (smooth open paths). The rail meets each station's plane
                // `py tan` along x of the path's point, so its distance is `1 + O(py^2)`
                // (`py`, the path's sideways run, is under 1e-4 here): the plain sweep's
                // closed form, to far inside the bound below.
                PathFrame::Railed { .. } => (closed_form(pieces, 0.0, 1.0), 1.0),
                PathFrame::Shaped(_) => panic!("{frame:?} on {pieces:?}: built"),
            };
            assert!(valid(b), "{frame:?} on {pieces:?}: {}", verdict(b));
            let crossed = with_cx(|cx| scx_check::faces_cross(b, cx).unwrap());
            // No crossing found. The intersector refuses every pair with a procedural face by
            // that name (it has no procedural surface-surface intersection yet), so those
            // pairs, and only those, may stay undecided; the volume below is the check.
            assert!(
                crossed.list.is_empty(),
                "{frame:?} on {pieces:?}: {crossed:?}"
            );
            // A twist through the short piece: each vertex's path turns at both its joints
            // and is cut there (PF3673), an edge a zone or a few long, along which the march
            // between the two walls beside it stalls (every twisted path here, pieces 1.19e-5
            // to 2.98e-5 long). Main built one edge over it that failed Full `Kink` at the
            // joint; the stall stays undecided, a finding no longer.
            let short_twist =
                matches!(frame, PathFrame::Shaped(Shape { twist, .. }) if *twist != 0.0);
            for u in &crossed.undecided {
                let scx_check::Undecided::SsiRefused { cause, .. } = u else {
                    panic!("{frame:?} on {pieces:?}: {u:?}")
                };
                let named = format!("{cause:?}");
                assert!(
                    named.starts_with("Procedural")
                        || (short_twist && named.starts_with("Stalled")),
                    "{frame:?} on {pieces:?}: {u:?}"
                );
            }
            // The one truth, to the body's own stated bound: the walls are the procedural
            // net, certified within the resolution's approximation tolerance of the law, so
            // the volume is within that times the walls' area (at most the profile's
            // perimeter, 3, scaled by the larger end, along the path), plus 1e-7 relative.
            let walls = 3.0 * end_scale.max(1.0) * pieces.iter().map(length).sum::<f64>();
            let bound = 1e-7 * want + doc().resolution().approx().mm() * walls;
            let v = vol(b);
            assert!(
                (v - want).abs() <= bound,
                "{frame:?} on {pieces:?}: vol {v:.12} want {want:.12}"
            );
            built += 1;
        }
    }
    eprintln!("built and true: {built}");
}
