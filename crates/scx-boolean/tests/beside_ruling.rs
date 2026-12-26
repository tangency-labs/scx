// Written for solidcorex. Apache-2.0.
//! A block whose side lies along a cone's or a cylinder's generator, a hair inside the wall, and
//! whose corner stands beside that generator: the side crosses the wall on one flank only, and
//! the body is cut there (PF8112).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn volume_of(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> f64 {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let mut budget = scx_num::budget::Budget::unlimited();
    scx_mass::volume(&done.body, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The wall `rho = 1 + k z` over the heights 0 to 8; the block's side 5e-6 inside its generator
/// at angle 0, its corner 0.001 beside it (the side crosses the wall 0.0032 to 0.0045 beside it).
/// Inward the block holds the half of the body past that corner; outward it holds a film of it
/// 5e-6 deep, which its volume cannot show: there the lost crossing left the union an edge of four
/// fins, which the contract refuses.
#[test]
fn a_block_beside_a_generator_takes_its_side_of_the_wall() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (inside, corner) = (5e-6, 1e-3);
    for k in [0.125, 0.0] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = if k == 0.0 {
            cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body
        } else {
            cone(&up, [mm(1.0), mm(2.0)], mm(8.0), &doc).unwrap().body
        };
        let whole = PI * (1.0 + 8.0 * k + 64.0 * k * k / 3.0) * 8.0;
        // Half of it, less the slab from the axis to the corner, `2 rho` wide but for `y^2`.
        let strip = 2.0 * corner * (8.0 + 32.0 * k);
        for side in [1.0, -1.0] {
            // The frame's `x` away from the generator, its `z` out of the wall.
            let n = Vec3::new(1.0, 0.0, -k);
            let x = Vec3::Y * side;
            let up_side = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
            for inward in [true, false] {
                let z = if inward { -n } else { n };
                let y = *z.cross(x).normalized().unwrap();
                // The block from 6 below the body to 12 above it, along its side.
                let low = if y.dot(up_side) > 0.0 { -6.0 } else { -14.0 };
                let o = Point3::new(1.0 - inside, 0.0, 0.0) + x * corner + y * low;
                let size = [mm(4.0), mm(20.0), mm(9.0)];
                let tool = block(&Frame::new(o, z, x).unwrap(), size, &doc)
                    .unwrap()
                    .body;
                let shared = if inward { 0.5 * whole - strip } else { 0.0 };
                for (a, b, order) in [(&body, &tool, "body first"), (&tool, &body, "tool first")] {
                    let tag = format!("k {k} side {side} inward {inward} {order}");
                    let first = if order == "body first" { whole } else { 720.0 };
                    for (op, want) in [
                        (BooleanOp::Union, whole + 720.0 - shared),
                        (BooleanOp::Subtract, first - shared),
                    ] {
                        let got = volume_of(a, b, op, &tag);
                        assert!((got - want).abs() <= 1e-5, "{tag} {op:?}: {got} not {want}");
                    }
                    if inward {
                        let got = volume_of(a, b, BooleanOp::Intersect, &tag);
                        assert!((got - shared).abs() <= 1e-5, "{tag}: {got} not {shared}");
                    }
                }
            }
        }
    }
}

/// The same block whole, its side parted by a seam 0.001 beside the generator instead of ending
/// there: the touch line on one piece stands for the crossing on the other, as on a side in one
/// piece. Read as cut past the seam, the empty results were refused for a sliver between the two.
#[test]
fn a_seam_beside_a_generator_cuts_no_sliver() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (inside, seam) = (5e-6, 1e-3);
    for k in [0.125, 0.0] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = if k == 0.0 {
            cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body
        } else {
            cone(&up, [mm(1.0), mm(2.0)], mm(8.0), &doc).unwrap().body
        };
        let whole = PI * (1.0 + 8.0 * k + 64.0 * k * k / 3.0) * 8.0;
        for inward in [true, false] {
            let n = Vec3::new(1.0, 0.0, -k);
            let z = if inward { -n } else { n };
            let y = *z.cross(Vec3::Y).normalized().unwrap();
            let low = if y.z > 0.0 { -6.0 } else { -14.0 };
            let o = Point3::new(1.0 - inside, -7.0, 0.0) + y * low;
            let size = [mm(15.0), mm(20.0), mm(9.0)];
            let tool = block(&Frame::new(o, z, Vec3::Y).unwrap(), size, &doc)
                .unwrap()
                .body;
            let by = Frame::new(Point3::new(0.0, seam, 0.0), Vec3::Y, Vec3::X).unwrap();
            let by = scx_surface::Surface::Plane(scx_surface::Plane::new(by));
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let stop = scx_num::budget::Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let faces: Vec<_> = tool.faces().map(scx_brep::Face::id).collect();
            let by = [scx_boolean::Tool::Surface(&by)];
            let tool = scx_boolean::split_faces(&tool, &faces, &by, &mut cx)
                .unwrap()
                .body;
            let tag = format!("k {k} inward {inward}");
            // The film outside the block is the touch's.
            let gone = if inward {
                BooleanOp::Subtract
            } else {
                BooleanOp::Intersect
            };
            let none =
                boolean(&body, &tool, gone, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(none.body.faces().count(), 0, "{tag}");
            let less = boolean(&tool, &body, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            // Inward the wall is open along the line from one flank to the other. A seam clear of
            // it leaves 28 edges; this one is in two pieces, and its ends part the two arcs that
            // close the opening. Outward nothing is cut, and the seam is taken out (20 with it).
            let edges = if inward { 31 } else { 19 };
            assert_eq!(less.body.edges().count(), edges, "{tag}: a sliver");
            let left = if inward { 2700.0 - whole } else { 2700.0 };
            let got = volume_of(&tool, &body, BooleanOp::Subtract, &tag);
            assert!((got - left).abs() <= 1e-4, "{tag}: {got} not {left}");
        }
    }
}

/// `a` united with `b` under `proofs`: its faces, edges, solids and volume, the contract held (solids may share a
/// line) and nothing found by the Full check.
fn united(a: &Brep, b: &Brep, proofs: Proofs, tag: &str) -> ([usize; 3], f64) {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let full = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{tag}: {:?}", full.list);
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let mut budget = scx_num::budget::Budget::unlimited();
    let volume = scx_mass::volume(&done.body, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value;
    let solids = done.body.regions().filter(|r| r.is_solid()).count();
    let counts = [done.body.faces().count(), done.body.edges().count(), solids];
    (counts, volume)
}

/// `body` with every face parted at `y = at`.
fn parted(body: &Brep, at: f64) -> Brep {
    let doc = Document::default();
    let by = Frame::new(Point3::new(0.0, at, 0.0), Vec3::Y, Vec3::X).unwrap();
    let by = scx_surface::Surface::Plane(scx_surface::Plane::new(by));
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    scx_boolean::split_faces(body, &faces, &[scx_boolean::Tool::Surface(&by)], &mut cx)
        .unwrap()
        .body
}

/// A cylinder of radius 1 beside a block's side `x = 1 - inside`, the side parted by a seam near
/// the line they touch at (PF8231). The two share that line alone, wherever the seam stands: two
/// solids, the parted block's 10 faces and the cylinder's 3. The cylinder's own seam stands on the
/// line, or a quarter turn off it: 20 edges and 3 either way.
#[test]
fn a_cylinder_touches_a_parted_side_as_it_does_a_whole_one() {
    let mm = Length::from_mm;
    let doc = Document::default();
    for (x, own_seam) in [(Vec3::X, true), (Vec3::Y, false)] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
        for inside in [0.0, 2e-6, 5e-6] {
            let o = Point3::new(1.0 - inside, -7.0, -6.0);
            let size = [mm(9.0), mm(15.0), mm(20.0)];
            let tool = block(&Frame::new(o, Vec3::Z, Vec3::X).unwrap(), size, &doc)
                .unwrap()
                .body;
            for seam in [5.0, 0.003, 0.001, -0.001, -0.003, 0.02] {
                let tool = parted(&tool, seam);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (a, b, order) in [(&tool, &rod, "block first"), (&rod, &tool, "rod first")]
                    {
                        let tag = format!(
                            "own seam {own_seam} in {inside:e} seam {seam} {proofs:?} {order}"
                        );
                        let (counts, volume) = united(a, b, proofs, &tag);
                        assert_eq!(counts, [13, 23, 2], "{tag}");
                        let want = 2700.0 + 8.0 * PI;
                        assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
                    }
                }
            }
        }
    }
}

/// The same, the block standing on a foot that carries the cylinder too: the line is no sole link,
/// the crevice either side of it is closed, and it is closed past the seam as it is on a whole
/// side.
#[test]
fn a_crevice_beside_a_parted_side_is_closed_past_the_seam() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let made = |o: Point3, size: [f64; 3]| {
        block(
            &Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
            size.map(mm),
            &doc,
        )
        .unwrap()
        .body
    };
    let join = |a: &Brep, b: &Brep| {
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = scx_num::budget::Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
    };
    for (x, own_seam) in [(Vec3::X, true), (Vec3::Y, false)] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
        for inside in [0.0, 2e-6, 5e-6] {
            let side = 1.0 - inside;
            let foot = made(Point3::new(-3.0, -7.0, -6.0), [15.0, 15.0, 6.0]);
            let wall = made(Point3::new(side, -7.0, -6.0), [9.0, 15.0, 20.0]);
            let whole = join(&foot, &wall);
            let base = 15.0 * 15.0 * 6.0 + 9.0 * 15.0 * 14.0;
            let mut of_whole = None;
            for seam in [None, Some(5.0), Some(0.003), Some(0.001), Some(-0.001)] {
                let tool = seam.map_or_else(|| whole.clone(), |y| parted(&whole, y));
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (a, b, order) in [(&tool, &rod, "block first"), (&rod, &tool, "rod first")]
                    {
                        let tag = format!(
                            "foot, own seam {own_seam} in {inside:e} seam {seam:?} {proofs:?} {order}"
                        );
                        let (counts, volume) = united(a, b, proofs, &tag);
                        assert_eq!(counts[2], 1, "{tag}");
                        let want = *of_whole.get_or_insert(volume);
                        assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
                    }
                }
            }
            let want = of_whole.unwrap();
            assert!((want - base - 8.0 * PI).abs() < 1e-5, "{inside:e}: {want}");
        }
    }
}

/// The touch interrupted: a round hole in the block's side, on the line (PF8112). The closed body and
/// its volume, whether the side is parted or not.
///
/// Radius 0.02: the line stands to either side of the hole, two solids. (A seam beside the line there
/// is [`a_hole_and_a_seam_beside_the_line_build_no_wrong_body`].) Radius 0.0005, the rim all within
/// the coincidence of the cylinder: a side a hair inside the wall is cut on its flanks. (With the
/// side on the wall exactly, no flank to cut, the order of the faces round the line is undecided, as
/// it was.)
#[test]
fn a_cylinder_touches_a_side_past_a_hole_on_the_line() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let deep = 0.5;
    let seams = [None, Some(5.0), Some(0.001), Some(-0.001)];
    for (r, depths, seams) in [
        (0.02, &[0.0, 2e-6, 5e-6][..], &seams[..2]),
        (5e-4, &[2e-6, 5e-6][..], &seams[..]),
    ] {
        for (x, own_seam) in [(Vec3::X, true), (Vec3::Y, false)] {
            let up = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
            let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
            for &inside in depths {
                let side = 1.0 - inside;
                let at = Frame::new(Point3::new(side, -7.0, -6.0), Vec3::Z, Vec3::X).unwrap();
                let whole = block(&at, [mm(9.0), mm(15.0), mm(20.0)], &doc)
                    .unwrap()
                    .body;
                let into = Point3::new(side - 0.5, 0.0, 4.0);
                let into = Frame::new(into, Vec3::X, Vec3::Y).unwrap();
                let drill = cylinder(&into, mm(r), mm(0.5 + deep), &doc).unwrap().body;
                let (settings, mut scratch) = (Settings::new(), Scratch::new());
                let stop = scx_num::budget::Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let whole = boolean(&whole, &drill, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
                for &seam in seams {
                    let tool = seam.map_or_else(|| whole.clone(), |y| parted(&whole, y));
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        for (a, b, order) in
                            [(&tool, &rod, "block first"), (&rod, &tool, "rod first")]
                        {
                            let tag = format!(
                                "hole {r}, own seam {own_seam} in {inside:e} seam {seam:?} \
                                 {proofs:?} {order}"
                            );
                            let (counts, volume) = united(a, b, proofs, &tag);
                            if r > 0.01 {
                                assert_eq!(counts[2], 2, "{tag}: {counts:?}");
                            }
                            let want = 2700.0 + PI * (8.0 - r * r * deep);
                            assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
                        }
                    }
                }
            }
        }
    }
}

/// A hole wider than the coincidence on the line, and a seam beside the line within it: refused, as
/// before, or a body of the right volume in which the Full check finds nothing. (Read as crossings on
/// one piece and as the touch on the other, it was built with vertices within the coincidence of each
/// other.)
#[test]
fn a_hole_and_a_seam_beside_the_line_build_no_wrong_body() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for (r, x, inside) in [
        (0.02, Vec3::X, 2e-6),
        (0.02, Vec3::Y, 5e-6),
        (0.5, Vec3::X, 5e-6),
        (0.5, Vec3::Y, 2e-6),
    ] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
        let at = Frame::new(Point3::new(1.0 - inside, -7.0, -6.0), Vec3::Z, Vec3::X).unwrap();
        let whole = block(&at, [mm(9.0), mm(15.0), mm(20.0)], &doc)
            .unwrap()
            .body;
        let into = Frame::new(Point3::new(0.5 - inside, 0.0, 4.0), Vec3::X, Vec3::Y).unwrap();
        let drill = cylinder(&into, mm(r), mm(1.0), &doc).unwrap().body;
        let whole = boolean(&whole, &drill, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        for seam in [0.001, -0.001] {
            let tool = parted(&whole, seam);
            for (a, b) in [(&tool, &rod), (&rod, &tool)] {
                let Ok(done) = boolean(a, b, BooleanOp::Union, &mut cx) else {
                    continue;
                };
                let tag = format!("hole {r} in {inside:e} seam {seam}");
                let full = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(full.list.is_empty(), "{tag}: {:?}", full.list);
                let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
                let mut budget = scx_num::budget::Budget::unlimited();
                let volume =
                    scx_mass::volume(&done.body, acc, &mut Scratch::new(), &mut budget, &stop)
                        .unwrap()
                        .value;
                let want = 2700.0 + PI * (8.0 - r * r * 0.5);
                assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
            }
        }
    }
}

/// PF8417: a side that holds the touch line and ends in a corner 0.001 past it, square or turning
/// 45 degrees away. The corner stands within the coincidence of the wall, so the wall meets the
/// block there and on the line: no sole link, and the crevice is closed from the corner's edge to
/// the mouth's line on the other flank, one solid of 9 faces (as the pin has it, with 19 edges).
/// The corner's edge is cut in three and the mouth's line is one more; each rim of the cylinder
/// keeps its arc and bounds the side inside the mouth in two pieces, parted at the touch line's
/// end (the pin's two edges fewer), wherever the cylinder's own seam is.
///
/// A slot across the square corner cuts the strip in two, a third face's sections: each part is
/// closed by itself, up to the slot's faces and no farther.
#[test]
fn a_side_that_ends_in_a_corner_beside_its_touch_line_is_joined_to_the_corner() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let made = |f: &Frame, size: [f64; 3]| block(f, size.map(mm), &doc).unwrap().body;
    for (x, own_seam) in [(Vec3::X, true), (Vec3::Y, false)] {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
        for inside in [0.0, 2e-6, 5e-6] {
            let side = 1.0 - inside;
            let at = |o: Point3| Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let low = at(Point3::new(side, -7.0, -6.0));
            let corner = made(&low, [9.0, 7.001, 20.0]);
            let on = Vec3::new(1.0, 1.0, 0.0);
            let o = Point3::new(side, 0.001, -7.0) - on * 5.0;
            let cut = made(&Frame::new(o, Vec3::Z, on).unwrap(), [30.0, 30.0, 22.0]);
            let turned = {
                let (settings, mut scratch) = (Settings::new(), Scratch::new());
                let stop = scx_num::budget::Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let full = made(&low, [9.0, 15.0, 20.0]);
                boolean(&full, &cut, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body
            };
            let slotted = {
                let (settings, mut scratch) = (Settings::new(), Scratch::new());
                let stop = scx_num::budget::Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let slot = made(&at(Point3::new(0.0, -8.0, 3.0)), [1.5, 9.0, 2.0]);
                boolean(&corner, &slot, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body
            };
            let square = 9.0 * 7.001 * 20.0;
            let cut_off = (1.5 - side) * 7.001 * 2.0;
            let away = 2700.0 - 0.5 * 7.999 * 7.999 * 20.0;
            for (name, tool, alone, [faces, edges]) in [
                ("square", &corner, square, [6, 12]),
                ("turned", &turned, away, [7, 15]),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (a, b, order) in [(tool, &rod, "block first"), (&rod, tool, "rod first")] {
                        let tag =
                            format!("{name}, own seam {own_seam} in {inside:e} {proofs:?} {order}");
                        let (counts, volume) = united(a, b, proofs, &tag);
                        let want = [faces + 3, edges + 9, 1];
                        assert_eq!(counts, want, "{tag}");
                        let want = alone + 8.0 * PI;
                        assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
                    }
                }
            }
            for (a, b) in [(&slotted, &rod), (&rod, &slotted)] {
                let tag = format!("slotted, own seam {own_seam} in {inside:e}");
                let ([faces, _, solids], volume) = united(a, b, Proofs::Prove, &tag);
                assert_eq!([faces, solids], [13, 1], "{tag}");
                let want = square - cut_off + 8.0 * PI;
                assert!((volume - want).abs() < 1e-6, "{tag}: {volume} not {want}");
            }
        }
    }
}
