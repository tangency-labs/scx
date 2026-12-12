// Written for solidcorex. Apache-2.0.
//! Parts whose figures are closed forms, read from files that write them awkwardly: a sliver
//! lens, a plate finer than the file states, cylinders a micrometre apart, a swept tube wall,
//! a pocket inside its edge tolerance, a dome whose edges lie off it, a rounded corner written
//! as a spline.

use super::*;
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{EdgeId, EdgeShape};
use scx_make::{block, cylinder};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Note, ProvedTo};
use scx_surface::blend::Section;
use std::f64::consts::PI;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn box_solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    run(|cx| block(&frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), size, cx))
        .unwrap()
        .body
}

fn step_of(b: &Brep) -> String {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new("body", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .text
}

/// SolidCraft `a_sliver_planar_face_passes_smlibs_check` (#12757): a lens 0.77 mm long and 1e-5 mm
/// wide on a plane (a sliver where two faces of a part nearly meet), in a file stating 1e-6 mm,
/// reads as one sheet face of the lens's area, 2/3 * 0.77 * 1e-5, and passes the full check (SMLib
/// refused such a body for the plane's parameter box lying within its tolerance across the lens).
#[test]
fn a_sliver_planar_face_passes_smlibs_check() {
    let imp = read_text(&planar_lens(0.77, 1e-5));
    let b = the_body(&imp, SolidOrSheet::Sheet, "lens");
    assert_eq!(b.body.faces().count(), 1);
    // A circular segment of chord L and height w: (2/3) L w, to a relative (4/5)(w/L)^2 = 1.4e-10.
    let want = 2.0 / 3.0 * 0.77 * 1e-5;
    assert!(
        rel(surface_area(&b.body), want) < 1e-6,
        "{} vs {want}",
        surface_area(&b.body)
    );
    // A full check finds no defect. It leaves one thing undecided: the lens's two edges, 1e-5
    // apart at the middle, are exactly the 1e-5 within which it cannot tell them from one edge.
    let r = run(|cx| scx_check::check(&b.body, cx, Scope::Full)).unwrap();
    assert!(r.list.is_empty(), "{:?}", r.list);
    assert!(
        r.undecided.iter().all(|u| matches!(
            u,
            scx_check::Undecided::EdgesWithinCoincidence {
                why: scx_check::Why::AtAllowance,
                ..
            }
        )),
        "{:?}",
        r.undecided
    );
}

/// SolidCraft `a_solid_with_edges_shorter_than_the_stated_tolerance_is_read_at_its_own`: a plate 4
/// um thick in a file that states 0.01 mm, as exporters do beside geometry far finer: the plate's
/// 4 um edges are shorter than the stated tolerance can tell from a point. It reads as the closed
/// plate (volume 0.4 mm^3, full check clean) and says it was proved finer than stated; a file whose
/// stated tolerance resolves every edge is read once, at what it states, and so is one whose
/// shortest edge is twice the stated tolerance.
#[test]
fn a_solid_with_edges_shorter_than_the_stated_tolerance_is_read_at_its_own() {
    let stating_coarse = |thickness: f64| {
        let text = step_of(&box_solid([0.0; 3], [10.0, 10.0, thickness]));
        let line = text
            .lines()
            .find(|l| l.contains("UNCERTAINTY_MEASURE_WITH_UNIT"))
            .unwrap();
        let (head, rest) = line.split_once("LENGTH_MEASURE(").unwrap();
        let (_, tail) = rest.split_once(')').unwrap();
        let coarse = text.replace(line, &format!("{head}LENGTH_MEASURE(0.01){tail}"));
        (text, coarse)
    };
    let source = ReadOptions::default().proving_to(ProvedTo::Source);
    let finer = |imp: &Import| {
        imp.built[0].notes.iter().find_map(|n| match n {
            Note::ProvedFinerThanStated {
                stated,
                smallest,
                proved_to,
            } => Some((*stated, *smallest, *proved_to)),
            _ => None,
        })
    };
    let (text, coarse) = stating_coarse(0.004);
    let imp = import_with(&coarse, &source);
    let b = the_body(&imp, SolidOrSheet::Solid, "thin plate");
    assert!(rel(vol(&b.body), 0.4) < 1e-9, "volume {}", vol(&b.body));
    sound_solid("thin plate", &b.body);
    // The part is read at a quarter of its shortest edge (1 um), and says so.
    let (stated, smallest, proved_to) = finer(&imp).expect("read finer than stated");
    assert!(
        (stated - 0.01).abs() < 1e-12
            && (smallest - 0.004).abs() < 1e-12
            && (proved_to - 1e-3).abs() < 1e-12,
        "{:?}",
        b.notes
    );
    // A file whose stated tolerance resolves every edge is read once, at what it states.
    let imp = import_with(&text, &source);
    let b = the_body(&imp, SolidOrSheet::Solid, "plate as written");
    assert_eq!(finer(&imp), None, "{:?}", b.notes);
    // So is one whose shortest edge is twice the stated tolerance: its vertices' balls touch, no more.
    let (_, coarse) = stating_coarse(0.02);
    let imp = import_with(&coarse, &source);
    let b = the_body(&imp, SolidOrSheet::Solid, "plate at twice the tolerance");
    assert!(rel(vol(&b.body), 2.0) < 1e-9);
    assert_eq!(finer(&imp), None, "{:?}", b.notes);
}

/// SolidCraft `a_strip_between_two_circles_a_micrometre_apart_reads_finer_and_passes_the_check`
/// (#25974): two cylinders of radius 17.65 and height 10, one on the other, whose axes are 1 um
/// apart, in a file stating 0.01 mm. At the step their circles cross and leave two strips at most
/// 1 um wide. The part is read finer than stated and passes the full check, with the two
/// cylinders' volume (the strips have none); a hole of radius 1.5 cut through the step passes it
/// too, with the volume less each half's overlap of the hole's disc with its cylinder's disc
/// over a height of 5.
#[test]
fn a_strip_between_two_circles_a_micrometre_apart_reads_finer_and_passes_the_check() {
    let imp = read_text(include_str!("../data/b19_cylinders_offset_by_a_strip.step"));
    let b = the_body(&imp, SolidOrSheet::Solid, "two cylinders");
    assert_eq!(b.body.faces().count(), 6);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    sound_solid("two cylinders", &b.body);
    let (r, h) = (17.65, 10.0);
    assert!(rel(vol(&b.body), 2.0 * PI * r * r * h) < 1e-6);
    // A hole of radius 1.5 about x = -r, from z = 5 to 15, through the wall of both cylinders and
    // the strip between them.
    let hole = run(|cx| {
        cylinder(
            &frame([-r, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(1.5),
            mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let holed = run(|cx| boolean(&b.body, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    sound_solid("holed", &holed);
    let overlap = |d: f64| {
        let (a, b) = (1.5_f64, r);
        let s = ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)).sqrt();
        a * a * ((d * d + a * a - b * b) / (2.0 * d * a)).det_acos()
            + b * b * ((d * d + b * b - a * a) / (2.0 * d * b)).det_acos()
            - 0.5 * s
    };
    let volume = 2.0 * PI * r * r * h - 5.0 * (overlap(r) + overlap(r + 1e-3));
    assert!(
        rel(vol(&holed), volume) < 1e-6,
        "{} vs {volume}",
        vol(&holed)
    );
}

/// SolidCraft `a_swept_tube_wall_with_its_seam_on_the_knots_start_reads_whole` (#21379): the last
/// wall of a circle of radius 5 swept along a 3D spline, with its two caps. The wall is a spline
/// closed round u whose seam edge is its first control column, on the knots' start; the part
/// reads whole as three faces and the straight tube's volume, pi 25 times the 48.0000050022914 mm
/// between the rims' centres.
#[test]
fn a_swept_tube_wall_with_its_seam_on_the_knots_start_reads_whole() {
    let imp = read_text(include_str!("../data/b19_swept_tube_last_wall.step"));
    let b = the_body(&imp, SolidOrSheet::Solid, "tube");
    assert_eq!(b.body.faces().count(), 3);
    let volume = PI * 25.0 * 48.000_005_002_291_4;
    assert!(
        rel(vol(&b.body), volume) < 1e-6,
        "volume {} against {volume}",
        vol(&b.body)
    );
    sound_solid("tube", &b.body);
}

/// SolidCraft `an_imported_pocket_within_its_edge_tolerance_can_be_measured`: the pocket rim lies
/// 0.3 mm from the floor, inside its 0.45 mm edge zone, the file's seven faces leaving the four
/// walls between rim and floor out. The body reads closed and is measured: volume
/// 40 * 30 * 10 - 20 * 10 * 0.3 (the walls the file omits contribute nothing to the integral of
/// z n_z). scx builds the four omitted walls ("walls rebuilt", 0.3 mm high), so it has eleven faces
/// and the area of the file's seven (3800) and of the walls, 2 (20 + 10) 0.3 = 18.
#[test]
fn an_imported_pocket_within_its_edge_tolerance_can_be_measured() {
    let imp = read_text(include_str!("../data/b19_cr_edgetol_0001.step"));
    let b = the_body(&imp, SolidOrSheet::Solid, "pocket");
    assert!(
        b.notes.iter().any(|n| matches!(n, Note::WallsRebuilt { walls: 4, highest, .. } if (*highest - 0.3).abs() < 1e-9)),
        "{:?}",
        b.notes
    );
    assert_eq!(b.body.faces().count(), 7 + 4);
    let want = 40.0 * 30.0 * 10.0 - 20.0 * 10.0 * 0.3;
    assert!(
        (vol(&b.body) - want).abs() < 1e-6,
        "volume {}",
        vol(&b.body)
    );
    assert!(
        (surface_area(&b.body) - 3818.0).abs() < 1e-6,
        "area {}",
        surface_area(&b.body)
    );
    sound_solid("pocket", &b.body);
}

/// SolidCraft `circular_seam_end_cuts_cover_the_edges_parameter_interval`, the read half: a
/// rational cone-and-cylinder tube whose circular rims end at the wall's seam reads closed, volume
/// 98 pi, full check clean. (The other half moves one rim's pcurve across the seam in the
/// SMLib record to make its seam completion cut an edge's end; scx has no such second form of a
/// body to edit.)
#[test]
fn circular_seam_end_cuts_cover_the_edges_parameter_interval() {
    let imp = read_text(&rational_seam_end_tube_file());
    let b = the_body(&imp, SolidOrSheet::Solid, "tube");
    assert!(rel(vol(&b.body), 98.0 * PI) < 1e-6, "{}", vol(&b.body));
    sound_solid("tube", &b.body);
}

/// SolidCraft `edges_written_off_their_spline_face_carry_their_gap_as_their_tolerance`: a domed
/// cubic patch 30 mm across whose four edges (cubic B-splines on its boundary rows) are written
/// 0.2 um off it, in a file stating 1e-6 mm: each edge's accuracy is raised to cover its gap and
/// the face imports, the raises recorded; 1.5 mm off, it is refused.
#[test]
fn edges_written_off_their_spline_face_carry_their_gap_as_their_tolerance() {
    let imp = read_text(&dome_with_edges_raised(2e-4));
    let b = the_body(&imp, SolidOrSheet::Sheet, "dome");
    let edge_raises: Vec<f64> = b
        .raised
        .iter()
        .filter(|r| r.gap == scx_step::GapKind::EdgeToFace)
        .map(|r| r.after)
        .collect();
    assert_eq!(edge_raises.len(), 4, "{:?}", b.raised);
    assert!(
        edge_raises.iter().all(|a| *a >= 2e-4 && *a < 1e-3),
        "{edge_raises:?}"
    );
    // Far off (1.5 mm) is refused.
    let far = read_text(&dome_with_edges_raised(1.5));
    assert!(far.built.is_empty(), "{:?}", far.built.len());
    assert_eq!(far.unbuilt.len(), 1, "{:?}", far.unbuilt);
}

/// The edge whose curve passes through `q` at its middle.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// SolidCraft `a_top_fillet_at_the_radius_of_an_imported_spline_corner_builds` (#431): knot
/// insertion leaves a rational quarter-cylinder unchanged; a ball as wide as the quarter-cylinder
/// rounds its top edge into an octant of the sphere. A block with a radius-1 rounded corner,
/// written with the corner wall as a rational B-spline of four spans, then read and rounded on
/// its three top edges there at radius 1, loses the straight rounds' corners of cross-section
/// 1 - pi/4 along 10, 9 and 11 mm, and the sphere octant's pi/12 where they meet (the three
/// rounds meet in the quarter cylinder's top 1 mm).
#[test]
fn a_top_fillet_at_the_radius_of_an_imported_spline_corner_builds() {
    use std::f64::consts::FRAC_1_SQRT_2;
    use std::fmt::Write as _;
    let (cx, cy) = (300.0, 8.0);
    let block = box_solid([cx - 9.0, cy - 11.0, 0.0], [cx + 1.0, cy + 1.0, 10.0]);
    let fillet = |b: &Brep, picks: &[[f64; 3]], r: f64| {
        let ask = BlendAsk {
            edges: picks.iter().map(|&q| edge_at(b, q)).collect(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        run(|cx| blend(b, &[ask], cx)).unwrap().done.body
    };
    let rounded = fillet(&block, &[[cx + 1.0, cy + 1.0, 5.0]], 1.0);
    let text = step_of(&rounded);
    // The quadratic quarter-circle's three homogeneous poles are (0,1,1), (k,k,k) and (1,0,1),
    // k = cos(pi/4). Knot insertion gives each new pole by evaluating the symmetric bilinear
    // form of the original arc at two successive knots.
    let mut points = String::new();
    let mut rows = Vec::new();
    let mut weights = Vec::new();
    for (i, span) in [0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0].windows(2).enumerate() {
        let (u, v) = (span[0], span[1]);
        let a = (1.0 - u) * (1.0 - v);
        let b = FRAC_1_SQRT_2 * ((1.0 - u) * v + u * (1.0 - v));
        let c = u * v;
        let w = a + b + c;
        let (x, y) = (cx + (b + c) / w, cy + (a + b) / w);
        let top = 900000 + 2 * i;
        let bottom = top + 1;
        writeln!(points, "#{top}=CARTESIAN_POINT('',({x:?},{y:?},10.0));").unwrap();
        writeln!(points, "#{bottom}=CARTESIAN_POINT('',({x:?},{y:?},0.0));").unwrap();
        rows.push(format!("(#{top},#{bottom})"));
        weights.push(format!("({w:?},{w:?})"));
    }
    let wall = text
        .lines()
        .find(|line| line.contains("=CYLINDRICAL_SURFACE("))
        .unwrap();
    let (id, _) = wall.split_once('=').unwrap();
    let spline = format!(
        "{id}=(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((3,1,1,1,3),(2,2),(0.,0.25,0.5,0.75,1.),(0.,1.),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE());",
        rows.join(","),
        weights.join(",")
    );
    let imp = read_text(&stating(&text.replace(wall, &spline), &points));
    let b = the_body(&imp, SolidOrSheet::Solid, "block with a spline corner");
    let edges = [
        [cx + 1.0, cy - 5.5, 10.0],
        [cx + FRAC_1_SQRT_2, cy + FRAC_1_SQRT_2, 10.0],
        [cx - 4.5, cy + 1.0, 10.0],
    ];
    let top = fillet(&b.body, &edges, 1.0);
    let expected = 1200.0 - 30.0 * (1.0 - PI / 4.0) - PI / 12.0;
    assert!(
        (vol(&top) - expected).abs() < 1e-6,
        "{} vs {expected}",
        vol(&top)
    );
    sound_solid("rounded", &top);
}
