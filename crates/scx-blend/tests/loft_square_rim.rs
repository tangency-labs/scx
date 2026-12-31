// Written for solidcorex. Apache-2.0.
//! Chamfers and rounds on the square rim of a square-to-circle loft (row `PF1703`, a
//! SolidCraft case). The loft writes the square as one NURBS curve with a joint at each
//! corner, and each wall's rim edge runs on it over one span, so an edge's interval ends at a
//! joint where the curve turns a quarter turn. The trace reads its spine on the edge's own
//! span: a station at the edge's end on the whole curve read the next side's tangent there,
//! and the march refused `Station { Undecided }` at the corner for every size.
//!
//! **Truth.** The pin builds each case, one rim edge or the whole rim, by chamfer or round of
//! 0.1, 1 and 3: one edge adds its blend face (7 faces, 15 edges, 10 vertices), the whole rim
//! its four, mitred at the corners (10, 20, 12). A round's volume is the pin's on the same loft,
//! held to `1e-7` of the body's; the loft's walls are rational patches with no closed form.
//! A chamfer holds its distance along both faces at every station (row `PF1992`, rulings D59,
//! D70 = B), so its volume is derived apart from both kernels: each wall is the ruled patch from
//! a side to its quarter arc, the section square to the rim is its curve at one `y`, walked for
//! the distance, and the areas cut are integrated along the side, a neighbour's wall bounding
//! them past the seam and the diagonal at a mitre (two orders agree to 1e-9). The pin's fixed
//! offsets take 0.157484 off one edge at 0.1 where the held chamfer takes 0.146915.
//! One edge rounded 3 is `7.8e-8` under the pin (1.4e-3 mm^3, growing as the size's fifth
//! power): its ends lie past the side seams, where the blend reads wall 0 continued past its boundary to meet the
//! next wall; scx continues the wall's own polynomial, and the pin's continuation is not
//! known to be closer to anything, so the difference is held, not ruled on.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The loft of a square of side 30 at z = 0 to a circle of radius 10 at z = 30, each of four
/// segments, the circle's quarters starting under the square's corners.
fn square_to_circle() -> Brep {
    let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let turned = |h: f64| [(h, -h), (h, h), (-h, h), (-h, -h)].map(|(x, y)| Point2::new(x, y));
    let sides = turned(15.0);
    let rim = turned(10.0 * core::f64::consts::FRAC_1_SQRT_2);
    let square = (0..4)
        .map(|i| Segment::line(sides[i], sides[(i + 1) % 4]))
        .collect();
    let circle = (0..4)
        .map(|i| {
            Segment::arc(
                Point2::new(0.0, 0.0),
                rim[i],
                rim[(i + 1) % 4],
                Sense::Forward,
            )
        })
        .collect();
    let sections = [
        Profile::new(level(0.0), square),
        Profile::new(level(30.0), circle),
    ];
    cx_run(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body
}

/// The square rim's edges, in the body's order.
fn rim_edges(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z.abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

/// Blends `edges` of the loft by `size` and holds the result to the pin's counts and the volume `want`.
fn holds(edges: usize, size: &Size, counts: [usize; 3], want: f64) {
    let body = square_to_circle();
    let rim = rim_edges(&body);
    assert_eq!(rim.len(), 4);
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let ask = BlendAsk {
        edges: rim[..edges].to_vec(),
        size: size.clone(),
        section,
    };
    let out = cx_run(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let report = cx_run(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{edges} {size:?}: {report:?}");
    let got = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    assert_eq!(got, counts, "{edges} {size:?}");
    let v = vol(&out);
    assert!(
        (v - want).abs() <= 1e-7 * want,
        "{edges} {size:?}: {v} against {want}"
    );
}

const ONE: [usize; 3] = [7, 15, 10];
const RIM: [usize; 3] = [10, 20, 12];

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
}

fn round(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

#[test]
fn one_rim_edge_takes_a_chamfer_of_each_size() {
    holds(1, &chamfer(0.1), ONE, 17_518.159_126_031);
    holds(1, &chamfer(1.0), ONE, 17_503.686_265_652);
    holds(1, &chamfer(3.0), ONE, 17_388.114_788_694);
}

#[test]
fn one_rim_edge_takes_a_round_of_each_size() {
    holds(1, &round(0.1), ONE, 17_518.204_922_388);
    holds(1, &round(1.0), ONE, 17_508.211_961_115);
    holds(1, &round(3.0), ONE, 17_427.732_942_116);
}

#[test]
fn the_whole_rim_takes_a_chamfer_of_each_size() {
    holds(4, &chamfer(0.1), RIM, 17_517.719_669_777);
    holds(4, &chamfer(1.0), RIM, 17_461.118_206_802);
    holds(4, &chamfer(3.0), RIM, 17_032.522_988_593);
}

#[test]
fn the_whole_rim_takes_a_round_of_each_size() {
    holds(4, &round(0.1), RIM, 17_517.902_495_122);
    holds(4, &round(1.0), RIM, 17_478.858_909_659);
    holds(4, &round(3.0), RIM, 17_181.135_371_745);
}
