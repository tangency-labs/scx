// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers reported against another kernel, on shapes built here from their sizes.
//! Where there is no closed form, what must hold is said: which way the volume goes, what a
//! mirror image gives, which surfaces are left.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, FaceId};
use scx_make::loft::{Leave, LeaveRule, Loft, LoftEnd, LoftRules, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, atan, cos, sin, tan};
use scx_num::frame::Frame;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Corner, Span, Taper};

use crate::sc::{
    block, chain, chamfer, circle, common, cut, edge_at, edges_at, extrude_in, face_area, frame,
    mm, p3, polygon, round, sound, union, vol, with_cx,
};

/// Rounds, chamfers and the full check with sampled proofs, for the shapes whose proofs take
/// seconds.
mod quick {
    use super::{BlendAsk, Brep, Chamfer, Section, Size, blend, mm};
    use scx_blend::InsertError;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Document, EdgeId};
    use scx_check::{Class, Scope};
    use scx_num::budget::Stop;

    fn cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    fn one(b: &Brep, edges: &[EdgeId], size: Size, section: Section) -> Result<Brep, InsertError> {
        let edges = edges.to_vec();
        let ask = BlendAsk {
            edges,
            size,
            section,
        };
        cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
    }

    pub(super) fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
        one(b, edges, Size::Radius(mm(r)), Section::Circle)
    }

    pub(super) fn chamfer(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, InsertError> {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        one(b, edges, size, Section::Chord)
    }

    /// `b` is one solid the full check finds nothing in.
    pub(super) fn sound(case: &str, b: &Brep) {
        let solids = b.regions().filter(|r| r.is_solid()).count();
        assert_eq!(solids, 1, "{case}: solids");
        let r = cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
        assert!(r.is_clean() && r.class == Class::Solid, "{case}: {r:?}");
    }
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The cylinder of radius `r`, `h` along the z of `f`, its seam on the x of `f`.
fn rod(f: &Frame, r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(f, mm(r), mm(h), cx).unwrap().body)
}

/// The cylinder of radius `r` from `o` up by `h`.
fn post(o: [f64; 3], r: f64, h: f64) -> Brep {
    rod(&frame(o, Z, X), r, h)
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&frame(c, Z, X), mm(r), cx).unwrap().body)
}

/// `outer` on z = 0 extruded `h`, its walls leaning in by `draft` degrees.
fn drafted(at: [f64; 3], outer: Vec<scx_planar::Segment>, h: f64, draft: f64) -> Brep {
    let taper = Taper::new(draft.to_radians(), Corner::Extend);
    with_cx(|cx| {
        let region = scx_planar::Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(h));
        scx_taper::extrude(&region, &frame(at, Z, X), span, taper, cx)
            .unwrap()
            .body
    })
}

/// [`is`], the check with sampled proofs.
fn near(what: &str, b: &Brep, want: f64, by: f64) {
    let got = vol(b);
    assert!((got - want).abs() <= by, "{what}: volume {got}, not {want}");
    quick::sound(what, b);
}

/// `b` is one clean solid of volume `want` to `by`.
fn is(what: &str, b: &Brep, want: f64, by: f64) {
    let got = vol(b);
    assert!((got - want).abs() <= by, "{what}: volume {got}, not {want}");
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    sound(what, b);
}

fn count(b: &Brep, f: impl Fn(&Surface) -> bool) -> usize {
    b.faces().filter(|g| f(g.surface())).count()
}

/// The groove between two cylinders that touch along a line is a cusp of no angle; a round
/// fills it (#10).
#[test]
fn a_round_fills_the_cusp_between_two_touching_cylinders() {
    let big = 4.5f64;
    let b = union(
        &union(
            &post([0.0; 3], big, 20.0),
            &block([0.0; 3], [9.0, big, 20.0]),
        ),
        &post([9.0, 0.0, 0.0], big, 20.0),
    );
    let start = 20.0 * (1.5 * PI * big * big + 9.0 * big);
    is("start", &b, start, 1e-8);
    for r in [0.01, 1.0] {
        let d = (r * r + 2.0 * r * big).sqrt();
        let t = atan(d / big);
        let filled = 20.0 * (big * d - big * big * t - r * r * (0.5 * PI - t));
        let o = round(&b, &edges_at(&b, &[[4.5, 0.0, 10.0]]), r).unwrap();
        is(&format!("r {r}"), &o, start + filled, 1e-7);
    }
}

/// A cylinder of 25 with a loft on it to a circle of 11, the loft's control points held at the
/// angles `leave` at its ends.
fn lofted_post(leave: [f64; 2]) -> Brep {
    let end = |a: f64| {
        LoftEnd::Leave(Leave {
            angle: a.to_radians(),
            strength: 1.0,
        })
    };
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(end(leave[0]), end(leave[1]))
        .with_leave_rule(LeaveRule::ControlPoints);
    let sections = [
        scx_make::loft::Section::new(frame([0.0, 0.0, 14.0], Z, X), circle([0.0; 2], 25.0)),
        scx_make::loft::Section::new(frame([0.0, 0.0, 44.0], Z, X), circle([0.0; 2], 11.0)),
    ];
    let top = with_cx(|cx| loft(&sections, &how, cx).unwrap().body);
    union(&post([0.0; 3], 25.0, 14.0), &top)
}

/// The rounds of a lofted post: the foot of the loft, which is hollow, gains material (#21),
/// and its small end loses some, more for a larger radius (#22).
#[test]
fn a_lofted_post_is_rounded_at_its_foot_and_at_its_small_end() {
    let b = lofted_post([45.0, 25.0]);
    near("start", &b, 72083.92, 0.005);
    let start = vol(&b);
    let foot = chain(&b, &edges_at(&b, &[[-25.0, 0.0, 14.0]]));
    let o = quick::round(&b, &foot, 3.0).unwrap();
    assert!(vol(&o) > start + 0.1, "foot: {} of {start}", vol(&o));
    quick::sound("foot", &o);
    let end = chain(&b, &edges_at(&b, &[[-11.0, 0.0, 44.0]]));
    let small = quick::round(&b, &end, 2.5).unwrap();
    near("end, 2.5", &small, 72076.78, 0.01);
    let large = quick::round(&b, &end, 4.0).unwrap();
    assert!(vol(&large) < vol(&small) - 1.0, "end, 4: {}", vol(&large));
    quick::sound("end, 4", &large);
}

/// A knob's scallop, its floor's rim rounded, then the knob's top edge, then the seven wall
/// edges of the scallop (#24). The issue has five scallops, which do not touch: rounding one's
/// walls takes the same from a knob with that one only.
#[test]
fn a_scallops_seven_wall_edges_are_rounded_after_its_floor_and_rim() {
    let turn = 306f64.to_radians();
    let at = |r: f64, z: f64| [r * cos(turn), r * sin(turn), z];
    let b = cut(&post([0.0; 3], 20.0, 15.0), &post(at(20.0, 2.0), 8.0, 20.0));
    let floor = quick::round(&b, &edges_at(&b, &[at(12.0, 2.0)]), 5.0).unwrap();
    let rim = edges_at(&floor, &[[-20.0, 0.0, 15.0], at(12.0, 15.0)]);
    let knob = quick::round(&floor, &rim, 3.5).unwrap();
    quick::sound("knob", &knob);
    let walls = [
        [4.474, -19.493, 9.25],
        [5.916, -19.105, 3.460],
        [2.828, -18.549, 14.170],
        [11.756, -16.180, 2.0],
        [16.342, -11.530, 3.460],
        [17.157, -10.279, 9.25],
        [16.767, -8.422, 14.170],
    ];
    let o = quick::round(&knob, &edges_at(&knob, &walls), 1.0).unwrap();
    assert!(vol(&o) < vol(&knob) - 1.0, "{} of {}", vol(&o), vol(&knob));
    quick::sound("walls", &o);
}

/// The edge where a closed pocket's wall meets its ceiling, chamfered 5 down the wall at 20
/// degrees: which face takes which distance is read off the new edges (#25).
#[test]
fn a_chamfer_at_a_pockets_ceiling_goes_down_the_wall_it_is_measured_on() {
    let b = union(
        &cut(
            &block([0.0; 3], [100.0, 60.0, 50.0]),
            &block([20.0, 15.0, 10.0], [60.0, 30.0, 40.0]),
        ),
        &block([0.0, 0.0, 50.0], [100.0, 60.0, 10.0]),
    );
    let along = 5.0 * tan(20f64.to_radians());
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let wall = scx_bodyq::closest_to_point(
        &b,
        &all,
        &[],
        p3([50.0, 45.0, 30.0]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let scx_brep::Entity::Face(wall) = wall.member else {
        panic!("no wall: {wall:?}")
    };
    let ask = BlendAsk {
        edges: edges_at(&b, &[[50.0, 45.0, 50.0]]),
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(5.0),
            second: mm(along),
            along: wall,
        }),
        section: Section::Chord,
    };
    let o = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    is("chamfer", &o, 288000.0 + 0.5 * 5.0 * along * 60.0, 1e-7);
    edge_at(&o, [50.0, 45.0, 45.0]);
    edge_at(&o, [50.0, 45.0 - along, 50.0]);
}

/// The rim where a cylinder's top is hollowed by a ball takes one round, one torus the whole
/// way round (#26). The body has four faces: the bottom, the cylinder, the ball and the torus.
/// The issue says five, the count of the round split in two.
#[test]
fn a_hollowed_cylinders_rim_is_rounded_by_one_torus() {
    let b = cut(&post([0.0; 3], 15.0, 30.0), &ball([0.0, 0.0, 40.0], 20.0));
    let rim = 40.0 - 175f64.sqrt();
    let o = round(&b, &edges_at(&b, &[[-15.0, 0.0, rim]]), 2.0).unwrap();
    is("rim", &o, 16005.13, 0.005);
    let tori: Vec<f64> = o
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(face_area)
        .collect();
    let turn = PI - acos(13.0 / 22.0);
    let want = 4.0 * PI * (13.0 * turn + 2.0 * sin(turn));
    assert_eq!((tori.len(), o.faces().count()), (1, 4));
    assert!((tori[0] - want).abs() < 1e-7, "{} not {want}", tori[0]);
}

/// The four edges of two crossed cylinders' common part, which meet at two points in fours
/// (#32). An edge of an angle between 90 and 180 degrees loses at most (1 - pi/4) r^2 a unit
/// of length. The volumes are solidcore's too, to 1e-3.
#[test]
fn the_common_part_of_two_crossed_cylinders_is_rounded_by_6() {
    crossed_cylinders_rounded_by(6.0, 41_874.303_7);
}

/// As [`the_common_part_of_two_crossed_cylinders_is_rounded_by_6`].
#[test]
fn the_common_part_of_two_crossed_cylinders_is_rounded_by_7() {
    crossed_cylinders_rounded_by(7.0, 41_585.089_9);
}

/// As [`the_common_part_of_two_crossed_cylinders_is_rounded_by_6`].
#[test]
fn the_common_part_of_two_crossed_cylinders_is_rounded_by_8() {
    crossed_cylinders_rounded_by(8.0, 41_249.968_5);
}

fn crossed_cylinders_rounded_by(r: f64, want: f64) {
    let b = common(
        &post([0.0; 3], 20.0, 40.0),
        &rod(&frame([-20.0, 0.0, 20.0], X, Y), 20.0, 40.0),
    );
    let start = 16.0 / 3.0 * 8000.0;
    near("start", &b, start, 1e-6);
    let all: Vec<_> = b
        .edges()
        .filter(|e| {
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            on.windows(2).any(|w| w[0] != w[1])
        })
        .map(scx_brep::Edge::id)
        .collect();
    let o = quick::round(&b, &all, r).unwrap();
    let (got, least) = (vol(&o), start - (1.0 - 0.25 * PI) * r * r * 305.62);
    assert!(got < start && got > least, "{got}, at least {least}");
    assert!((got - want).abs() < 1e-3, "{got}, not {want}");
    assert_eq!(o.faces().count(), 8);
    quick::sound("rounded", &o);
}

/// The foot of a boss on a face that narrows to a point where the two circles touch from
/// inside (#38). The gain falls as the boss moves up to the touch, since the crescent beside
/// it narrows and leaves the round less room; the issue has it rise, which is backwards. The
/// last, shorter step falls by less than the first: no jump at the touch.
#[test]
fn a_boss_that_touches_its_faces_rim_is_rounded_at_its_foot() {
    let shape = |z: f64| {
        union(
            &rod(&frame([0.0, -11.0, 4.0], Y, X), 10.0, 11.0),
            &rod(&frame([0.0, 0.0, z], Y, X), 5.0, 3.0),
        )
    };
    let start = 1100.0 * PI + 75.0 * PI;
    let gain = |z: f64, r: f64| {
        let b = shape(z);
        near(&format!("boss at {z}"), &b, start, 1e-7);
        let foot = [5.0 * cos(3.5), 0.0, z + 5.0 * sin(3.5)];
        let o = quick::round(&b, &edges_at(&b, &[foot]), r).unwrap();
        quick::sound(&format!("boss at {z}, r {r}"), &o);
        vol(&o) - start
    };
    let [a, b, c] = [8.9, 8.99, 9.0].map(|z| gain(z, 1.0));
    assert!(c > 0.0 && c < b && b < a, "{a} {b} {c}");
    assert!(b - c < a - b, "a jump at the touch: {a} {b} {c}");
    let small = gain(9.0, 0.01);
    assert!(small > 0.0 && small < 0.01, "{small}");
}

/// A pyramid's four edges chamfered up to the apex they meet at (#40), and its four base edges.
#[test]
fn a_pyramids_four_edges_are_chamfered_where_they_meet_at_its_apex() {
    let s = polygon(&[[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]]);
    let b = drafted([0.0; 3], s, 30.0, atan(2.0 / 3.0).to_degrees());
    is("pyramid", &b, 16000.0, 1e-7);
    let q = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
    let apex = q.map(|[x, y]| [10.0 * x, 10.0 * y, 15.0]);
    let base = [
        [0.0, -20.0, 0.0],
        [20.0, 0.0, 0.0],
        [0.0, 20.0, 0.0],
        [-20.0, 0.0, 0.0],
    ];
    // the issue's volumes are those of the pyramid cut by the four planes
    for (what, at, want) in [("apex", apex, 15923.781567), ("base", base, 15935.160761)] {
        let o = chamfer(&b, &edges_at(&b, &at), 1.0).unwrap();
        is(what, &o, want, 1e-6);
        assert_eq!(o.faces().count(), 9, "{what}");
        if what == "apex" {
            let top = o.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
            assert!((top - 29.142342).abs() < 1e-6, "top at {top}");
        }
    }
}

/// A box set against a tube's bore, which its side touches along a line, where the bore's end
/// is rounded (#42), and one that stops a tenth short of that line.
#[test]
fn a_box_that_touches_a_bore_joins_where_the_bores_end_is_rounded() {
    let tube = cut(
        &post([0.0, 0.0, -27.5], 15.0, 27.5),
        &post([0.0, 0.0, -30.0], 7.5, 40.0),
    );
    let tube = round(&tube, &edges_at(&tube, &[[-7.5, 0.0, -27.5]]), 1.0).unwrap();
    let start = 168.75 * PI * 27.5 - 2.0 * PI * (8.0 - (8.5 * PI / 4.0 - 1.0 / 3.0));
    is("tube", &tube, start, 1e-7);
    for (deep, want) in [(2.5, 14730.28819), (2.4, 14728.0501853)] {
        let o = union(&tube, &block([-7.5, 5.0, -28.0], [10.0, deep, 10.0]));
        is(&format!("box {deep} deep"), &o, want, 1e-5);
    }
}

/// The edge between a ball and a cylinder off its centre, chamfered, and the same in the mirror
/// (#68). The loss is half the square of the distance times the integral along the edge of the
/// sine of the angle between the faces, to first order.
#[test]
fn an_off_centre_ball_and_cylinders_edge_is_chamfered_as_its_mirror_image() {
    let (d, want, by) = (0.1, 0.0403, 1e-4);
    let mut lost = Vec::new();
    for x in [-1.0, 1.0] {
        let b = common(&ball([0.0; 3], 3.0), &post([x, 0.0, -4.0], 1.5, 8.0));
        near(&format!("start, axis at {x}"), &b, 36.773553, 1e-6);
        let (u, v) = (x * (1.0 + 1.5 * cos(1.7)), 1.5 * sin(1.7));
        let at = [u, v, (9.0 - u * u - v * v).sqrt()];
        let o = quick::chamfer(&b, &edges_at(&b, &[at]), d).unwrap();
        quick::sound(&format!("{d}, axis at {x}"), &o);
        lost.push(vol(&b) - vol(&o));
    }
    assert!((lost[0] - lost[1]).abs() < 1e-8, "{d}: {lost:?}");
    assert!((lost[0] - want).abs() < by, "{d}: {lost:?}, not {want}");
}

/// A slab between two cones, tangent to both, its top edge rounded: the round runs out on the
/// cones and leaves them cones (#79).
#[test]
fn a_slabs_round_runs_out_on_two_cones_it_is_tangent_to() {
    let lean = tan(5f64.to_radians());
    let side = 10.0 - 10.0 * lean;
    let slab = extrude_in(
        &frame([0.0; 3], X, Y),
        polygon(&[[-10.0, 0.0], [10.0, 0.0], [side, 10.0], [-side, 10.0]]),
        Vec::new(),
        0.0,
        30.0,
    );
    let post = |x: f64| drafted([x, 0.0, 0.0], circle([0.0; 2], 10.0), 20.0, 5.0);
    let b = union(&union(&post(0.0), &post(30.0)), &slab);
    let o = round(&b, &edges_at(&b, &[[15.0, -side, 10.0]]), 3.0).unwrap();
    sound("round", &o);
    assert_eq!(o.regions().filter(|r| r.is_solid()).count(), 1);
    assert_eq!(count(&o, |s| matches!(s, Surface::Plane(_))), 6);
    assert_eq!(count(&o, |s| matches!(s, Surface::Cone(_))), 2);
    let rolled =
        |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 3.0).abs() < 1e-9);
    assert_eq!(count(&o, rolled), 1);
    assert_eq!(o.faces().count(), 9);
    // a unit of the edge loses the corner of 95 degrees less the round in it, all of it where
    // the round's upper side lies clear of the cones' rims
    let half = 47.5f64.to_radians();
    let unit = 9.0 * (1.0 / tan(half) - (0.5 * PI - half));
    let long = (vol(&b) - vol(&o)) / unit;
    let rim = 10.0 - 10.0 * lean;
    let up = rim - 3.0 / tan(half);
    let clear = 30.0 - 2.0 * (rim * rim - up * up).sqrt();
    assert!(long > clear && long < 30.0, "as if {long} long");
}

/// The mouth of a hole that breaks out through the side of a round pin, rounded near the
/// largest radius that fits (#100). Turning the pin's seam changes nothing.
#[test]
fn a_hole_through_a_pins_side_is_rounded_whatever_the_pins_seam() {
    for (seam, sizes) in [
        (
            [0.0, 0.0, -1.0],
            &[(0.1, 16549.5454), (0.2, 16549.3725)][..],
        ),
        ([1.0, 0.0, 0.0], &[(0.15, 16549.4810)][..]),
    ] {
        let pin = rod(&frame([20.0, 1.0, 5.0], [0.0, -1.0, 0.0], seam), 3.0, 21.0);
        let b = cut(
            &union(&block([0.0; 3], [40.0, 40.0, 10.0]), &pin),
            &post([21.5, -10.0, -5.0], 1.0, 20.0),
        );
        near("start", &b, 16549.5889, 1e-4);
        let (u, v) = (cos(0.87), sin(0.87));
        let at = [
            21.5 + u,
            v - 10.0,
            5.0 + (9.0 - (1.5 + u) * (1.5 + u)).sqrt(),
        ];
        for &(r, want) in sizes {
            let o = quick::round(&b, &edges_at(&b, &[at]), r).unwrap();
            near(&format!("seam {seam:?}, r {r}"), &o, want, 1e-4);
        }
    }
}
