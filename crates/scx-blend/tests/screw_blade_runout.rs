// Written for solidcorex. Apache-2.0.
//! Rounds on the helical inner edges of a screw blade (row PF5464, a SolidCraft user's design):
//! an ellipse (semi-axes 10 along y and 5 along x) swept 10 mm up Z with a 270 degree twist,
//! bored by an r 6 cylinder about Z, which leaves two congruent blades. Each blade has two
//! helical edges between the bore and a helicoid flank (r 6, pitch 40/3); each runs out
//! obliquely through both flat caps.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Overflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The ellipse about the origin, major semi-axis 10 along y, minor 5, in two halves meeting
/// at the major tips.
fn profile() -> Region {
    Region::new(
        halves().into(),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

/// [`profile`]'s halves, from the +y tip.
fn halves() -> [Segment; 2] {
    let (top, bottom) = (Point2::new(0.0, 10.0), Point2::new(0.0, -10.0));
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            Vec2::new(0.0, 10.0),
            0.5,
            [from, to],
            Sense::Forward,
        )
    };
    [half(top, bottom), half(bottom, top)]
}

/// The two blades: the ellipse swept 10 up Z turning 270 degrees, less the r 6 bore, its seam
/// at `seam` degrees from +x.
fn blades(seam: f64) -> Brep {
    blades_of(&profile(), seam)
}

/// [`blades`] of another drawing of the profile.
fn blades_of(profile: &Region, seam: f64) -> Brep {
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::new(0.0, 0.0, 0.0),
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: 270.0_f64.to_radians(),
        ..Shape::PLAIN
    });
    let swept = sweep(profile, &plane, &path, &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (sin, cos) = scx_num::fmath::sin_cos(seam.to_radians());
    let x = Vec3::new(cos, sin, 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, x).unwrap();
    let bore = cylinder(
        &at,
        Length::from_mm(6.0),
        Length::from_mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| {
        boolean(&swept, &bore, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges passing within 1e-6 of `at`.
fn edges_at(b: &Brep, at: Point3) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let near = |t: f64| (curve.point(t) - at).length();
            let (mut lo, mut hi) = (interval.min(), interval.max());
            let n = 4096;
            let (mut best, mut bt) = (f64::INFINITY, lo);
            for i in 0..=n {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(n);
                if near(t) < best {
                    (best, bt) = (near(t), t);
                }
            }
            let step = (hi - lo) / f64::from(n);
            (lo, hi) = (
                (bt - step).max(interval.min()),
                (bt + step).min(interval.max()),
            );
            for _ in 0..80 {
                let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if near(a) < near(c) {
                    hi = c;
                } else {
                    lo = a;
                }
            }
            near(0.5 * (lo + hi)) < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `edges` of `b` rounded `r`, under [`Proofs::Sample`] (the pin's sampled route).
fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    round_typed(b, edges, r).map_err(|e| format!("{e}"))
}

fn round_typed(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    blend_with(b, &asks, &BlendOptions::default(), &mut cx).map(|d| d.done.body)
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// One blade's volume, the bore taken: the pin's and the closed form's (the user case's
/// `V0`, 272.6228735).
const BLADE: f64 = 272.622_873_5;

/// The closed form of one blade rounded on one helical inner edge (the user case's derivation,
/// cross-checked against every congruent edge below): the bore leaves the blade
/// screw-invariant (a screw motion of 27 degrees per mm about Z carries it to itself), so the
/// round is a helical sweep of one section, cut square by the flat caps, and it takes the same
/// area `A(r)` from every z-slice: `V = 272.6228735 - 10 A(r)`.
fn truth(r: f64) -> f64 {
    match r {
        0.25 => 271.382_950,
        0.5 => 268.050_466,
        1.0 => 256.168_741,
        // area-sharp-spiral-c2-1's independent z-slice derivation (PF5463)
        1.5 => 237.787_574,
        2.0 => 212.453_775,
        // row PF5521's re-derivation by the same method (it gives r 1.5 and 2 within 5e-6;
        // review 1218zz38's independent section integral gives 237.787577, 212.453780,
        // 185.603769, 184.026716): the bore rail reaches the far helical edge at r CONTACT
        2.4 => 185.603_769,
        2.42 => 184.026_716,
        _ => unreachable!("no closed form for r {r}"),
    }
}

/// The volume error a round of radius `r` along a 30 mm helix may carry: its face, at most
/// 30 mm long and `r (pi - theta)` across (theta the 57.86 degree dihedral, so under `2.2 r`),
/// within twice the document's approximation of its definition, plus the closed form's last
/// digit.
fn tolerance(r: f64) -> f64 {
    let approx = Document::default().resolution().approx().mm();
    2.0 * 30.0 * 2.2 * r * approx + 1e-6
}

/// Each helical edge `at` (its tangent chain, as SolidCraft picks it) of the blades with the
/// bore's seam at `seam` degrees, rounded `r`: a solid blade at the closed form.
fn rounds_at_truth(seam: f64, at: Point3, r: f64) -> Brep {
    rounds_within(&blades(seam), at, r, tolerance(r))
}

/// [`rounds_at_truth`] of the blades `b`, within `by` of the closed form.
fn rounds_within(b: &Brep, at: Point3, r: f64, by: f64) -> Brep {
    let whole = vol(b);
    let edges = chain(b, edges_at(b, at));
    let done = round(b, edges, r).unwrap();
    let v = vol(&done) - whole + BLADE;
    assert!(
        (v - truth(r)).abs() <= by,
        "r {r}: {v} against {}",
        truth(r)
    );
    assert!(solid(&done));
    done
}

/// Every question of `b`'s Import check decided (row PF5625: the round's rail on the flank,
/// a twisted path sweep, whose pcurve's end enclosure reached a rounding past the flank's net
/// box, was undecided with no upper end until the sweep was read past its box).
fn decided(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().undecided).is_empty()
}

/// Edge A, no seam on it (the user's Body1 A): the rail on the bore at the top cap crosses the
/// cap 2.4 mm past the edge's end along the spine at r 0.5. The trace stopped 2.09 mm past
/// it, where the tangents at the helix's two ends pass nearest (the pin's closing
/// extension), though those tangents pass 12.7 mm apart and the helix holds no point twice
/// however far it runs on: refused `geom_run_out` (BL35) before row PF5464.
#[test]
fn a_helical_edge_rounds_past_half_a_turn_through_its_oblique_end_caps() {
    let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
    assert!(decided(&rounds_at_truth(0.0, a, 0.5)));
    assert!(decided(&rounds_at_truth(0.0, a, 1.0)));
}

/// Edge A at r 1.5 and 2 (row PF5521): the flank, a twisted path sweep, ended at its domain,
/// so the centres run on past the top end stalled where its foot's Newton steps stop, short
/// of the bore rail's crossing of the cap, and the run past each end was cut at 2.09 mm
/// from r 1.3791 on by the closing limit (twice the reach, not twice the feet's distance):
/// refused `geom_run_out` (BL35) before. The flank is now carried past its domain by its
/// definition.
#[test]
fn a_helical_edge_rounds_through_its_oblique_caps_on_its_flank_carried_past_its_domain() {
    let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
    rounds_at_truth(0.0, a, 1.5);
    rounds_at_truth(0.0, a, 2.0);
}

/// Edge A where the profile is drawn from its other tip (row PF7381): the swept wall is one
/// closed surface whose seam then lies on the other blade, so the flank of edge A runs unbroken
/// round this blade's tip and holds both its sides. Past some radius the nearest point of
/// that wall to where the ball starts lies on the far side, and the ball was rolled there: a
/// round of r 1 whose rail lay on the wrong side of the tip, and at r 2.4 a refusal naming
/// 1.469 as the most that builds. The wall drawn from this blade's tip holds both sides as
/// well, so the tests above are of the same.
#[test]
fn a_helical_edge_rounds_on_its_own_side_of_a_flank_that_turns_round_the_tip() {
    let [first, second] = halves();
    let turned = Region::new(
        vec![second, first],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let b = blades_of(&turned, 0.0);
    let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
    for r in [0.5, 1.0, 1.5, 2.0, 2.4] {
        rounds_within(&b, a, r, tolerance(r));
    }
}

/// The same on a profile of cubics (row PF7381): the wall is a spline, not a conic. Each
/// quarter is the cubic with handles `4/3 (sqrt 2 - 1)` of the semi-axes, which lies outside
/// the ellipse by at most 2.8e-4 of its axes, 2.8e-3 mm. The round takes from the wall a band
/// no more than `2.2 r` wide ([`tolerance`]) and 30 mm long, moved by that much.
#[test]
fn a_helical_edge_of_a_spline_blade_rounds_on_its_own_side_of_the_tip() {
    let k = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    let p = |x: f64, y: f64| Point2::new(5.0 * x, 10.0 * y);
    // each quarter from `(a, b)` a quarter turn on
    let quarter = |a: f64, b: f64| {
        let (c, d) = (-b, a);
        Segment::cubic(
            p(a, b),
            p(a + k * c, b + k * d),
            p(c + k * a, d + k * b),
            p(c, d),
        )
    };
    let turns = [(0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
    let oval = Region::new(
        turns.map(|(a, b)| quarter(a, b)).into(),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let b = blades_of(&oval, 0.0);
    let bore = 6.0;
    for r in [1.0, 2.0] {
        // the edge where the drawn cubics cross the bore, half way up
        let at = b
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => Some((e.id(), curve, interval)),
                EdgeShape::Collapsed => None,
            })
            .map(|(e, c, i)| (e, c.point(0.5 * (i.min() + i.max()))))
            .filter(|(_, p)| (scx_num::fmath::hypot(p.x, p.y) - bore).abs() < 1e-3)
            .min_by(|(_, p), (_, q)| {
                let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
                (*p - a).length().total_cmp(&(*q - a).length())
            })
            .unwrap()
            .1;
        rounds_within(&b, at, r, 2.2 * r * 30.0 * 2.8e-3);
    }
}

/// Where the bore rail reaches edge B: 2.443232 by row PF5521's re-derivation, 2.44323008 by
/// review 1218zz38's independent solve for the centre; approximate in its last digits.
const CONTACT: f64 = 2.443_230_08;

/// `e` says that a rail of the round lies off the bore's face all along the edge, and names no
/// size (before row PF7381 the march lost the ball there and refused a station).
fn off_the_bore(e: &InsertError) {
    let InsertError::Unrolled { overflow, .. } = e else {
        panic!("{e:?}");
    };
    let Overflow::Off { face, .. } = **overflow else {
        panic!("{e:?}");
    };
    let b = blades(0.0);
    let on = b.face(face).unwrap().surface();
    assert!(matches!(on, scx_surface::Surface::Cylinder(_)), "{e:?}");
    assert!(!format!("{e}").contains("fits"), "{e}");
}

/// Edge A at r 2.4 and 2.42 (row PF5521): the bore rail lies 1.72 and 0.93 degrees short of
/// edge B, so the bore face keeps a strip and the round builds at the closed form; past
/// [`CONTACT`] the rail lies past B and the ball touches no part of the bore face: r 2.5 is
/// refused. It is refused as a round whose rail lies off the bore face from end to end
/// ([`off_the_bore`]), naming no size (row PF5557 owes the size); a size it names (`blend_too_large`) must be one that builds, at
/// least 2.42 and no more than the contact, read within the document's approximation (the
/// contact is known to that, not to its last digit); the ball through the flank's major tip,
/// r 1.99, is not the blend's and must not be named.
#[test]
fn a_helical_edge_rounds_up_to_where_its_bore_rail_reaches_the_far_edge() {
    let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
    rounds_at_truth(0.0, a, 2.4);
    rounds_at_truth(0.0, a, 2.42);
    let b = blades(0.0);
    let edges = chain(&b, edges_at(&b, a));
    let refused = round_typed(&b, edges, 2.5).unwrap_err();
    let slack = Document::default().resolution().approx().mm();
    match refused {
        InsertError::TooLarge { fits, .. } => assert!(
            fits == 0.0 || (2.42..=CONTACT + slack).contains(&fits),
            "a false bound: {fits}"
        ),
        other => off_the_bore(&other),
    }
}

/// Edge A at r 2.5, past the bound (row PF5557): the round's bore rail reaches edge B at
/// r 2.443232 (row PF5521's z-slice derivation, docs/12 `screw-blade-inner-helix-round-refused`),
/// and the fit's ball through B there touches the flank where the round's own ball does,
/// confirmed on its section. At other points of B the search's steps lose the flank's sheet
/// (the local drop from the last foot is refused or moved, as the pin's verdict has it, and the
/// global drop takes the nearest point, on the blade's tip, as the pin's does: its global solve
/// answers with the nearest point and its seam copies only, row PF5599), so the ball found there is not shown to
/// touch (its search ends at 2.32 to 2.42, under 2.443232), and no bound below it is known
/// past the radius read before its drops followed the flank's sheet (t2's review 1218zz69):
/// it could be the bound, so no size is named, as an estimate or as built. Never the tip's ball, 1.99, nor the jump's, 2.288.
#[test]
fn past_edge_a_no_size_is_named_while_the_bound_is_unresolved() {
    let a = Point3::new(-5.973_999_125, 0.557_973_522, 5.0);
    let b = blades(0.0);
    let edges = chain(&b, edges_at(&b, a));
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(2.5)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        named_fit: scx_blend::NamedFit::Estimated,
        ..BlendOptions::default()
    };
    // the same refusal in both modes, as an estimate and as built (the default), never a size
    // not shown to build
    for opts in [opts, BlendOptions::default()] {
        let refused = blend_with(&b, &asks, &opts, &mut cx).unwrap_err();
        off_the_bore(&refused);
        let shown = format!("{refused}");
        assert!(!shown.contains("builds up to"), "{shown}");
    }
}

/// Edge B, cut by the bore's seam 1.86 mm below the top cap (the bore's seam on +x): at r 1
/// the top link's middle lies 0.93 mm under the cap, and the rail on the bore there, carried
/// up past the cap as at every station near an oblique run-out, was read as the round running
/// past its end face (`geom_rail_past_end_face`) before row PF5464; read at the chain's
/// longer link it lies under the cap. The same edge with the seam elsewhere built.
#[test]
fn a_helical_edge_cut_short_by_a_seam_near_its_cap_is_judged_on_its_chain() {
    rounds_at_truth(0.0, Point3::new(0.557_973_522, -5.973_999_125, 5.0), 1.0);
}

/// Edge B with the seam 0.56 mm below the top cap, as SolidCraft's bore puts it (the user's
/// Body1 B; the pin builds 271.382987 here): refused `geom_rail_past_end_face` before row
/// PF5464, as above.
#[test]
fn a_helical_edge_split_as_solidcraft_splits_it_rounds_at_the_closed_form() {
    rounds_at_truth(35.2, Point3::new(0.557_973_522, -5.973_999_125, 5.0), 0.25);
}

/// `out` and the edges joined to it across vertices on the same two faces (the cylinder's
/// seam vertex cuts a helical edge in two): SolidCraft's tangent chain.
fn chain(b: &Brep, mut out: Vec<EdgeId>) -> Vec<EdgeId> {
    let faces = |e: EdgeId| {
        let mut f: Vec<_> = b.edge(e).unwrap().fins().map(|x| x.face).collect();
        f.sort_unstable();
        f
    };
    let mut grew = true;
    while grew {
        grew = false;
        for e in b.edges() {
            if out.contains(&e.id()) {
                continue;
            }
            let ends = [e.start().id(), e.end().id()];
            let joined = out.iter().any(|&o| {
                let oe = b.edge(o).unwrap();
                faces(o) == faces(e.id())
                    && [oe.start().id(), oe.end().id()]
                        .iter()
                        .any(|v| ends.contains(v))
            });
            if joined {
                out.push(e.id());
                grew = true;
            }
        }
    }
    out
}
