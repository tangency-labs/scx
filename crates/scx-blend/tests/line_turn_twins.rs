// Written for solidcorex. Apache-2.0.
//! Turns of equal rounds along straight edges, on planes and on their NURBS twins (row
//! `PF7379`): the twin's corner is the planes', whether geometry promotion may read the nets as
//! planes or not, or it is refused by name. Before, with promotion off, the twin's corner was
//! set back and filled: a sound solid of another volume.
//!
//! **Closed forms.** A round of radius `r` in a right angle takes (or adds) `a = (1 - pi/4) r^2`
//! per length. Its depth at `s` from the ball's equator is `d = r - sqrt(r^2 - s^2)`, and two
//! such rounds at a square turn share `m`, the integral of `d^2` over `s` from 0 to `r`:
//! `(5/3 - pi/2) r^3`. Mitred outside or on a pocket's floor, two rounds change
//! `a (l1 + l2) - m`. About an L's inside corner the edges end at the corner, so the mitre
//! takes `a (l1 + l2) + m` and the ball swinging round the sharp edge, a quarter turn of
//! the same section, `a (l1 + l2) + (pi/4) m`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerChoice, CornerError, FillError, InsertError, SetBack,
    SetbackWhy, Size, TurnChoice, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{area, block, cut, edge_at, extrude_xy, mm, polygon, vol, with_cx};

const R: f64 = 4.0;

/// What a round takes per length.
fn strip() -> f64 {
    (1.0 - PI / 4.0) * R * R
}

/// What two rounds share at a square mitre.
fn shared() -> f64 {
    (5.0 / 3.0 - PI / 2.0) * R * R * R
}

/// `asks` (edges by a point of each, and their radius) on `body`.
fn rounded(
    body: &Brep,
    asks: &[(&[[f64; 3]], f64)],
    proofs: Proofs,
    promote: bool,
    turn: TurnChoice,
) -> Result<Brep, InsertError> {
    let asks: Vec<_> = asks
        .iter()
        .map(|(at, r)| BlendAsk {
            edges: at.iter().map(|p| edge_at(body, *p)).collect(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    asked(body, &asks, &opts, proofs, promote)
}

/// `asks` on `body` with `opts`.
fn asked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    proofs: Proofs,
    promote: bool,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let mut settings = Settings::new().with_geometry_promotion_disabled(!promote);
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx).map(|d| d.done.body)
}

/// `body`'s twin, every face a net.
fn twin(body: &Brep) -> Brep {
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// Holds `got` to a sound solid of `faces` faces and volume `want`, to the resolution over
/// its area.
fn held(label: &str, got: &Brep, faces: usize, want: f64) {
    let report = with_cx(|cx| scx_check::check(got, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{label}: {:?}",
        report.list
    );
    assert_eq!(got.faces().count(), faces, "{label}: faces");
    let within = area(got) * got.resolution().approx().mm();
    let v = vol(got);
    assert!((v - want).abs() <= within, "{label}: {v} against {want}");
}

/// The rounds of [`R`] at `edges` on the planes and on the twin, in both modes, with
/// promotion and without.
fn as_planes(name: &str, body: &Brep, edges: &[[f64; 3]], faces: usize, want: f64) {
    let net = twin(body);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (on, promote, form) in [
            (body, true, "planes"),
            (&net, true, "twin, promoted"),
            (&net, false, "twin"),
        ] {
            let label = format!("{name}, {form}, {proofs:?}");
            let got = rounded(on, &[(edges, R)], proofs, promote, TurnChoice::Auto)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            held(&label, &got, faces, want);
        }
    }
}

const TOP: [[f64; 3]; 4] = [
    [20.0, 0.0, 40.0],
    [0.0, 20.0, 40.0],
    [20.0, 40.0, 40.0],
    [40.0, 20.0, 40.0],
];

const FLOOR: [[f64; 3]; 4] = [
    [20.0, 8.0, 20.0],
    [8.0, 20.0, 20.0],
    [20.0, 32.0, 20.0],
    [32.0, 20.0, 20.0],
];

fn cube() -> Brep {
    block([0.0; 3], [40.0; 3])
}

/// The cube with a square pocket, 24 wide and 20 deep.
fn pocket() -> Brep {
    cut(&cube(), &block([8.0, 8.0, 20.0], [24.0, 24.0, 21.0]))
}

/// An L, 40 high, its inside corner's edge at (20, 20).
fn ell() -> Brep {
    let l = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    extrude_xy(polygon(&l), vec![], 0.0, 40.0)
}

/// The top edges at the L's inside corner.
const INNER: [[f64; 3]; 2] = [[30.0, 20.0, 40.0], [20.0, 30.0, 40.0]];

#[test]
fn two_top_edges_of_a_cubes_twin_mitre_as_on_planes() {
    let want = 64000.0 - 80.0 * strip() + shared();
    as_planes("turn", &cube(), &TOP[..2], 8, want);
}

#[test]
fn a_cubes_top_loop_on_its_twin_mitres_as_on_planes() {
    let want = 64000.0 - 160.0 * strip() + 4.0 * shared();
    as_planes("top loop", &cube(), &TOP, 10, want);
}

#[test]
fn two_floor_edges_of_a_pockets_twin_mitre_as_on_planes() {
    let want = 52480.0 + 48.0 * strip() - shared();
    as_planes("floor turn", &pocket(), &FLOOR[..2], 13, want);
}

#[test]
fn a_pockets_floor_loop_on_its_twin_mitres_as_on_planes() {
    let want = 52480.0 + 96.0 * strip() - 4.0 * shared();
    as_planes("floor loop", &pocket(), &FLOOR, 15, want);
}

/// About the L's inside corner the ball swings round the sharp edge, on nets as on planes. A
/// mitre asked is built on both. The Full check leaves two pairs undecided on the nets' swept
/// body, none on the planes' (row `PF7239`), and finds nothing.
#[test]
fn a_turn_about_an_inside_corner_on_a_twin_is_swept_as_on_planes() {
    let swept = 48000.0 - 40.0 * strip() - PI / 4.0 * shared();
    as_planes("inside turn", &ell(), &INNER, 11, swept);
    let mitred = 48000.0 - 40.0 * strip() - shared();
    let body = ell();
    let net = twin(&body);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (on, promote) in [(&body, true), (&net, true), (&net, false)] {
            let got = rounded(on, &[(&INNER, R)], proofs, promote, TurnChoice::Mitre).unwrap();
            held("mitred", &got, 10, mitred);
        }
    }
}

/// The L's whole top: five outside corners mitred, the inside one swept.
#[test]
fn an_ls_top_loop_on_its_twin_is_the_planes() {
    let all = [
        INNER[0],
        INNER[1],
        [20.0, 0.0, 40.0],
        [0.0, 20.0, 40.0],
        [40.0, 10.0, 40.0],
        [10.0, 40.0, 40.0],
    ];
    let want = 48000.0 - 160.0 * strip() + (5.0 - PI / 4.0) * shared();
    as_planes("L loop", &ell(), &all, 15, want);
}

/// Two rounds in unlike angles, so their side rails reach the sharp edge apart: at the acute
/// corner of a trapezium's prism and at the obtuse one. The volumes are integrals over slices
/// along the shared face, with no kernel: at each depth the two rounds cut strips square to
/// each other, and share the strips' product.
#[test]
fn a_turn_between_unlike_angles_on_a_twin_is_the_planes() {
    let l = [[0.0, 0.0], [40.0, 0.0], [30.0, 40.0], [0.0, 40.0]];
    let body = extrude_xy(polygon(&l), vec![], 0.0, 40.0);
    let acute = [[40.0, 0.0, 20.0], [20.0, 0.0, 40.0]];
    as_planes("acute", &body, &acute, 8, 55_633.997_951_48);
    let obtuse = [[30.0, 40.0, 20.0], [15.0, 40.0, 40.0]];
    as_planes("obtuse", &body, &obtuse, 8, 55_824.680_162_62);
}

/// The L's top a plane and its walls nets, promotion off: the torus stands on the plane, each
/// round ending on its own section, as between planes.
#[test]
fn a_turn_about_an_inside_corner_under_a_plane_top_is_swept_on_nets() {
    let body = ell();
    let top = body
        .edge(edge_at(&body, [30.0, 20.0, 40.0]))
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| {
            body.edge(edge_at(&body, [20.0, 30.0, 40.0]))
                .unwrap()
                .fins()
                .any(|g| g.face == *f)
        })
        .unwrap();
    let net = scx_bodyq::nurbs_twin(&body, &[top]).unwrap().body;
    let want = 48000.0 - 40.0 * strip() - PI / 4.0 * shared();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for promote in [true, false] {
            let got = rounded(&net, &[(&INNER, R)], proofs, promote, TurnChoice::Auto)
                .unwrap_or_else(|e| panic!("{proofs:?} promote {promote}: {e}"));
            held(
                &format!("plane top, {proofs:?} promote {promote}"),
                &got,
                11,
                want,
            );
        }
    }
}

/// Two rounds of 3 and one of 8 at a cube's corner.
const SUITCASE: [(&[[f64; 3]], f64); 2] = [
    (&[[20.0, 0.0, 40.0], [0.0, 20.0, 40.0]], 3.0),
    (&[[0.0, 0.0, 20.0]], 8.0),
];

/// [`SUITCASE`] on `body` under `opts`.
fn suitcase(
    body: &Brep,
    proofs: Proofs,
    promote: bool,
    opts: &BlendOptions,
) -> Result<Brep, InsertError> {
    let asks = SUITCASE.map(|(at, r)| BlendAsk {
        edges: at.iter().map(|p| edge_at(body, *p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    });
    let doc = Document::default();
    let mut settings = Settings::new().with_geometry_promotion_disabled(!promote);
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, opts, &mut cx).map(|d| d.done.body)
}

/// The two ways a setback is asked at the suitcase's corner of `body`: the style, and a
/// distance along each of its rounds.
fn setbacks_asked(body: &Brep) -> [(&'static str, BlendOptions); 2] {
    let vertex = body
        .vertices()
        .find(|v| (v.point() - Point3::new(0.0, 0.0, 40.0)).length() < 1e-9)
        .unwrap()
        .id();
    let style = BlendOptions {
        corner: CornerChoice::Setback,
        ..BlendOptions::default()
    };
    let along = SUITCASE
        .iter()
        .flat_map(|(at, _)| at.iter())
        .map(|p| SetBack {
            edge: edge_at(body, *p),
            vertex: Some(vertex),
            distance: mm(12.0),
        })
        .collect();
    let distance = BlendOptions {
        setbacks: along,
        ..BlendOptions::default()
    };
    [("style", style), ("distance", distance)]
}

/// Two rounds of `r` = 3 and one of `R` at a cube's corner, 8 and to either side of it, and 5, under
/// `2 r`: the small ball rolls round the large round, a torus of major radius `R - r`. On the twin
/// the same, promotion or not: the large round goes first and the small ball rolls round it along
/// the nets (row `PF7566`; without promotion it was refused by name before). The setback fill is
/// another body.
///
/// Truth, by hand: the rounds take their sections along their runs, `(1 - pi/4) R^2` on 40 and
/// `(1 - pi/4) r^2` on `40 - R` twice, and round the corner the small section, its centroid
/// `r^3 (5/6 - pi/4)` in moment from the wall, turns a quarter about the large round's axis
/// (Pappus): 567.2971221132, 695.2292530058 and 840.3295308266 for 7, 8 and 9. Slicing the
/// corner level by level gives the same: at the height where the small round stands `d` in,
/// the square of side `40 - d` less `(1 - pi/4) (R - d)^2`.
#[test]
fn a_suitcase_on_a_twin_is_the_planes() {
    let body = cube();
    let net = twin(&body);
    let (small, large): (&[[f64; 3]], &[[f64; 3]]) = (&TOP[..2], &[[0.0, 0.0, 20.0]]);
    let (r, side, s) = (3.0_f64, 40.0, 1.0 - PI / 4.0);
    for big in [5.0, 7.0, 8.0, 9.0] {
        let turned = PI / 2.0 * (big * s * r * r - (5.0 / 6.0 - PI / 4.0) * r * r * r);
        let taken = side * s * big * big + 2.0 * (side - big) * s * r * r + turned;
        let want = side * side * side - taken;
        let asks = [(small, r), (large, big)];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (on, promote, form) in [
                (&body, true, "planes"),
                (&net, true, "twin, promoted"),
                (&net, false, "twin"),
            ] {
                let what = format!("suitcase {big}, {form}, {proofs:?}");
                let got = rounded(on, &asks, proofs, promote, TurnChoice::Auto)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                held(&what, &got, 10, want);
            }
        }
    }
}

/// A setback asked at the suitcase's corner by the style is filled on the twin as on the
/// planes, promotion or not. One asked by distances is filled on the twin, the same with
/// promotion as without, and takes more than the rolled ball, as the style's does. (On the
/// planes those distances are refused, `AtEnd`: not of this row, so not asserted.)
#[test]
fn a_setback_asked_at_a_suitcase_is_built_on_its_twin() {
    let body = cube();
    let net = twin(&body);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let [(_, on_planes), _] = setbacks_asked(&body);
        let want = suitcase(&body, proofs, true, &on_planes).unwrap();
        let rolled = suitcase(&body, proofs, true, &BlendOptions::default()).unwrap();
        let [(_, style), (_, distance)] = setbacks_asked(&net);
        let by_distance = suitcase(&net, proofs, false, &distance).unwrap();
        assert!(vol(&by_distance) < vol(&want) && vol(&want) < vol(&rolled));
        for promote in [true, false] {
            for (opts, want) in [(&style, &want), (&distance, &by_distance)] {
                let label = format!("{proofs:?} promote {promote}");
                let got = suitcase(&net, proofs, promote, opts).unwrap();
                held(&label, &got, want.faces().count(), vol(want));
            }
        }
    }
}

/// The cube's twin, its top a net of degree 2 by 2 whose borders are the straight edges and
/// whose middle pole alone is raised, by 4: straight edges at the corner prove no plane.
fn raised_top() -> Brep {
    let net = twin(&cube());
    let top = net
        .faces()
        .find(|f| {
            let over = f.uv_box().unwrap();
            (f.surface().point(over.mid()) - Point3::new(20.0, 20.0, 40.0)).length() < 1e-9
        })
        .unwrap();
    let (id, old, over) = (top.id(), top.surface().clone(), top.uv_box().unwrap());
    let (i, j) = (over.x_interval(), over.y_interval());
    let knots = |e: scx_num::extent1d::Extent1d| {
        let (a, b) = (e.min(), e.max());
        KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
    };
    let mut points = Vec::new();
    for u in [0.0, 0.5, 1.0] {
        for v in [0.0, 0.5, 1.0] {
            let p = old.point(Point2::new(i.evaluate(u), j.evaluate(v)));
            let up = if u == 0.5 && v == 0.5 { 4.0 } else { 0.0 };
            points.push([p.x, p.y, p.z + up]);
        }
    }
    let raised = Net::new(3, 3, points).unwrap();
    let raised = NurbsSurface::new(knots(i), knots(j), raised, None).unwrap();
    let mut d = net.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(raised));
    d.finish(&Document::default()).unwrap().0
}

/// Beside the raised top the larger round goes first all the same and the ball of 3 rolls round
/// it (row `PF7638`), whatever promotion may read. What the rounds take is worked out without the
/// kernel: the height between the raised top and the highest of the balls that touch it and the
/// rounded walls from inside, by Gauss quadrature (675.2079077; 675.2079097 with 16 points a
/// piece for 24; under a flat top it is the closed form to 1e-11). A setback asked goes to the
/// fill, which refuses it for its own reason: the flat rounds' ends leave the raised face.
#[test]
fn a_suitcase_beside_a_raised_top_is_rolled_round() {
    let body = raised_top();
    // the middle pole's share of the top: 4 (1/3)^2 of 40 by 40
    let plain = 64000.0 + 4.0 / 9.0 * 1600.0;
    assert!((vol(&body) - plain).abs() < 1e-6, "{}", vol(&body));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for promote in [true, false] {
            let label = format!("raised, {proofs:?} promote {promote}");
            let auto = suitcase(&body, proofs, promote, &BlendOptions::default())
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            held(&label, &auto, 10, plain - 675.207_907_7);
            for (name, opts) in &setbacks_asked(&body) {
                let got = suitcase(&body, proofs, promote, opts);
                assert!(
                    matches!(got, Err(InsertError::Fill { .. })),
                    "{label} {name}: {got:?}"
                );
            }
        }
    }
}

/// Corners that agreed before row `PF7379`, held so its route does not move them: three
/// rounds on one ball, which takes `(1 - pi/6) r^3` of a cube's corner, the rest of each edge
/// its strip.
#[test]
fn balls_at_a_cubes_corners_and_in_a_pocket_are_the_planes() {
    let ball = (1.0 - PI / 6.0) * R * R * R;
    let one = [TOP[0], TOP[1], [0.0, 0.0, 20.0]];
    let want = 64000.0 - 3.0 * 36.0 * strip() - ball;
    as_planes("ball", &cube(), &one, 10, want);
    let within = [FLOOR[0], FLOOR[1], [8.0, 8.0, 30.0]];
    let want = 52480.0 + (20.0 + 20.0 + 16.0) * strip() + ball;
    as_planes("ball in a pocket", &pocket(), &within, 15, want);
}

/// All twelve edges of the cube: 32 on a side, swelled by the radius (Steiner).
#[test]
fn every_edge_of_a_cubes_twin_is_the_planes() {
    let s: f64 = 32.0;
    let want = s * s * s + 6.0 * s * s * R + 3.0 * PI * s * R * R + 4.0 / 3.0 * PI * R * R * R;
    let mut all = Vec::new();
    for (a, b) in [(0.0, 0.0), (0.0, 40.0), (40.0, 0.0), (40.0, 40.0)] {
        all.extend([[20.0, a, b], [a, 20.0, b], [a, b, 20.0]]);
    }
    as_planes("every edge", &cube(), &all, 26, want);
}

/// The L's inside edge rounded with the two top edges at its end: the inside round adds its
/// strip, and the top round runs a quarter turn about its axis, `r` away, taking
/// `(pi/2)(r a + m / 2)` there (Pappus).
#[test]
fn a_mixed_corner_on_an_ls_twin_is_the_planes() {
    let edges = [INNER[0], INNER[1], [20.0, 20.0, 20.0]];
    let turned = PI / 2.0 * (R * strip() + shared() / 2.0);
    let want = 48000.0 + 40.0 * strip() - 2.0 * 16.0 * strip() - turned;
    as_planes("mixed", &ell(), &edges, 12, want);
}

/// The setback corner asked at the L's inside corner needs no torus: on the twin the fill is
/// the planes', promotion or not.
#[test]
fn a_setback_asked_at_an_ls_inside_corner_is_the_planes_on_its_twin() {
    let body = ell();
    let net = twin(&body);
    let filled = |on: &Brep, promote: bool| {
        let asks = [BlendAsk {
            edges: INNER.iter().map(|p| edge_at(on, *p)).collect(),
            size: Size::Radius(mm(R)),
            section: Section::Circle,
        }];
        let opts = BlendOptions {
            corner: CornerChoice::Setback,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let settings = Settings::new().with_geometry_promotion_disabled(!promote);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(on, &asks, &opts, &mut cx).map(|d| d.done.body)
    };
    let want = filled(&body, true).unwrap_or_else(|e| panic!("planes: {e}"));
    for promote in [true, false] {
        let got = filled(&net, promote).unwrap_or_else(|e| panic!("promote {promote}: {e}"));
        held("setback", &got, want.faces().count(), vol(&want));
    }
}

/// An L's inside corner whose one edge, `short` long, is shorter than the radius and ends at
/// another round: no ball swings there, and the two rounds mitre, on nets as on planes (row
/// `PF7426`). The inside mitre takes what two rounds share once more and the outside one once
/// less, so the three take their strips alone. Before, the twin was refused with promotion off:
/// the short round was traced half its side face past the corner, and the rounds' rails cross 4
/// past it.
#[test]
fn a_short_round_about_an_inside_corner_mitres_on_its_twin_as_on_planes() {
    for short in [1.0, 3.0] {
        let end = 20.0 + short;
        let l = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 20.0],
            [20.0, 20.0],
            [20.0, end],
            [0.0, end],
        ];
        let body = extrude_xy(polygon(&l), vec![], 0.0, 40.0);
        let edges = [
            [30.0, 20.0, 40.0],
            [20.0, 20.0 + 0.5 * short, 40.0],
            [10.0, end, 40.0],
        ];
        let want = 40.0 * (800.0 + 20.0 * short) - (40.0 + short) * strip();
        as_planes("short", &body, &edges, 11, want);
    }
}

/// The rolling ball asked at a cube's corner is Auto's there, on the twin as on planes, promotion
/// or not, for three equal rounds and for the suitcase (row `PF7650`). Before, the twin's style was
/// judged on its nets and refused for its radii. Where the radii themselves have no ball it is
/// still refused for them.
#[test]
fn a_rolling_ball_asked_on_a_twin_is_the_planes() {
    let body = cube();
    let net = twin(&body);
    let corner = [TOP[0], TOP[1], [0.0, 0.0, 20.0]];
    let run = |on: &Brep, radii: [f64; 3], corner_style, proofs, promote| {
        let asks: Vec<_> = corner
            .iter()
            .zip(radii)
            .map(|(p, r)| BlendAsk {
                edges: vec![edge_at(on, *p)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let opts = BlendOptions {
            corner: corner_style,
            ..BlendOptions::default()
        };
        asked(on, &asks, &opts, proofs, promote)
    };
    let ball = CornerChoice::RollingBall;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for radii in [[4.0; 3], [3.0, 3.0, 8.0]] {
            let want = run(&body, radii, CornerChoice::Auto, proofs, true).unwrap();
            for (on, promote) in [(&body, true), (&net, true), (&net, false)] {
                let got = run(on, radii, ball, proofs, promote)
                    .unwrap_or_else(|e| panic!("{radii:?} {proofs:?} {promote}: {e}"));
                held("rolled", &got, want.faces().count(), vol(&want));
            }
        }
        for promote in [true, false] {
            let unlike = run(&net, [3.0, 4.0, 8.0], ball, proofs, promote);
            assert!(
                matches!(
                    unlike,
                    Err(InsertError::Fill {
                        cause: FillError::RollingBall {
                            why: RollingBallWhy::UnequalRadii,
                            ..
                        },
                        ..
                    })
                ),
                "{proofs:?} {promote}: {unlike:?}"
            );
        }
    }
}

/// The chamfers of `d` at `edges` of the L on planes and on its twin, in both modes, with
/// promotion and without.
fn chamfered_as_planes(
    name: &str,
    d: f64,
    pick: &dyn Fn(&Brep) -> Vec<EdgeId>,
    want: (usize, f64),
) {
    let body = ell();
    let net = twin(&body);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (on, promote) in [(&body, true), (&net, true), (&net, false)] {
            let asks = [BlendAsk {
                edges: pick(on),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }];
            let label = format!("{name} {d}, {proofs:?}, promote {promote}");
            let got = asked(on, &asks, &BlendOptions::default(), proofs, promote)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            held(&label, &got, want.0, want.1);
        }
    }
}

/// The L's inside upright chamfered with the two top edges at its end (row `PF7426`): the top
/// chamfers run on over the upright's wedge until all three meet. By slices at depth `t`: above
/// `d` the top pair takes `40 s + s^2`, `s = d - t`, `d^3 / 3 + 20 d^2` in all; the wedge, `d^2 / 2`
/// in section, is cut back to a triangle of legs `2 (t - d)` short over the next `d / 2`, so adds
/// `d^2 / 2` over `40 - 3 d / 2` and `d^3 / 6` more. The sum is `48000 - 11 d^3 / 12`. Before, the
/// twin was refused: its top nets end at their rails, short of where the three meet.
#[test]
fn chamfers_of_both_convexities_on_an_ls_twin_mitre_as_on_planes() {
    let edges = [INNER[0], INNER[1], [20.0, 20.0, 20.0]];
    for d in [1.0, 4.0, 7.0] {
        let want = 48000.0 - 11.0 / 12.0 * d * d * d;
        let pick = |b: &Brep| edges.iter().map(|p| edge_at(b, *p)).collect();
        chamfered_as_planes("three", d, &pick, (11, want));
    }
}

/// All the L's edges chamfered. Within `d` of each end the outline is set in by `s` and its five
/// outside uprights cut, `(1200 - 160 s + 4 s^2) - 5 (d - 2 s)^2 / 2` in section (the last while
/// `2 s < d`); between, `1200 - 5 d^2 / 2 + d^2 / 2`, short by `d^3 / 12` at each end where the
/// inside wedge is cut back.
#[test]
fn every_edge_of_an_ls_twin_chamfered_is_the_planes() {
    let d = 4.0;
    let cube = d * d * d;
    let end = 1200.0 * d - 80.0 * d * d + 4.0 / 3.0 * cube - 5.0 / 12.0 * cube;
    let middle = (40.0 - 2.0 * d) * (1200.0 - 2.0 * d * d) - cube / 6.0;
    let want = 2.0 * end + middle;
    let pick = |b: &Brep| b.edges().map(scx_brep::Edge::id).collect();
    chamfered_as_planes("every", d, &pick, (26, want));
}

/// The Gauss points and weights of order 5 on `[-1, 1]`.
const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// The integral of `f` between each two neighbours of `at` (sorted here), by [`GAUSS`].
fn over(mut at: Vec<f64>, f: &dyn Fn(f64) -> f64) -> f64 {
    at.sort_by(f64::total_cmp);
    at.windows(2)
        .map(|w| {
            let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            h * GAUSS.iter().map(|(x, g)| g * f(m + h * x)).sum::<f64>()
        })
        .sum()
}

/// The cube less a post of radius 40 about `(60, 20)` past `y = 20`: at `(20, 20)` a plane wall
/// and a round one stand square, as at the L's inside corner.
fn bent() -> Brep {
    let post = crate::sc::common(
        &crate::sc::cylinder([60.0, 20.0, -1.0], [0.0, 0.0, 1.0], 40.0, 42.0),
        &block([0.0, 20.0, -2.0], [90.0, 60.0, 60.0]),
    );
    cut(&cube(), &post)
}

/// The volume of [`bent`] with its three edges at `(20, 20, 40)` chamfered `d`, with no kernel:
/// slices at depth `t`, strips in `y`. The top chamfers are the plane `d - t` in from the plane
/// wall and the cone `d - t` in from the round one, both run on past the walls; the upright's is
/// the plane through its two rails, `(ax, 20)` and `(bx, by)`.
fn bent_chamfered(d: f64, ax: f64, [bx, by]: [f64; 2]) -> f64 {
    let round = |r: f64, y: f64| 60.0 - (r * r - (y - 20.0) * (y - 20.0)).sqrt();
    let slice = |t: f64| {
        let s = d - t;
        let strip = |y: f64| {
            let wall = if y > 20.0 { round(40.0, y) } else { 40.0 };
            let filled = if y > 20.0 && y < by {
                wall.max(ax + (bx - ax) * (y - 20.0) / (by - 20.0))
            } else {
                wall
            };
            if y > 20.0 - s {
                filled.min(round(40.0 + s, y))
            } else {
                filled
            }
        };
        let mut at: Vec<f64> = (0..=60)
            .map(|i| 20.0 - d + 0.05 * d * f64::from(i))
            .collect();
        at.extend([0.0, 20.0, by, (20.0 - s).min(40.0), 40.0]);
        over(at, &strip)
    };
    let mut at: Vec<f64> = (0..=32).map(|i| d / 16.0 * f64::from(i)).collect();
    at.push(40.0);
    over(at, &slice)
}

/// Chamfers of both convexities where one wall is round (row `PF7426`): on the exact faces the
/// three run on until they meet, and take what the slices say, the upright's rails `d` along
/// each wall. On nets, promoted or not, they are refused by name: a chamfer beside a curved net
/// is cut to another size there (row `PF6008`).
#[test]
fn chamfers_of_both_convexities_at_a_round_wall_take_what_the_slices_say() {
    let body = bent();
    let net = twin(&body);
    let edges = [
        [30.0, 20.0, 40.0],
        [60.0 - 1500.0_f64.sqrt(), 30.0, 40.0],
        [20.0, 20.0, 20.0],
    ];
    for d in [2.0, 4.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (on, promote) in [(&body, true), (&net, true), (&net, false)] {
                let asks = [BlendAsk {
                    edges: edges.iter().map(|p| edge_at(on, *p)).collect(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                }];
                let label = format!("bent {d}, {proofs:?}, promote {promote}");
                let got = asked(on, &asks, &BlendOptions::default(), proofs, promote);
                if core::ptr::eq(on, &raw const net) {
                    let named = matches!(
                        got,
                        Err(InsertError::CornerSolve {
                            cause: CornerError::ChamferOnNet { .. },
                            ..
                        })
                    );
                    assert!(named, "{label}: {:?}", got.map(|b| vol(&b)));
                    continue;
                }
                let got = got.unwrap_or_else(|e| panic!("{label}: {e}"));
                // the upright's rails end on the foot, clear of the cube's own corners
                let feet: Vec<_> = got
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| p.z.abs() < 1e-9 && p.x < 30.0 && p.y < 30.0 && p.x > 1.0)
                    .collect();
                let [a, b] = feet[..] else {
                    panic!("{label}: {feet:?}")
                };
                let (a, b) = if a.y < b.y { (a, b) } else { (b, a) };
                assert!((a.y - 20.0).abs() < 1e-9, "{label}: {a:?}");
                held(&label, &got, 11, bent_chamfered(d, a.x, [b.x, b.y]));
            }
        }
    }
}

/// The pyramid on the base corners `base` at `z = 0`, in order, its apex at `(0, 0, h)`.
fn pyramid(base: &[[f64; 2]], h: f64) -> Brep {
    let n = base.len();
    let mut at: Vec<_> = base.iter().map(|[x, y]| Point3::new(*x, *y, 0.0)).collect();
    at.push(Point3::new(0.0, 0.0, h));
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
    crate::corner_style::solid(&at, &rings)
}

/// `n` corners of a regular base about the origin, its sides `d` from it.
fn regular(n: usize, d: f64) -> Vec<[f64; 2]> {
    let step = PI / n as f64;
    (0..n)
        .map(|i| {
            let (s, c) = fmath::sin_cos(step * (2 * i + 1) as f64);
            [d / fmath::cos(step) * c, d / fmath::cos(step) * s]
        })
        .collect()
}

/// The apex edges of [`pyramid`] rounded `r` with the corner style `corner`.
fn apex_rounded(
    (on, base, h): (&Brep, &[[f64; 2]], f64),
    r: f64,
    corner: CornerChoice,
    proofs: Proofs,
    promote: bool,
) -> Result<Brep, InsertError> {
    let edges = base
        .iter()
        .map(|[x, y]| edge_at(on, [0.5 * x, 0.5 * y, 0.5 * h]))
        .collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        corner,
        ..BlendOptions::default()
    };
    asked(on, &asks, &opts, proofs, promote)
}

/// What rounding the apex edges of a pyramid by `r` leaves, its base a regular `n`-gon with
/// sides `h` from the centre, `h` its height (so its sides lean 45 degrees). One ball touches all
/// the sides, `r sqrt(2)` under the apex. Past the planes square to the edges through its centre,
/// each edge loses the strip between its two sides and the round, to the base, which cuts it at
/// a slant (so its length is the one at the strip's centroid). Nearer the apex the sides' kites
/// about the ball stand on its centre, `r / 3` times their area, less the ball's part, `r^3 / 3`
/// times the spherical polygon of the sides' normals.
fn rounded_pyramid(n: usize, h: f64, r: f64) -> f64 {
    let half = PI / n as f64;
    let base = n as f64 * h * h * fmath::tan(half);
    // the edges' lean: `h` high over the base's corners, `h / cos(half)` out
    let out = h / fmath::cos(half);
    let edge = (h * h + out * out).sqrt();
    // half the turn of the normal over an edge
    let turn = fmath::asin(fmath::sin(half) / 2.0_f64.sqrt());
    let (kite, sector) = (fmath::tan(turn), turn);
    // the centroid's distance in from the edge, over the kite less the sector
    let deep = 1.0 / fmath::cos(turn);
    let of_kite = (deep + fmath::tan(turn) * fmath::sin(turn)) / 3.0;
    let of_sector = deep - 2.0 * fmath::sin(turn) / (3.0 * turn);
    let strip = (kite - sector) * r * r;
    let inward = (kite * of_kite - sector * of_sector) / (kite - sector) * r;
    // from the edge's foot of the ball's centre to the base
    let first = r * 2.0_f64.sqrt() * h / edge;
    let long = edge - first - inward * out / h;
    // each side's kite has its right angles at the feet on the edges
    let foot = r * kite;
    let kites = n as f64 * first * foot;
    // the angle of each side at the apex, and the polygon's
    let angle = 2.0 * fmath::asin(h * fmath::tan(half) / edge);
    let polygon = 2.0 * PI - n as f64 * angle;
    let apex = r / 3.0 * kites - r * r * r / 3.0 * polygon;
    base * h / 3.0 - n as f64 * strip * long - apex
}

/// A pyramid's apex, all its edges rounded alike, on a twin (row `PF7984`): one ball touches all
/// the sides, so Auto and the rolling ball give it on the nets as on planes, promotion or not.
/// Before, Auto filled the twin's corner (17 faces, 1324.380988 for the square base of 20 and
/// `r` 1.5) and the rolling ball was refused there for its shape.
#[test]
fn a_pyramids_apex_on_its_twin_is_the_planes_ball() {
    for (n, r) in [(4, 0.5), (4, 1.5), (4, 3.0), (5, 1.5)] {
        let (base, h) = (regular(n, 10.0), 10.0);
        let body = pyramid(&base, h);
        let net = twin(&body);
        let want = rounded_pyramid(n, h, r);
        for corner in [CornerChoice::Auto, CornerChoice::RollingBall] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for (on, promote) in [(&body, true), (&net, true), (&net, false)] {
                    let label = format!("{n} sides, r {r}, {corner:?}, {proofs:?}, {promote}");
                    let got = apex_rounded((on, &base, h), r, corner, proofs, promote)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                    held(&label, &got, 2 * n + 2, want);
                }
            }
        }
    }
}

/// The pyramid on an oblong base has no one ball: two and the round of the ridge between them,
/// 631.765288105 by the edges' strips, the sides' prisms on the two centres and the ridge's axis,
/// and the balls' sectors, with no kernel (`bug:oblong-pyramid-apex-filled`: the pin fills it),
/// on planes and on a twin put on its planes (row `PF7984`). On the nets themselves they are not
/// built (row `PF7985`): the rolling ball is refused there for the nets, not given the fill. The
/// setback asked is the same fill everywhere.
#[test]
fn an_oblong_pyramids_apex_on_its_twin_is_the_planes_ridge() {
    let (base, h) = (
        [[10.0, 6.0], [-10.0, 6.0], [-10.0, -6.0], [10.0, -6.0]],
        8.0,
    );
    let body = pyramid(&base, h);
    let net = twin(&body);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let run = |on, corner, promote| apex_rounded((on, &base, h), 1.5, corner, proofs, promote);
        let ridge = run(&body, CornerChoice::Auto, true).unwrap();
        let fill = run(&body, CornerChoice::Setback, true).unwrap();
        held("planes", &ridge, 12, 631.765_288_105);
        assert!((vol(&ridge) - vol(&fill)).abs() > 0.05);
        for corner in [CornerChoice::Auto, CornerChoice::RollingBall] {
            let got = run(&net, corner, true).unwrap();
            held("ridge", &got, 12, 631.765_288_105);
        }
        let refused = run(&net, CornerChoice::RollingBall, false);
        assert!(
            matches!(
                refused,
                Err(InsertError::ViaSetback {
                    why: SetbackWhy::NotPlanar,
                    ..
                })
            ),
            "{proofs:?}: {:?}",
            refused.map(|b| vol(&b))
        );
        for promote in [true, false] {
            let got = run(&net, CornerChoice::Setback, promote).unwrap();
            held("fill", &got, fill.faces().count(), vol(&fill));
        }
    }
}

/// Which face of the body is first does not decide what an apex is (row `PF7984`, t2 1247Y): the
/// square pyramid with one side leaning more by `near` times about the tolerance, its sides made in every
/// order of a first and a last, on nets, and with two of them left planes. One ball at `near` 1;
/// at 40 the setback's fill, as before, and the rolling ball refused for the nets.
#[test]
fn an_apexs_ball_does_not_depend_on_the_order_of_its_faces() {
    let (h, r) = (10.0, 1.0);
    let approx = Document::default().resolution().approx().mm();
    for near in [1.0, 40.0] {
        let a = 1.0 + near * 1.08 * 2.0_f64.sqrt() * approx;
        let base = [[h, -a * h], [h, h], [-h, h], [-h, -a * h]];
        let mut at = base.map(|[x, y]| Point3::new(x, y, 0.0)).to_vec();
        at.push(Point3::new(0.0, 0.0, h));
        let mut first = None;
        for (k, order) in [[0, 1, 2, 3], [2, 3, 1, 0], [1, 3, 0, 2], [3, 0, 2, 1]]
            .into_iter()
            .enumerate()
        {
            let mut rings: Vec<_> = order.map(|i| vec![i, (i + 1) % 4, 4]).to_vec();
            rings.push(vec![3, 2, 1, 0]);
            let body = crate::corner_style::solid(&at, &rings);
            let planes: Vec<_> = body.faces().map(scx_brep::Face::id).take(2).collect();
            for keep in [vec![], planes] {
                let on = scx_bodyq::nurbs_twin(&body, &keep).unwrap().body;
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let run = |corner| apex_rounded((&on, &base, h), r, corner, proofs, false);
                    let label = format!("{near}, order {k}, {} planes, {proofs:?}", keep.len());
                    let got = run(CornerChoice::Auto).unwrap_or_else(|e| panic!("{label}: {e}"));
                    let v = *first.get_or_insert_with(|| vol(&got));
                    held(&label, &got, if near == 1.0 { 10 } else { 17 }, v);
                    let ball = run(CornerChoice::RollingBall);
                    if near == 1.0 {
                        held(&label, &ball.unwrap(), 10, v);
                    } else {
                        assert!(
                            matches!(
                                ball,
                                Err(InsertError::ViaSetback {
                                    why: SetbackWhy::NotPlanar,
                                    ..
                                })
                            ),
                            "{label}: {:?}",
                            ball.map(|b| vol(&b))
                        );
                    }
                }
            }
        }
    }
}
