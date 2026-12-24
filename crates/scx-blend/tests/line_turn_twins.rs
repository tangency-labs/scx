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

use scx_blend::{
    BlendAsk, BlendOptions, CornerChoice, InsertError, SetBack, Size, TurnChoice, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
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
    let doc = Document::default();
    let mut settings = Settings::new().with_geometry_promotion_disabled(!promote);
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &opts, &mut cx).map(|d| d.done.body)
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

/// An L's inside corner whose one edge is shorter than the radius and ends at another round:
/// no ball swings there, and the planes mitre, as does the twin put on its planes. On the nets
/// themselves the mitre is asked too, not a fill, and is refused by name: the rounds touch at
/// the foot of the corner, a contact not traced (row `PF7426`).
#[test]
fn a_short_round_about_an_inside_corner_mitres_or_is_refused_by_name() {
    let l = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 23.0],
        [0.0, 23.0],
    ];
    let body = extrude_xy(polygon(&l), vec![], 0.0, 40.0);
    let net = twin(&body);
    let edges = [[30.0, 20.0, 40.0], [20.0, 21.5, 40.0], [10.0, 23.0, 40.0]];
    let run = |on: &Brep, promote| {
        rounded(
            on,
            &[(&edges, R)],
            Proofs::Sample,
            promote,
            TurnChoice::Auto,
        )
    };
    let want = run(&body, true).unwrap();
    let got = run(&net, true).unwrap();
    held("short", &got, want.faces().count(), vol(&want));
    let refused = run(&net, false);
    assert!(
        matches!(refused, Err(InsertError::Mitre { .. })),
        "{refused:?}"
    );
}
