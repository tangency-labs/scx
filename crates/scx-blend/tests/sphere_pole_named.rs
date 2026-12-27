// Written for solidcorex. Apache-2.0.
//! A blend whose asked edge ends on a ball's pole (PF7287): what builds there, and the name and
//! witness of what does not.

#![allow(clippy::expect_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, PoleLink, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{cut, edge_at, frame, mm, round, sound, union, vertex_at, vol, with_cx};

const ARC_X: [f64; 3] = [10.0, 0.0, 48.989_794_855_663_56];
const ARC_Y: [f64; 3] = [0.0, 10.0, 48.989_794_855_663_56];

/// The ball of radius 50, its seam at `seam` degrees, with the 20 x 20 post out of its pole
/// joined or cut away.
fn on_pole(joined: bool, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let ball = with_cx(|cx| {
        scx_make::sphere(&frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]), mm(50.0), cx)
            .expect("a ball")
            .body
    });
    let post = crate::sc::block([0.0; 3], [20.0, 20.0, 75.0]);
    if joined {
        union(&ball, &post)
    } else {
        cut(&ball, &post)
    }
}

/// How a blend on the pole ends.
#[derive(Debug, PartialEq)]
enum Ends {
    /// Built, with this volume.
    Built(f64),
    /// Refused at the pole by its witness: a rail through it.
    Rail,
    /// All three edges, the seam at 200 degrees: a loop of the ball's face misses closing
    /// by a turn. A defect, the pole told beside it.
    Open,
}

fn ends(body: &Brep, picks: &[[f64; 3]], r: f64, proofs: Proofs, case: &str) -> Ends {
    let edges: Vec<_> = picks.iter().map(|&p| edge_at(body, p)).collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let e = match in_mode(proofs, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx)
    }) {
        Ok(b) => return Ends::Built(checked(&b.done.body, proofs, case)),
        Err(e) => e,
    };
    let pole = vertex_at(body, [0.0, 0.0, 50.0]);
    match &e {
        InsertError::AtPole {
            vertex,
            link: PoleLink::Rail { .. },
            cause,
            ..
        } if matches!(&**cause, InsertError::CornerSolve { .. }) => {
            assert_eq!(e.name(), "blend_at_pole");
            assert_eq!(e.row(), Some("PF7287"));
            assert_eq!(e.kind(), ErrorKind::Unsupported, "{case}");
            assert_eq!(*vertex, pole, "{case}");
            Ends::Rail
        }
        InsertError::BesidePole { vertex, .. } => {
            assert_eq!(e.kind(), ErrorKind::Defect, "{case}");
            assert_eq!(*vertex, pole, "{case}");
            match e.name() {
                "blend_finish" => Ends::Open,
                _ => panic!("{case}: {e:?}"),
            }
        }
        _ => panic!("{case}: {e:?}"),
    }
}

/// `f` in the mode `proofs`.
fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `b`'s volume, `b` one solid with no fault found under the full check. One pair of rounds, of
/// the three edges joined, is left undecided in some seats of the seam; off the pole too.
fn checked(b: &Brep, proofs: Proofs, case: &str) -> f64 {
    let report = in_mode(proofs, |cx| {
        scx_check::check(b, cx, Scope::Full).expect("a check")
    });
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    vol(b)
}

/// Every set of the corner's edges on the pole, the ball's own seam at four places and in both
/// modes: what builds has the volume of its integral, which knows no seam and no pole, and each
/// failure is refused by its own name. The seam at 0 and 90 degrees runs along an asked arc, at 30
/// out into the post's foot, at 200 out of the corner over the ball.
///
/// The volumes are quadratures of the shapes, written without the kernel: the post's square (or
/// its square rounded at the upright) under or over the ball; along an arc the section between the
/// plane, the ball and the rolling circle, turned about the ball's axis square to that plane, to
/// the post's other side; two arcs meeting at the sharp upright, to the plane that halves them; at
/// the rounded upright, the same section in the planes square to the rolling ball's path round it.
#[test]
fn a_blend_ending_on_a_balls_pole_builds_or_names_its_failure() {
    use Ends::{Built, Open, Rail};
    // the three edges, both arcs, one arc, the upright
    let volumes = [
        (
            true,
            2.0,
            [
                534_720.990_793,
                534_743.215_108,
                534_725.903_581,
                534_687.818_985,
            ],
        ),
        (
            true,
            4.0,
            [
                534_748.803_158,
                534_839.815_843,
                534_772.032_905,
                534_623.350_781,
            ],
        ),
        (
            false,
            2.0,
            [
                504_714.733_314,
                504_670.749_601,
                504_690.444_263,
                504_752.199_536,
            ],
        ),
        (
            false,
            4.0,
            [
                504_721.904_162,
                504_540.171_518,
                504_628.556_926,
                504_880.872_985,
            ],
        ),
    ];
    for (joined, r, [all, arcs, arc, upright]) in volumes {
        let up = [0.0, 0.0, if joined { 60.0 } else { 25.0 }];
        for seam in [0.0, 30.0, 90.0, 200.0] {
            let body = on_pole(joined, seam);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (picks, want) in [
                    (
                        &[ARC_X, ARC_Y, up][..],
                        match (joined, seam < 100.0) {
                            (_, true) => Built(all),
                            (_, false) => Open,
                        },
                    ),
                    (&[ARC_X, ARC_Y], Built(arcs)),
                    (&[ARC_X], Built(arc)),
                    (&[ARC_Y], Built(arc)),
                    (&[ARC_X, up], Rail),
                    (&[up], Built(upright)),
                ] {
                    let case =
                        format!("joined {joined}, r {r}, seam {seam}, {proofs:?}, {picks:?}");
                    let got = ends(&body, picks, r, proofs, &case);
                    let same = match (&got, &want) {
                        // the integrals to the digits given, the volume to its own accuracy
                        (Built(a), Built(b)) => (a - b).abs() < 2e-6,
                        (a, b) => a == b,
                    };
                    assert!(same, "{case}: {got:?}, not {want:?}");
                }
            }
        }
    }
}

/// The post's upright alone, out of the ball's pole: the round leaves the pole inside the ball's
/// face, a little way off its foot. The body is the one with the upright out of the equator, turned
/// (the ball is the same all round): its volume, which solidcore's is too there (it refuses the
/// pole at these seams), and its faces; and the ball's face has the pole's vertex, once, on a
/// seam along the ball's own `u = 0`, wherever that lies: in the round's foot's middle, or at an
/// end of it. At either pole.
#[test]
fn a_posts_upright_out_of_a_balls_pole_rounds_to_the_volume_off_the_pole() {
    for (joined, up, wants) in [
        (true, 60.0, [(2.0, 534_687.818_985), (4.0, 534_623.350_781)]),
        (
            false,
            25.0,
            [(2.0, 504_752.199_536), (4.0, 504_880.872_985)],
        ),
    ] {
        for (r, want) in wants {
            // the equator's: the post along -y, off the seam
            let ball = with_cx(|cx| {
                let on = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
                scx_make::sphere(&on, mm(50.0), cx).expect("a ball").body
            });
            let post = crate::sc::block([0.0, -75.0, 0.0], [20.0, 75.0, 20.0]);
            let off = if joined {
                union(&ball, &post)
            } else {
                cut(&ball, &post)
            };
            let off = round(&off, &[edge_at(&off, [0.0, -up, 0.0])], r).expect("off the pole");
            assert!((vol(&off) - want).abs() < 1e-6 * want, "{}", vol(&off));
            for (seam, low) in [0.0, 30.0, 90.0]
                .into_iter()
                .flat_map(|s| [(s, false), (s, true)])
            {
                let case = format!("joined {joined}, r {r}, seam {seam}, low {low}");
                let (s, c) = fmath::sin_cos(f64::to_radians(seam));
                let to = if low { -1.0 } else { 1.0 };
                let ball = with_cx(|cx| {
                    let on = frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]);
                    scx_make::sphere(&on, mm(50.0), cx).expect("a ball").body
                });
                let from = if low { -75.0 } else { 0.0 };
                let post = crate::sc::block([0.0, 0.0, from], [20.0, 20.0, 75.0]);
                let body = if joined {
                    union(&ball, &post)
                } else {
                    cut(&ball, &post)
                };
                let edge = edge_at(&body, [0.0, 0.0, up * to]);
                let b = round(&body, &[edge], r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &b);
                assert!(
                    (vol(&b) - vol(&off)).abs() < 1e-9 * want,
                    "{case}: {}",
                    vol(&b)
                );
                assert_eq!(b.faces().count(), off.faces().count(), "{case}");
                let pole = vertex_at(&b, [0.0, 0.0, 50.0 * to]);
                let on = b.vertex(pole).expect("the pole");
                let seams: Vec<_> = on
                    .edges()
                    .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
                    .collect();
                let [seam] = seams[..] else {
                    panic!("{case}: {} edges at the pole", seams.len());
                };
                let foot = [seam.start(), seam.end()]
                    .into_iter()
                    .find(|v| v.id() != pole)
                    .expect("its foot")
                    .point();
                assert!((foot.y * c - foot.x * s).abs() < 1e-5, "{case}: {foot:?}");
                let far = (foot.x * foot.x + foot.y * foot.y).sqrt();
                assert!(
                    foot.x * c + foot.y * s > 0.0 && far < r * 1.000_001,
                    "{case}: {foot:?}"
                );
            }
        }
    }
}

/// Two uprights side by side, the ball's axis along the way between them and its seam through both
/// corners: a seam of the ball's to each of its poles ends at one of them, along the arc between.
/// Both are laid again, each from its pole to the new boundary. The body is the one with the seam
/// elsewhere: `r^2 (1 - pi / 4)` less of the post at each upright, over (or, cut, under) the ball.
/// Each seam and its line at the pole keep their ids, and nothing else of the ball's is renamed.
#[test]
fn two_uprights_on_a_balls_seam_keep_it_to_both_poles() {
    for (joined, up, wants) in [
        (true, 60.0, [(2.0, 534_662.936_025), (4.0, 534_524.405_692)]),
        (
            false,
            25.0,
            [(2.0, 504_791.697_127), (4.0, 505_039.450_099)],
        ),
    ] {
        for (r, want) in wants {
            let mut faces = Vec::new();
            for seam in [0.0, 200.0] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("joined {joined}, r {r}, seam {seam}, {proofs:?}");
                    let (s, c) = fmath::sin_cos(f64::to_radians(seam));
                    let on = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, s, c]);
                    let ball =
                        with_cx(|cx| scx_make::sphere(&on, mm(50.0), cx).expect("a ball").body);
                    let post = crate::sc::block([0.0; 3], [20.0, 20.0, 75.0]);
                    let body = if joined {
                        union(&ball, &post)
                    } else {
                        cut(&ball, &post)
                    };
                    let asks = [BlendAsk {
                        edges: vec![
                            edge_at(&body, [0.0, 0.0, up]),
                            edge_at(&body, [20.0, 0.0, up]),
                        ],
                        size: Size::Radius(mm(r)),
                        section: Section::Circle,
                    }];
                    let b = in_mode(proofs, |cx| {
                        blend_with(&body, &asks, &BlendOptions::default(), cx)
                    })
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .done
                    .body;
                    let v = checked(&b, proofs, &case);
                    assert!((v - want).abs() < 2e-6, "{case}: {v}");
                    faces.push(b.faces().count());
                    for x in [[50.0, 0.0, 0.0], [-50.0, 0.0, 0.0]] {
                        let pole = vertex_at(&b, x);
                        let own: Vec<_> = b
                            .vertex(pole)
                            .expect("the pole")
                            .edges()
                            .map(scx_brep::Edge::id)
                            .collect();
                        assert_eq!(own.len(), 2, "{case}: a seam and its line at {x:?}");
                        let was = vertex_at(&body, x);
                        let had: Vec<_> = body
                            .vertex(was)
                            .expect("the pole")
                            .edges()
                            .map(scx_brep::Edge::id)
                            .collect();
                        assert_eq!((pole, own), (was, had), "{case}");
                    }
                }
            }
            assert!(faces.iter().all(|&n| n == 8), "{faces:?}");
        }
    }
}

/// The ball of radius 50 with the 20 x 20 post out of it at `place` (its corner's edge along the
/// place's `z`), joined or cut; the ball's axis along `axis`, its seam towards `to`.
fn placed(place: &Place, joined: bool, axis: [f64; 3], to: [f64; 3]) -> Brep {
    let (o, up, x) = (
        place.at([0.0; 3]),
        place.along([0.0, 0.0, 1.0]),
        place.along([1.0, 0.0, 0.0]),
    );
    let on = frame(o, place.along(axis), place.along(to));
    with_cx(|cx| {
        let ball = scx_make::sphere(&on, mm(50.0), cx).expect("a ball").body;
        let size = [mm(20.0), mm(20.0), mm(75.0)];
        let post = scx_make::block(&frame(o, up, x), size, cx)
            .expect("a post")
            .body;
        if joined {
            union(&ball, &post)
        } else {
            cut(&ball, &post)
        }
    })
}

/// A place in space: an origin and its `x` and `z`.
struct Place([f64; 3], [f64; 3], [f64; 3]);

/// At home; moved; moved and turned (the frame of sevenths).
const PLACES: [Place; 3] = [
    Place([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    Place([13.7, -8.3, 21.9], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    Place(
        [13.7, -8.3, 21.9],
        [6.0 / 7.0, 2.0 / 7.0, -3.0 / 7.0],
        [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0],
    ),
];

impl Place {
    fn along(&self, p: [f64; 3]) -> [f64; 3] {
        let Self(_, x, z) = self;
        let y = [
            z[1] * x[2] - z[2] * x[1],
            z[2] * x[0] - z[0] * x[2],
            z[0] * x[1] - z[1] * x[0],
        ];
        [0, 1, 2].map(|i| p[0] * x[i] + p[1] * y[i] + p[2] * z[i])
    }

    fn at(&self, p: [f64; 3]) -> [f64; 3] {
        let d = self.along(p);
        [0, 1, 2].map(|i| self.0[i] + d[i])
    }
}

/// `body` with the ball's face as a net, promotion to be left off.
fn net_of(body: &Brep) -> Brep {
    let balls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    let twin = scx_bodyq::nurbs_twin_of(body, &balls).expect("a twin").body;
    let kept = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
    assert!(!twin.faces().any(kept), "the ball is no net");
    twin
}

/// The edges at `picks` rounded with `r`; `net` leaves promotion off.
fn rounded(
    b: &Brep,
    picks: &[[f64; 3]],
    r: f64,
    proofs: Proofs,
    net: bool,
) -> Result<Brep, InsertError> {
    let mut edges: Vec<_> = picks.iter().map(|&p| edge_at(b, p)).collect();
    edges.sort_unstable();
    edges.dedup();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(net);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// The upright rounded first with 4, which leaves the ball's pole inside its face, `4 (sqrt 2 - 1)`
/// off the upright's round, with its seam from there to the post's foot; then the foot's three arcs
/// as one chain. A ball that wide or less leaves the pole outside its band, and the seam is an edge
/// its rail crosses; a wider one takes the pole, and the seam with it. Either side of that, at home,
/// moved and turned, the volume is the integral written without the kernel, and so it is with the
/// ball given as a net. Just beside the limit the volumes are those of the ball with its axis
/// elsewhere, its seam off the foot.
#[test]
fn a_seam_goes_with_the_band_that_takes_its_pole_and_is_crossed_by_one_that_does_not() {
    let limit = 4.0 * (2f64.sqrt() - 1.0);
    // on the foot's arcs: the post's two sides, and the round between them by its angle
    let on = |x: f64, y: f64| [x, y, (2500.0 - x * x - y * y).sqrt()];
    let foot = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        on(4.0 - 4.0 * c, 4.0 - 4.0 * s)
    };
    let chain = [
        on(12.0, 0.0),
        foot(5.0),
        foot(45.0),
        foot(85.0),
        on(0.0, 12.0),
    ];
    for (joined, up, wants) in [
        (true, 60.0, [(1.0, 534_631.700_271), (2.0, 534_656.043_472)]),
        (
            false,
            25.0,
            [(1.0, 504_872.133_595), (2.0, 504_844.438_246)],
        ),
    ] {
        for (i, place) in PLACES.iter().enumerate() {
            let picks = chain.map(|p| place.at(p));
            let start = |axis, to| {
                let b = placed(place, joined, axis, to);
                let edge = edge_at(&b, place.at([0.0, 0.0, up]));
                round(&b, &[edge], 4.0).expect("the upright")
            };
            let b = start([0.0, 0.0, 1.0], [0.75f64.sqrt(), 0.5, 0.0]);
            let net = net_of(&b);
            for (r, want) in wants {
                for (body, net) in [(&b, false), (&net, true)] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let case =
                            format!("joined {joined}, place {i}, r {r}, net {net}, {proofs:?}");
                        let got = rounded(body, &picks, r, proofs, net)
                            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        let v = checked(&got, proofs, &case);
                        assert!((v - want).abs() < 2e-6, "{case}: {v}");
                    }
                }
            }
            if i == 0 {
                let off = start([1.0, 0.0, 0.0], [0.0, 0.6, -0.8]);
                for r in [limit - 1e-3, limit + 1e-3] {
                    let case = format!("joined {joined}, r {r}");
                    let [got, want] = [&b, &off].map(|b| {
                        let made = rounded(b, &picks, r, Proofs::Prove, false)
                            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        checked(&made, Proofs::Prove, &case)
                    });
                    assert!((got - want).abs() < 2e-6, "{case}: {got}, {want}");
                }
            }
        }
    }
}

/// One arc of the post's foot, the ball's seam on that arc's circle and running on past the arc's
/// end: the rail runs beside the seam, which is laid again where it was. Turned by a thousandth of a
/// degree the seam lies on a circle of its own, a micron off, and is an edge of that end as before.
/// Both have the volume of the integral, at home, moved and turned. Turned by a billionth, the
/// Boolean lays the arc on the seam's own circle: the first case. The ball as a net builds the same
/// or refuses the end: a net's seam is not read as a ball's.
#[test]
fn a_seam_on_an_asked_arcs_circle_is_no_edge_of_its_end_and_one_beside_it_is() {
    let circle = |b: &Brep, e: scx_brep::EdgeId| match b.edge(e).expect("an edge").shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm()),
        x => panic!("{x:?}"),
    };
    for (joined, want) in [(true, 534_725.903_581), (false, 504_690.444_263)] {
        for (i, place) in PLACES.iter().enumerate() {
            for (seam, same) in [(0.0, true), (1e-9, true), (1e-3, false)] {
                let (s, c) = fmath::sin_cos(f64::to_radians(seam));
                let b = placed(place, joined, [0.0, 0.0, 1.0], [c, s, 0.0]);
                let pick = place.at(ARC_X);
                let own = b
                    .edges()
                    .find(|e| {
                        let mut f = e.fins().map(|f| f.face);
                        matches!(e.shape(), EdgeShape::Curve { .. }) && f.next() == f.next()
                    })
                    .expect("the ball's seam")
                    .id();
                let (arc, line) = (circle(&b, edge_at(&b, pick)), circle(&b, own));
                let one =
                    arc.0 == line.0 && arc.2 == line.2 && (arc.1 == line.1 || arc.1 == -line.1);
                assert_eq!(one, same, "joined {joined}, place {i}, seam {seam}");
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("joined {joined}, place {i}, seam {seam}, {proofs:?}");
                    let got = rounded(&b, &[pick], 2.0, proofs, false)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let v = checked(&got, proofs, &case);
                    assert!((v - want).abs() < 2e-6, "{case}: {v}");
                }
                if seam == 0.0 {
                    let case = format!("joined {joined}, place {i}, the net");
                    match rounded(&net_of(&b), &[pick], 2.0, Proofs::Prove, true) {
                        Ok(got) => {
                            let v = checked(&got, Proofs::Prove, &case);
                            assert!((v - want).abs() < 2e-6, "{case}: {v}");
                        }
                        Err(e) => assert_eq!(e.name(), "blend_corner", "{case}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// The upright rounded with 4 as above, the ball's seam at 30 degrees parting the round's foot. The
/// foot is nearest the pole, 1.657 off it, on one piece alone. Only one round over both pieces
/// takes the pole and the seam with it. One piece planned alone, or the two with 1 and 2 in either
/// order, leaves the seam an edge of the corner, as with a ball too small for the pole.
#[test]
fn a_seam_stays_an_edge_where_no_one_round_covers_both_sides_of_it() {
    let foot = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        let (x, y) = (4.0 - 4.0 * c, 4.0 - 4.0 * s);
        [x, y, (2500.0 - x * x - y * y).sqrt()]
    };
    for (joined, up) in [(true, 60.0), (false, 25.0)] {
        let sharp = on_pole(joined, 30.0);
        let edge = edge_at(&sharp, [0.0, 0.0, up]);
        let b = round(&sharp, &[edge], 4.0).expect("the upright");
        let near = edge_at(&b, foot(45.0));
        let [far] = [foot(5.0), foot(85.0)]
            .map(|p| edge_at(&b, p))
            .into_iter()
            .filter(|&e| e != near)
            .collect::<Vec<_>>()[..]
        else {
            panic!("joined {joined}: the seam parts the foot once");
        };
        let ends = |e| b.edge(e).expect("an edge").ends();
        let v = *ends(near)
            .iter()
            .find(|v| ends(far).contains(v))
            .expect("the seam's foot");
        let seam = b
            .edges()
            .find(|e| {
                let mut f = e.fins().map(|f| f.face);
                e.ends().contains(&v) && f.next() == f.next()
            })
            .expect("the seam")
            .id();
        let ask = |edges: &[scx_brep::EdgeId], r| BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let planned = |asks: &[BlendAsk], case: &str| {
            let mut budget = scx_num::budget::Budget::unlimited();
            let plan = scx_blend::plan(&b, asks, mm(1e-5), &mut budget, &Stop::new());
            let plan = plan.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let corner = plan
                .corner(v)
                .expect("the seam's foot is an end or a joint");
            corner.others().contains(&seam)
        };
        let built = |asks: &[BlendAsk], proofs| {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(&b, asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
        };
        let one = [ask(&[near, far], 2.0)];
        for (case, asks, stays) in [
            ("one ask of 2", one.to_vec(), false),
            ("one ask of 1", vec![ask(&[near, far], 1.0)], true),
            ("the far piece", vec![ask(&[far], 2.0)], true),
            ("the near piece", vec![ask(&[near], 2.0)], true),
            ("2 and 2", vec![ask(&[far], 2.0), ask(&[near], 2.0)], false),
        ] {
            let case = format!("joined {joined}, {case}");
            assert_eq!(planned(&asks, &case), stays, "{case}");
        }
        for (n, f) in [(1.0, 2.0), (2.0, 1.0)] {
            let (n, f) = (ask(&[near], n), ask(&[far], f));
            for asks in [vec![n.clone(), f.clone()], vec![f, n]] {
                let case = format!("joined {joined}, {asks:?}");
                assert!(planned(&asks, &case), "{case}");
                let got = built(&asks, Proofs::Prove).map(|b| b.faces().count());
                let name = got.expect_err("two sizes on one arc").name();
                assert_eq!(name, "blend_too_large", "{case}");
            }
        }
        // a blend of one piece runs on over the seam to the other: the same solid
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [want, by_far, by_near] = [&one[..], &[ask(&[far], 2.0)], &[ask(&[near], 2.0)]]
                .map(|asks| {
                    let case = format!("joined {joined}, {asks:?}, {proofs:?}");
                    let got = built(asks, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    checked(&got, proofs, &case)
                });
            assert!((by_far - want).abs() < 2e-6, "{by_far}, {want}");
            assert!((by_near - want).abs() < 2e-6, "{by_near}, {want}");
        }
    }
}
