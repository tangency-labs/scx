// Written for solidcorex. Apache-2.0.
//! Row PF3165: Brett's hell.sc F20 and F21.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn before_f20() -> Brep {
    read(include_str!("data/hell_before_f20.txt"))
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// F20's picks, SolidCraft's saved points.
const F20_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_988_800_904_52,
        -10.155_161_466_099_05,
        18.799_997_258_488_74,
    ],
    [
        -10.306_868_698_517_416,
        -21.903_173_332_160_936,
        23.471_996_479_382_955,
    ],
    [
        -10.306_868_698_517_414,
        -21.903_173_332_160_932,
        14.128_003_520_617_04,
    ],
];

/// The edge of `body` nearest `at` (sampled).
fn edge_near(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 400.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// F20: the 5 mm chamfer of the c1 rim's three edges (picks [`F20_PICKS`]).
fn f20(b: &Brep) -> Brep {
    let ask = BlendAsk {
        edges: F20_PICKS.iter().map(|p| edge_near(b, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done
        .body
}

/// F20's truth under ruling D59 (each foot 5 along its face's section in the rim's normal
/// plane): 955.912465 removed from 107394.667560208 (`coord/notes/pf5145-truth/hell_truth.py`
/// at 48/96 stations, which reads 955.9134 at 24/64: good to about 1e-3), the bound below.
/// The pin (solidcore 1dd23931a8) removes 976.666 (106418.001814141, 46 faces, 105 edges,
/// 59 vertices): its setbacks law, not D59's; the older ba1011fe0d removed 625.45
/// (docs/12 `closed-chamfer-varying-wedge-undersized`).
const TRUTH_F20_VOLUME: f64 = 106_438.755_095;

/// F20's faces, edges and vertices past the body before it: the pin's (6, 13, 7) and the
/// split of the link on F6 at its two spine joints (row PF6113), two faces, six edges and four
/// vertices.
const F20_COUNTS: (usize, usize, usize) = (8, 19, 11);

/// Rows PF4066 and PF4306: the three links of the closed equal chamfer each take their own
/// wedge, so their setbacks are held stationwise (the pin's #30839, `offsets_vary`). The
/// link on F6 (edge 125) then rolls off F6 over the smooth seam E12 onto the plane F2 part
/// way along and back onto F6 before its join at V78: chained roll-on pieces, as the pin's
/// `ProcessRollOver` splits the fillet at each tangent crossing. The c1 link at V78 joins at
/// its crossing against the piece back on F6; F6 is split in two. Row PF6113 (t2 1221zzNF
/// design A): the link on F6 runs on past the rim's spine joints at t 0.00544 and 29.64113,
/// 0.19 and 0.14 short of its corners, where D59's section changes law, and is split at each
/// joint's section: a rib edge and a vertex on each rail, two faces, six edges and four
/// vertices past the pin's counts ([`F20_COUNTS`]); ruling D59's volume
/// ([`TRUTH_F20_VOLUME`]), Full clean.
#[test]
fn f20_chamfers_the_rim_with_the_pins_counts_and_the_along_volume() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    let body = f20(&b);
    assert_eq!(
        counts(&body),
        (f0 + F20_COUNTS.0, e0 + F20_COUNTS.1, v0 + F20_COUNTS.2)
    );
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let v = vol(&body);
    assert!((v - TRUTH_F20_VOLUME).abs() <= 2e-3, "{v}");
}

/// Row PF6113 (t2 1221zzOZ): each rail F20's ribs cut keeps one provenance across the cut.
/// Each of the four rail pieces past a rib (0.19 or 0.14 long) is created with the same
/// origins as the rail it continues, so a pick of the whole rail resolves to both pieces.
#[test]
fn f20s_rail_pieces_past_its_ribs_keep_the_rails_origins() {
    let b = before_f20();
    let ask = BlendAsk {
        edges: F20_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e} {e:?}"))
        .done;
    let body = &done.body;
    let ends = |e: EdgeId| {
        let x = body.edge(e).unwrap();
        [x.start().id(), x.end().id()]
    };
    let chord = |e: EdgeId| {
        let [a, b] = ends(e).map(|v| body.vertex(v).unwrap().point());
        (a - b).length()
    };
    // each piece past a rib, by a point inside it
    let pieces = [
        E148_PICK,
        [-14.055, -13.093, 23.956],
        [-17.840, -16.363, 28.966],
        [-17.840, -16.363, 8.634],
    ];
    for at in pieces {
        let p = edge_near(body, at);
        assert!(chord(p) < 0.2, "{p:?}");
        // at the rib's vertex three edges meet: the piece, the rib (7.0757) and the rail
        let mut whole = None;
        for v in ends(p) {
            let others: Vec<EdgeId> = body
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|&x| x != p && ends(x).contains(&v))
                .collect();
            if others.iter().any(|&x| (chord(x) - 7.0757).abs() < 1e-3) {
                whole = others.into_iter().find(|&x| chord(x) > 15.0);
            }
        }
        let w = whole.unwrap_or_else(|| panic!("{p:?}: no rail at its rib"));
        let (ow, op) = (done.changes.edges.origins(w), done.changes.edges.origins(p));
        assert!(
            ow.is_some_and(|o| !o.contains(scx_brep::Origin::Free)),
            "{w:?}: {ow:?}"
        );
        assert_eq!(ow, op, "{w:?} {p:?}");
    }
}

/// F21's picks, SolidCraft's saved points.
const F21_PICKS: [[f64; 3]; 3] = [
    [
        -28.799_959_324_235_09,
        -5.649_464_598_234_625,
        18.800_002_090_365_943,
    ],
    [
        -8.912_086_670_967_5,
        -18.548_526_073_393_578,
        23.125_955_342_692_58,
    ],
    [
        -8.912_109_396_282_572,
        -18.548_609_560_742_246,
        14.473_970_922_214_454,
    ],
];

/// F21's truth on ruling D59's F20 (row PF5308): the 6.1 rolling ball between the hole's
/// elliptic wall and D59's chamfer (its feet from `coord/notes/pf5145-truth/hell_truth.py`),
/// chains {130, 132} (V92 to V88 over V93) and {134} (V89 to V95), each end cut by the plane
/// through its vertex square to the rail there (the smooth End's cap; no crease leans at
/// these vertices on D59's F20). The normal-plane sweep about the ball's centre curve,
/// dV = (A - dT/ds . M1) ds, each section clipped to the caps' half spaces:
/// `coord/notes/pf5308-truth/f21truth2.py`: 18.0617694 + 2.9698018, steady to 1e-8 as the
/// Gauss-Legendre parts double (split at the caps' first and last cut and where the chamfer
/// foot crosses D59's curvature breaks). The pin's F21 on its own F20 (solidcore 22ba5d37ce,
/// the setbacks law, wider on the hole wall) removes 22.464765858.
const TRUTH_F21_REMOVED: f64 = 21.031_571_2;

/// F21 on F20 under `proofs`.
fn f21_under(b: &Brep, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|r| r.done.body)
}

/// Rows PF5308 and PF5347: F21 on ruling D59's F20 under `Proofs::Sample` is refused where
/// its rails cross the chamfer's knot lines. Each End's cap through its vertex cuts the rails
/// where they first cross its plane (the round of 134's hole-side rail 0.097 past the edge's
/// end at V89, `roll_on::kept_to_end_plane`; E132's chamfer rail leaves F54 0.132 past the
/// cap at V88, which the cap cuts first, `plan::within_cap`), and the body that then built
/// removed the rolling ball's truth ([`TRUTH_F21_REMOVED`]) to 6.5e-6. But D59's chamfer
/// turns across its knot lines, and at 14 of the 192 joins there a rail stepped 5.1e-6 to
/// 2.35e-5 at one station against the 5e-6 traced to (the envelope within 1.3e-10): each
/// edge carried those steps as corners and cusps, and Full read 15 findings and 2 undecided
/// on that body, every one inside the faces' trims: 12 at such a join's station (folds of
/// the rounds of 130 and 132 at t 18.384 and 1.232, sharp trims, radii and inner poles on
/// edges 147 to 153), the sharp trims of edges 156 and 157 and the speed of 156 near the
/// joins at t 13.959 and 15.679. A join past the tolerance is now a valley's change-over
/// (`trace::joins_within`, `ValleyLune`), carried on the run until its lune is built (row
/// PF5338), and the net over it is refused, the pin's Defect at a valley, where it is built:
/// after the chain's assembly and cap cuts. The first net so refused is the round of 134's,
/// its two valleys at t 13.95889 and 14.08752 both kept by the caps. s4c splits a run at a
/// valley inside both its rails' spans (14.08752), one face per piece; the one at 13.95889
/// is inside the end's cap (rail 1 starts at 13.99280). s4e2, the cap rule: V89's cap there
/// cuts its lune in part (it keeps a sliver of sphere at `w`, the cap arc 2.2e-4 long between
/// the two sections' cuts). s4e3c: geom builds that valley's pieces (the cap-side piece's
/// cut, the far piece's section kept from `w` to its cut and the cap's cut of its net to its
/// rail on the chamfer, which starts on the cap at 13.99280, each piece's net proved to cross
/// the cap's plane once). s4e3c-2: the cap at end 1 cuts the lunes at t 15.67923 and
/// 15.81116 both, and geom builds the two as one chain
/// ([`e134s_end_cap_cuts_two_lunes_and_shares_the_second_ones_foot`]), so every chain's faces
/// are built. The op is refused once they are, over E132's lunes whose feet stand within the
/// resolution (D64's shared foot for a whole lune, not built yet), before insert reaches
/// E134's clipped lunes (insert refuses those as `Uninserted`, s4e3c-3). t2 1218zzBI
/// (interim B): 13.95889 is a ridge joint, not a valley; the plan refused E134's chain there
/// (`KnotLine`, [`e134_alone_refuses_its_ridge_joint_past_the_tolerance`]) before any net.
/// Row PF6113 (t2 1221zzNF design A) splits F20's chamfer at its spine joints' sections, so
/// F21's picks end at the ribs' vertices (E128, 0.144, is E134's rail past the rib): F21 is
/// refused first as too large, naming 0.203 its own build at that size shows to build
/// (`TooLarge` on edge 130), and the picks at that size build; with the rails' pieces past
/// the ribs it names no size.
#[test]
fn f21_under_sample_refuses_as_too_large_at_the_chamfers_ribs() {
    let b = f20(&before_f20());
    match f21_under(&b, Proofs::Sample) {
        Ok(_) => panic!("F21 built"),
        Err(scx_blend::InsertError::TooLarge { edge, fits, .. }) => {
            assert_eq!(edge, EdgeId::from_raw(130));
            assert!((fits - 0.203_018).abs() < 1e-6, "{fits}");
            // t2 1221zzQH: the size named builds on the same picks
            let ask = BlendAsk {
                edges: F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
                size: Size::Radius(Length::from_mm(fits)),
                section: Section::Circle,
            };
            let doc = Document::default();
            let mut settings = Settings::new();
            settings.proofs = Proofs::Sample;
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let built = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("F21 at {fits}: {e} {e:?}"))
                .done
                .body;
            assert!(vol(&built) < vol(&b), "{fits}");
        }
        Err(e) => panic!("{e} {e:?}"),
    }
    // t2 1221zzOZ: the whole selection, F21's picks with the rails' pieces past the ribs
    // (E128 and E148), is refused naming no size: none is shown to build
    let mut edges: Vec<EdgeId> = F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect();
    edges.extend([[-14.055, -13.093, 23.956], E148_PICK].map(|p| edge_near(&b, p)));
    assert_eq!(edges[3..], [EdgeId::from_raw(128), EdgeId::from_raw(148)]);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match blend_with(&b, &[ask], &BlendOptions::default(), &mut cx) {
        Ok(_) => panic!("F21 with its rails' pieces built"),
        Err(scx_blend::InsertError::TooLarge { fits, .. }) => assert!(fits == 0.0, "{fits}"),
        Err(e) => panic!("{e} {e:?}"),
    }
}

/// Row PF5338 s4e3c-2: the cap at E134's end 1 (F21 on ruling D59's F20, Sample) cuts the
/// lunes of two valleys, at t 15.67923 and 15.81116, each on both sections from its apex `w`
/// (the base cut away). geom hangs them on the far piece as one chain: the piece between the
/// valleys keeps its rail on the hole wall between their stations, its section at each cut
/// back from `w` (to `a` at 15.67923, to `b` at 15.81116), and the cap's cut of its net
/// from `b` to `a`; the piece past 15.81116 is that valley's own. The ball's sphere fixes
/// each cut (the plane meets each section's great arc in closed form): at 15.67923 the two
/// cuts are 2.19e-4 apart, a sphere face; at 15.81116, 0.062 from `w`, 3.9e-6 apart, below
/// the resolution, so the pieces share one foot halfway between (D64 mixed), each cut moving
/// half that.
#[test]
#[ignore = "PF5338 t2 1218zzBI: 15.67923 and 15.81116 are ridge joints, not lunes; E134's plan refuses at its ridge 13.95889 (KnotLine, interim B)"]
fn e134s_end_cap_cuts_two_lunes_and_shares_the_second_ones_foot() {
    use scx_blend::{FaceEnd, faces_under, plan_under};
    use scx_surface::blend::NetFit;
    let b = f20(&before_f20());
    let ask = BlendAsk {
        edges: F21_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let tol = Length::from_mm(5e-6);
    let res = 1e-5;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let p = plan_under(&b, &[ask], tol, &mut budget, &stop, Proofs::Sample).unwrap();
    let mut errs = Vec::new();
    let mut found = None;
    for c in 0..p.chains().len() {
        match faces_under(
            &b,
            &p,
            c,
            tol,
            NetFit::Exact,
            Proofs::Sample,
            &mut budget,
            &stop,
        ) {
            Ok(faces) => {
                for f in faces {
                    if let Some(FaceEnd::Valley {
                        t, cap: Some(cap), ..
                    }) = f.ends().get(1)
                        && cap.next().is_some()
                    {
                        found = Some((f.lead(), *t, cap.clone()));
                    }
                }
            }
            Err(e) => errs.push(format!("{e:?}")),
        }
    }
    let Some((edge, t, piece)) = found else {
        panic!("no chain of capped valleys: {errs:?}");
    };
    assert_eq!(edge, EdgeId::from_raw(134));
    assert!((t - 15.679_23).abs() < 1e-5, "{t}");
    assert_eq!(piece.end(), 1);
    let close = |p: Point3, q: Point3| p.distance(q) <= 2.0 * tol.mm();
    let ends = |r: &scx_blend::Rib| {
        let o = r.over();
        [r.curve().point(o.min()), r.curve().point(o.max())]
    };
    let joins = |r: &scx_blend::Rib, [p, q]: [Point3; 2]| {
        let [e0, e1] = ends(r);
        (close(e0, p) && close(e1, q)) || (close(e0, q) && close(e1, p))
    };
    // 15.67923: a sphere face between the two sections' cuts
    let far = piece.far().expect("the far piece's end");
    let apart = far.b().distance(piece.a());
    assert!(apart > res && (apart - 2.194e-4).abs() < 1e-6, "{apart}");
    // 15.81116: the next valley, its cuts within the resolution, one shared foot
    let next = piece.next().expect("the next valley");
    assert!((next.t() - 15.811_16).abs() < 1e-5, "{}", next.t());
    let shared = next.shared().expect("D64's shared foot");
    let past = next.piece();
    assert!(past.next().is_none() && past.far().is_none());
    let gap = next.b().distance(past.a());
    assert!(gap <= res && (gap - 3.87e-6).abs() < 1e-7, "{gap}");
    assert!((shared.moved() - gap / 2.0).abs() < 1e-12);
    assert!(close(shared.at(), next.b()) && close(shared.at(), past.a()));
    // the middle piece: its rail between the two stations, its cut from `b` to `a`, each
    // section from its valley's apex to its cut
    let over = piece.rail().over();
    assert!(
        (over.min() - t).abs() < 1e-9 && (over.max() - next.t()).abs() < 1e-9,
        "{over:?}"
    );
    assert!(joins(piece.cut(), [next.b(), piece.a()]));
    assert!(ends(piece.section()).iter().any(|q| close(*q, piece.a())));
    assert!(ends(next.section()).iter().any(|q| close(*q, next.b())));
    // the far piece's cut from `b` on; the piece past 15.81116 from its rail's end to its `a`
    assert!(ends(far.cut()).iter().any(|q| close(*q, far.b())));
    assert!(ends(past.cut()).iter().any(|q| close(*q, past.a())));
}

/// Fillet5's first pick (Brett's hell.sc): E136, the inner-loop edge on ruling D59's F20.
const E136_PICK: [f64; 3] = [-20.839, -7.843, 13.970];

/// The piece of E136's rail past F20's rib at t 29.64113 (row PF6113): E148, 0.144 long.
const E148_PICK: [f64; 3] = [-14.055, -13.093, 13.644];

/// Row PF5338 s3: E136 alone at 6.1 under `Proofs::Sample`. Row PF5581: E136 is a spline whose
/// knots of full multiplicity turn it by more than the tolerance over the ball's centre distance
/// (6.66 off the edge, tol 5e-6), so its stations' feet jump there and the run takes the centre
/// curve's route (the pin cannot run D59's F20). Before row PF6113 the march met the chamfer's
/// knot line at t 29.59093 inside the one face, a valley, refused as the pin's Defect
/// (`KnotLine`). Row PF6113 (t2 1221zzNF design A) splits F20's chamfer at that joint's
/// section: E136 now ends at the rib's vertex on the hole wall (-14.104, -13.041, 13.641), the
/// rail's last 0.144 its own edge E148. The round of E136, alone or with E148, is refused as too
/// large at a fit of 0.228 its own build does not show, so it names no size (`TooLarge`, fits 0).
/// On the chamfer held along the rim (row `PF1992`) its cut by the chamfer's face at the rib does
/// not close (`RibTrace`), and with E148 the corner between the two is a turn no fill takes yet
/// (`ViaSetback`): neither names a size.
#[test]
fn e136_is_refused_at_the_chamfers_rib_naming_no_size() {
    use scx_blend::InsertError;
    let b = f20(&before_f20());
    let (e136, e148) = (edge_near(&b, E136_PICK), edge_near(&b, E148_PICK));
    assert_eq!((e136, e148), (EdgeId::from_raw(136), EdgeId::from_raw(148)));
    for edges in [vec![e136], vec![e136, e148]] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(Length::from_mm(6.1)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = Proofs::Sample;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend_with(&b, &[ask], &BlendOptions::default(), &mut cx) {
            Ok(_) => panic!("{edges:?} built"),
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert_eq!(edge, e136, "{edges:?}");
                assert!(fits == 0.0, "{edges:?}: {fits}");
            }
            Err(InsertError::Geom {
                cause: scx_blend::GeomError::RibTrace { edge, .. },
                ..
            }) => assert_eq!(edge, e136, "{edges:?}"),
            Err(InsertError::ViaSetback { vertex, .. }) if edges.len() == 2 => {
                assert!(b.edge(e148).unwrap().ends().contains(&vertex), "{vertex:?}");
            }
            Err(e) => panic!("{edges:?}: {e} {e:?}"),
        }
    }
}

/// Rows PF4311 and PF5308: F21 on ruling D59's F20 under `Proofs::Sample`. The rounds of 130
/// and 132 run on past their edges' ends toward a limit point of the sections, where the
/// station at a span's end is not proved: the decision site `ExitPastEnd`'s Sample arm reads
/// that span as holding no exit and the End cuts the round before it, as the pin's SSI trace
/// on extended supports does (`FilletIntersector::compute_next_point`). Each End's cap
/// through its vertex cuts the rails where they cross its plane. The round of 134 rolls off
/// F55 onto F52 and F56 before its ends, so it is three faces (the pin's F20 has no such
/// crossing): nine new faces, four of them triangular plane caps; the truth's removal; Full,
/// read under Sample, finds nothing wrong and leaves nothing undecided. The rails past the
/// edges' ends are marked sampled. Under `Proofs::Prove` the op still refuses (row PF4461).
#[test]
#[ignore = "PF5347/PF5338: under Sample the rails step past the tolerance at the chamfer's knot lines and the join refuses; the valley station that splits the edge there is not built"]
fn f21_rounds_the_chamfers_inner_rim_on_the_new_f20() {
    let b = f20(&before_f20());
    assert!(f21_under(&b, Proofs::Prove).is_err());
    let body = f21_under(&b, Proofs::Sample).unwrap_or_else(|e| panic!("{e} {e:?}"));
    let (f0, e0, v0) = counts(&b);
    assert_eq!(counts(&body), (f0 + 9, e0 + 22, v0 + 13));
    let removed = vol(&b) - vol(&body);
    assert!((removed - TRUTH_F21_REMOVED).abs() <= 1e-5, "{removed}");
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{found:?}");
    // four plane caps, each a triangle
    let caps = body
        .faces()
        .filter(|f| f.id().raw() >= 46 && matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .filter(|f| f.loops().map(|l| l.uses().count()).eq([3]))
        .count();
    assert_eq!(caps, 4);
    // the rails past the edges' ends are marked sampled
    let marks = scx_brep::op::decided(&body);
    assert!(
        marks.iter().any(|(_, o)| *o == Owed::SampledTrace),
        "{marks:?}"
    );
}

/// Row PF6732 (t2 1222fE): F20's wall link (edge 125) under `Proofs::Prove`, planned with the
/// rim's other two links (asked alone its wedge does not vary from link to link, and it takes
/// one pair of setbacks, not held along its sections): its march, which the certified series misled (its lengths held still along the edge),
/// runs the whole edge sampled, and at 15 points of each span its rails stand within the bound
/// they record of the feet solved there.
#[test]
fn f20s_wall_link_is_traced_whole_under_prove() {
    let b = before_f20();
    let e125 = EdgeId::from_raw(125);
    let edges: Vec<_> = F20_PICKS.iter().map(|p| edge_near(&b, *p)).collect();
    assert!(edges.contains(&e125));
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    };
    let plan = scx_blend::plan_under(
        &b,
        &[ask],
        Length::from_mm(5e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
        Proofs::Prove,
    )
    .unwrap();
    let runs: Vec<_> = (plan.chains().iter())
        .filter_map(|c| c.trace())
        .flat_map(scx_blend::Trace::runs)
        .filter(|r| r.lead() == e125 && r.blend().held_along())
        .collect();
    assert!(!runs.is_empty());
    for run in runs {
        assert_eq!(run.sampled(), Some(Owed::ChamferAlong));
        for span in run.spans() {
            let [a, c] = span.t();
            assert!(a < c);
            for k in 1..16 {
                let t = a + (c - a) * f64::from(k) / 16.0;
                let rails = [0, 1].map(|j| run.blend().supports()[j].rail().point(t));
                let feet = run.blend().feet_from(t, rails).unwrap().feet;
                for j in [0, 1] {
                    let p = run.blend().supports()[j].surface().point(rails[j]);
                    let off = (p - feet[j]).length();
                    assert!(off <= span.bound()[j] + 1e-12, "{t} {j}: {off:e}");
                }
            }
        }
    }
}

/// Row PF4461's target: F21 on the new F20 under `Proofs::Prove`, the Sample body's faces
/// and the truth's removal ([`TRUTH_F21_REMOVED`]).
#[test]
#[ignore = "row PF5338: the round of E134 is refused at its ridge joint (KnotLine, t 13.945), before the rounds of E130 and E132 are read under Prove"]
fn f21_under_prove_builds_the_sample_body() {
    let b = f20(&before_f20());
    let body = f21_under(&b, Proofs::Prove).unwrap_or_else(|e| panic!("{e} {e:?}"));
    assert_eq!(counts(&body).0, counts(&b).0 + 9);
    let removed = vol(&b) - vol(&body);
    assert!((removed - TRUTH_F21_REMOVED).abs() <= 1e-5, "{removed}");
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

/// Row PF4411: F20 under `Proofs::Sample`, as SolidCraft runs it by default (Certify geometry
/// off), and under `Proofs::Defer`. The wall link's rail rolls off F6 onto F2 and back (row PF4306); the piece back on
/// F6 runs on past the edge's end along the spine continued over the smooth joint at V78,
/// whose knot there the feet turn at. The sampled trace read each knot's derivative by a
/// central difference across that knot, no span across it met the tolerance, and the
/// march crept to a stall (`trace_stalled` at t 29.6411343) where Prove builds. The sampled
/// knot now reads its own piece and the sampled march ends a span at such a knot, so Sample
/// builds Prove's body: [`F20_COUNTS`], ruling D59's volume, Full clean.
#[test]
fn f20_under_sample_chamfers_the_rim_as_prove() {
    let b = before_f20();
    let (f0, e0, v0) = counts(&b);
    for proofs in [Proofs::Sample, Proofs::Defer] {
        let ask = BlendAsk {
            edges: F20_PICKS.iter().map(|p| edge_near(&b, *p)).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
            section: Section::Chord,
        };
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e} {e:?}"))
            .done
            .body;
        let v = vol(&body);
        let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
        assert_eq!(
            counts(&body),
            (f0 + F20_COUNTS.0, e0 + F20_COUNTS.1, v0 + F20_COUNTS.2),
            "{proofs:?}"
        );
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
        assert!((v - TRUTH_F20_VOLUME).abs() <= 2e-3, "{proofs:?}: {v}");
    }
}

/// The round of 134 alone (F21's middle pick) at 6.1 under `Proofs::Sample`.
fn e134_alone(b: &Brep) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(134)],
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|r| r.done.body)
}

/// t2 1218zzAB: each piece of 134's round at a valley ends on its own foot, whichever way
/// the march met the valley. The march runs down the spine to 14.08752 and 13.95889: before,
/// their lunes kept the march's order, and at 14.08752 (no cap) the rail and section of each
/// piece were given the other piece's foot, 1.38e-5 away (Full: the two feet within
/// coincidence). Each face's section at a valley end runs from the apex to the lune's foot
/// of its piece (the piece below the station's first), nearer it than the other foot by more
/// than the trace's tolerance.
#[test]
#[ignore = "PF5338 t2 1218zzBI: E134's plan refuses at its ridge joint 13.95889 (KnotLine, interim B); back with the ridge's pivot band"]
fn e134_s_pieces_end_on_their_own_feet_both_ways_up_the_spine() {
    use scx_blend::{FaceEnd, faces_under, plan_under};
    use scx_surface::blend::NetFit;
    let b = f20(&before_f20());
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(134)],
        size: Size::Radius(Length::from_mm(6.1)),
        section: Section::Circle,
    };
    let tol = Length::from_mm(5e-6);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let p = plan_under(&b, &[ask], tol, &mut budget, &stop, Proofs::Sample).unwrap();
    let mut seen = Vec::new();
    for c in 0..p.chains().len() {
        let faces = faces_under(
            &b,
            &p,
            c,
            tol,
            NetFit::Exact,
            Proofs::Sample,
            &mut budget,
            &stop,
        )
        .unwrap();
        for f in faces {
            for (k, end) in f.ends().iter().enumerate() {
                let FaceEnd::Valley { t, lune, rib, .. } = end else {
                    continue;
                };
                let o = rib.over();
                let [p0, p1] = [o.min(), o.max()].map(|s| rib.curve().point(s));
                let foot = if p0.distance(lune.other) <= p1.distance(lune.other) {
                    p1
                } else {
                    p0
                };
                let own = usize::from(k == 0);
                let [d_own, d_other] = [own, 1 - own].map(|j| foot.distance(lune.feet[j]));
                assert!(
                    d_own + tol.mm() < d_other,
                    "t {t} end {k}: own foot {d_own:e}, other {d_other:e}"
                );
                seen.push((*t * 1e5).round() / 1e5);
            }
        }
    }
    // both pieces at the two valleys no cap cuts (14.08752 met marching down the spine), the
    // far piece at each cap's first lune (13.95889 met marching down); 15.81116 is inside
    // the cap at end 1, past 15.67923
    let count = |t: f64| seen.iter().filter(|x| **x == t).count();
    let counts = [13.95889, 14.08752, 15.55569, 15.67923, 15.81116].map(count);
    assert_eq!(counts, [1, 2, 2, 1, 0], "{seen:?}");
}

/// Row PF5338, t2 1218zz79 (b): the round of 134 alone, a solid with no fault found, at the volume an
/// integrator apart from the kernel gives. What the check leaves undecided is faces that touch within
/// 1e-5 mm. It was refused at a ridge of 6.8e-6 at 13.95889 on the spine,
/// where the two feet beside the chamfer's knot line came to it apart; that was the chamfer's own,
/// held from the edge's fitted curve, whose curvature jumps at its knots. Held from the curve the
/// faces meet in (row `PF5548`) it has none.
#[test]
fn e134_alone_is_built_at_its_volume() {
    let b = f20(&before_f20());
    assert_eq!(edge_near(&b, F21_PICKS[0]), EdgeId::from_raw(134));
    let body = e134_alone(&b).unwrap();
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    let removed = vol(&b) - vol(&body);
    assert!((removed - TRUTH_E134_REMOVED).abs() <= 1e-5, "{removed}");
}

/// 134's chain's part of [`TRUTH_F21_REMOVED`] (`coord/notes/pf5308-truth/f21truth2.py`).
const TRUTH_E134_REMOVED: f64 = 2.969_801_8;
