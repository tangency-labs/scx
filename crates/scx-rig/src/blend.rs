// Written for solidcorex. Apache-2.0.
//! The rig's blend calls as scx blend asks.
//!
//! - `blend_dropping` (edges, kind, sizes, turn): one [`BlendAsk`] per size, the edges of
//!   each size together, with the turn named ([`TurnChoice`]);
//! - `blend_setback` and `blend_setback_open` (edges, kind, sizes, corners, setbacks): the
//!   same asks, with a [`SetBack`] on each picked edge at each picked corner it ends at;
//!   `blend_setback_open` leaves the set-back corners open (`scx_blend::blend_open`);
//! - `chamfer_sides` (edges, distance, first, second): one chamfer per edge, of two distances
//!   or a distance and an angle, its first distance along the face `first` points into
//!   ([`edge_faces_along`]);
//! - `fillet_variable` (edge, degree, knots, radii, start): one rolling-ball round whose radius
//!   is the B-spline law of `radii` from the end nearest `start` ([`EdgeLaw::bspline`]);
//! - `fillet_two_distances` (edges, distances, flip): the conic tangent to both faces between
//!   two setbacks, the first along the face facing up most, swapped by `flip`, with the mitre
//!   turn ([`two_distance_conic`], row `PF1391`).
//!
//! The kinds: `round` and `chord` a circular section (`chord` sized by its chord width),
//! `chamfer` a flat one, `curvature` a G2 section of equal area. Each runs through
//! `scx_blend::blend_with` (`blend_open` for `blend_setback_open`) ([`crate::ops::run`]).

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, MixedChamfers, RimCorner, SetBack, Size, SizeError,
    SurfaceExtension, TurnChoice, edge_faces_along, two_distance_conic,
};
use scx_brep::EdgeId;
use scx_brep::VertexId;
use scx_brep::op::Cx;
use scx_import_sc::Value as Json;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

use crate::json::{get, num, nums};

use crate::profile::point;
use crate::{Land, Operand, input, landed, pick};

/// The ops [`asks`] maps.
pub const OPS: [&str; 6] = [
    "blend_dropping",
    "blend_setback",
    "blend_setback_open",
    "chamfer_sides",
    "fillet_variable",
    "fillet_two_distances",
];

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The lengths of the array `v`, a `null` read as not a number: the capture writes a size that
/// was not finite as `null` (JSON has no NaN), a length the blend refuses, not bad replay data.
fn lengths(v: &Json) -> Option<Vec<f64>> {
    match v {
        Json::Array(a) => a
            .iter()
            .map(|x| match x {
                Json::Null => Some(f64::NAN),
                x => num(x),
            })
            .collect(),
        _ => None,
    }
}

/// The first of `xs` that is not finite and above zero, refused as scx refuses such a size
/// ([`SizeError::NotPositive`]), before a repeated pick drops one: the pin's `blend` checks
/// every value given (`Error::Argument`), so a bad duplicate does not disappear (row PF1674).
fn all_positive(xs: &[f64]) -> Result<(), Land> {
    match xs.iter().find(|x| !(x.is_finite() && **x > 0.0)) {
        Some(&x) => Err(Land::Refused(
            SizeError::NotPositive { size: mm(x) }.name().to_owned(),
        )),
        None => Ok(()),
    }
}

/// A pick's input landing with the op's name before it.
fn named(op: &str) -> impl Fn(Land) -> Land + '_ {
    move |l| match l {
        Land::Input(w) => input(op, &w),
        l => l,
    }
}

/// The asks and options of the blend call `op` with `p` on `o`, or how the call does not map.
///
/// A filling and a cutting chamfer that meet are asked for the flat face
/// ([`MixedChamfers::Flat`], row `PF7424`), the corner solidcore makes: scx's own default is
/// the corner its saved designs hold. So is a ball that rolls on along the seam of a rim's rounds
/// ([`RimCorner::Ball`], row `PF13349`).
///
/// # Errors
///
/// [`Land::Input`] for a call not well formed (a missing parameter, a pick of nothing);
/// [`Land::Unsupported`] for a knotted variable law scx does not take; [`Land::Refused`] for
/// a law it refuses or sizes neither one nor one per edge; [`Land::Failed`] when the face a chamfer's first distance runs along
/// cannot be read.
pub fn asks(
    op: &str,
    p: &Json,
    o: Operand<'_>,
    cx: &Cx<'_>,
) -> Result<(Vec<BlendAsk>, BlendOptions), Land> {
    let (asks, options) = read_asks(op, p, o, cx)?;
    Ok((
        asks,
        BlendOptions {
            mixed_chamfers: MixedChamfers::Flat,
            rim_corner: RimCorner::Ball,
            ..options
        },
    ))
}

/// [`asks`], with every option the call does not name at its default.
fn read_asks(
    op: &str,
    p: &Json,
    o: Operand<'_>,
    cx: &Cx<'_>,
) -> Result<(Vec<BlendAsk>, BlendOptions), Land> {
    let input = |w: &str| input(op, w);
    let sel = if op == "fillet_variable" {
        get(p, "edge")
    } else {
        get(p, "edges")
    };
    // each pick's run of edges (one edge, or the pieces scx parts it into), and the pick
    // each edge came from, which names its size
    let runs = pick::edge_runs(sel, o, cx).map_err(named(op))?;
    let pick_of: Vec<usize> = runs
        .iter()
        .enumerate()
        .flat_map(|(k, r)| r.iter().map(move |_| k))
        .collect();
    let edges: Vec<EdgeId> = runs.iter().flatten().copied().collect();
    let section = |kind: &str| match kind {
        "round" | "chord" => Ok(Section::Circle),
        "chamfer" => Ok(Section::Chord),
        "curvature" => Ok(Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        }),
        k => Err(input(&format!("kind {k}"))),
    };
    let size = |kind: &str, x: f64| match kind {
        "chord" => Size::ChordWidth(mm(x)),
        "chamfer" => Size::Chamfer(Chamfer::Equal(mm(x))),
        _ => Size::Radius(mm(x)),
    };
    // edges grouped by size, first appearance first; a repeated edge keeps its first size
    let grouped = |kind: &str, sizes: &[f64]| -> Result<Vec<BlendAsk>, Land> {
        let sec = section(kind)?;
        let one = sizes.len() == 1;
        // sizes neither one nor one per pick: the pin's `blend` refuses the call
        // (`Error::Argument`, its test `arguments_are_checked_before_the_kernel`), a refusal,
        // not bad replay data (row PF1674)
        if !(one || sizes.len() == runs.len()) {
            return Err(Land::Refused(format!("{op}_sizes_not_one_per_edge")));
        }
        all_positive(sizes)?;
        let mut seen = Vec::new();
        let mut out: Vec<(f64, Vec<EdgeId>)> = Vec::new();
        for (e, &k) in edges.iter().zip(&pick_of) {
            if seen.contains(e) {
                continue;
            }
            seen.push(*e);
            let x = *sizes
                .get(if one { 0 } else { k })
                .ok_or_else(|| input("sizes"))?;
            match out.iter_mut().find(|g| g.0 == x) {
                Some(g) => g.1.push(*e),
                None => out.push((x, vec![*e])),
            }
        }
        // no edge picked: the call asks one size of nothing, which scx refuses as an ask with
        // no edge ([`scx_blend::PlanError::NoEdges`]), as the pin refuses it (PF1372), not as
        // no ask at all
        if edges.is_empty()
            && let Some(&x) = sizes.first()
        {
            out.push((x, Vec::new()));
        }
        Ok(out
            .into_iter()
            .map(|(x, edges)| BlendAsk {
                edges,
                size: size(kind, x),
                section: sec,
            })
            .collect())
    };
    let kind = get(p, "kind").as_str().unwrap_or("");
    match op {
        "blend_dropping" => {
            let turn = match get(p, "turn").as_str() {
                // unnamed: scx's default, the rolling ball's turn where it passes (row PF505)
                None => TurnChoice::default(),
                Some("mitre") => TurnChoice::Mitre,
                Some("swept") => TurnChoice::Swept,
                Some("auto") => TurnChoice::Auto,
                // the pin's Turn::MitreFirst (#27140, row PF2086)
                Some("mitre-first" | "mitre_first") => TurnChoice::MitreFirst,
                Some(t) => return Err(input(&format!("turn {t}"))),
            };
            let sizes = lengths(get(p, "sizes")).ok_or_else(|| input("sizes"))?;
            Ok((grouped(kind, &sizes)?, BlendOptions { turn, ..the_pins() }))
        }
        "blend_setback" | "blend_setback_open" => {
            let sizes = lengths(get(p, "sizes")).ok_or_else(|| input("sizes"))?;
            let distances = lengths(get(p, "setbacks")).ok_or_else(|| input("setbacks"))?;
            let corners = pick::vertices(get(p, "corners"), o).map_err(named(op))?;
            if corners.len() != distances.len() {
                return Err(input("setbacks"));
            }
            all_positive(&distances)?;
            let mut setbacks = Vec::new();
            for (&v, d) in corners.iter().zip(&distances) {
                for e in &edges {
                    let at = o.body.edge(*e).is_some_and(|x| x.ends().contains(&v));
                    if at
                        && !setbacks
                            .iter()
                            .any(|s: &SetBack| s.edge == *e && s.vertex == Some(v))
                    {
                        setbacks.push(SetBack {
                            edge: *e,
                            vertex: Some(v),
                            distance: mm(*d),
                        });
                    }
                }
            }
            Ok((
                grouped(kind, &sizes)?,
                BlendOptions {
                    setbacks,
                    ..the_pins()
                },
            ))
        }
        "chamfer_sides" => {
            let d = num(get(p, "distance")).ok_or_else(|| input("distance"))?;
            let dir = point(get(p, "first")).ok_or_else(|| input("first"))?;
            let mut out = Vec::new();
            for e in &edges {
                let pair = edge_faces_along(
                    o.body,
                    *e,
                    Vec3::new(dir.x, dir.y, dir.z),
                    &mut cx.budget(),
                    cx.stop,
                )
                .map_err(|w| Land::Failed(format!("edge_faces_along: {}", w.name())))?;
                let along = if pair[0].1 >= pair[1].1 {
                    pair[0].0
                } else {
                    pair[1].0
                };
                let second = get(p, "second");
                let chamfer = match (num(get(second, "distance")), num(get(second, "angle"))) {
                    (Some(s), None) => Chamfer::Distances {
                        first: mm(d),
                        second: mm(s),
                        along,
                    },
                    (None, Some(a)) => Chamfer::DistanceAngle {
                        distance: mm(d),
                        angle: a,
                        along,
                    },
                    _ => return Err(input("second")),
                };
                out.push(BlendAsk {
                    edges: vec![*e],
                    size: Size::Chamfer(chamfer),
                    section: Section::Chord,
                });
            }
            Ok((out, the_pins()))
        }
        "fillet_variable" => {
            let [e] = edges.as_slice() else {
                return Err(input("one edge"));
            };
            let degree = get(p, "degree")
                .as_u64()
                .and_then(|d| usize::try_from(d).ok())
                .ok_or_else(|| input("degree"))?;
            let knots = nums(get(p, "knots")).ok_or_else(|| input("knots"))?;
            let radii = nums(get(p, "radii")).ok_or_else(|| input("radii"))?;
            let s = point(get(p, "start")).ok_or_else(|| input("start"))?;
            let ends = o.body.edge(*e).ok_or_else(|| input("edge"))?.ends();
            let dist = |v: VertexId| {
                o.body
                    .vertex(v)
                    .map_or(f64::INFINITY, |x| (x.point() - s).length())
            };
            let from = if dist(ends[0]) <= dist(ends[1]) {
                ends[0]
            } else {
                ends[1]
            };
            // The pin's variable round is the envelope of the balls: the case's method names
            // the characteristic circle (research 80 "BL56 as built").
            let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
            // a knotted law is a B-spline of several pieces (row PT200)
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::RollingBall,
                degree,
                &knots,
                &values,
                from,
            )
            .map_err(|w| match w {
                // the pin's data check (`law_ok`): knots and the count of radii
                SizeError::LawKnots { .. } | SizeError::LawValues { .. } => {
                    Land::Unsupported(format!("law: {w}"))
                }
                w => Land::Refused(format!("law: {w}")),
            })?;
            Ok((
                vec![BlendAsk {
                    edges: vec![*e],
                    size: Size::law(law),
                    section: Section::Circle,
                }],
                the_pins(),
            ))
        }
        "fillet_two_distances" => {
            let d = nums(get(p, "distances")).ok_or_else(|| input("distances"))?;
            let &[a, b] = d.as_slice() else {
                return Err(input("distances"));
            };
            let flip = get(p, "flip").as_bool().ok_or_else(|| input("flip"))?;
            // no edge picked: one ask of nothing, which scx refuses as an ask with no edge
            // ([`scx_blend::PlanError::NoEdges`]), as the pin refuses it
            if edges.is_empty() {
                let none = BlendAsk {
                    edges: Vec::new(),
                    size: Size::Radius(mm(a)),
                    section: Section::Circle,
                };
                return Ok((vec![none], the_pins()));
            }
            let asks = two_distance_conic(
                o.body,
                &edges,
                [mm(a), mm(b)],
                flip,
                &mut cx.budget(),
                cx.stop,
            )
            .map_err(|w| landed(w.kind(), w.name()))?;
            Ok((
                asks,
                BlendOptions {
                    turn: TurnChoice::Mitre,
                    ..the_pins()
                },
            ))
        }
        op => Err(input(&format!("op {op}"))),
    }
}

/// The options of a recorded solidcore blend: the crate's defaults, a round's end on the end
/// face carried on, solidcore's only end (row `PF6136`).
fn the_pins() -> BlendOptions {
    BlendOptions {
        surface_extension: SurfaceExtension::Follow,
        ..BlendOptions::default()
    }
}
