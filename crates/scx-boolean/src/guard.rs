// Written for solidcorex. Apache-2.0.
//! The two guards that keep a Boolean from returning a wrong body as a success (CO8, 74 §77).
//!
//! - **A solid lost below the resolution** ([`thin_at_contacts`]). Where two faces meet
//!   tangentially within coincidence (a touch point, or a tangent section), stage 4 reads them
//!   as touching. Their exact surfaces may still cross there: two balls overlapping by 1e-6
//!   under a 1e-5 resolution have a lens between them that is in both. When the selection
//!   makes that sliver solid and both cells beside it void (an intersection's lens), and no
//!   kept face bounds a solid of its kind, the sliver, where proved thinner than the
//!   resolution, is gone (Brett, 12-12, `PF3173`): the result is built without it and records
//!   it, named by a warning with its area times the zone ([`Thin::lost`]). One not proved
//!   under the resolution stays refused [`BooleanRefusal::ThinnerThanResolution`] (ruling
//!   (e)). A sliver that joins solid on one side (a union's
//!   neck, a subtraction's dimple) is within the resolution of the result and passes; so does
//!   a void sliver (a gap closed within the resolution). At a tangent section the sliver is
//!   refused where its solid is kept elsewhere (ruling (b), Brett 12-12: to be built valid
//!   with a warning, PF3319): a wall between two voids, thinner than the resolution along the line, is closed there into an edge of four fins, a body
//!   touching itself where the exact one is a manifold wall (a tube bored a micron from its
//!   wall, brep-bench `tangent/bore-a-micron-from-the-wall`, research 88 `PF506`). One as thick
//!   as the resolution, within the reach stage 4 read its two surfaces as one place at, is
//!   closed so too (`PF8251`). Surfaces
//!   tangent within rounding (a wall of nothing) build the four-fin edge as D5 has it. Faces stage 4 found coincident over a
//!   patch are asked the same at points of the patch (`MR1q`, 74 §106): a cube less a copy of
//!   itself raised by less than the resolution would otherwise lose the slab between them, and
//!   a cube in common with the half-space above a plane a millionth steep through its top's
//!   middle the wedge between them (research 88 `BB1`): gone, as above, where the pair's film
//!   is proved under the resolution. Where one of them is a net read as the
//!   plane or cylinder it is ([`crate::reading`]), a film no thicker than the net is proved
//!   within of that is the net's own error, not a solid, and passes (`PF907b`). A convex
//!   edge stage 4 reads as lying on a face it stands off by less than the resolution, with
//!   such a wall between, is refused the same way (`PF2740`, [`pinched_corner`]), or pinched
//!   with a warning where proved under the resolution all along it (PF3319; a straight edge
//!   on a NURBS face by [`net_line_depth`], PF3434).
//!   A wall the build drops between a coincident pair must not split the result, read on the
//!   built body (`PF2784`, [`sheets`], [`sheets_held`]); a lump removed or a void closed is
//!   gone (Brett 12-12, `PF3173`).
//! - **A body enclosing no volume** ([`encloses_volume`]). Every solid region of a built
//!   result must enclose a certified volume above the resolution's cube; a region whose
//!   enclosure cannot leave zero, or stays below it, is
//!   [`BooleanDefect::NoVolume`]. An empty result (no faces) is a correct answer and passes.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, PointClass};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, UvSide};
use scx_curve::CurveError;
use scx_mass::{MassDefect, MassError, MassUnsupported, Sign};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::{EPS_REL, PARALLEL_ANGLE_RAD};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_ssi::general::SharedRegion;
use scx_surface::{Surface, SurfaceKind, revolution_twin, turning};

use crate::cells::{Labels, Membership, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, NurbsSite};
use crate::faceface::{Coincidence, FaceFace, Lying, Section};
use crate::film::{NetFilms, NetRead};
use crate::geom::{Operands, Side, face_foot, nurbs_at, surface_foot};
use scx_ssi::analytic::{BallAtPlane, Contact, ball_at_plane, near_touch};

/// Units in the last place of a foot's coordinates that the offset between two feet may
/// carry: each foot is a closed form of a few roundings at the coordinates' magnitude, and
/// the offset is their difference read along a normal.
const COORD_ROUNDINGS: f64 = 16.0;

/// The rounding of a unit normal's direction, in radians, generously.
const NORMAL_ROUNDING: f64 = 1e-9;

/// Refuses a selection that would drop a solid sliver thinner than the resolution at a
/// tangent contact of stage 4 (a touch point, or a tangent section's middle), where the exact
/// surfaces cross, or between two faces it found coincident over a patch (at the vertex
/// centroid of the patch's first piece and, unless both faces lie on one surface, halfway from
/// it to each of the piece's corners, on `a`'s surface), where the exact surfaces stand apart.
///
/// Along `a`'s face normal at the contact, `a`'s surface is at 0 and `b`'s at `s` (each
/// surface's foot of the contact point). Where `|s|` is above rounding the cells below, between
/// and above the two surfaces are read off the faces' sides; a solid cell between two void
/// ones, of a kind no kept face bounds (`kept` says whether one does), is a solid the result
/// loses, gone where proved under the resolution ([`Thin::lost`], `PF3173`); at a tangent
/// section or a lying edge, of a kind kept elsewhere, a wall the result pinches to an edge
/// (`PF506`), refused. A component of the same kind kept elsewhere hides a lost one (two separate
/// overlaps, one thin at a touch): not caught.
///
/// A straight contact (a tangent line, a lying straight edge) is asked at its two ends as
/// well as its middle, and its wall decided over the three ([`Along`], PF3385): a wall
/// standing under the face only toward one end, the contact over it at its middle (a rod
/// tilted a hair across a block's top), is pinched and named as one under it all along is.
///
/// Its work is two foot points per tangent contact (three times on a straight one, where the
/// cells could make a wall), and per asked point of a coincident pair
/// (one more than the piece has corners, or the centroid alone on one surface), where the
/// operation could lose a solid there (an intersection's, or a subtraction's across a
/// coincident pair) or, at a tangent section, pinch a wall between two voids (a subtraction
/// whose tangent faces both bound the wall); none elsewhere.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] for a pinched wall, or a lost solid not proved
/// thinner than the resolution; the feet's errors.
pub(crate) fn thin_at_contacts(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    strip_edges: &BTreeSet<usize>,
    nets: &NetFilms,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Thin, BooleanError> {
    // perf: a straight contact's two ends are asked as its middle is (PF3385): two more
    // cell readings, and where they could be a wall two more foot pairs (rod tilted across a
    // block's top: 2.108M to 2.214M instructions, +5.0%, 88 PF3385).
    // Each asked place carries how much more than where asked the wall there may be thick
    // along its contact (PF3319): a lying piece's [`line_spread`]; a tangent section's is read
    // per pair below (`spread`); a point has none to read.
    let touches = ff
        .touches
        .iter()
        .map(|t| (t.faces, t.at, Asked::Point, f64::INFINITY, None));
    // A straight contact (a tangent section that is a line, or a lying edge) is asked at its
    // ends too (PF3385): its wall can stand on one side of it at an end and on the other at
    // its middle (a rod tilted a hair across a block's top), so a reading at the middle alone
    // can miss it. The readings of one contact are taken together ([`Along`]).
    let tangents = ff
        .sections
        .iter()
        .enumerate()
        .filter(|(_, s)| s.contact == Contact::Tangent)
        .flat_map(|(i, s)| {
            let ts = if s.curve.as_line().is_some() {
                vec![(0, s.t.min()), (1, s.t.mid()), (2, s.t.max())]
            } else {
                vec![(1, s.t.mid())]
            };
            ts.into_iter().map(move |(part, t)| {
                (
                    s.faces,
                    s.curve.point(t),
                    Asked::Section,
                    f64::INFINITY,
                    Some(((0, i, s.faces[0]), part)),
                )
            })
        });
    // An edge lying on a face of the other side (a cylinder's seam on the ruling where a
    // bore touches the wall) is a tangent line where a face beside it is tangent to that
    // face there, which `lost_sliver` reads off their normals. An edge running along a
    // boundary edge of a face that stage 4 found coincident over a patch with the face beside
    // the edge is that patch's outline, not a tangent line inside it: the pair is asked as a
    // coincident pair below (`PF1647`, one reading of the pair). An edge inside the face (a
    // pin's seam a hair off its hole's) is still asked as a tangent line.
    let paired: BTreeSet<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    let near = near_faces(ff);
    let zone = ops.a.resolution().zone().mm();
    let pieces = ff.lying.iter().enumerate().flat_map(|(li, l)| {
        let edge = ops.of(l.side).edge(l.edge);
        let line = edge.and_then(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => {
                let t = l.t.mid();
                Some((
                    curve.point(t),
                    curve.tangent_dir(t, Approach::Above)?.as_vec(),
                    curve,
                ))
            }
            EdgeShape::Collapsed => None,
        });
        // Each face beside the edge with its use's sense; a face using it twice (a seam) lies
        // on both sides of it and has none.
        let mut beside: BTreeMap<FaceId, Option<Sense>> = BTreeMap::new();
        for f in edge.iter().flat_map(|e| e.fins()) {
            beside
                .entry(f.face)
                .and_modify(|s| *s = None)
                .or_insert(Some(f.sense));
        }
        // Where the edge runs along a boundary edge of the face, that face's one use of it
        // (none for a seam of the face).
        let along = l.along.and_then(|e| {
            let edge = ops.of(l.side.other()).edge(e)?;
            let mut uses = edge.fins().filter(|f| f.face == l.face);
            match (uses.next(), uses.next()) {
                (Some(f), None) => Some((e, f.sense)),
                _ => None,
            }
        });
        // Where the edge lies inside the face and the face beside it is that face's
        // coincident partner, the cell between the pair ends at the edge and opens, past it,
        // into the cell the edge's other face bounds against the face (no face crosses
        // between them): one cell with it. That cell holds material past the resolution
        // unless the other face lies within coincidence of a face of the other side too
        // (blocks a hair apart, whose cells are all slabs), so then nothing is lost at the
        // edge and the pair is asked as a coincident pair alone (`PF1647`).
        let open = |own: FaceId| {
            let mut others = beside.iter().filter(|(f, _)| **f != own);
            match (others.next(), others.next()) {
                (Some((&h, Some(_))), None) => !near.contains(&(l.side, h)),
                _ => false,
            }
        };
        let opens: BTreeSet<FaceId> = beside
            .keys()
            .copied()
            .filter(|&own| l.along.is_none() && open(own))
            .collect();
        let paired = &paired;
        beside.into_iter().filter_map(move |(own, own_sense)| {
            let (at, tangent, curve) = line?;
            let faces = match l.side {
                Side::A => [own, l.face],
                Side::B => [l.face, own],
            };
            let beside = along.zip(own_sense).map(|((edge, sense), own)| Beside {
                side: l.side,
                own,
                edge,
                other: sense,
            });
            let inside_pair = paired.contains(&faces);
            // A pair opened at a pinch (PF2887): an edge lying within the zone of the
            // plane bounds the mouth, read as one place with it, no contact.
            if ff.opened.contains(&faces) {
                return None;
            }
            let asked = match along {
                None => !(inside_pair && opens.contains(&own)),
                Some(_) => !inside_pair,
            };
            asked.then_some((faces, at, tangent, beside, curve, l, li, own))
        })
    });
    let mut nets_read = Extrusions::default();
    let mut lying = Vec::new();
    for (faces, at, tangent, beside, curve, l, li, own) in pieces {
        stop.check()?;
        let on = [(l.side, own), (l.side.other(), l.face)];
        let of = on.map(|(side, f)| ops.of(side).face(f).map(scx_brep::Face::surface));
        let mut leans = || line_spread_on(ops, curve, l.t, at, on, &mut nets_read, budget, stop);
        // perf: the piece's two ends and two leans, per lying piece asked (PF3319).
        // A ball's circle lying along a ring torus's meridian (PF4414: the ball's seam
        // or meridian along the tube's wall it is inscribed in) by the two surfaces'
        // moves off the circle's axis, as its tangent section is ([`circle_spread`]).
        let more = match of {
            [
                Some(o @ (Surface::Sphere(_) | Surface::Torus(_))),
                Some(f @ (Surface::Sphere(_) | Surface::Torus(_))),
            ] if core::mem::discriminant(o) != core::mem::discriminant(f) => match curve {
                scx_curve::Curve::Circle(c) => circle_spread(c, &[o, f]),
                _ => leans()?,
            },
            // PF6507: a ring torus's seam round its equator, on a wall about its axis (a
            // ring in a bore of its own radius); a bound past the zone proves nothing.
            [Some(o), Some(f)] if crate::removed::ringed(o, f) => match curve {
                scx_curve::Curve::Circle(c) => {
                    let spread = circle_spread(c, &[o, f]);
                    if spread < zone { spread } else { f64::INFINITY }
                }
                _ => leans()?,
            },
            // PF12791: a rod's or a cone's rim on a ball about its axis, a hair short of the wall:
            // the lip between them is as thick all round. Where the two cross beside the rim, what is
            // left between the crossing and the rim is all such a lip, and is not told here.
            [Some(o), Some(f)]
                if crate::ball_wall::pair(o, f)
                    && !ff.sections.iter().any(|s| s.faces == faces) =>
            {
                match curve {
                    scx_curve::Curve::Circle(c) => {
                        let spread = circle_spread(c, &[o, f]);
                        if spread < zone { spread } else { f64::INFINITY }
                    }
                    _ => leans()?,
                }
            }
            _ => leans()?,
        };
        // The piece's ends too where its wall is bounded along it (a straight piece).
        let mut parts = vec![(1, at)];
        if more.is_finite() {
            parts.push((0, curve.point(l.t.min())));
            parts.push((2, curve.point(l.t.max())));
        }
        lying.extend(parts.into_iter().map(|(part, p)| {
            (
                faces,
                p,
                Asked::Lying(tangent, beside),
                more,
                Some(((1, li, own), part)),
            )
        }));
    }
    // A coincident pair is asked at its first polygon's centroid and halfway from it to each
    // of the corners: two planes within coincidence that cross under the piece
    // (a wedge a millionth steep, research 88 `BB1`) stand apart nowhere near a centroid on
    // their crossing line, and furthest apart at the piece's corners. Two faces on one
    // surface stand apart nowhere: the centroid alone is asked (a part less itself). A region
    // that has no outline of its own is asked at the points beside it that are known.
    let coincident = ff.coincident.iter().flat_map(|c| {
        let surface = ops.a.face(c.faces[0]).map(scx_brep::Face::surface);
        let same =
            surface.is_some_and(|s| ops.b.face(c.faces[1]).is_some_and(|f| f.surface() == s));
        coincident_at(c, same).into_iter().filter_map(move |uv| {
            Some((
                c.faces,
                surface?.point(uv),
                Asked::Point,
                f64::INFINITY,
                None,
            ))
        })
    });
    let films: BTreeMap<[FaceId; 2], f64> =
        ff.coincident.iter().map(|c| (c.faces, c.film)).collect();
    let mut thin = Thin::default();
    // What [`strip_depth`] says of a pair, read once.
    let mut strips: BTreeMap<[FaceId; 2], f64> = BTreeMap::new();
    let solid_kept = kept;
    // PF3319: how much a tangent section's wall may thicken along it past its middle, per
    // pair: two cylinders' surfaces along a line section part by at most the line's length
    // times the sine between their axes more than at its middle (none for parallel axes, the
    // parallel holes); unbounded for any other pair or curve, which stays refused.
    let mut spread: BTreeMap<[FaceId; 2], f64> = BTreeMap::new();
    for sec in ff.sections.iter().filter(|s| s.contact == Contact::Tangent) {
        stop.check()?;
        let axes = ops.a.face(sec.faces[0]).zip(ops.b.face(sec.faces[1]));
        let more = match (&sec.curve, axes.map(|(a, b)| (a.surface(), b.surface()))) {
            (scx_curve::Curve::Line(_), Some((Surface::Cylinder(ca), Surface::Cylinder(cb)))) => {
                let sine = ca
                    .frame()
                    .z()
                    .as_vec()
                    .cross(cb.frame().z().as_vec())
                    .length();
                let length = sec
                    .curve
                    .point(sec.t.min())
                    .distance(sec.curve.point(sec.t.max()));
                length * (sine + NORMAL_ROUNDING)
            }
            // PF3112: a circle about the axis of two revolutions (a ball inside a cone
            // within the resolution of its wall) by their moves off that axis
            // ([`circle_spread`]).
            (scx_curve::Curve::Circle(c), Some((sa, sb))) => circle_spread(c, &[sa, sb]),
            // PF7888: the helix a screw wall and a cylinder on its axis touch along
            // ([`helix_spread`]).
            (_, Some((Surface::Procedural(w), Surface::Cylinder(c)))) => helix_spread(sec, 0, w, c),
            (_, Some((Surface::Cylinder(c), Surface::Procedural(w)))) => helix_spread(sec, 1, w, c),
            // PF3347: any other straight section (a cylinder beside a cone along its
            // generator) by its surfaces' leans along it.
            (_, Some(_)) => {
                let on = [(Side::A, sec.faces[0]), (Side::B, sec.faces[1])];
                let at = sec.curve.point(sec.t.mid());
                line_spread_on(ops, &sec.curve, sec.t, at, on, &mut nets_read, budget, stop)?
            }
            _ => f64::INFINITY,
        };
        let e = spread.entry(sec.faces).or_insert(0.0);
        *e = e.max(more);
    }
    let mut along: BTreeMap<(u8, usize, FaceId), Along> = BTreeMap::new();
    for (faces, at, asked, more, part) in touches.chain(tangents).chain(lying).chain(coincident) {
        stop.check()?;
        let film = films.get(&faces).copied().unwrap_or(0.0);
        let kept = |m| matches!(asked, Asked::Point) && solid_kept(m);
        // An edge lying inside the face of the other side it is a coincident pair with
        // (PF2684): what stands between them is the pair's film.
        let pair = matches!(asked, Asked::Lying(_, None)) && paired.contains(&faces);
        // A straight lying piece's wall is decided over its readings by its leans.
        let leans = matches!(asked, Asked::Lying(..)) && part.is_some() && more.is_finite();
        // PF6815: two nets' film where it was proved for the pieces this place is on.
        let net = match (asked, part) {
            (Asked::Lying(_, None), Some(((1, li, _), _))) if pair => nets.at_lying(faces, li),
            (Asked::Point, _) if paired.contains(&faces) => nets.at_point(faces, at),
            _ => None,
        };
        let reading = lost_sliver(
            ops,
            faces,
            at,
            asked,
            pair,
            (film, net),
            leans,
            rule,
            labels,
            &kept,
            budget,
            stop,
        )?;
        // The leans only bound a wall along the piece ([`Along::bound`]): anything else is
        // decided by the piece's middle read as it was before they were read (a wall the
        // leans alone find and cannot bound under the resolution is not refused).
        let strict = match reading {
            Reading::Lost { .. } if leans && part.is_some_and(|(_, p)| p == 1) => lost_sliver(
                ops,
                faces,
                at,
                asked,
                pair,
                (film, net),
                false,
                rule,
                labels,
                &kept,
                budget,
                stop,
            )?,
            _ => reading,
        };
        // How high the wall may stand at this place of a straight contact, where the reading
        // bounds it ([`Along::height`]).
        let whole_pair = pair && paired.contains(&faces);
        if let Some((key, part)) = part.filter(|_| !whole_pair) {
            let height = Along::height(reading, solid_kept);
            let at_part = along.entry(key).or_insert_with(|| Along {
                faces,
                section: matches!(asked, Asked::Section),
                more,
                bend: contact_bend(ops, ff, key),
                depth: [None; 3],
                rounding: [0.0; 3],
                wall: false,
                mid_wall: false,
                at,
            });
            if let Some(slot) = at_part.depth.get_mut(part) {
                *slot = height;
            }
            if let Some((a, b)) = ops.a.face(faces[0]).zip(ops.b.face(faces[1]))
                && let Some(slot) = at_part.rounding.get_mut(part)
            {
                *slot = feet_rounding([a, b], at);
            }
            at_part.wall |= matches!(reading, Reading::Lost { kind, .. } if solid_kept(kind));
            at_part.mid_wall |=
                part == 1 && matches!(strict, Reading::Lost { kind, .. } if solid_kept(kind));
            // The ends were asked only to bound the wall along the contact: what they read
            // is decided by the middle, as before they were asked.
            if part != 1 {
                continue;
            }
            at_part.at = at;
        }
        match strict {
            Reading::Clear | Reading::Within { .. } | Reading::Beyond { .. } => {}
            // PF3173 (Brett 12-12): a solid of a kind no kept face bounds, proved thinner than
            // the resolution, is gone: the result is built without it and records it. At a
            // tangent section or a lying edge whose solid is kept elsewhere it is a wall
            // pinched to an edge of four fins (`PF506`, ruling (b): to be built valid with a
            // warning, PF3319), and one not proved under the resolution may be at or past it
            // (ruling (e)): both stay refused here.
            Reading::Lost { kind, depth, side } => {
                // A coincident pair's solid lies between the faces wherever they overlap, not
                // only where asked: its depth is the pair's proved film bound (none proved:
                // not shown under the resolution, refused), on the solid's own side of two
                // planes' crossing where only that side loses one (`side`, PF3261/PF3262: a
                // cap's band about its crossing with a face).
                // An edge lying inside its coincident partner (`pair`) reads the same film.
                let whole = (matches!(asked, Asked::Point) || pair) && paired.contains(&faces);
                // PF3319 (Brett 12-12, ruling (b): build valid, warn): a wall kept elsewhere,
                // pinched at a tangent section or a lying edge and proved under the resolution
                // all along it, is built as the four-fin edge D5 builds for surfaces tangent
                // within rounding (the pin's answer to the parallel holes a hair apart), named
                // and recorded: decided over all of the contact's readings below. One read as
                // a coincident pair's film is bounded over the whole pair already.
                let walled = !matches!(asked, Asked::Point) && solid_kept(kind);
                if walled && !whole {
                    continue;
                }
                let depth = if let Some(net) = net.filter(|_| whole) {
                    // These pieces' alone: nothing is held for the pair ([`Thin::depths`]).
                    net.bound
                } else if whole {
                    let mut depth = pair_depth(ops, faces, side);
                    let strip = depth >= zone;
                    if strip {
                        let known = strips.get(&faces).copied();
                        let read = match known {
                            Some(d) => d,
                            None => strip_depth(ops, ff, faces, budget, stop)?,
                        };
                        strips.insert(faces, read);
                        depth = depth.min(read);
                    }
                    if side.is_some() || (strip && depth < zone) {
                        thin.deepen(faces, depth);
                    }
                    depth
                } else {
                    depth
                };
                // PF4881: a coincident pair stage 4 read as one place (its faces within the
                // coincidence reach of each other) whose film is proved within that reach is
                // one place here too, though not under the zone: a solid between its faces at
                // most the resolution thick at its thickest is gone with the rest (a cube cut
                // at slope 2e-6 through its top's middle, the wedge 1e-5 thick at its end; the
                // pin returns it empty). Past the reach, and at any other contact at or past the
                // zone, it stays refused (ruling (e)).
                if whole && depth >= zone && depth <= ops.coincidence(None, None) {
                    thin.at_reach(faces, depth);
                } else if depth >= zone {
                    return Err(thinner(faces));
                }
                if walled {
                    thin.pinch(faces, Seat::Other);
                    continue;
                }
                thin.lose(faces);
            }
            Reading::Pinched { .. } => return Err(thinner(faces)),
            Reading::Film { owner, bound } => thin.film(faces, owner, bound),
        }
    }
    // PF12791: a lip or a collar thinner than the resolution, a part of its own.
    let coincidence = ops.coincidence(None, None);
    if let Some(faces) = crate::ball_wall::thin_part_kept(
        ops,
        ff,
        rule.solid,
        labels.tool,
        coincidence,
        budget,
        stop,
    )? {
        return Err(thinner(faces));
    }
    // Before the walls read along a contact: a seam that runs beside a ball's and a post's touch
    // reads the same wall there, bounded along the seam alone, not proved thin.
    if let Some(faces) = film_at_near_touch(ops, ff, rule, labels, budget, stop)? {
        return Err(thinner(faces));
    }
    // PF3319, PF3385: a wall kept elsewhere read at a tangent section or a lying edge, proved
    // under the resolution all along the contact ([`Along::bound`]), is pinched to an edge of
    // four fins; one whose middle reads the wall and not so proved is refused. A wall read
    // only at an end and not so proved is left as before the ends were asked: the middle
    // reads nothing lost there (the corpus's filleted boxes 1e-4 apart build so).
    // PF3546: a lying piece whose middle reads the wall, and whose lean does not prove it thin (a
    // curved piece has none), is bounded all along by its certified distance from the face where it lies at the
    // face's rim, which the pinch builds ([`lying_cap`]); read only there, where it would
    // otherwise be refused.
    for (&key, a) in along.iter().filter(|(_, a)| a.wall) {
        let more = if a.section {
            spread.get(&a.faces).copied().unwrap_or(f64::INFINITY)
        } else {
            a.more
        };
        let seat = match key {
            (0, i, _) => Seat::Section(i),
            (_, i, _) => Seat::Lying(i),
        };
        let bound = a.bound(more);
        // PF8251: a wall as thick as the resolution to rounding, whose nominal readings bound it
        // within the coincidence reach stage 4 holds nominal distances to ([`Along::nominal`]),
        // is pinched with the thinner ones. That bound decides only which rule holds here; the
        // wall is recorded at its proved depth, `bound`.
        if bound < zone {
            thin.pinch(a.faces, seat);
        } else if a.mid_wall && a.nominal(more) <= ops.coincidence(None, None) {
            thin.pinch(a.faces, seat);
            thin.at_reach(a.faces, bound);
        } else if a.mid_wall {
            let piece = match key {
                (1, i, own) if !a.section => ff.lying.get(i).zip(Some(own)),
                _ => None,
            };
            // #4242: a piece so short that its bends cannot carry the wall to the zone is bounded by those.
            let brief = match (piece, a.depth) {
                (Some((l, own)), [_, Some(mid), _]) => {
                    mid + brief_spread(ops, l, own, a.at, budget, stop)?
                }
                _ => f64::INFINITY,
            };
            let cap = match piece {
                _ if brief < zone => brief,
                Some((l, own)) => lying_cap(ops, l, own, zone, rule, labels, budget, stop)?,
                None => f64::INFINITY,
            };
            if cap < zone {
                thin.pinch(a.faces, seat);
            } else {
                return Err(unproved(ops, a.faces, a.at));
            }
        }
    }
    // A lying piece that bounds a strip (`classify::strips`) stands off its face by no wall:
    // the strip's two pieces are one place and both go, so nothing is pinched (`PF2751`).
    for (_, l) in ff
        .lying
        .iter()
        .enumerate()
        .filter(|(i, _)| !strip_edges.contains(i))
    {
        stop.check()?;
        match pinched_corner(ops, ff, l, rule, labels, budget, stop)? {
            None => {}
            Some((faces, Reading::Film { owner, bound })) => thin.film(faces, owner, bound),
            // PF3319 (Brett 12-12, ruling (b)): the wall between the edge and the face, proved
            // under the resolution all along the lying piece, is built pinched to the edge of
            // four fins the build closes it into, named and recorded as at a tangent section.
            // A stem's corner edge on a weld tack's tip 1e-9 past the stem's end face is one
            // (PF3434): the sliver of the tip past that face is gone with its piece of the face.
            Some((faces, Reading::Pinched { depth })) if depth < zone => {
                thin.pinch(faces, Seat::Other);
            }
            Some((faces, _)) => return Err(thinner(faces)),
        }
        // The lump's depth is proved at the edge's ends (a line on a plane): gone only under
        // the resolution, else refused (ruling (e)), as a lost sliver at a contact.
        if let Some((faces, depth)) = dipped_corner(ops, ff, l, rule, labels, budget, stop)? {
            if depth >= zone {
                return Err(thinner(faces));
            }
            thin.lose(faces);
        }
    }
    Ok(thin)
}

/// The pair of a ball's and a post's face that cross a hair beside their touch with a wall thinner
/// than the resolution between them there, solid between two voids (PF10296: a post cut out of a
/// ball, 1e-6 short of its wall). Such a wall counts as absent, and the body opened there is not
/// built yet, so the caller refuses it.
///
/// The wall is thinnest at the touch and nothing marks that place: only a seam that happens to pass
/// it lies on the other face, or is cut beside it. So it is asked at the touch itself, and the answer
/// is one wherever the seams lie. A wall of the resolution or more stays, as does what stands within
/// the feet's rounding, which is a touch.
///
/// A section elsewhere on the two faces does not say that they reach the touch: a wall proved thin
/// there stands only where both do ([`stands`]). Where that is not told, or either boundary is too
/// long to ask ([`TRIM_MOST`]), the pair is refused as not told apart ([`unproved`]).
// perf: a look at two surfaces a section, a unit each 64 of them, and for each pair of a ball and a
// post that cross within the tolerance of touching the pieces of both boundaries, which are enclosed
// on their first read, and two feet. A wall proved thin there takes two feet more, with the place of
// each against its face.
fn film_at_near_touch(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[FaceId; 2]>, BooleanError> {
    let res = ops.a.resolution();
    let mut pairs: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    for some in ff.sections.chunks(POLL) {
        stop.check()?;
        budget.charge(some.len() as u64 / 64)?;
        pairs.extend(
            some.iter()
                .map(|s| s.faces)
                .filter(|&f| nearly_touch(ops, f)),
        );
    }
    for faces in pairs {
        let (Some(a), Some(b)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
            continue;
        };
        let long = boundary_size(a, budget, stop)?.max(boundary_size(b, budget, stop)?);
        let uv_box = |face: scx_brep::Face<'_>, side: Side| {
            face.uv_box().ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::NoUvBox {
                    operand: side.operand(),
                    face: face.id(),
                })
            })
        };
        let (ae, be) = (uv_box(a, Side::A)?, uv_box(b, Side::B)?);
        let acc = Accuracy::new(Length::from_mm(ops.coincidence(a.accuracy(), b.accuracy())))
            .ok_or(BooleanError::Defect(BooleanDefect::Build))?;
        let Some(near) = near_touch(a.surface(), &ae, b.surface(), &be, [acc; 2], res) else {
            continue;
        };
        let reading = lost_sliver(
            ops,
            faces,
            near.touch,
            Asked::Section,
            false,
            (0.0, None),
            false,
            rule,
            labels,
            &|_| false,
            budget,
            stop,
        )?;
        if !matches!(reading, Reading::Lost { depth, .. } if depth < res.zone().mm()) {
            continue;
        }
        if long > TRIM_MOST {
            return Err(unproved(ops, faces, near.touch));
        }
        let mut sides = [None; 2];
        for (slot, (face, side)) in sides.iter_mut().zip([(a, Side::A), (b, Side::B)]) {
            stop.check()?;
            *slot = face_foot(face, side, near.touch, budget, stop)?.side;
        }
        match stands(sides) {
            Some(true) => return Ok(Some(faces)),
            Some(false) => {}
            None => return Err(unproved(ops, faces, near.touch)),
        }
    }
    Ok(None)
}

/// The sections or boundary pieces read between two looks at the stop flag.
const POLL: usize = 1024;

/// The most pieces of one face's boundary a place is asked against in [`film_at_near_touch`].
const TRIM_MOST: u64 = 1 << 20;

/// Whether `faces` are a ball's and a post's whose walls pass each other, from inside the ball,
/// within a few times what the pair is held together by: in plain arithmetic, so that no other
/// pair's boundary is read. [`near_touch`] decides.
fn nearly_touch(ops: Operands<'_>, faces: [FaceId; 2]) -> bool {
    let (Some(a), Some(b)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
        return false;
    };
    let ((Surface::Sphere(ball), Surface::Cylinder(post))
    | (Surface::Cylinder(post), Surface::Sphere(ball))) = (a.surface(), b.surface())
    else {
        return false;
    };
    let (o, axis) = (ball.frame().origin(), post.frame());
    let off = (o - axis.origin()).cross(axis.z().as_vec()).length();
    let gap = off - (ball.radius().mm() - post.radius().mm());
    let reach = ops.coincidence(a.accuracy(), b.accuracy());
    gap.abs() <= 4.0 * reach + feet_rounding([a, b], o)
}

/// The pieces the boundary of `face` is enclosed in on its first read: one a use, and one for each
/// control point of a spline. Each is charged as it is counted.
fn boundary_size(
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<u64, BooleanError> {
    let mut size = 0_u64;
    for (i, u) in face.uses().enumerate() {
        if i % POLL == 0 {
            stop.check()?;
        }
        let points = match u.geom() {
            UseGeom::Pcurve {
                curve: scx_curve::Curve2::Nurbs(c),
                ..
            } => c.points().len(),
            UseGeom::Pcurve {
                curve: scx_curve::Curve2::OnChart(c),
                ..
            } => match c.curve() {
                scx_curve::Curve::Nurbs(c) => c.points().len(),
                _ => 0,
            },
            _ => 0,
        } as u64;
        budget.charge(1 + points)?;
        size = size.saturating_add(1 + points);
    }
    Ok(size)
}

/// Whether both faces reach a place, from where it lies against each: not where it is outside
/// either, whatever is told of the other; `None` where neither says so and one is not told. A place
/// at a face's boundary is reached: the wall runs on from it on the face's side.
fn stands(sides: [Option<UvSide>; 2]) -> Option<bool> {
    if sides.contains(&Some(UvSide::Outside)) {
        return Some(false);
    }
    sides.iter().all(Option::is_some).then_some(true)
}

/// Whether a convex edge lying inside a face of the other side stands off it by more than
/// rounding with a wall between them that the selection makes solid between two voids
/// (`PF2740`): the edge's operand void past the edge, the face's far side void. Stage 4 reads
/// the edge as lying on the face, so the build closes the wall into an edge of four fins, a
/// body touching itself where the exact one is a manifold wall: refused as a wall thinner
/// than the resolution pinched to an edge (`PF506`), as at a tangent section. A pocket's tool
/// whose top is tilted a hair below the plate's top is one: its top and the plate's are no
/// coincident pair (they part by more than the zone at its far side), and the edge at its
/// near side lies within the zone under the plate's top.
///
/// The edge is the closest approach of its operand to the face there where every face beside
/// it turns its outside toward the face or square to it (`u . out >= 0`, `u` from the edge
/// toward the face) and one does past rounding: the cell between holds none of the edge's
/// operand, the cell past the edge all of it (the edge is convex), the face's far side none.
/// An edge on the face within rounding (a wall of nothing, the four-fin edge `BO31b` builds),
/// running along the face's boundary (`PF1647`), beside a face that is the face's coincident
/// partner (that pair is asked as one above), or not proved convex is not asked here.
///
/// Its work is nothing where the selection loses no wall either way the edge could stand off
/// the face; else a foot on the face and on each face beside the edge, and a convexity
/// reading where the edge stands off past rounding.
///
/// The pair (`a`'s face, then `b`'s) with [`Reading::Pinched`] for a pinched wall, or with
/// [`Reading::Film`] where a face beside the edge lies under the resolution of the face over
/// its whole extent (Brett's sub-resolution ruling (a), (e)): the film between them is
/// dropped as a coincident pair's is, held to the result's connectivity ((c),
/// [`sheets_held`]) and recorded at its thickness ([`Film`]) (`PF2748`).
///
/// # Errors
///
/// The feet's errors.
fn pinched_corner(
    ops: Operands<'_>,
    ff: &FaceFace,
    l: &Lying,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([FaceId; 2], Reading)>, BooleanError> {
    if l.along.is_some() {
        return Ok(None);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (own, other) = (ops.of(l.side), ops.of(l.side.other()));
    let edge = own.edge(l.edge).ok_or_else(defect)?;
    let beside: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let [f0, f1] = beside[..] else {
        return Ok(None);
    };
    if f0 == f1 {
        return Ok(None);
    }
    let pair = |f: FaceId| match l.side {
        Side::A => [f, l.face],
        Side::B => [l.face, f],
    };
    if ff
        .coincident
        .iter()
        .any(|c| c.faces == pair(f0) || c.faces == pair(f1))
        // the corner of a mouth (PF2887): its pieces are read as one place, as a coincident
        // pair's
        || ff.opened.contains(&pair(f0))
        || ff.opened.contains(&pair(f1))
    {
        return Ok(None);
    }
    // The cells either side of the face (`edge_side` the one the edge stands in, `far` the
    // other) and either side of the edge's operand near it (`out`, `inn`), each as the
    // membership it adds; then whether the wall between is lost: solid, with both cells
    // beside it void.
    let face_back = material_back(other, l.face)?;
    let own_back = material_back(own, f0)?;
    let lost = |in_front: bool| -> Result<bool, BooleanError> {
        let (edge_side, far, out, inn) = match l.side {
            Side::B => {
                let [front, back] = labels.face_cells(other, l.face)?;
                let (near, far) = if in_front {
                    (front, back)
                } else {
                    (back, front)
                };
                (near, far, Membership::NONE, labels.tool)
            }
            Side::A => {
                let [front, back] = labels.face_cells(own, f0)?;
                let (out, inn) = if own_back {
                    (front, back)
                } else {
                    (back, front)
                };
                let tool = |m: bool| {
                    if m { labels.tool } else { Membership::NONE }
                };
                (
                    tool(in_front != face_back),
                    tool(in_front == face_back),
                    out,
                    inn,
                )
            }
        };
        let solid = |m: Membership| (rule.solid)(m);
        Ok(solid(edge_side.union(out)) && !solid(far.union(out)) && !solid(edge_side.union(inn)))
    };
    if !(lost(true)? || lost(false)?) {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let t = l.t.mid();
    let at = curve.point(t);
    let face = other.face(l.face).ok_or_else(defect)?;
    // perf: one foot on the face per lying piece inside it where the selection could lose the
    // wall (most subtractions with an edge on a face; PF2740).
    let (uv, foot, _) = surface_foot(face, l.side.other(), at, budget, stop)?;
    let Some(n) = face
        .surface()
        .normal(uv, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let s = (at - foot).dot(n);
    if s.abs() <= feet_rounding([face, own.face(f0).ok_or_else(defect)?], at) {
        return Ok(None);
    }
    // From the edge toward the face.
    let u = if s > 0.0 { -n } else { n };
    let mut toward = Vec::with_capacity(2);
    for f in [f0, f1] {
        let beside = own.face(f).ok_or_else(defect)?;
        let (uv, _, _) = surface_foot(beside, l.side, at, budget, stop)?;
        let Some(nf) = beside
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        let out = if material_back(own, f)? { nf } else { -nf };
        toward.push((u.dot(out), f));
    }
    if toward.iter().any(|&(d, _)| d < -NORMAL_ROUNDING)
        || !toward.iter().any(|&(d, _)| d > NORMAL_ROUNDING)
    {
        return Ok(None);
    }
    if !lost(s > 0.0)? {
        return Ok(None);
    }
    // A face turned toward the face that lies under the resolution of it over its whole
    // extent is a film between them thinner than the resolution, not a wall pinched at the
    // edge: built as the faces on one another build (as a coincident pair is, `PF2684`), the
    // film of the face's operand, held and recorded as one (`PF2748`).
    let zone = own.resolution().zone().mm();
    for &(d, f) in &toward {
        if d <= NORMAL_ROUNDING {
            continue;
        }
        if let Some(bound) = within_plane(face.surface(), own.face(f).ok_or_else(defect)?, zone) {
            return Ok(Some((
                pair(f),
                Reading::Film {
                    owner: l.side,
                    bound,
                },
            )));
        }
    }
    // perf: one convexity reading per lying edge that stands off its face past rounding with
    // a wall the selection would lose (PF2740).
    let convex = scx_bodyq::convex_at_param(own, l.edge, t, PARALLEL_ANGLE_RAD)
        .is_ok_and(|c| c == scx_bodyq::Convexity::Convex);
    if !convex {
        return Ok(None);
    }
    let nearest = toward
        .iter()
        .max_by(|p, q| p.0.total_cmp(&q.0))
        .map_or(f0, |&(_, f)| f);
    // The wall's depth at the edge, all along the lying piece (PF3319): the edge's height
    // over the face at its middle with the feet's rounding, and what a line's height may
    // grow by toward its ends ([`line_spread`]); a line on a NURBS face by its ends' feet
    // and the net's bend between them ([`net_line_depth`], PF3434); unbounded for any other
    // edge or face.
    // PF3546: a piece no lean bounds (an arc) by its certified distance from the face all
    // along it where it lies at the face's rim ([`lying_cap`]), read only where the lean
    // bounds nothing.
    let rounding = feet_rounding([face, own.face(f0).ok_or_else(defect)?], at);
    // A line on a NURBS face: both bounds are certified, so the smaller holds; main's rim
    // cap is kept where the net's bend proves less (a seam between the feet).
    let depth = if let (Some(_), Surface::Nurbs(_)) = (curve.as_line(), face.surface()) {
        (net_line_depth(face, l.side.other(), curve, l.t, budget, stop)? + rounding)
            .min(lying_cap(ops, l, f0, zone, rule, labels, budget, stop)?)
    } else {
        // (a straight piece on a net is read above)
        let spread = line_spread(curve, l.t, at, &[(face.surface(), None)]);
        if spread.is_finite() {
            s.abs() + rounding + spread
        } else {
            lying_cap(ops, l, f0, zone, rule, labels, budget, stop)?
        }
    };
    Ok(Some((pair(nearest), Reading::Pinched { depth })))
}

/// How far the straight piece `curve` over `t` stands off the NURBS face `face` (of `side`)
/// at most, certified (PF3434: a stem's corner edge across a weld tack's tip 1e-9 past the
/// stem's end face, which leaves the tip 8.9e-5 up the edge): no point of the piece is
/// farther from the surface than from the point `S(g(s))` of the uv segment `g` between its
/// two ends' feet. The piece is `p(s) = (1 - s) p0 + s p1`, so `p(s) - S(g(s))` is the
/// chord of its ends' offsets but for `S`'s own bend along `g`, by at most `s (1 - s) / 2 <=
/// 1 / 8` times `|d^2 S(g) / ds^2| = |du^2 S_uu + 2 du dv S_uv + dv^2 S_vv|` (each coordinate),
/// the second partials enclosed over the uv box of the two feet, which holds the segment
/// ([`Surface::jet_over`]). So the depth is at most the larger
/// end's offset plus an eighth of that bend. Infinite where the box's partials are not
/// enclosed (a seam between the feet gives a box over the whole span, its bend too large
/// to prove anything). The feet's own rounding is the caller's.
///
/// Its work is two feet on the face and one jet enclosure over their box, per lying piece
/// asked (a straight edge on a NURBS face where the selection could lose its wall).
///
/// # Errors
///
/// The feet's errors.
// perf: two feet on the face and one second-order jet enclosure per straight piece lying on a NURBS
// face where the selection could lose its wall (always refused before PF3434).
fn net_line_depth(
    face: scx_brep::Face<'_>,
    side: Side,
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let (p0, p1) = (curve.point(t.min()), curve.point(t.max()));
    let (uv0, f0, _) = surface_foot(face, side, p0, budget, stop)?;
    let (uv1, f1, _) = surface_foot(face, side, p1, budget, stop)?;
    let ends = p0.distance(f0).max(p1.distance(f1));
    let Some(uv) = scx_num::extent2d::Extent2d::from_bounds(
        uv0.x.min(uv1.x),
        uv0.y.min(uv1.y),
        uv0.x.max(uv1.x),
        uv0.y.max(uv1.y),
    ) else {
        return Ok(f64::INFINITY);
    };
    let Some(j) = face.surface().jet_over(uv) else {
        return Ok(f64::INFINITY);
    };
    let (du, dv) = (
        Ivl::from(uv1.x).sub_ulp(Ivl::from(uv0.x)),
        Ivl::from(uv1.y).sub_ulp(Ivl::from(uv0.y)),
    );
    let (uu, uv2, vv) = (
        du.mul_ulp(du),
        du.mul_ulp(dv).mul_ulp(Ivl::from(2.0)),
        dv.mul_ulp(dv),
    );
    let bend = |a: Ivl, b: Ivl, c: Ivl| {
        uu.mul_ulp(a)
            .add_ulp(uv2.mul_ulp(b))
            .add_ulp(vv.mul_ulp(c))
            .mag()
    };
    let parts = [
        bend(j.suu.x, j.suv.x, j.svv.x),
        bend(j.suu.y, j.suv.y, j.svv.y),
        bend(j.suu.z, j.suv.z, j.svv.z),
    ];
    let bend = parts.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !(ends.is_finite() && bend.is_finite()) {
        return Ok(f64::INFINITY);
    }
    Ok(ends + bend / 8.0)
}

/// The most a solid between the coincident pair `faces` (`a`'s face, then `b`'s) can be
/// thick: their proved film bound ([`film_bound`]), infinite where none is proved. The solid
/// lies where the two faces overlap, so inside each face: the bound of `b`'s face off `a`'s
/// surface and that of `a`'s face off `b`'s both hold, and the smaller is taken (a plane a
/// millionth steep under a small cube's top stands far off it at its own far corners, but
/// not over the top, research 88 `BB1`). Two planes: the face's boundary heights
/// ([`plane_heights`]), exact for lines and arcs; failing that a planar face is bounded over
/// the image of its uv box, a parallelogram in its plane holding the face (an affine map); any
/// other over its box, which its records grow (a plane's heights over that would count the
/// growth as film).
///
/// `side`, for two planes: the direction from `a`'s surface toward `b`'s where the solid lies,
/// where it lies on one side of their crossing only. Between two planes the cell between them
/// on the other side of the crossing is the complement of this one in both operands, so the
/// solid is there only: its depth is the larger of `b`'s heights over `a`'s plane toward
/// `side` (and of `a`'s under `b`'s), not the largest height either way (PF3261/PF3262: a cap
/// within the zone on its solid side, parting past it on the other).
pub(crate) fn pair_depth(ops: Operands<'_>, [fa, fb]: [FaceId; 2], side: Option<Vec3>) -> f64 {
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return f64::INFINITY;
    };
    let within = |face: scx_brep::Face<'_>| match face.surface() {
        Surface::Plane(_) => face.uv_box().and_then(|b| {
            let (lo, hi) = (b.min(), b.max());
            scx_num::extent3d::Extent3d::hull(
                [(lo.x, lo.y), (lo.x, hi.y), (hi.x, lo.y), (hi.x, hi.y)]
                    .map(|(u, v)| face.surface().point(Point2::new(u, v))),
            )
        }),
        _ => face.bounding_box(),
    };
    let off = |on: scx_brep::Face<'_>, of: scx_brep::Face<'_>, toward: Option<Vec3>| {
        // Two planes: `of`'s face read by its boundary (an affine height is largest on it),
        // not by its uv box, whose image over-covers a disc by up to 2^(1/2) off its axes
        // (cap-review-3: a cap turned 0.7 rad about its axis read 1.28e-5 deep for a lump
        // 9.9e-6 deep). Any other boundary falls back to the box.
        // perf: one boundary walk per planar face of a coincident plane pair.
        if let (Surface::Plane(p), Surface::Plane(own)) = (on.surface(), of.surface())
            && let Some(h) = plane_heights(
                p.frame().origin(),
                p.frame().z().as_vec(),
                Some(own),
                face_edges(of),
            )
        {
            let n = p.frame().z().as_vec();
            return one_side(h.lo, h.hi, toward.map(|u| u.dot(n))) + 4.0 * h.rounding();
        }
        within(of)
            .and_then(|x| film_bound(ops, on.surface(), of.surface(), &x, toward))
            .map_or(f64::INFINITY, |f| f.bound)
    };
    off(face_a, face_b, side).min(off(face_b, face_a, side.map(|u| -u)))
}

/// The film between a plane face and a net face at most, over all that the pair shares: how far off the
/// plane the net's own Bézier points over the shared regions are, for the net lies in their hull. A wall
/// that shares a strip with the plane and goes off elsewhere is as far off it as the whole face for
/// [`pair_depth`]; the solid the build leaves out of the pair lies between the pieces that are one place,
/// which are the strip's. Infinite for any other pair, a region not known by its outline and a weight
/// not proved positive.
// perf: only for a pair whose film would be refused: a unit for each point of the net, and for each
// region the points of the patches it meets, no more than those of the net's spans.
fn strip_depth(
    ops: Operands<'_>,
    ff: &FaceFace,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let (Some(a), Some(b)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
        return Ok(f64::INFINITY);
    };
    let (plane, net, on_a) = match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Nurbs(n)) => (p, n, false),
        (Surface::Nurbs(n), Surface::Plane(p)) => (p, n, true),
        _ => return Ok(f64::INFINITY),
    };
    let (o, z) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (mut far, mut asked) = (0.0_f64, false);
    for c in ff.coincident.iter().filter(|c| c.faces == faces) {
        for region in &c.shared {
            stop.check()?;
            budget.charge(net.points().points().len() as u64)?;
            let SharedRegion::Polygon(shared) = region else {
                return Ok(f64::INFINITY);
            };
            let outline = if on_a { &shared.on_a } else { &shared.on_b };
            let patches = scx_num::extent2d::Extent2d::hull(outline.iter().copied())
                .and_then(|over| scx_nurbs_surface::bezier::patches_within(net, &over));
            let Some(patches) = patches else {
                return Ok(f64::INFINITY);
            };
            for ([x, y, zz, w], [ex, ey, ez, ew]) in patches.iter().flat_map(|p| &p.net) {
                let least = w - ew;
                if least.is_nan() || least <= 0.0 {
                    return Ok(f64::INFINITY);
                }
                let q = Point3::new(x / w, y / w, zz / w);
                let slack: f64 = [
                    (z.x, q.x, o.x, ex),
                    (z.y, q.y, o.y, ey),
                    (z.z, q.z, o.z, ez),
                ]
                .iter()
                .map(|(n, q, o, e)| {
                    let stored = COORD_ROUNDINGS * f64::EPSILON * (q.abs() + o.abs());
                    n.abs() * (stored + (*e + q.abs() * ew) / least)
                })
                .sum();
                let height = (q - o).dot(z).abs() + slack;
                if height.is_nan() {
                    return Ok(f64::INFINITY);
                }
                far = far.max(height);
                asked = true;
            }
        }
    }
    Ok(if asked { far } else { f64::INFINITY })
}

/// How much more than at `at`, its middle, a straight piece `curve` over `t` (a lying edge,
/// or a tangent section) may stand off its surfaces `of` (PF3319, PF3347): a point's distance
/// from a plane changes along a line by at most the distance moved times the cosine of the
/// line to the plane's normal, and from a cylinder (its distance from the axis) by at most
/// that times the line's sine to the axis; so by the farther end's distance from `at` times
/// each surface's lean, with the normal's rounding. A cone's distance is at most a point's
/// distance from the generator in its half-plane, `cos a |rho - (r + k v)|` (`rho` from the
/// axis, `v` along it, `k = tan a`), whose rate along the line `d` is `cos a (d . e - k d . z)`
/// with `e` the radial direction: `d . e` is the cosine of the radial position's angle to the
/// radial part of `d`, which moving along `d` only closes, so the rate is monotone along the
/// piece and largest in size at an end (read there), where the line keeps off the axis.
/// An extruded net's (PF12662) is the same all along its rulings, so as a cylinder's, and by
/// twice what its surface stands off the exact extrusion: both read before ([`extruded_along`]), and
/// given with the net; one given without bounds nothing.
/// Infinite for a curve that is not a line (a straight NURBS curve is one,
/// [`scx_curve::Curve::as_line`]), a cone point on its axis or any other surface: the wall
/// along it is not bounded.
fn line_spread(
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    at: Point3,
    of: &[(&Surface, Extruded)],
) -> f64 {
    let Some(line) = curve.as_line() else {
        return f64::INFINITY;
    };
    let (p, q) = (line.point(t.min()), line.point(t.max()));
    let reach = at.distance(p).max(at.distance(q));
    let length = p.distance(q);
    if length == 0.0 {
        return reach * (of.iter().map(|_| 1.0).sum::<f64>() + NORMAL_ROUNDING);
    }
    let d = (q - p) / length;
    let (mut lean, mut stray) = (NORMAL_ROUNDING, 0.0);
    for &(s, along) in of {
        lean += match s {
            Surface::Plane(k) => d.dot(k.frame().z().as_vec()).abs(),
            Surface::Cylinder(k) => d.cross(k.frame().z().as_vec()).length(),
            Surface::Cone(k) => {
                let z = k.frame().z().as_vec() * k.sense().sign();
                let radial = |x: Point3| {
                    let rel = x - k.frame().origin();
                    rel - z * rel.dot(z)
                };
                // The line must stay off the axis between the ends, where `e` is undefined.
                let (rp, rq) = (radial(p), radial(q));
                let off = scx_num::line::distance_to_segment(
                    Point3::ORIGIN,
                    rp.to_point(),
                    rq.to_point(),
                );
                if off == 0.0 {
                    return f64::INFINITY;
                }
                let (slope, cos) = (k.slope(), 1.0 / scx_num::fmath::hypot(k.slope(), 1.0));
                let rate = |r: Vec3| cos * (d.dot(r / r.length()) - slope * d.dot(z)).abs();
                rate(rp).max(rate(rq))
            }
            Surface::Nurbs(_) => {
                let Some((axis, off)) = along else {
                    return f64::INFINITY;
                };
                stray += 2.0 * off;
                d.cross(axis).length()
            }
            _ => return f64::INFINITY,
        };
    }
    reach * lean + stray
}

/// How much more than at `at`, its middle, the wall between the face `own` beside the lying piece `l` and the
/// face it lies on may be thick along the piece, by the length of the piece (#4242: a round's rail 4e-5 long
/// between two places it meets the next round at). A point's distance from a surface changes along a curve by at
/// most the step times the cosine of the curve to the normal at the middle, and half the step squared times
/// what the curve and the surface bend there ([`crate::contact::bend_bound`], which holds over the whole piece; a
/// tenth more for a point off the surface by up to the resolution). Infinite for any curve but a line and a circle,
/// a surface with no bend bound, and a step past a hundredth of a radius.
// perf: two closed-form normals, for a piece that is refused otherwise.
///
/// # Errors
///
/// Those of the two feet.
fn brief_spread(
    ops: Operands<'_>,
    l: &Lying,
    own: FaceId,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let Some(EdgeShape::Curve { curve, .. }) =
        ops.of(l.side).edge(l.edge).map(scx_brep::Edge::shape)
    else {
        return Ok(f64::INFINITY);
    };
    let Some(along) = curve.tangent_dir(l.t.mid(), Approach::Above) else {
        return Ok(f64::INFINITY);
    };
    // how far either end is from the middle, along the curve
    let (bend, step) = match curve {
        scx_curve::Curve::Line(_) => {
            let to = |t: f64| curve.point(t).distance(at);
            (0.0, to(l.t.min()).max(to(l.t.max())))
        }
        scx_curve::Curve::Circle(c) => {
            let r = c.radius().mm();
            (1.0 / r, r * l.t.length() / 2.0)
        }
        _ => return Ok(f64::INFINITY),
    };
    let mut more = 0.0;
    for (side, f) in [(l.side, own), (l.side.other(), l.face)] {
        let Some(face) = ops.of(side).face(f) else {
            return Ok(f64::INFINITY);
        };
        let Some(k) = crate::contact::bend_bound(face.surface(), at, 2.0 * step) else {
            return Ok(f64::INFINITY);
        };
        if step * k.max(bend) > 0.01 {
            return Ok(f64::INFINITY);
        }
        let (uv, _, _) = surface_foot(face, side, at, budget, stop)?;
        let Some(n) = face.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(f64::INFINITY);
        };
        more += step * (along.as_vec().dot(n.as_vec()).abs() + NORMAL_ROUNDING)
            + 0.5 * step * step * (bend + 1.1 * k);
    }
    Ok(more)
}

/// The unit direction a net is extruded along, and how far its surface may stand off the exact
/// extrusion of its first row; `None` for a net that is no extrusion ([`extruded_along`]).
type Extruded = Option<(Vec3, f64)>;

/// What [`extruded_along`] told of each net asked, "none" too, by its operand and face: a wall with many
/// straight pieces beside it is read once.
#[derive(Default)]
struct Extrusions(BTreeMap<(Side, FaceId), Extruded>);

impl Extrusions {
    /// The net `n` of the face `on`, read where it was not before.
    ///
    /// # Errors
    ///
    /// As [`extruded_along`]; nothing is kept then.
    fn of(
        &mut self,
        on: (Side, FaceId),
        n: &scx_nurbs_surface::NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Extruded, BooleanError> {
        if let Some(&told) = self.0.get(&on) {
            return Ok(told);
        }
        let told = extruded_along(n, budget, stop)?;
        self.0.insert(on, told);
        Ok(told)
    }
}

/// [`line_spread`] of the piece on the surfaces of the two faces `on`. A net's rulings are read only for a
/// straight piece whose two surfaces each may bound it by their kind; infinite where a face is missing.
///
/// # Errors
///
/// The limit reached or the stop set while a net is read.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn line_spread_on(
    ops: Operands<'_>,
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    at: Point3,
    on: [(Side, FaceId); 2],
    nets: &mut Extrusions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let [Some(a), Some(b)] = on.map(|(side, f)| ops.of(side).face(f).map(scx_brep::Face::surface))
    else {
        return Ok(f64::INFINITY);
    };
    let may = |s: &Surface| match s {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => true,
        Surface::Nurbs(n) => n.rulings().is_some(),
        _ => false,
    };
    let mut of = [(a, None), (b, None)];
    let net = |s: &Surface| matches!(s, Surface::Nurbs(_));
    if (net(a) || net(b)) && may(a) && may(b) && curve.as_line().is_some() {
        for ((s, along), on) in of.iter_mut().zip(on) {
            if let Surface::Nurbs(n) = s {
                *along = nets.of(on, n, budget, stop)?;
                if along.is_none() {
                    return Ok(f64::INFINITY);
                }
            }
        }
    }
    Ok(line_spread(curve, t, at, &of))
}

/// How many rulings of a net are read between two looks at the stop, for one unit of work.
const RULINGS: usize = 64;

/// The unit direction the net `n` is extruded along, and how far its surface may stand off the
/// exact extrusion of its first row: each ruling's two control points of one weight, and every
/// ruling's vector the first's to the rounding of the coordinates (a turned net's). `None` for any
/// other net, a ruled one whose rulings differ by more among them: nothing is bounded there.
///
/// Each block of rulings is paid for before it is read, and a net that is not ruled costs nothing.
///
/// # Errors
///
/// The limit reached or the stop set.
// perf: one pass over the control points of a net of two rows, once for a face ([`Extrusions`]).
fn extruded_along(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extruded, BooleanError> {
    let Some(rulings) = n.rulings() else {
        return Ok(None);
    };
    let at = |(i, j): (usize, usize)| {
        let w = n.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
        Some((Vec3::from(*n.points().get(i, j)?), w))
    };
    let mut first: Option<Vec3> = None;
    let (mut off, mut size) = (0.0_f64, 0.0_f64);
    for (k, [p, q]) in rulings.enumerate() {
        if k.is_multiple_of(RULINGS) {
            stop.check()?;
            budget.charge(1)?;
        }
        let (Some((a, wa)), Some((b, wb))) = (at(p), at(q)) else {
            return Ok(None);
        };
        if wa != wb || wa <= 0.0 {
            return Ok(None);
        }
        off = off.max((b - a - *first.get_or_insert(b - a)).length());
        size = size.max(a.length()).max(b.length());
    }
    let Some(first) = first else {
        return Ok(None);
    };
    let (length, rounding) = (first.length(), COORD_ROUNDINGS * f64::EPSILON * size);
    Ok((length > 0.0 && off <= 4.0 * rounding).then(|| (first / length, off + rounding)))
}

/// How much more than at its middle the wall between a screw wall `w`, of the operand `on`, and a
/// cylinder `c` on the screw's axis may stand along the section `sec` of the two (PF7888), where that
/// runs along one row of the wall. The screw's own motion carries both surfaces onto themselves,
/// and the row with them, so with the axes one the wall is as high all along. The cylinder's axis
/// stands off the screw's by at most their distance at the screw's origin and their angle over the
/// section's reach from it, and the wall's surface off its definition by its bound, or the section
/// off the row by the pcurve's gap where that is more: a height is read off each at both places.
///
/// The row is the section's own pcurve on the wall, one value of the profile's parameter all along
/// ([`along_a_row`]), as the closed form gives a helix. Infinite where the section carries none (a
/// traced one, tangent or not, may wander over the profile), for a wall that is no screw, one whose
/// radius grows with the turn, and a curve with no control points to bound its reach by.
fn helix_spread(
    sec: &Section,
    on: usize,
    w: &scx_surface::Procedural,
    c: &scx_surface::Cylinder,
) -> f64 {
    let t = sec.t;
    let row = sec.pcurves.get(on).and_then(Option::as_ref);
    if !row.is_some_and(along_a_row) {
        return f64::INFINITY;
    }
    let Some(gap) = sec.gaps.get(on).copied().flatten() else {
        return f64::INFINITY;
    };
    let scx_surface::Definition::Sweep(sweep) = w.definition() else {
        return f64::INFINITY;
    };
    let scx_surface::Motion::Screw(m) = sweep.motion() else {
        return f64::INFINITY;
    };
    let scx_curve::Curve::Nurbs(n) = &sec.curve else {
        return f64::INFINITY;
    };
    if m.law().is_some() || t.min() >= t.max() {
        return f64::INFINITY;
    }
    let (o, k) = (m.origin(), m.axis().as_vec());
    let z = c.frame().z().as_vec();
    let rel = o - c.frame().origin();
    // The section lies in the hull of its control points.
    let reach = n
        .points()
        .iter()
        .map(|&p| Point3::from_array(p).distance(o))
        .fold(0.0, f64::max);
    let off = (rel - z * rel.dot(z)).length() + z.cross(k).length() * reach;
    2.0 * (off + w.bound().max(gap.mm()) + NORMAL_ROUNDING * (reach + rel.length()))
}

/// Whether a pcurve on a swept wall holds one value of the profile's parameter, `v`, exactly: a line
/// along the row, or a curve without weights whose control points all have that `v`. One with weights
/// is not read: its control points are quotients, and equal ones do not prove the row.
fn along_a_row(pc: &scx_curve::Curve2) -> bool {
    match pc {
        scx_curve::Curve2::Line(l) => l.direction().y == 0.0,
        scx_curve::Curve2::Nurbs(n) if n.weights().is_none() => match n.points() {
            [[_, v], rest @ ..] => rest.iter().all(|[_, x]| x == v),
            [] => false,
        },
        _ => false,
    }
}

/// How much deeper than at one point the wall between two surfaces of revolution may stand
/// anywhere along a circle about their shared axis (PF3112: a ball inside a cone within the
/// resolution of its wall touches it along such a circle). Two revolutions on the circle's
/// own axis part by the same height all round it; each surface is that within its move
/// onto the axis, its axis's offset from the circle's plus the turn of its direction (the
/// chord `|z - n|`) times the reach from its foot to the circle: a sphere moves by its
/// centre's offset alone, and a plane, turned square to the axis about where they meet, by the
/// circle's radius times the sine between its normal and the axis. The wall's height changes by at most the two moves' sum each way,
/// so twice it bounds the change round the circle. Infinite for any other surface.
fn circle_spread(circle: &scx_curve::Circle, of: &[&Surface]) -> f64 {
    let (c, n) = (circle.frame().origin(), circle.frame().z().as_vec());
    let rho = circle.radius().mm();
    let off = |o: Point3| {
        let w = o - c;
        (w - n * w.dot(n)).length()
    };
    let axial = |o: Point3, z: Vec3| {
        let w = o - c;
        let foot = c + n * w.dot(n);
        let turn = (z - n).length().min((z + n).length());
        off(o) + turn * (foot.distance(c) + rho + foot.distance(o))
    };
    let mut moved = 0.0;
    for s in of {
        moved += match s {
            Surface::Sphere(k) => off(k.frame().origin()),
            Surface::Cylinder(k) => axial(k.frame().origin(), k.frame().z().as_vec()),
            Surface::Cone(k) => axial(k.frame().origin(), k.frame().z().as_vec()),
            Surface::Torus(k) => {
                axial(k.frame().origin(), k.frame().z().as_vec()).min(meridian_move(k, c, n, rho))
            }
            // PF6507: a plane square to the axis (a ring torus sunk a hair into a plate).
            Surface::Plane(k) => rho * k.frame().z().as_vec().cross(n).length(),
            _ => return f64::INFINITY,
        };
    }
    2.0 * moved + NORMAL_ROUNDING * (rho + c.to_vec().length())
}

/// How far a ring torus moves off a surface of revolution about the axis of the circle
/// (centre `c`, unit normal `n`, radius `rho`) along it, where the circle lies by one of the
/// torus's meridians (PF4414: a ball inscribed in the tube, its contact circle the meridian
/// through the ball's centre). The torus holds its meridian `M` (centre `c0` on the centre
/// circle, radius `r`) and, a turn `phi` about its axis from `M`'s plane, stands off the
/// sphere `S(c0, r)` by exactly `r (sqrt(1 + 2 R (R + r cos v) (1 - cos phi) / r^2) - 1)`,
/// at most `R (R + r) phi^2 / (2 r)`; a point `delta` off `M`'s plane has
/// `phi <= delta / (R - r)`. `S(c0, r)` is a revolution about every line through `c0`, so the
/// torus moves by `c0`'s offset from the circle's axis plus that standing off, with `delta`
/// the circle's farthest reach off `M`'s plane (its centre's, plus `rho` times the sine
/// between the planes). Infinite where the torus is no ring, the circle's centre stands on
/// the torus's axis, or `delta` reaches the tube's radius (the bound is then no reading of a
/// meridian).
fn meridian_move(k: &scx_surface::Torus, c: Point3, n: Vec3, rho: f64) -> f64 {
    let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
    let (big, r) = (k.major().mm().abs(), k.minor().mm().abs());
    let w = c - o;
    let radial = w - z * w.dot(z);
    let Some(e) = radial.normalized() else {
        return f64::INFINITY;
    };
    let e = e.as_vec();
    if !(big > r && r > 0.0) {
        return f64::INFINITY;
    }
    let c0 = o + e * big;
    let t0 = z.cross(e);
    let delta = t0.dot(c - c0).abs() + rho * t0.cross(n).length();
    if delta.partial_cmp(&r) != Some(core::cmp::Ordering::Less) {
        return f64::INFINITY;
    }
    let d = c0 - c;
    let off = (d - n * d.dot(n)).length();
    let gap = big - r;
    off + big * (big + r) * delta * delta / (2.0 * r * gap * gap)
}

/// A bound on the wall's depth all along the lying piece `l` (with `own`, a face beside its
/// edge) of [`thin_at_contacts`] or [`pinched_corner`], for a piece no lean bounds (a curve
/// that is not a line, PF3546: a rod's rim circle lying on a thread's wall moved a hair
/// across it), where the pinch route (PF3319) can build it; infinite elsewhere (the wall
/// stays refused).
///
/// The pinch builds the edge closed onto the face, an edge of four fins. That is the body
/// only where the wall ends at the piece. The bound is read only where the piece lies at the
/// face's rim: runs along a boundary edge of the face (stage 4's `along`) or lies within the
/// zone of one. A seam of the face (an edge it uses twice) is no rim: the face goes on
/// across it. A piece that lies inside the face away from its boundary stands a wall up
/// across the face that runs on past the piece: where the edge leaves the zone of the face
/// (a counterbore's bore `6e-6` off its pilot hole's axis: the bore's rim lies within the
/// zone of the hole's wall over a window only, and the walls stand `1.2e-5` apart beyond it)
/// or up the face beside it (a tilted bore's floor rim on its hole's wall, the crescent above
/// growing past the zone). Being at the rim is a matter of distance, not yet that the wall
/// ends there: that is proved apart ([`wall_ends`], the place past both rims not solid; a
/// tilted bore's floor rim on its pilot hole's wall stepped at the floor is at the rim, but
/// the crescent stands on the plate under the step). The pinch cannot build a wall that
/// does not end at the piece (the faces left crossing, or not manifold): refused, as before.
///
/// At a point of the piece the wall's depth is the offset `|s|` between the two surfaces'
/// feet plus their rounding ([`lost_sliver`]); the feet stand within the point's distance
/// from each surface of it, so `|s|` is at most the sum of the two: from its own face's
/// surface the edge's record (none recorded: on it), from the other face's surface the
/// piece's one-sided distance from a rim edge of the face ([`scx_surface::curve_curve_gap`],
/// from each point of the piece to the nearest of the edge) with that edge's record (a point
/// of a boundary edge is a point of the face's surface within its record), asked against
/// what the zone leaves of the record and the rounding. A piece stage 4 proved running along
/// a boundary edge is at the rim by that proof, and its distance from the surface
/// ([`scx_surface::curve_surface_gap`]) bounds it too. The rounding is read at the corner of
/// the edge's box farthest from the origin in each coordinate, which bounds it at every
/// point of the piece. Exact closed forms and certified enclosures only: no sampled step.
///
/// The distance is certified; that the wall ends there is read at the piece's middle alone
/// ([`wall_ends`]) and says nothing of how a free rim bends elsewhere along it.
///
/// Each use of the face's boundary is paid for as it is passed, one whose box is apart too.
///
/// # Errors
///
/// The limit reached or the stop set, in any reading or search here: never told as a wall not
/// bounded.
///
/// perf: per lying piece whose middle reads a wall that would otherwise be refused,
/// [`wall_ends`]'s readings at each rim edge asked (the one it runs along, then each rim
/// edge whose box comes within the allowance of the piece's ends and middle), and where the
/// wall ends there one certified gap: curve-to-surface for the edge it runs along, else
/// curve-to-curve, until one is under the allowance; nothing elsewhere.
#[allow(clippy::too_many_arguments)]
fn lying_cap(
    ops: Operands<'_>,
    l: &Lying,
    own: FaceId,
    zone: f64,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let other = ops.of(l.side.other());
    let (Some(edge), Some(own_face), Some(face)) = (
        ops.of(l.side).edge(l.edge),
        ops.of(l.side).face(own),
        other.face(l.face),
    ) else {
        return Ok(f64::INFINITY);
    };
    let (EdgeShape::Curve { curve, .. }, Some(bx)) = (edge.shape(), edge.bounding_box()) else {
        return Ok(f64::INFINITY);
    };
    let far = |lo: f64, hi: f64| lo.abs().max(hi.abs());
    let (lo, hi) = (bx.min(), bx.max());
    let corner = Point3::new(far(lo.x, hi.x), far(lo.y, hi.y), far(lo.z, hi.z));
    let faces = match l.side {
        Side::A => [own_face, face],
        Side::B => [face, own_face],
    };
    let own_gap = crate::geom::recorded(edge.accuracy()).map_or(0.0, |a| a.length().mm());
    let rounding = feet_rounding(faces, corner);
    let allowance = zone - own_gap - rounding;
    if allowance <= 0.0 {
        return Ok(f64::INFINITY);
    }
    let aim = scx_surface::Aim::Against(allowance);
    // A seam of the face (an edge it uses twice) is no rim: the face goes on across it.
    let rim_of = |e: EdgeId| {
        other
            .edge(e)
            .filter(|e| e.fins().filter(|f| f.face == l.face).count() == 1)
    };
    // Whether the wall ends at the piece where it lies at the rim edge `e` ([`wall_ends`]),
    // asked of a rim edge before its gap (its feet cost less than the certified gap, and a
    // wall that does not end there is refused whatever the gap).
    let ends = |e: EdgeId, budget: &mut Budget| {
        wall_ends(ops, l, own, e, rule, labels, budget, stop).map(|told| told == Some(true))
    };
    // A gap search's bound: infinite where it ended without one, but for the caller's limit and stop.
    let told = |g: Result<scx_surface::Bracket, scx_surface::GapError>| match g {
        Ok(g) => Ok(g.upper()),
        Err(e) => crate::returning::unproved(&e).map(|()| f64::INFINITY),
    };
    let along = l.along.and_then(rim_of).map(scx_brep::Edge::id);
    let along_ends = match along {
        Some(e) => ends(e, budget)?,
        None => false,
    };
    let onto = if along_ends {
        told(scx_surface::curve_surface_gap(
            curve,
            &l.t,
            face.surface(),
            aim,
            budget,
            stop,
        ))?
    } else {
        f64::INFINITY
    };
    // The piece's distance from a rim edge of the face at which the wall ends: the one it
    // runs along first, then the face's boundary, rim edge by rim edge until one is under the
    // allowance (a rod's rim just past a thread wall's seam, whose net's search near its
    // start rim stops short of the surface's own gap).
    let mut rim = f64::INFINITY;
    if onto > allowance {
        let probes = [l.t.min(), l.t.mid(), l.t.max()].map(|t| curve.point(t));
        let mut seen = BTreeSet::new();
        let edges = along.into_iter().chain(face.uses().map(|u| u.edge().id()));
        let mut scanned = crate::contact::Scanned::default();
        for e in edges {
            stop.check()?;
            // the use, its edge's fins and the box against the three places
            let fins = other.edge(e).map_or(0, |e| e.fins().len());
            scanned.pass(4 + fins, budget)?;
            let Some(e) = rim_of(e) else {
                continue;
            };
            // A rim edge whose box stands farther than the allowance from the piece's middle
            // or either end is farther than that from the piece somewhere (the one-sided
            // distance is the largest over the piece): not asked (a bore's floor rim across
            // its hole's wall, a quarter turn from the hole's seam).
            let apart = e.bounding_box().is_some_and(|b| {
                probes.iter().any(|p| {
                    scx_num::extent3d::Extent3d::spanning(*p, *p)
                        .is_some_and(|q| b.min_distance(&q) > allowance)
                })
            });
            if apart || !seen.insert(e.id()) {
                continue;
            }
            let EdgeShape::Curve { curve: c, interval } = e.shape() else {
                continue;
            };
            let at_end = if Some(e.id()) == along {
                along_ends
            } else {
                ends(e.id(), budget)?
            };
            if !at_end {
                continue;
            }
            let record = crate::geom::recorded(e.accuracy()).map_or(0.0, |a| a.length().mm());
            let gap = scx_surface::curve_curve_gap(curve, &l.t, c, interval, aim, budget, stop);
            rim = rim.min(told(gap)? + record);
            if rim <= allowance {
                break;
            }
        }
    }
    Ok(onto.min(rim) + own_gap + rounding)
}

/// Whether the wall between the lying piece `l`'s face `own` and the face it lies on ends at
/// the piece, where the piece lies at the face's rim edge `rim` (PF3546): whether what lies
/// past the piece, beyond both rims, is not solid. Where it is solid, the wall stands on
/// material past the piece and does not end there; pinching it to an edge would hang the
/// wall above by that edge (a tilted bore's floor rim on its pilot hole's wall stepped at
/// the floor: the crescent between bore and hole, under the resolution at the floor and past
/// it above, stands on the plate under the step). Refused there, as before.
///
/// The two faces lie within the smooth angle of each other at the piece's middle (else the
/// wall is no sliver between near faces and is not read here). Past its rim, each operand's
/// face runs on into the operand's material where its edge is concave there and into its
/// outside where convex, each read past the smooth angle: so in every direction within the
/// smooth angle of each face's run past the rim, the two directions among them, each operand
/// holds or leaves the place as the edge says. The cells are the faces' own (each operand's
/// material behind its face or in front); the rule decides whether their union is solid.
/// Read at the piece's middle and the rim edge's foot of it, as [`pinched_corner`] reads its
/// edge's convexity. `None` where a reading is not had (not proved: the wall stays refused).
///
/// # Errors
///
/// The limit reached or the stop set in a foot's search.
///
/// perf: per piece the pinch would take, six feet on surfaces and one on the rim edge.
#[allow(clippy::too_many_arguments)]
fn wall_ends(
    ops: Operands<'_>,
    l: &Lying,
    own: FaceId,
    rim: EdgeId,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let other = l.side.other();
    let Some(EdgeShape::Curve { curve, .. }) =
        ops.of(l.side).edge(l.edge).map(scx_brep::Edge::shape)
    else {
        return Ok(None);
    };
    let t = l.t.mid();
    let at = curve.point(t);
    // A face's surface normal at the foot of `p` (its front: the face's own normal).
    let normal = |side: Side, f: FaceId, p: Point3, budget: &mut Budget| {
        let Some(face) = ops.of(side).face(f) else {
            return Ok(None);
        };
        let foot = read(surface_foot(face, side, p, budget, stop))?;
        Ok::<_, BooleanError>(foot.and_then(|(uv, _, _)| {
            face.surface()
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec)
        }))
    };
    let Some(n_own) = normal(l.side, own, at, budget)? else {
        return Ok(None);
    };
    let Some(n_face) = normal(other, l.face, at, budget)? else {
        return Ok(None);
    };
    if n_own.cross(n_face).length() + NORMAL_ROUNDING >= scx_num::fmath::sin(PARALLEL_ANGLE_RAD) {
        return Ok(None);
    }
    // The rim edge's nearest point to the piece's middle, its ends included (a piece at the
    // rim's end vertex, a rod's rim at a thread wall's seam).
    let Some(EdgeShape::Curve {
        curve: rim_curve,
        interval,
    }) = ops.of(other).edge(rim).map(scx_brep::Edge::shape)
    else {
        return Ok(None);
    };
    budget.charge(1)?;
    let rim_t = match rim_curve.invert_within(at, Some(interval), budget, stop) {
        Ok(found) => found.foot().at,
        Err(CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
        Err(_) => return Ok(None),
    };
    // Whether `side`'s operand holds the place past its face `f`'s rim edge `e` at its
    // parameter `t`, run on from the face: `-w`, where `w` (the face's normal across the
    // edge's run in the face's use, as `scx_bodyq`'s convexity reads it) points from the edge
    // into the face, against the inward normal `m` of the edge's other face. Held where
    // `w . m` is below minus the sine of the smooth angle (the edge concave there), not held
    // where above it (convex), else not read. The faces' own normals at the feet, so a
    // procedural face (a thread's screw wall) is read as a closed form is; the margin, the
    // smooth angle, is far past their rounding.
    let holds = |side: Side, e: EdgeId, f: FaceId, t: f64, budget: &mut Budget| {
        let body = ops.of(side);
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let t = t.clamp(interval.min(), interval.max());
        let q = curve.point(t);
        let Some(tangent) = curve.tangent_dir(t, Approach::Above) else {
            return Ok(None);
        };
        let tangent = tangent.as_vec();
        let mut fins = edge.fins();
        let (Some(x), Some(y), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(None);
        };
        let (this, next) = match (x.face == f, y.face == f) {
            (true, false) => (x, y),
            (false, true) => (y, x),
            _ => return Ok(None),
        };
        let run = if this.sense == Sense::Forward {
            tangent
        } else {
            -tangent
        };
        let Some(w) = normal(side, f, q, budget)?.map(|n| n.cross(run)) else {
            return Ok(None);
        };
        let Some(n) = normal(side, next.face, q, budget)? else {
            return Ok(None);
        };
        let Ok(behind) = material_back(body, next.face) else {
            return Ok(None);
        };
        let c = w.dot(if behind { -n } else { n });
        let smooth = scx_num::fmath::sin(PARALLEL_ANGLE_RAD);
        Ok::<_, BooleanError>(if c < -smooth {
            Some(true)
        } else if c > smooth {
            Some(false)
        } else {
            None
        })
    };
    // The cell an operand's face has behind or in front of it on its material's side
    // (`inside`) or the other.
    let cell = |side: Side, f: FaceId, inside: bool| match side {
        Side::B => Some(if inside {
            labels.tool
        } else {
            Membership::NONE
        }),
        Side::A => {
            let body = ops.of(Side::A);
            let [front, back] = labels.face_cells(body, f).ok()?;
            Some(if inside == material_back(body, f).ok()? {
                back
            } else {
                front
            })
        }
    };
    let Some(own_holds) = holds(l.side, l.edge, own, t, budget)? else {
        return Ok(None);
    };
    let Some(other_holds) = holds(other, rim, l.face, rim_t, budget)? else {
        return Ok(None);
    };
    let past = cell(l.side, own, own_holds)
        .zip(cell(other, l.face, other_holds))
        .map(|(a, b)| a.union(b));
    Ok(past.map(|past| !(rule.solid)(past)))
}

/// What a reading gave: none where the geometry was not told, the limit reached and the stop set as the
/// errors they are.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn read<T>(got: Result<T, BooleanError>) -> Result<Option<T>, BooleanError> {
    match got {
        Ok(got) => Ok(Some(got)),
        Err(e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The straight contact `key` names in [`thin_at_contacts`] (a tangent section `(0, i, _)`, or
/// lying piece `(1, i, own)` with its own side's face `own`), read by [`line_bend`].
fn contact_bend(ops: Operands<'_>, ff: &FaceFace, (kind, i, own): (u8, usize, FaceId)) -> f64 {
    let face_of = |side: Side, f: FaceId| ops.of(side).face(f).map(scx_brep::Face::surface);
    let read =
        |curve: &scx_curve::Curve, t: scx_num::extent1d::Extent1d, of: [Option<&Surface>; 2]| {
            match of {
                [Some(a), Some(b)] => line_bend(curve, t, curve.point(t.mid()), &[a, b]),
                _ => f64::INFINITY,
            }
        };
    match kind {
        0 => ff.sections.get(i).map_or(f64::INFINITY, |s| {
            read(
                &s.curve,
                s.t,
                [face_of(Side::A, s.faces[0]), face_of(Side::B, s.faces[1])],
            )
        }),
        _ => ff.lying.get(i).map_or(f64::INFINITY, |l| {
            match ops.of(l.side).edge(l.edge).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, .. }) => read(
                    curve,
                    l.t,
                    [face_of(l.side, own), face_of(l.side.other(), l.face)],
                ),
                _ => f64::INFINITY,
            }
        }),
    }
}

/// How much a straight piece `curve` over `t`'s wall between surfaces `of` may stand above
/// the straight lines through its readings at its ends and at `at` (PF3439): on a half of
/// length `h` a height whose second derivative along the line is at most `K` in size stands
/// at most `K x (h - x) / 2 <= K h^2 / 8` above the chord through its ends' heights. The wall's
/// height is the difference of the point's distances from the two surfaces, so `K` is the
/// sum of theirs: a plane's distance is affine along a line (0); a cylinder's is the point's
/// distance `rho` from the axis less the radius, and with `w` the line's unit direction less
/// its part along the axis, `rho'' = (|w|^2 - rho'^2) / rho`, between 0 and `|w|^2 / rho`,
/// largest where the piece passes nearest the axis; a sphere's is the distance from its
/// centre, `rho'' = (1 - rho'^2) / rho`, at most `1 / rho` there. Exact closed forms: a
/// certified enclosure, read nowhere sampled. Infinite for a curve that is not a line, a piece
/// through an axis or centre, or any other surface (the wall's turn along it is not bounded).
fn line_bend(
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    at: Point3,
    of: &[&Surface],
) -> f64 {
    let Some(line) = curve.as_line() else {
        return f64::INFINITY;
    };
    let (p, q) = (line.point(t.min()), line.point(t.max()));
    let half = at.distance(p).max(at.distance(q));
    let length = p.distance(q);
    if length == 0.0 {
        return 0.0;
    }
    let d = (q - p) / length;
    // The nearest a segment `a + s w` (`s` in [0, 1]) comes to the origin.
    let nearest = |a: Vec3, w: Vec3| {
        let (at, _) = scx_num::line::nearest_on_run(Point3::ORIGIN, a.to_point(), w);
        at.to_vec().length()
    };
    let mut bend = 0.0;
    for s in of {
        bend += match s {
            Surface::Plane(_) => 0.0,
            Surface::Cylinder(k) => {
                let z = k.frame().z().as_vec();
                let radial = |x: Point3| {
                    let rel = x - k.frame().origin();
                    rel - z * rel.dot(z)
                };
                let (rp, rq) = (radial(p), radial(q));
                let rho = nearest(rp, rq - rp);
                let w = d - z * d.dot(z);
                // The square of `w`'s length, the length off by at most the directions'
                // rounding (PF3393: the rounding added to the square read a rod's seam, a
                // ruling with `w` nought, as bent by it, so a seam a hair under the
                // resolution below a block's top was not proved under it).
                let w_most = w.length() + NORMAL_ROUNDING;
                w_most * w_most / rho
            }
            Surface::Sphere(k) => {
                let o = k.frame().origin();
                (1.0 + NORMAL_ROUNDING) / nearest(p - o, q - p)
            }
            _ => return f64::INFINITY,
        };
    }
    if !bend.is_finite() {
        return f64::INFINITY;
    }
    bend * half * half / 8.0 * (1.0 + 4.0 * EPS_REL)
}

/// The edges bounding the face `f`, each `None` where it has no shape.
pub(crate) fn face_edges(f: scx_brep::Face<'_>) -> impl Iterator<Item = Option<&EdgeShape>> {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| Some(u.edge().shape()))
}

/// The most of the heights `[lo, hi]` over a plane on the side `w` (the sign of a direction's
/// component along its normal), none where they lie wholly on the other; without a side, the
/// largest either way ([`pair_depth`], [`film_bound`]).
fn one_side(lo: f64, hi: f64, w: Option<f64>) -> f64 {
    match w {
        Some(w) if w > 0.0 => hi.max(0.0),
        Some(w) if w < 0.0 => (-lo).max(0.0),
        _ => lo.abs().max(hi.abs()),
    }
}

/// The refusal of a wall pinched to an edge of four fins, or of a solid not proved thinner
/// than the resolution, at `faces` (`a`'s face, then `b`'s).
fn thinner(faces: [FaceId; 2]) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces })
}

/// The refusal of a wall at `at` between `faces` that reads as one within the reach and is not
/// proved thinner than the resolution. A ball and a post that nearly touch may well leave one of
/// exactly the resolution, which stays, so nothing is said of its thickness: their faces are not
/// told apart there (PF11102). Any other pair is refused as before.
fn unproved(ops: Operands<'_>, faces: [FaceId; 2], at: Point3) -> BooleanError {
    let kinds = ops.a.face(faces[0]).zip(ops.b.face(faces[1]));
    let Some(kinds) =
        kinds.map(|(a, b)| [SurfaceKind::of(a.surface()), SurfaceKind::of(b.surface())])
    else {
        return thinner(faces);
    };
    if !matches!(
        kinds,
        [SurfaceKind::Sphere, SurfaceKind::Cylinder] | [SurfaceKind::Cylinder, SurfaceKind::Sphere]
    ) {
        return thinner(faces);
    }
    let size = Length::from_mm(ops.a.resolution().zone().mm());
    BooleanError::of_ssi(SsiError::Unresolved { at, size }, faces[0], faces[1], kinds)
}

/// Whether a convex edge lying on a planar face of the other side (inside it, or along its
/// boundary edge) dips through it past rounding, its operand's corner standing on the face's
/// material side, both planar faces beside it rising from it toward the face (`PF2867`): the
/// material of both operands between the edge and the face lies in the wedge of the two
/// faces' planes under the face's, a lump no thicker than the edge's depth, which the zone
/// bounds, and where
/// the selection makes it solid with both cells beside it void (the operands' own sides of
/// it, an intersection's) the build answers empty there, a lump removed whole: gone, as
/// the pin answers (Brett 12-12, `PF3173`; the strip cubes below the collapse offsets, the
/// corner of the turned cube 1e-7 to 5e-7 inside the other's face), recorded by the build
/// ([`Thin::lost`]), where the depth is proved under the zone: the pair with the lump's
/// depth, the largest of the lying piece's ends' heights under the face's plane with their
/// rounding (a line's height over a plane is affine along it, so largest at an end); infinite
/// for an edge that is not a line, whose deepest point is not proved (thin-review-2).
///
/// An edge beside a face that is the face's coincident partner, on the face within
/// rounding, not convex, with a face beside it falling away from the face (its material
/// reaching deeper than the edge), or with a face that is not a plane is not asked here. Nor
/// is one along the face's boundary edge where the material of both operands is proved to go
/// on from the edge past that boundary edge and over the face's plane ([`runs_on_past`],
/// PF7494): it is no lump.
///
/// Its work is nothing where the selection keeps the lump's cell or one beside it either
/// way the face could stand; else a foot on the face, and where the edge dips past rounding,
/// a foot and a normal on each face beside it and a convexity reading.
///
/// # Errors
///
/// The feet's errors.
fn dipped_corner(
    ops: Operands<'_>,
    ff: &FaceFace,
    l: &Lying,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([FaceId; 2], f64)>, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (own, other) = (ops.of(l.side), ops.of(l.side.other()));
    let edge = own.edge(l.edge).ok_or_else(defect)?;
    let beside: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let [f0, f1] = beside[..] else {
        return Ok(None);
    };
    let plane =
        |f: Option<scx_brep::Face<'_>>| f.is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
    if f0 == f1 || !plane(other.face(l.face)) || !plane(own.face(f0)) || !plane(own.face(f1)) {
        return Ok(None);
    }
    let pair = |f: FaceId| match l.side {
        Side::A => [f, l.face],
        Side::B => [l.face, f],
    };
    if ff
        .coincident
        .iter()
        .any(|c| c.faces == pair(f0) || c.faces == pair(f1))
    {
        return Ok(None);
    }
    // The cells: inside both operands (between the edge and the face), inside the face's
    // operand alone (past the edge's faces) and inside the edge's alone (past the face).
    let face_back = material_back(other, l.face)?;
    let (both, face_only, edge_only) = match l.side {
        Side::B => {
            let [front, back] = labels.face_cells(other, l.face)?;
            let (inside, outside) = if face_back {
                (back, front)
            } else {
                (front, back)
            };
            (
                inside.union(labels.tool),
                inside,
                outside.union(labels.tool),
            )
        }
        Side::A => {
            let [front, back] = labels.face_cells(own, f0)?;
            let (out, inn) = if material_back(own, f0)? {
                (front, back)
            } else {
                (back, front)
            };
            (inn.union(labels.tool), out.union(labels.tool), inn)
        }
    };
    let solid = |m: Membership| (rule.solid)(m);
    if !(solid(both) && !solid(face_only) && !solid(edge_only)) {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let t = l.t.mid();
    let at = curve.point(t);
    let Some(tangent) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(None);
    };
    let tangent = tangent.as_vec();
    let face = other.face(l.face).ok_or_else(defect)?;
    // perf: one foot on the face per lying piece inside it where the selection would lose
    // the lump (intersections with an edge on a face; PF2867).
    let (uv, foot, _) = surface_foot(face, l.side.other(), at, budget, stop)?;
    let Some(n) = face
        .surface()
        .normal(uv, [Approach::Above; 2])
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    // From the edge toward the face: the face's outside, where the edge stands inside it.
    let up = if face_back { n } else { -n };
    let depth = (foot - at).dot(up);
    if depth <= feet_rounding([face, own.face(f0).ok_or_else(defect)?], at) {
        return Ok(None);
    }
    // Each face beside the edge: its outside normal, and its direction away from the edge
    // square to it (the side of the other face's outside it lies on, the edge convex).
    let mut outs = Vec::with_capacity(2);
    for f in [f0, f1] {
        let beside = own.face(f).ok_or_else(defect)?;
        let (uv, _, _) = surface_foot(beside, l.side, at, budget, stop)?;
        let Some(nf) = beside
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        outs.push(if material_back(own, f)? { nf } else { -nf });
    }
    let [o0, o1] = outs[..] else {
        return Ok(None);
    };
    let away = |o: Vec3, other: Vec3| {
        let w = tangent.cross(o);
        if w.dot(other) > 0.0 { -w } else { w }
    };
    let aways = [away(o0, o1), away(o1, o0)];
    if aways.iter().any(|w| w.dot(up) < -NORMAL_ROUNDING) {
        return Ok(None);
    }
    if let Some(e) = l.along
        && runs_on_past(ops, l, e, at, (up, depth), aways, budget, stop)?
    {
        return Ok(None);
    }
    // perf: one convexity reading per lying edge that dips through its face past rounding
    // with a lump the selection would lose (PF2867).
    let convex = scx_bodyq::convex_at_param(own, l.edge, t, PARALLEL_ANGLE_RAD)
        .is_ok_and(|c| c == scx_bodyq::Convexity::Convex);
    if !convex {
        return Ok(None);
    }
    // The lump's depth: the lying piece's ends' heights under the face's plane, the most of
    // them with their rounding (thin-review-2: read at the middle alone it missed a tilted
    // edge's deeper end).
    let deepest = match (curve, face.surface()) {
        (scx_curve::Curve::Line(_), Surface::Plane(p)) => {
            let (o, pn) = (p.frame().origin(), p.frame().z().as_vec());
            let side = pn.dot(up);
            let own_face = own.face(f0).ok_or_else(defect)?;
            [l.t.min(), l.t.max()]
                .into_iter()
                .map(|t| {
                    let q = curve.point(t);
                    (o - q).dot(pn) * side + feet_rounding([face, own_face], q)
                })
                .fold(depth, f64::max)
        }
        _ => f64::INFINITY,
    };
    Ok(Some((pair(f0), deepest)))
}

/// Whether the lump under the plane of the other side's face `l.face` that the lying edge's
/// corner makes at `at`, `depth` under the plane against `up`, its two faces leaving the corner
/// along `aways`, is part of a body of the common material that goes on past the face's
/// straight boundary edge `e` and over the plane (PF7494). A box whose corner is put 0.0045
/// under a notch's floor at the floor's end, where the notch's side rises: the floor stops at
/// the corner and the box and the part go on under the side.
///
/// Proved by a straight run from `at` to a point over the plane that lies inside both operands
/// and that no face of either cuts ([`clear_of`]): all of it is then in both materials, so the
/// lump and that point are one piece. The run is taken in the section square to `e`, midway
/// between the directions that bound it: the wedge's two sides, the plane, the way to `e` (it
/// must pass `e` on the side the face does not lie on) and the face beyond `e`, which has to
/// rise from `e` past rounding (one level with the plane, a face split along `e`, leaves
/// nothing over it). It ends over the plane by twice what the operands' records of the two
/// edges leave open and the resolution, so the point stands clear of what they cannot tell
/// apart, and it crosses the plane farther than the resolution past `e`.
///
/// `false` wherever that is not proved: `e` not straight or not between two planar faces, no
/// such direction, a face cut or not decided, an end not proved inside. The lump is then
/// judged as any other.
// perf: only for a corner that dips through a face along the face's edge with a lump the
// selection would lose: a sign or a box for each face of both operands, and where none cuts
// the run, one point classified against each.
#[expect(
    clippy::too_many_arguments,
    reason = "the lump as its caller has read it"
)]
fn runs_on_past(
    ops: Operands<'_>,
    l: &Lying,
    e: EdgeId,
    at: Point3,
    (up, depth): (Vec3, f64),
    aways: [Vec3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (own, body) = (ops.of(l.side), ops.of(l.side.other()));
    let (Some(edge), Some(lying)) = (body.edge(e), own.edge(l.edge)) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(false);
    };
    let line = curve.as_line();
    let Some((o, d)) = line.and_then(|l| Some((l.origin(), l.direction().normalized()?.as_vec())))
    else {
        return Ok(false);
    };
    // The way each face beside the edge leaves it, square to it ([`Beside`]).
    let (mut within, mut beyond) = (None, None);
    for fin in edge.fins() {
        let Some(Surface::Plane(p)) = body.face(fin.face).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        let leaves = p.frame().z().as_vec().cross(d) * fin.sense.sign();
        let way = if fin.face == l.face {
            &mut within
        } else {
            &mut beyond
        };
        if way.replace(leaves).is_some() {
            return Ok(false);
        }
    }
    let (Some(within), Some(beyond)) = (within, beyond) else {
        return Ok(false);
    };
    if beyond.dot(up) <= NORMAL_ROUNDING {
        return Ok(false);
    }
    // The section square to `e`: away from the face, then up.
    let out = -within;
    let flat = |v: Vec3| Vec2::new(v.dot(out), v.dot(up));
    let to_edge = flat(o + d * (at - o).dot(d) - at);
    // Every direction here is level or rises, so they are in order by their cross products.
    let [w0, w1] = aways.map(flat);
    let (first, last) = if w0.cross(w1) > 0.0 {
        (w0, w1)
    } else {
        (w1, w0)
    };
    let level = Vec2::new(1.0, 0.0);
    let low = if level.cross(first) > 0.0 {
        first
    } else {
        level
    };
    let high = [last, flat(beyond)]
        .into_iter()
        .fold(to_edge, |h, w| if h.cross(w) < 0.0 { w } else { h });
    let (Some(low), Some(high)) = (low.normalized(), high.normalized()) else {
        return Ok(false);
    };
    let (low, high) = (low.as_vec(), high.as_vec());
    if low.cross(high) <= NORMAL_ROUNDING {
        return Ok(false);
    }
    let run = low + high;
    // `low` is level or rises and `high` rises, so the run does.
    let zone = ops.a.resolution().zone().mm();
    if run.x / run.y * depth - to_edge.x <= zone {
        return Ok(false);
    }
    let mm = |a: Option<Accuracy>| a.map_or(0.0, |a| a.length().mm());
    let held = |b: &Brep, e: scx_brep::Edge<'_>| {
        e.ends()
            .into_iter()
            .filter_map(|v| b.vertex(v))
            .map(|v| mm(crate::geom::recorded(v.accuracy())))
            .fold(mm(crate::geom::recorded(e.accuracy())), f64::max)
    };
    let over = 2.0 * (held(body, edge) + held(own, lying) + zone);
    let end = at + (out * run.x + up * run.y) * ((depth + over) / run.y);
    let beside: Vec<FaceId> = lying.fins().map(|f| f.face).collect();
    // The two faces beside the corner bound the wedge the run starts into.
    for (b, but) in [(body, &[][..]), (own, &beside[..])] {
        for f in b.faces().filter(|f| !but.contains(&f.id())) {
            stop.check()?;
            if !clear_of(f, at, end) {
                return Ok(false);
            }
        }
    }
    for b in [body, own] {
        match scx_bodyq::classify_point(b, end, budget, stop) {
            Ok(PointClass::In(r)) if b.region(r).is_some_and(scx_brep::Region::is_solid) => {}
            Err(BodyqError::Exhausted { limit }) => return Err(BooleanError::Exhausted { limit }),
            Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
            // on the boundary, outside, or not decided: not proved inside
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether the straight run from `a` to `b` is proved not to meet the face `f`: both ends on
/// one side of a planar face's plane past rounding, or on its two sides past rounding with
/// everywhere the crossing can be outside the face's loops ([`crossing_box`],
/// [`scx_brep::Face::side_of_cell`]); else, and for any other face, where the boxes stand apart.
pub(crate) fn clear_of(f: scx_brep::Face<'_>, a: Point3, b: Point3) -> bool {
    if let Surface::Plane(p) = f.surface() {
        let [ha, hb] = [a, b].map(|q| {
            let h = height_over(p.frame(), q);
            let room = feet_rounding([f, f], q);
            (h.lo > room, h.hi < -room, h)
        });
        match (ha, hb) {
            ((true, _, _), (true, _, _)) | ((_, true, _), (_, true, _)) => return true,
            ((true, _, ha), (_, true, hb)) | ((_, true, ha), (true, _, hb))
                if crossing_box(p.frame(), [a, b], [ha, hb])
                    .is_some_and(|cell| f.side_of_cell(cell) == Some(UvSide::Outside)) =>
            {
                return true;
            }
            _ => {}
        }
    }
    let run = scx_num::extent3d::Extent3d::spanning(a, b);
    run.zip(f.bounding_box())
        .is_some_and(|(r, f)| r.are_disjoint(&f, 0.0))
}

/// The axes of the plane `f` spans, as it evaluates them, and `q` from its origin, enclosed.
fn from_origin(f: &scx_num::frame::Frame, q: Point3) -> [Vec3<Ivl>; 3] {
    let o = f.origin();
    let d = Vec3::new(
        Ivl::from(q.x) - Ivl::from(o.x),
        Ivl::from(q.y) - Ivl::from(o.y),
        Ivl::from(q.z) - Ivl::from(o.z),
    );
    [
        f.x().as_vec().map(Ivl::from),
        f.y().as_vec().map(Ivl::from),
        d,
    ]
}

/// The height of `q` over the plane `f` spans, enclosed, along the product of its two axes (the
/// stored normal is square to them only to rounding, which a far origin makes a distance).
pub(crate) fn height_over(f: &scx_num::frame::Frame, q: Point3) -> Ivl {
    let [x, y, d] = from_origin(f, q);
    d.dot(x.cross(y))
}

/// A uv box holding the point where the run from `a` to `b`, `heights` over the plane `f` spans
/// and on its two sides, crosses it: the heights, the fraction of the run and the plane's
/// parameters there (its axes square and of unit length only to rounding) all enclosed, so a run
/// nearly along the plane, or a plane with a far origin, has a wide box and not a wrong point.
/// `None` where the box is not finite.
fn crossing_box(
    f: &scx_num::frame::Frame,
    [a, b]: [Point3; 2],
    [ha, hb]: [Ivl; 2],
) -> Option<scx_num::extent2d::Extent2d> {
    let [x, y, from] = from_origin(f, a);
    let [_, _, to] = from_origin(f, b);
    let along = ha / (ha - hb);
    let d = from + (to - from) * along;
    let (xx, xy, yy) = (x.dot(x), x.dot(y), y.dot(y));
    let (dx, dy) = (d.dot(x), d.dot(y));
    let det = xx * yy - xy * xy;
    let (u, v) = ((dx * yy - dy * xy) / det, (dy * xx - dx * xy) / det);
    scx_num::extent2d::Extent2d::from_corners(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi))
}

/// How far the planar face `f` stands from the plane `of` at most, with rounding, where that
/// is proved under `zone` (the resolution) everywhere: a planar face's distance from a plane
/// is affine on it, so it is largest on its boundary; every boundary edge a line (a straight
/// NURBS curve too, [`scx_curve::Curve::as_line`]), each end read, or a circle's arc, read at
/// its ends and its highest and lowest points on it (PF3261/PF3262). `None` at or
/// past the zone (nothing at or above the resolution is removed, Brett's sub-resolution
/// ruling (e)), and for any other surface or edge.
pub(crate) fn within_plane(of: &Surface, f: scx_brep::Face<'_>, zone: f64) -> Option<f64> {
    plane_off(of, f.surface(), face_edges(f), zone, false)
}

/// [`within_plane`] for a face of the Boolean's draft (a piece the selection drops,
/// thin-review-2: its offset proved where it lies, not over its operand face's extent); an
/// edge the draft does not hold yet is not proved. A piece of a cylinder or a cone, and one
/// bounded by circle arcs, is read too (PF3435, [`plane_off`]): a cylinder's end rim
/// leaning `2e-6`, `1e-6` under a block's top, intersected, drops the lens's wall piece and
/// its cap piece, bounded by the rim's arc.
///
/// A cylinder's piece across a parallel cylinder's face is read by the bound the strips are
/// read by ([`crate::classify::strip_gap`] over the piece's uv enclosure, PF3885): two
/// parallel cylinders overlapping 2e-6, intersected with a seam beside the touch's line, drop
/// the lens's two strips, each within that bound of the other's wall, so the lens is proved
/// under the zone and gone, as with the seam anywhere else.
pub(crate) fn piece_within_plane(
    of: &Surface,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    zone: f64,
) -> Option<f64> {
    plane_off(of, f.surface(), drafted_edges(f), zone, true).or_else(|| {
        let (Surface::Cylinder(c), Surface::Cylinder(_)) = (f.surface(), of) else {
            return None;
        };
        let (gap, _) = crate::classify::strip_gap(c, &f.uv_enclosure()?, of)?;
        (gap < zone).then_some(gap)
    })
}

/// The most the flat draft piece `f` stands off the wall `of`, a cylinder, with rounding, where
/// that is proved under `zone` (the resolution) everywhere (PF7222: a cylinder leaning 1e-10 to
/// 5e-7 along a block's side, cut from it, drops a strip of that side). `None` at or past the
/// zone, as [`piece_within_plane`], and for any other surface or edge.
///
/// The strip ends on the rulings where the wall stands the resolution `Z` off the side's plane.
/// The wall's normal leans there, so the strip's distance from the wall is less, by `Z^2 / R`:
/// 4e-12 at a radius of 25. That is under the rounding of coordinates 1000 mm out, so no
/// place is formed in them: the edges' stored numbers are taken from a point of the axis first,
/// and all from there on is enclosed ([`flat_off_wall`]). The enclosure is the wider, and the
/// strip not proved, from a radius between 100 and 150 on, and about an axis that leans to the
/// coordinate axes for a strip far along it from its origin: at a radius of 25 one 2000 along is
/// proved and one 4000 along is not.
pub(crate) fn flat_within_wall(
    of: &Surface,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    zone: f64,
) -> Option<f64> {
    let (Surface::Plane(p), Surface::Cylinder(c)) = (f.surface(), of) else {
        return None;
    };
    let mut ends = Vec::new();
    for shape in drafted_edges(f) {
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            return None;
        };
        ends.extend([interval.min(), interval.max()].map(|t| (curve, t)));
    }
    flat_off_wall(p, c, &ends).filter(|&gap| gap < zone)
}

/// The place at `t` on the straight `curve`, from `o`, enclosed: `o` is taken from the stored
/// points before anything is added to them, so what rounds is as large as the place's distance
/// from `o` and the line's own run, not as the coordinates. A NURBS curve's from its two control
/// points, not from [`scx_curve::Curve::as_line`]'s line, which is itself rounded. `None` for a
/// curve that is no line.
fn line_end_from(curve: &scx_curve::Curve, t: f64, o: Point3) -> Option<Vec3<Ivl>> {
    let line = curve.as_line()?;
    let from = |p: Point3| p.map(Ivl::from) - o.map(Ivl::from);
    let scx_curve::Curve::Nurbs(n) = curve else {
        return Some(from(line.origin()) + line.direction().map(Ivl::from) * Ivl::from(t));
    };
    let [p, q] = n.points() else { return None };
    let (p, q) = (Point3::from_array(*p), Point3::from_array(*q));
    let over = n.domain();
    let start = Ivl::from(over.min());
    let part = (Ivl::from(t) - start) / (Ivl::from(over.max()) - start);
    Some(from(p) + (q.map(Ivl::from) - p.map(Ivl::from)) * part)
}

/// The most the hull of the feet on the plane `p` of `ends` (each a straight edge and a parameter
/// on it) stands off the cylinder `c`, either way, no less than it by rounding; `None` for no
/// end, and for an edge that is no line.
///
/// The ends are read at their feet (an edge may stand off its face's plane within its
/// tolerance, [`plane_heights`]). The distance from the axis is convex: over the hull it is
/// largest at a corner. It is no less than the height over the plane of the axis at the point's
/// foot there; the feet lie between the corners' and that height is affine along the axis, so it
/// is least at an end of their range, or 0 where it changes sign. The greater of the two ways
/// off the radius bounds the hull.
///
/// Every step from the stored numbers on is an enclosure ([`Ivl`]), the places from the axis's
/// origin ([`line_end_from`]), the axis and the normal at their own lengths. The wall's section
/// is a circle only as nearly as its frame's axes are unit and square; how nearly these are is
/// added ([`section_off_round`]).
fn flat_off_wall(
    p: &scx_surface::Plane,
    c: &scx_surface::Cylinder,
    ends: &[(&scx_curve::Curve, f64)],
) -> Option<f64> {
    let o = c.frame().origin();
    let axis = c.frame().z().as_vec().map(Ivl::from);
    let n = p.frame().z().as_vec().map(Ivl::from);
    let level = (p.frame().origin().map(Ivl::from) - o.map(Ivl::from)).dot(n);
    let r = Ivl::from(c.radius().mm());
    let (mut far, mut lo, mut hi) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for &(curve, t) in ends {
        let x = line_end_from(curve, t, o)?;
        let foot = x - n * ((x.dot(n) - level) / n.norm_squared());
        far = far.max((foot.cross(axis).norm() / axis.norm()).hi);
        // the height over the plane of the axis at the foot there
        let along = foot.dot(axis) / axis.norm_squared();
        let h = (along * axis.dot(n) - level) / n.norm();
        (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
    }
    let near = if lo > 0.0 { lo } else { (-hi).max(0.0) };
    let off = (Ivl::from(far) - r).hi.max((r - Ivl::from(near)).hi);
    let bound = Ivl::from(off) + r * Ivl::from(section_off_round(c.frame()));
    (!ends.is_empty()).then_some(bound.hi)
}

/// The most the section, square to the z of `frame`, of a cylinder of radius 1 in it stands off
/// the circle of radius 1 along any ray from the axis, no less than it by rounding.
///
/// The cylinder's points are `x cos u + y sin u + v z` with the axes as stored, `y` as
/// [`Frame::y`](scx_num::frame::Frame::y) rounds it, so the section is the image of the unit
/// circle by the 3 x 2 matrix `[x, y]` less its part along `z`: it stands between that matrix's
/// two singular values `s` from the axis. Their squares are the eigenvalues of its Gram matrix
/// `G`, each within `e = max(|G11 - 1|, |G22 - 1|) + |G12|` of 1 (Gershgorin), so
/// `|s - 1| = |s^2 - 1| / (s + 1) <= e / (2 - e)`. No single axis's tolerance bounds this: `y`
/// is as long as `x` and `z` together make it, and rounded besides.
fn section_off_round(frame: &scx_num::frame::Frame) -> f64 {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|a| a.as_vec().map(Ivl::from));
    let along = z.norm_squared();
    let gram = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.dot(b) - a.dot(z) * b.dot(z) / along;
    let off_one = |a: Vec3<Ivl>| (gram(a, a) - Ivl::from(1.0)).mag();
    let e = Ivl::from(off_one(x).max(off_one(y))) + Ivl::from(gram(x, y).mag());
    (e / (Ivl::from(2.0) - e)).hi
}

/// The height of the place at `t` on `curve` over the wall `of`, enclosed: over a plane along its
/// normal, over a cylinder or a ball from its axis or centre less the radius, positive outside
/// whatever way the face looks. An enclosure off 0 proves the place's side of the wall as stored
/// (the plane its two axes span; a round one as far out of round as its frame's axes leave it,
/// [`section_off_round`], [`ball_off_round`]), and no foot is formed on it. `None` for any other
/// surface.
///
/// The place is taken from the wall's origin first ([`scx_curve::Curve::point_about`]), so what rounds is as
/// large as its distance from there, not as the coordinates.
pub(crate) fn height_over_wall(of: &Surface, curve: &scx_curve::Curve, t: f64) -> Option<Ivl> {
    let from = |o: Point3| curve.point_about(Ivl::from(t), o);
    let stored =
        |f: &scx_num::frame::Frame| [f.x(), f.y(), f.z()].map(|a| a.as_vec().map(Ivl::from));
    let round = |far: Ivl, r: f64, off: f64| {
        let off = (Ivl::from(r) * Ivl::from(off)).hi;
        far - Ivl::from(r) + Ivl::new(-off, off)
    };
    let h = match of {
        Surface::Plane(p) => {
            let [x, y, _] = stored(p.frame());
            let n = x.cross(y);
            from(p.frame().origin()).dot(n) / n.norm()
        }
        Surface::Cylinder(c) => {
            let [_, _, z] = stored(c.frame());
            let far = from(c.frame().origin()).cross(z).norm() / z.norm();
            round(far, c.radius().mm(), section_off_round(c.frame()))
        }
        Surface::Sphere(s) => {
            let far = from(s.frame().origin()).norm();
            round(far, s.radius().mm(), ball_off_round(s.frame()))
        }
        _ => return None,
    };
    h.is_finite().then_some(h)
}

/// The most a ball of radius 1 in `frame` stands off the sphere of radius 1 along any ray from its
/// centre, no less than it by rounding: [`section_off_round`]'s reading for the matrix of all three
/// axes as stored, `e` its Gram matrix's greatest row sum less the identity.
fn ball_off_round(frame: &scx_num::frame::Frame) -> f64 {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|a| a.as_vec().map(Ivl::from));
    let row = |a: Vec3<Ivl>, b: Vec3<Ivl>, c: Vec3<Ivl>| {
        let own = (a.norm_squared() - Ivl::from(1.0)).mag();
        (Ivl::from(own) + Ivl::from(a.dot(b).mag()) + Ivl::from(a.dot(c).mag())).hi
    };
    let e = Ivl::from(row(x, y, z).max(row(y, z, x)).max(row(z, x, y)));
    (e / (Ivl::from(2.0) - e)).hi
}

/// The edges bounding the draft face `f`, each `None` where it has no shape.
fn drafted_edges<'e>(
    f: scx_brep::Face<'e, scx_brep::Drafting<'e>>,
) -> impl Iterator<Item = Option<&'e EdgeShape>> {
    f.loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.edge().and_then(scx_brep::Edge::shape))
}

/// The heights of the planar draft face `f` (a piece the selection drops) over the plane `of`
/// ([`plane_heights`], read at its feet on its own plane), with that plane's unit normal: read
/// on one side of `of` where the film it bounds lies on one side only ([`Dropped::depth`]).
/// `None` for any other surface or edge.
pub(crate) fn piece_heights(
    of: &Surface,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
) -> Option<(Heights, Vec3)> {
    let (Surface::Plane(p), Surface::Plane(own)) = (of, f.surface()) else {
        return None;
    };
    let n = p.frame().z().as_vec();
    let h = plane_heights(p.frame().origin(), n, Some(own), drafted_edges(f))?;
    Some((h, n))
}

/// The heights over the plane through `o` square to the unit `n` of the draft face `f` (a
/// lump [`crate::lump`] reads, PF3270): a planar face's read at its feet on its own plane, a
/// cylinder's or a cone's piece by its boundary, its lines' ends and its circle and ellipse
/// arcs' extremes ([`plane_off`]'s `wide` reading: each ruling crosses the piece from
/// boundary to boundary, the height affine along it). `None` for any other surface or edge.
pub(crate) fn piece_heights_over(
    o: Point3,
    n: Vec3,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
) -> Option<Heights> {
    let onto = match f.surface() {
        Surface::Plane(own) => Some(own),
        Surface::Cylinder(_) | Surface::Cone(_) => None,
        _ => return None,
    };
    heights(o, n, onto, true, drafted_edges(f))
}

/// The most the planar `surface`, bounded by `edges`, stands off the plane `of`, read at the
/// edges' ends, with rounding, where under `zone` ([`within_plane`]).
///
/// `wide` ([`piece_within_plane`], PF3435) reads a cylinder's or a cone's piece too, and
/// circle and ellipse arcs among the edges. Each such surface is ruled by lines that cross the piece
/// from boundary to boundary, along which the height over the plane is affine, so the
/// height is largest in size on the boundary, as a plane's is. Along a circle or an ellipse
/// arc (each at angle `t`) the
/// height is the sinusoid `h_c + M cos(t - phi)` (read at `0`, `pi / 2` and `pi`, as
/// `touch_lens` reads it), largest in size at the arc's ends or at `phi` or `phi + pi` where
/// the arc holds them.
fn plane_off<'e>(
    of: &Surface,
    surface: &Surface,
    edges: impl Iterator<Item = Option<&'e EdgeShape>>,
    zone: f64,
    wide: bool,
) -> Option<f64> {
    let Surface::Plane(p) = of else {
        return None;
    };
    let onto = match surface {
        Surface::Plane(own) => Some(own),
        Surface::Cylinder(_) | Surface::Cone(_) if wide => None,
        _ => return None,
    };
    let h = heights(
        p.frame().origin(),
        p.frame().z().as_vec(),
        onto,
        wide,
        edges,
    )?;
    // The corners' heights are each a few roundings at the coordinates' magnitude.
    let bound = one_side(h.lo, h.hi, None) + h.rounding();
    (bound < zone).then_some(bound)
}

/// The heights over a plane of a planar region's boundary ([`plane_heights`]), and the
/// coordinates' largest magnitude there (what their rounding scales with).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Heights {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    reach: f64,
}

/// The rounding of heights read at coordinates of magnitude `reach` ([`Heights::rounding`]).
pub(crate) fn coordinate_rounding(reach: f64) -> f64 {
    COORD_ROUNDINGS * f64::EPSILON * reach
}

impl Heights {
    /// The heights' rounding: a few units in the last place at the coordinates' magnitude.
    pub(crate) fn rounding(&self) -> f64 {
        coordinate_rounding(self.reach)
    }
}

/// The lowest and highest heights over the plane through `o` square to the unit `n` of the
/// boundary `edges` of a planar region (or of any one edge's piece), read exactly: a line's at its ends (a straight NURBS curve too,
/// [`scx_curve::Curve::as_line`]), a circle's arc at its ends and at the circle's highest and
/// lowest points where they lie on it. A height over a plane is affine on a planar region, so
/// these bound it over the whole region. `None` for any other edge, or none.
///
/// `onto`, the region's own plane: each boundary point is read at its foot there. An edge of
/// a region may stand off it within its tolerance (a piece of a block's face bounded by a
/// pin cap's rim lying on it, 1.6e-6 to 1.001e-5 off it); the region's heights are its own
/// plane's, not its edges' (cap-review-4 FIX 2: such a piece read 5.6e-15 off the cap's plane
/// by its rim, and was dropped as a sheet under the resolution). The foot is affine in the
/// point, so the arc's extremes stay where they are read.
pub(crate) fn plane_heights<'e>(
    o: Point3,
    n: Vec3,
    onto: Option<&scx_surface::Plane>,
    edges: impl Iterator<Item = Option<&'e EdgeShape>>,
) -> Option<Heights> {
    heights(o, n, onto, false, edges)
}

/// [`plane_heights`], and with `ellipses` (a piece [`piece_within_plane`] reads, PF3435) an
/// ellipse's arc too: its height is the sinusoid `A + B cos t + C sin t` as a circle's is, its
/// terms read at `0`, `pi / 2` and `pi` (as `touch_lens` reads it).
fn heights<'e>(
    o: Point3,
    n: Vec3,
    onto: Option<&scx_surface::Plane>,
    ellipses: bool,
    edges: impl Iterator<Item = Option<&'e EdgeShape>>,
) -> Option<Heights> {
    let mut h = Heights {
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
        reach: 0.0,
    };
    // The height of the foot on `onto` (`q`, unit `m`) of `x`: `n . (x - o) - (n . m) m . (x
    // - q)`; of a direction, its part along `n` less `(n . m)` times its part along `m`.
    let (q, m) = onto.map_or((o, Vec3::new(0.0, 0.0, 0.0)), |k| {
        (k.frame().origin(), k.frame().z().as_vec())
    });
    let k = n.dot(m);
    let height = |x: Point3| (x - o).dot(n) - k * (x - q).dot(m);
    let along = |v: Vec3| v.dot(n) - k * v.dot(m);
    let at = |h: &mut Heights, q: f64| {
        h.lo = h.lo.min(q);
        h.hi = h.hi.max(q);
    };
    for shape in edges {
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            return None;
        };
        let ends = [interval.min(), interval.max()];
        // An arc (a cap's rim, PF3261/PF3262): its height over the plane is `h(t) = A +
        // B cos t + C sin t`, so its extremes over the arc are at an end or at the circle's
        // highest or lowest point, `A +- (B^2 + C^2)^(1/2)` at `atan2(C, B)` and half a turn
        // on, where that angle lies on the arc (with its rounding).
        // perf: one atan2 per arc.
        let arc = match curve {
            scx_curve::Curve::Circle(k) => {
                let f = k.frame();
                let r = k.radius().mm();
                let mid = f.origin();
                Some((
                    height(mid),
                    r * along(f.x().as_vec()),
                    r * k.sense().sign() * along(f.y().as_vec()),
                    mid.x.abs().max(mid.y.abs()).max(mid.z.abs()) + r,
                ))
            }
            scx_curve::Curve::Ellipse(e) if ellipses => {
                let [p0, p1, p2] =
                    [0.0, 0.5 * core::f64::consts::PI, core::f64::consts::PI].map(|t| e.point(t));
                let mid = p0 + (p2 - p0) * 0.5;
                let (h0, h1, h2) = (height(p0), height(p1), height(p2));
                let a = 0.5 * (h0 + h2);
                let r = (p0 - mid).length().max((p1 - mid).length());
                Some((
                    a,
                    h0 - a,
                    h1 - a,
                    mid.x.abs().max(mid.y.abs()).max(mid.z.abs()) + r,
                ))
            }
            _ => None,
        };
        if let Some((a, b, c, reach)) = arc {
            let swing = scx_num::fmath::hypot(b, c);
            let top = scx_num::fmath::atan2(c, b);
            let turn = core::f64::consts::TAU;
            let slack = 4.0 * f64::EPSILON * ends[0].abs().max(ends[1].abs()).max(turn);
            for (t, y) in [(top, a + swing), (top + core::f64::consts::PI, a - swing)] {
                let k = ((ends[0] - slack - t) / turn).ceil();
                if t + turn * k <= ends[1] + slack {
                    at(&mut h, y);
                }
            }
            h.reach = h.reach.max(reach);
            for t in ends {
                let x = curve.point(t);
                at(&mut h, height(x));
                h.reach = h.reach.max(x.x.abs()).max(x.y.abs()).max(x.z.abs());
            }
            continue;
        }
        let line = curve.as_line()?;
        for t in ends {
            let x = line.point(t);
            at(&mut h, height(x));
            h.reach = h.reach.max(x.x.abs()).max(x.y.abs()).max(x.z.abs());
        }
    }
    (h.lo <= h.hi).then_some(h)
}

/// Below this offset of two feet along a normal is their rounding: a few units in the last
/// place of the coordinates of `at`, where the feet are taken, and of the analytic surfaces'
/// frame origins; and, where either face is a NURBS or procedural surface, whose foot is an
/// iterative inversion's, `EPS_REL` relative to the faces' own size (the pin's
/// `SM_EFF_ZERO`). Not relative to the distance from the origin, which read a lens 1e-6 thick
/// a million out as rounding and lost it (`MR1q`, 74 §106).
///
/// PF2924: a plane's, cylinder's, cone's, sphere's or torus's foot is a closed form (its
/// `invert`), a few roundings of its operands: the point and the frame's origin, the
/// distance between them standing within the sum of their magnitudes. A lens of two such
/// faces deeper than that is a lens, however much thinner than `EPS_REL` of their size (two
/// r5 balls 1e-11 into one another, PF2915).
pub(crate) fn feet_rounding(faces: [scx_brep::Face<'_>; 2], at: Point3) -> f64 {
    let mut origins = 0.0_f64;
    let mut iterative = false;
    for f in faces {
        match closed_form_origin(f.surface()) {
            Some(o) => origins = origins.max(inf_norm(o)),
            None => iterative = true,
        }
    }
    let coords = coords_rounding(inf_norm(at), origins);
    if !iterative {
        return coords;
    }
    let size = faces
        .into_iter()
        .filter_map(scx_brep::Face::bounding_box)
        .map(|b| {
            let d = b.size();
            d.x.max(d.y).max(d.z)
        })
        .fold(1.0_f64, f64::max);
    EPS_REL * size + coords
}

/// The largest coordinate magnitude of `p`.
pub(crate) fn inf_norm(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The frame origin of a closed-form surface (a plane, cylinder, cone, sphere or torus),
/// whose foot is its `invert`, a few roundings of the point and the origin (PF2924); `None`
/// for a NURBS or procedural surface (and any kind to come), whose foot is an iterative
/// inversion's.
pub(crate) fn closed_form_origin(s: &Surface) -> Option<Point3> {
    match s {
        Surface::Plane(k) => Some(k.frame().origin()),
        Surface::Cylinder(k) => Some(k.frame().origin()),
        Surface::Cone(k) => Some(k.frame().origin()),
        Surface::Sphere(k) => Some(k.frame().origin()),
        Surface::Torus(k) => Some(k.frame().origin()),
        _ => None,
    }
}

/// The frame origin of a closed-form curve (a line or a conic), whose crossing with a
/// closed-form surface is a closed form; `None` for a NURBS curve (and any kind to come),
/// whose crossings are solved iteratively (PF3793).
pub(crate) fn closed_form_curve_origin(c: &scx_curve::Curve) -> Option<Point3> {
    use scx_curve::Curve;
    match c {
        Curve::Line(k) => Some(k.origin()),
        Curve::Circle(k) => Some(k.frame().origin()),
        Curve::Ellipse(k) => Some(k.frame().origin()),
        Curve::Parabola(k) => Some(k.frame().origin()),
        Curve::Hyperbola(k) => Some(k.frame().origin()),
        _ => None,
    }
}

/// The rounding of a closed form's point: a few units in the last place of its coordinates
/// (`at` their largest magnitude) and of the frames' origins (`origins` likewise),
/// [`COORD_ROUNDINGS`] of each, as [`feet_rounding`] reads two closed-form feet.
pub(crate) fn coords_rounding(at: f64, origins: f64) -> f64 {
    COORD_ROUNDINGS * f64::EPSILON * (at + 2.0 * origins)
}

/// Whether the selection could lose a solid sliver between `faces`, however the two surfaces
/// lie (the cells test of [`lost_sliver`], no foot taken).
pub(crate) fn may_lose(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    rule: &Rule<'_>,
    labels: Labels<'_>,
) -> Result<bool, BooleanError> {
    let front_back = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    Ok([(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, toward)| {
            let [below, between, above] =
                slab(labels, front_back, b_back, s, toward).map(|m| (rule.solid)(m));
            between && !below && !above
        }))
}

/// Whether a film between a coincident pair, its normals agreeing or not (`same`), would be a
/// solid between two voids of the selection on either side: what the build leaves out where it
/// makes the pair one place. By the cells alone: a kept face elsewhere of the film's kind settles
/// whether that is refused ([`lost_sliver`]'s `kept`), never whether something is left out.
pub(crate) fn leaves_out(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    same: bool,
    rule: &Rule<'_>,
    labels: Labels<'_>,
) -> Result<bool, BooleanError> {
    let front_back = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    Ok([1.0, -1.0].into_iter().any(|s| {
        let [below, between, above] =
            slab(labels, front_back, b_back, s, same).map(|m| (rule.solid)(m));
        between && !below && !above
    }))
}

/// Where a coincident pair is asked, in `a`'s parameters: at its first polygon ([`across`],
/// the two faces the `same` surface or not), or at the points known beside a region with no
/// outline of its own.
pub(crate) fn coincident_at(c: &Coincidence, same: bool) -> Vec<Point2> {
    match c.shared.first() {
        Some(SharedRegion::Polygon(o)) => across(&o.on_a, same),
        Some(SharedRegion::InBothFaces(at)) => at.iter().map(|[a, _]| *a).collect(),
        None => Vec::new(),
    }
}

/// Where in the convex polygon `poly` a coincident pair is asked: its centroid, and unless the
/// two faces are the `same` surface, halfway from there to each corner.
fn across(poly: &[Point2], same: bool) -> Vec<Point2> {
    let Some(mid) = scx_ssi::analytic::centroid(poly) else {
        return Vec::new();
    };
    let corners = if same { &[][..] } else { poly };
    let toward = corners
        .iter()
        .map(|q| Point2::new(0.5 * (mid.x + q.x), 0.5 * (mid.y + q.y)));
    core::iter::once(mid).chain(toward).collect()
}

/// What a point [`thin_at_contacts`] asks stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Asked {
    /// A touch point, or a point of a coincident pair: a sliver whose solid is kept
    /// elsewhere passes.
    Point,
    /// The middle of a tangent section: a wall between two voids is pinched to an edge.
    Section,
    /// The middle of an edge lying on a face of the other side, the edge's unit tangent
    /// there: as a section where the faces are tangent at the feet. With the edge's use by
    /// the face beside it on its own side, and the other face's boundary edge it runs along
    /// when it does ([`Beside`]).
    Lying(Vec3, Option<Beside>),
}

/// The readings of one straight contact (a tangent section, or a lying piece with a face
/// beside it) at its start, middle and end (PF3385): at each, the depth of the wall kept
/// elsewhere where read as one; less than nothing (`-by`) where the surfaces stand past each
/// other by `by` on the side where nothing is lost ([`Reading::Beyond`]); the film and the
/// feet's rounding where they stand within that ([`Reading::Within`]); `None` where not read
/// or read by nothing that bounds the height ([`Self::height`]). `wall` where a wall was read
/// at one of them, `mid_wall` where at its middle. The heights are signed, so the slope bound
/// below holds for them as they are.
struct Along {
    faces: [FaceId; 2],
    section: bool,
    more: f64,
    /// How much the wall may stand above the lines through its readings ([`line_bend`]).
    bend: f64,
    depth: [Option<f64>; 3],
    /// What the feet's rounding adds to each reading of `depth`.
    rounding: [f64; 3],
    wall: bool,
    mid_wall: bool,
    /// Where it was read, at its middle once read there.
    at: Point3,
}

impl Along {
    /// The upper bound `reading` gives on the wall's signed height where it was taken, if it
    /// gives one: a wall of a kind kept elsewhere (`kept`), its depth; standing past on the
    /// side where nothing is lost, `-by`; within the film and the feet's rounding, that. Any
    /// other reading is decided before the feet's distance is used (the cells, the normals'
    /// turn, an abut, no bend or normal) or reads something other than this wall (a sliver
    /// kept nowhere, a film, a pinch), so it bounds nothing there (thin-review-5): `None`,
    /// and [`Self::bound`] falls back to the middle and `more`.
    fn height(reading: Reading, kept: impl Fn(Membership) -> bool) -> Option<f64> {
        match reading {
            Reading::Lost { kind, depth, .. } if kept(kind) => Some(depth),
            Reading::Beyond { by } => Some(-by),
            Reading::Within { height } => Some(height),
            Reading::Clear
            | Reading::Lost { .. }
            | Reading::Film { .. }
            | Reading::Pinched { .. } => None,
        }
    }

    /// A bound on the wall's depth all along the contact, `more` bounding how much deeper
    /// than at its middle it may be anywhere along it ([`line_spread`], or a tangent
    /// section's spread): the middle's depth plus `more`; and, read at both ends too, the
    /// smaller bound of the two halves. On a half of length `h` the wall's height off the
    /// face changes by at most `L` per mm, `L h <= more`, so at a point `x` from its end it
    /// is at most `min(w_end + L x, w_mid + L (h - x))`, whose largest is where the two meet:
    /// `(w_end + w_mid + L h) / 2`, a bound wherever they meet or not. Read at all three, it is
    /// also at most the largest reading plus `bend` (PF3439, [`line_bend`]): a height bounded
    /// at the ends of a half stands at most `bend` above the chord between them, which the
    /// larger end bounds. That holds where the lean does not, a wall that curves along the
    /// contact (filleted boxes 1e-4 apart: 0 at one end, a quarter at the middle, 2.5e-7 at
    /// the other, the lean's `more` 5e-4).
    fn bound(&self, more: f64) -> f64 {
        self.bound_of(self.depth, more)
    }

    /// [`Self::bound`] of the distances as they were read, each reading less what its own
    /// feet's rounding adds to it: what a nominal distance is held to, not a proof.
    fn nominal(&self, more: f64) -> f64 {
        let mut read = self.depth;
        for (d, r) in read.iter_mut().zip(self.rounding) {
            *d = d.map(|d| d - r);
        }
        self.bound_of(read, more)
    }

    fn bound_of(&self, [start, mid, end]: [Option<f64>; 3], more: f64) -> f64 {
        let Some(mid) = mid else {
            return f64::INFINITY;
        };
        let whole = mid + more;
        match (start, end) {
            (Some(s), Some(e)) => whole
                .min(0.5 * (s.max(e) + mid + more))
                .min(s.max(e).max(mid) + self.bend),
            _ => whole,
        }
    }
}

/// An edge lying along a boundary edge of a face of the other side (`PF1647`): the edge's
/// `side`, the sense of its use by the face beside it on that side (`own`), and the other
/// face's boundary edge it runs along with the sense of that face's use of it (`other`).
/// A use leaves into its face along `sense (N x T)` (`N` the surface's natural normal, `T`
/// the edge curve's tangent, as [`crate::stop::side`] reads it): two faces that leave the
/// line opposite ways abut there, one on each side of it, and no wall lies between them.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Beside {
    side: Side,
    own: Sense,
    edge: EdgeId,
    other: Sense,
}

/// Whether two surfaces an edge lies on could be tangent along it by the test the feet
/// would make, read exactly and before any foot (`PF506b`), so that flush and crossing
/// pairs take none. One surface on both sides stands apart nowhere (a part less itself).
/// A plane's normal is its frame's axis and turns by nothing; a cylinder's is square to its
/// axis everywhere and turns by at most the zone over its radius: two planes whose normals
/// disagree, or a plane whose normal leans off square to a cylinder's axis by more than
/// that, cross at an angle wherever the feet would fall. `true` otherwise, for the feet to
/// settle.
fn may_be_tangent(a: &Surface, b: &Surface, zone: f64) -> bool {
    if a == b {
        return false;
    }
    let plane_cylinder = |p: &scx_surface::Plane, c: &scx_surface::Cylinder| {
        p.frame().z().as_vec().dot(c.frame().z().as_vec()).abs()
            <= zone / c.radius().mm() + NORMAL_ROUNDING
    };
    match (a, b) {
        (Surface::Plane(pa), Surface::Plane(pb)) => {
            pa.frame()
                .z()
                .as_vec()
                .cross(pb.frame().z().as_vec())
                .length()
                <= NORMAL_ROUNDING
        }
        (Surface::Plane(p), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Plane(p)) => {
            plane_cylinder(p, c)
        }
        _ => true,
    }
}

/// The cells below, between and above two surfaces at a contact, each as the membership it
/// adds: `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
/// (`toward`) or against it. `a`'s face has the cells `[front, back]` either side; `b`'s
/// material is behind its face where `b_back`. A cell is `a`'s side of its face, the tool
/// added where it is on `b`'s material side.
pub(crate) fn slab(
    labels: Labels<'_>,
    [front, back]: [Membership; 2],
    b_back: bool,
    s: f64,
    toward: bool,
) -> [Membership; 3] {
    let cell = |h: f64| -> Membership {
        let m = if h > 0.0 { front } else { back };
        let in_front_of_b = ((h - s) > 0.0) == toward;
        if in_front_of_b == b_back {
            m
        } else {
            m.union(labels.tool)
        }
    };
    let (lo, hi) = (s.min(0.0), s.max(0.0));
    let width = hi - lo;
    [cell(lo - width), cell(0.5 * (lo + hi)), cell(hi + width)]
}

/// Whether the selection would lose a solid sliver at `at` between `faces`. The cells
/// are read first for each way the surfaces could lie (which crosses which, normals with or
/// against each other): where none loses a solid (a union, or a subtraction that keeps the
/// rest of the wall, `kept` answering so; at a tangent section it never does) the feet are
/// not taken. Surfaces no farther apart than `film` (beyond rounding) have no sliver between
/// them: the proved distance of the faces from the surfaces they were read as, 0 for faces
/// compared as they are. `net` is two nets' film proved for the pieces `at` is on
/// ([`crate::film`]), which no closed form ([`film_bound`]) reads.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
fn lost_sliver(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    at: Point3,
    asked: Asked,
    pair: bool,
    (film, net): (f64, Option<NetRead>),
    leans: bool,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reading, BooleanError> {
    let [front, back] = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    // With `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
    // (`toward`) or against it: whether the cell between is solid, those either side void,
    // and no kept face bounds a solid cell of the between cell's kind (a wall thinned to the
    // resolution at a contact is one solid with the rest of its cell, and kept).
    let lost_as = |s: f64, toward: bool| {
        let [below, between, above] = slab(labels, [front, back], b_back, s, toward);
        let solid = |m: Membership| (rule.solid)(m);
        (solid(between) && !solid(below) && !solid(above) && !kept(between)).then_some(between)
    };
    let lost = |s: f64, toward: bool| lost_as(s, toward).is_some();
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, toward)| lost(s, toward))
    {
        return Ok(Reading::Clear);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return Err(defect());
    };
    let zone = ops.a.resolution().zone().mm();
    // A plane's lean off square to a cylinder's axis is the line leaning off the plane along
    // it where the caller bounds that (`leans`): the feet's turn about the line decides.
    let planes = matches!(
        (face_a.surface(), face_b.surface()),
        (Surface::Plane(_), Surface::Plane(_))
    );
    if matches!(asked, Asked::Lying(..))
        && (!leans || planes)
        && !may_be_tangent(face_a.surface(), face_b.surface(), zone)
    {
        return Ok(Reading::Clear);
    }
    // Two planes an edge lies on (parallel, as `may_be_tangent` left them): their feet are
    // the point's projections and their normals their frames' axes, read exactly with no
    // inversion; a plane turns by nothing, so no bend is read.
    let planes = match (asked, face_a.surface(), face_b.surface()) {
        (Asked::Lying(..), Surface::Plane(pa), Surface::Plane(pb)) => Some((pa, pb)),
        _ => None,
    };
    let (na, nb, at_a, at_b) = if let Some((pa, pb)) = planes {
        let foot = |p: &scx_surface::Plane| {
            let n = p.frame().z().as_vec();
            (n, at - n * (at - p.frame().origin()).dot(n))
        };
        let ((na, at_a), (nb, at_b)) = (foot(pa), foot(pb));
        (na, nb, at_a, at_b)
    } else {
        // The surfaces' feet only: where they lie against their faces is not read.
        let (uv_a, at_a, _) = surface_foot(face_a, Side::A, at, budget, stop)?;
        let (uv_b, at_b, _) = surface_foot(face_b, Side::B, at, budget, stop)?;
        let normal = |face: scx_brep::Face<'_>, uv| {
            face.surface()
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec)
        };
        // No normal (a cone's apex): nothing to read, as stage 4 read nothing.
        let (Some(na), Some(nb)) = (normal(face_a, uv_a), normal(face_b, uv_b)) else {
            return Ok(Reading::Clear);
        };
        if let Asked::Lying(tangent, _) = asked {
            // Tangent where the normals at the feet agree within what the feet's distance
            // along the line, at most the zone, turns them by (each surface's largest
            // curvature times the zone), plus rounding: else the faces cross at an angle there
            // and stand as no sliver.
            let bend = |face: scx_brep::Face<'_>, uv| {
                face.surface()
                    .normal_curvature(uv, [Approach::Above; 2], tangent)
                    .map(|b| b.largest)
            };
            let (Some(ka), Some(kb)) = (bend(face_a, uv_a), bend(face_b, uv_b)) else {
                return Ok(Reading::Clear);
            };
            // Where the caller bounds the wall along a straight piece by its leans (`leans`,
            // [`Along`]), the normals' turn about the line alone is read: a turn about a
            // direction square to it is the surfaces leaning apart along the line, a wedge
            // the bound along it holds (a rod tilted across a block's top, thin-review-4 R1).
            let turn = na.cross(nb);
            let turn = if leans {
                turn.dot(tangent).abs()
            } else {
                turn.length()
            };
            if turn > (ka + kb) * zone + NORMAL_ROUNDING {
                return Ok(Reading::Clear);
            }
        }
        (na, nb, at_a, at_b)
    };
    // perf: one curve inversion per edge lying along the other face's edge that passes the
    // cells test (PF1647).
    if let Asked::Lying(tangent, Some(beside)) = asked
        && abut(ops, beside, tangent, at, [na, nb], budget, stop)?
    {
        return Ok(Reading::Clear);
    }
    let s = (at_b - at_a).dot(na);
    let toward = na.dot(nb) > 0.0;
    // The film between a coincident pair (PF2684: a counterbore's ring over a pilot hole its
    // inner wall is a copy of, 4.6e-10 off axis). Here the edge lies inside its partner face
    // and stands within the zone of it. Where, in either order, the wall between is of one
    // operand's material alone (one bit of the cell: a film of two operands' material is a
    // lens, read on as below) and stands between two voids of the result, and the two
    // surfaces are proved within the zone of each other over the whole of `b`'s face, the
    // copies are one surface to the resolution: the result is the one built for them exactly
    // on one another, the film dropped. The build answers for what that drops ([`Film`]).
    if pair && s.abs() <= zone {
        let h = if s == 0.0 { 1.0 } else { s };
        let walls = [lost_as(h, toward), lost_as(-h, toward)];
        let owner = walls.into_iter().flatten().next();
        let single = owner
            .filter(|m| m.bits().is_power_of_two() && walls.into_iter().flatten().all(|w| w == *m));
        // A net's bound is only from above, so it says how thick the film may be, not that there
        // is one: there is where the nets stand apart past the feet's rounding, here or inside
        // their pieces ([`crate::film`]); else they are in contact, read as `Within` below.
        let read = face_b
            .bounding_box()
            .and_then(|x| film_bound(ops, face_a.surface(), face_b.surface(), &x, None))
            .or_else(|| {
                let off = film + feet_rounding([face_a, face_b], at);
                let n = net.filter(|n| n.apart || s.abs() > off)?;
                Some(FilmBound {
                    bound: n.bound,
                    rounding: 0.0,
                })
            });
        // Two copies within their feet's rounding over the whole pair (the bound less its own
        // rounding, PF2924) stand apart nowhere: no film, nothing dropped (as the rounding
        // below passes one at the point asked).
        if read.is_some_and(|f| f.bound - f.rounding <= film + feet_rounding([face_a, face_b], at))
        {
            return Ok(Reading::Clear);
        }
        let bound = read.map(|f| f.bound);
        if let (Some(m), Some(bound)) = (single, bound)
            && bound <= zone
        {
            let owner = if m == labels.tool { Side::B } else { Side::A };
            return Ok(Reading::Film { owner, bound });
        }
    }
    // Below this `s` is the feet's rounding. What a net was proved within of the surface it
    // was read as says no more than that of a film beside it, so `film` (0 for surfaces
    // compared as they are) passes too.
    let rounding = feet_rounding([face_a, face_b], at);
    if s.abs() <= film + rounding {
        return Ok(Reading::Within {
            height: film + rounding,
        });
    }
    // PF7694: a ball and a plane that touch at one point do so because their cap is proved thinner
    // than the zone ([`scx_ssi::analytic::ball_at_plane`]): that proof, not the feet's rounding on
    // top of it, says how deep the cap is.
    let told = match (asked, face_a.surface(), face_b.surface()) {
        (Asked::Point, Surface::Sphere(k), Surface::Plane(p))
        | (Asked::Point, Surface::Plane(p), Surface::Sphere(k))
            if !pair =>
        {
            match ball_at_plane(
                k,
                p,
                ops.coincidence(face_a.accuracy(), face_b.accuracy()),
                zone,
            ) {
                BallAtPlane::Touch { depth } if depth.is_positive() => Some(depth.hi),
                _ => None,
            }
        }
        _ => None,
    };
    Ok(match lost_as(s, toward) {
        Some(kind) => Reading::Lost {
            kind,
            depth: told.unwrap_or_else(|| s.abs() + rounding),
            // The side of `a`'s surface `b`'s stands on here, where `b` standing on the other
            // side at the same distance loses no solid (one side of a crossing only).
            side: (!lost(-s, toward)).then(|| na * s.signum()),
        },
        // On the side where nothing is lost, past where it would be a wall the other way
        // (PF3385, thin-review-4 R1): by `|s|` less the rounding.
        None if lost(-s, toward) => Reading::Beyond {
            by: s.abs() - rounding,
        },
        None => Reading::Clear,
    })
}

/// What [`lost_sliver`] read at a contact.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Reading {
    /// No sliver lost.
    Clear,
    /// No sliver lost: the surfaces stand within `height` of each other where read (the film
    /// and the feet's rounding), a bound on a wall's height there ([`Along::height`]).
    Within { height: f64 },
    /// No sliver lost: the surfaces stand at least `by` past each other on the side where
    /// nothing is lost, where the other way round they would bound a wall (a straight
    /// contact's wall read over its length, [`Along`], PF3385).
    Beyond { by: f64 },
    /// A solid sliver of cell `kind` lost, `depth` thick where read (`|s|` and the feet's
    /// rounding): gone where its kind is kept nowhere and it is under the resolution, else a
    /// wall pinched to an edge (PF3173).
    Lost {
        kind: Membership,
        depth: f64,
        /// The direction from `a`'s surface toward `b`'s at the read, where only that side
        /// loses a solid ([`pair_depth`]).
        side: Option<Vec3>,
    },
    /// A wall pinched to an edge of four fins at a convex edge lying on a face
    /// ([`pinched_corner`]), at most `depth` thick at the edge along the whole lying piece
    /// (infinite where not proved): built pinched under the resolution (PF3319), else refused.
    Pinched { depth: f64 },
    /// The film between a coincident pair, or between a planar face and the plane a convex
    /// edge of its operand lies on ([`pinched_corner`]), of one operand's material alone
    /// (`owner`'s), proved no thicker than `bound` over the whole of the pair: built as the
    /// copies on one another, the film dropped ([`Film`]).
    Film { owner: Side, bound: f64 },
}

/// What the build may drop between coincident pairs (`a`'s face, then `b`'s): the films
/// [`thin_at_contacts`] records ([`Film`]); the pairs with a wall between two voids
/// (`walls`: those films, and the films [`crate::removed::films`] reads as opened) or a gap
/// between two solids (`gaps`: read as closed) somewhere. Their dropped pieces are held to
/// the result's connectivity ([`sheets`], [`sheets_held`], PF2784). Of those, the pairs of
/// lone pieces alone (`lone`: a piece lying on a face of the other side, no coincident pair
/// or strip, PF2783's reading) are held only against a lump or shell removed whole
/// (`PF2867`).
/// `lost` holds each pair (`a`'s face, then `b`'s) at which a solid proved thinner than the
/// resolution, of a kind no kept face bounds, was read lost, in the order read: gone, built
/// without and recorded by the build (Brett 12-12, PF3173).
#[derive(Debug, Default)]
pub(crate) struct Thin {
    pub(crate) films: Vec<Film>,
    pub(crate) walls: BTreeSet<[FaceId; 2]>,
    pub(crate) gaps: BTreeSet<[FaceId; 2]>,
    pub(crate) lone: BTreeSet<[FaceId; 2]>,
    pub(crate) lost: Vec<[FaceId; 2]>,
    /// For each pair whose film [`crate::removed::films`] read left out on one side of the
    /// planes' crossing only (`true` for a wall opened, `false` for a gap closed), the
    /// direction from `a`'s plane toward `b`'s on that side ([`crate::removed::Film::toward`]):
    /// a dropped piece's sheet removes only what lies there ([`Dropped::depth`]).
    pub(crate) toward: BTreeMap<([FaceId; 2], bool), Vec3>,
    /// Each coincident plane pair's proved depth of the solid read lost between it on one
    /// side of the planes' crossing ([`pair_depth`] with a side), the largest read: a sheet
    /// dropped on that pair is proved under the zone by it (PF3261/PF3262).
    pub(crate) depths: BTreeMap<[FaceId; 2], f64>,
    /// Each coincident pair whose film is proved within the coincidence reach stage 4 read the
    /// pair at, but not under the zone, with that proved depth, the largest read (PF4881): the
    /// pair is one place, so a sheet dropped on it is proved by the reach, and the solid
    /// recorded at that depth, not the zone. Also each pinched pair whose wall's nominal
    /// readings bound it within that reach ([`Along::nominal`], PF8251), with its proved depth,
    /// which their rounding may put past the reach: the solid is recorded at that depth.
    pub(crate) at_reach: BTreeMap<[FaceId; 2], f64>,
    /// Each pair (`a`'s face, then `b`'s) at whose tangent section a wall kept elsewhere,
    /// proved thinner than the resolution along it, is pinched to an edge of four fins: built
    /// so (D5), its pieces named and the result recording it (Brett 12-12 ruling (b),
    /// PF3319), with every contact the wall was read at, each once.
    pub(crate) pinched: Vec<([FaceId; 2], Vec<Seat>)>,
}

/// A contact of stage 4 a wall is pinched at, or a lens read along.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Seat {
    /// A tangent section, by its place in [`FaceFace::sections`].
    Section(usize),
    /// A piece of an edge lying along the other side's face, by its place in
    /// [`FaceFace::lying`].
    Lying(usize),
    /// Any other: a coincident pair's film, a corner's edge. No lens is read there.
    Other,
}

impl Thin {
    /// A wall pinched at `faces`, recorded once (PF3319).
    fn pinch(&mut self, faces: [FaceId; 2], at: Seat) {
        match self.pinched.iter_mut().find(|(f, _)| *f == faces) {
            Some((_, seats)) if seats.contains(&at) => {}
            Some((_, seats)) => seats.push(at),
            None => self.pinched.push((faces, vec![at])),
        }
    }

    /// A solid lost at `faces`, recorded once (PF3173).
    fn lose(&mut self, faces: [FaceId; 2]) {
        if !self.lost.contains(&faces) {
            self.lost.push(faces);
        }
    }

    /// The depth `depth` proved at the pair `faces`, not under the zone, whose film or wall is
    /// within the pair's reach as [`Self::at_reach`] has it, the largest kept (PF4881).
    fn at_reach(&mut self, faces: [FaceId; 2], depth: f64) {
        let d = self.at_reach.entry(faces).or_insert(depth);
        *d = d.max(depth);
    }

    /// The one-sided depth `depth` proved at the coincident pair `faces`, the largest kept.
    fn deepen(&mut self, faces: [FaceId; 2], depth: f64) {
        let d = self.depths.entry(faces).or_insert(depth);
        *d = d.max(depth);
    }

    /// The film between `faces`, of `owner`'s material, no thicker than `bound`: a wall whose
    /// dropped pieces are held to the result's connectivity, recorded at the largest bound
    /// read on the pair.
    fn film(&mut self, faces: [FaceId; 2], owner: Side, bound: f64) {
        self.walls.insert(faces);
        match self.films.iter_mut().find(|f| f.faces == faces) {
            Some(f) => f.bound = f.bound.max(bound),
            None => self.films.push(Film {
                faces,
                owner,
                bound,
            }),
        }
    }
}

/// A film [`thin_at_contacts`] let the build drop (PF2684, PF2748): between the coincident
/// pair `faces` (`a`'s, then `b`'s), or a planar face and the plane a convex edge of its
/// operand lies on ([`pinched_corner`]), of `owner`'s material alone, between two voids of
/// the result, and no thicker than `bound` mm anywhere over the pair. The build answers for
/// it: its dropped pieces are held to the result's connectivity ([`sheets_held`]), and the
/// edges of the pair's kept pieces are recorded as off the exact result by `bound`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Film {
    pub(crate) faces: [FaceId; 2],
    pub(crate) owner: Side,
    pub(crate) bound: f64,
}

/// A piece on a face of the other side that the selection dropped (PF2784), read before it
/// went: its `side`'s operand face `of`, the other side's operand faces whose pieces share
/// an edge with it (`across`: the face it lies on is among them), whether the cells either
/// side of it are solid (a dropped piece has both sides of one kind) and the edges it used.
pub(crate) struct Dropped {
    pub(crate) side: Side,
    pub(crate) of: FaceId,
    pub(crate) across: BTreeSet<FaceId>,
    pub(crate) solid: bool,
    pub(crate) edges: Vec<EdgeId>,
    /// For each face of `across` (the other side's) the piece is proved to lie under the zone
    /// of, that offset ([`piece_within_plane`], thin-review-2; [`flat_within_wall`], PF7222).
    pub(crate) off: BTreeMap<FaceId, f64>,
    /// The film proved between the piece, a net's, and the piece of the other side it is one
    /// place with ([`NetFilms::own`]): it holds whichever of `across` a pair names, which the
    /// piece may only share an edge with (PF8353).
    pub(crate) film: Option<f64>,
    /// For each planar face of `across`, the piece's heights over its plane and its normal
    /// ([`piece_heights`]): read on the side its film lies ([`Self::depth`]).
    pub(crate) heights: BTreeMap<FaceId, (Heights, Vec3)>,
}

impl Dropped {
    /// The depth of the film between the piece and the other side's face `other` where the
    /// film lies on one side of the planes' crossing only, `toward` (from `a`'s plane toward
    /// `b`'s there, [`Thin::toward`]): the piece's heights over `other`'s plane on that side,
    /// with their rounding. Between two planes crossing at a shallow angle the cell between
    /// them on the other side is the complement of this one in both operands, so the film's
    /// solid (a wall) or void (a gap) is not there (cap-review-5 FIX 3: a cap's band piece
    /// spans both sides; the lump it bounds is 2e-6 deep on its solid side, while its other
    /// side reaches the band's end, `tol (1 + (n_a . n_b)^2) / 2`, past the zone by the
    /// coincidence reach's rounding of copies where the scene stands 5000 off the origin).
    /// `None` without a side, or where the piece or `other` is not planar.
    fn depth(&self, other: FaceId, toward: Option<Vec3>) -> Option<f64> {
        let toward = toward?;
        let (h, n) = self.heights.get(&other)?;
        // `toward` points from `a`'s plane toward `b`'s: from `other`'s plane toward this
        // piece's it is `-toward` for `a`'s piece, `toward` for `b`'s.
        let w = match self.side {
            Side::A => -toward.dot(*n),
            Side::B => toward.dot(*n),
        };
        (w != 0.0).then(|| one_side(h.lo, h.hi, Some(w)) + h.rounding())
    }

    /// Whether the piece is one of `pair`'s (`a`'s face, then `b`'s).
    fn on(&self, pair: [FaceId; 2]) -> bool {
        let (own, other) = match self.side {
            Side::A => (pair[0], pair[1]),
            Side::B => (pair[1], pair[0]),
        };
        own == self.of && self.across.contains(&other)
    }
}

/// How far the solid a dropped piece `d` bounds can stand off the plane of `d`'s own face
/// (PF3435), where the piece is a wall's (void both sides) on a planar face: that solid is
/// inside `d`'s operand, so on its face's material side, and it lies between the piece and
/// the faces of the other side the piece shares edges with ([`Dropped::across`]), so no
/// deeper into that side than the deepest of their boxes (each holds its face). `None` for a
/// gap's piece, a face not a plane, or one whose material side is not one side alone.
/// A cylinder's rim leaning 2e-6, 1e-8 to 5e-6 under a block's top, intersected block first:
/// the top's dropped piece faces the wall and the cap, no planes it lies within, and nothing
/// of theirs is dropped; their boxes reach no deeper than the dip under the top.
fn facing_bound(ops: Operands<'_>, d: &Dropped) -> Option<f64> {
    if d.solid {
        return None;
    }
    let face = ops.of(d.side).face(d.of)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let solid = |s| face.shell(s).region().is_solid();
    let n = p.frame().z().as_vec();
    let into = match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (true, false) => n,
        (false, true) => -n,
        _ => return None,
    };
    let o = p.frame().origin();
    let mut deep = 0.0_f64;
    for &g in &d.across {
        deep = deep.max(deepest(ops.of(d.side.other()).face(g)?, o, into)?);
    }
    Some(deep)
}

/// How far past the plane through `o` with unit normal `into` the face `f` reaches, toward
/// `into`, with rounding ([`facing_bound`]): a cylinder's piece by its axis's heights at the
/// ends of its uv box along the axis plus its radius times the normal's sine to the axis; a
/// planar face by its boundary edges (a plane's region reaches farthest on its boundary),
/// a line's by its ends and a circle's by its centre's height plus its radius times the
/// normal's sine to the circle's own normal. `None` for any other face or edge.
fn deepest(f: scx_brep::Face<'_>, o: Point3, into: Vec3) -> Option<f64> {
    let mut reach = o.x.abs().max(o.y.abs()).max(o.z.abs());
    let mut deep = f64::NEG_INFINITY;
    let mut read = |q: Point3, more: f64, reach: &mut f64| {
        deep = deep.max((q - o).dot(into) + more);
        *reach = reach
            .max(q.x.abs() + more)
            .max(q.y.abs() + more)
            .max(q.z.abs() + more);
    };
    let sine = |axis: Vec3| (into - axis * into.dot(axis)).length();
    match f.surface() {
        Surface::Cylinder(k) => {
            let uv = f.uv_box()?;
            let (c, z) = (k.frame().origin(), k.frame().z().as_vec());
            let r = k.radius().mm() * sine(z);
            for v in [uv.min().y, uv.max().y] {
                read(c + z * v, r, &mut reach);
            }
        }
        Surface::Plane(_) => {
            for u in f.loops().flat_map(scx_brep::Loop::uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    return None;
                };
                match curve {
                    scx_curve::Curve::Line(_) => {
                        read(curve.point(interval.min()), 0.0, &mut reach);
                        read(curve.point(interval.max()), 0.0, &mut reach);
                    }
                    scx_curve::Curve::Circle(c) => {
                        let r = c.radius().mm() * sine(c.frame().z().as_vec());
                        read(c.frame().origin(), r, &mut reach);
                    }
                    _ => return None,
                }
            }
        }
        _ => return None,
    }
    // Each height is a few roundings at the coordinates' magnitude, as [`plane_off`] reads.
    deep.is_finite()
        .then_some(deep.max(0.0) + COORD_ROUNDINGS * f64::EPSILON * reach)
}

/// One connected sheet of what the build drops between coincident pairs (PF2784, Brett's
/// sub-resolution ruling (c)): a wall thinner than the resolution between two voids
/// (`wall`), or a gap thinner than it between two solids, collapsed onto the pair. `faces` is
/// one of its pairs, named in a refusal; `beside` the kept faces along its outline, the edges
/// its pieces use once (an edge between two of its pieces, or a seam, is inside it); for a
/// closed sheet, which uses no edge once, the kept faces at any of its edges (PF3189).
/// `lone` where every piece of it is on pairs of [`Thin::lone`] alone. `proved` where every
/// piece of it lies on a pair whose offset is proved under the zone (a film's bound, else the
/// piece's own corners' heights over the other face's plane, [`Dropped::off`], else the
/// pair's [`pair_depth`]): only such a sheet may remove a lump or a body whole
/// (thin-review-2; Brett's ruling (e), nothing at or above the resolution is removed).
#[derive(Debug)]
pub(crate) struct Sheet {
    pub(crate) faces: [FaceId; 2],
    pub(crate) wall: bool,
    pub(crate) beside: BTreeSet<FaceId>,
    pub(crate) lone: bool,
    pub(crate) proved: bool,
}

/// The sheets the build drops: the `dropped` pieces of the pairs `thin` read a wall on with
/// both their sides void, and of those it read a gap on with both sides solid, joined across
/// the edges they share; each with the faces of the draft (`uses`, each face's edges: the
/// kept ones, after the selection) along its outline. Nothing for a build that drops none.
pub(crate) fn sheets(
    ops: Operands<'_>,
    dropped: &[Dropped],
    thin: &Thin,
    uses: impl Iterator<Item = (FaceId, Vec<EdgeId>)>,
) -> Vec<Sheet> {
    let pieces: Vec<(usize, bool)> = dropped
        .iter()
        .enumerate()
        .filter(|(_, d)| {
            let pairs = if d.solid { &thin.gaps } else { &thin.walls };
            pairs.iter().any(|&p| d.on(p))
        })
        .map(|(i, d)| (i, !d.solid))
        .collect();
    if pieces.is_empty() {
        return Vec::new();
    }
    // Each sheet: its pieces, joined across shared edges (of one kind), by search.
    let mut at: BTreeMap<(bool, EdgeId), Vec<usize>> = BTreeMap::new();
    for &(i, wall) in &pieces {
        for &e in dropped.get(i).map_or(&[][..], |d| &d.edges[..]) {
            at.entry((wall, e)).or_default().push(i);
        }
    }
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut sheets: Vec<(Sheet, BTreeSet<EdgeId>)> = Vec::new();
    for &(first, wall) in &pieces {
        if !seen.insert(first) {
            continue;
        }
        let mut uses_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
        let mut todo = vec![first];
        let mut faces = None;
        let mut lone = true;
        let mut proved = true;
        let zone = ops.a.resolution().zone().mm();
        let reach = ops.coincidence(None, None);
        // Two nets' film is proved piece by piece ([`crate::film`]): one piece's says nothing
        // of another dropped on the same pair.
        let net = |side: Side, f: FaceId| {
            let face = ops.of(side).face(f).map(scx_brep::Face::surface);
            matches!(face, Some(Surface::Nurbs(_)))
        };
        while let Some(i) = todo.pop() {
            let Some(d) = dropped.get(i) else {
                continue;
            };
            let pairs = if d.solid { &thin.gaps } else { &thin.walls };
            if faces.is_none() {
                faces = pairs.iter().find(|&&p| d.on(p)).copied();
            }
            // perf: a film's bound, else one pair_depth per pair of a dropped piece (a few
            // corner reads; only builds that drop a sheet).
            proved &= pairs.iter().filter(|&&p| d.on(p)).any(|&p| {
                let other = match d.side {
                    Side::A => p[1],
                    Side::B => p[0],
                };
                let bound = thin
                    .films
                    .iter()
                    .find(|f| f.faces == p && !(net(Side::A, p[0]) && net(Side::B, p[1])))
                    .map(|f| f.bound)
                    .or_else(|| d.off.get(&other).copied())
                    .or(d.film)
                    .or_else(|| d.depth(other, thin.toward.get(&(p, !d.solid)).copied()))
                    .or_else(|| thin.depths.get(&p).copied())
                    .or_else(|| facing_bound(ops, d))
                    .unwrap_or_else(|| pair_depth(ops, p, None));
                // PF4881: a pair read as one place within its reach is proved by the reach.
                bound < zone || (thin.at_reach.contains_key(&p) && bound <= reach)
            });
            lone &= pairs
                .iter()
                .filter(|&&p| d.on(p))
                .all(|p| thin.lone.contains(p));
            for &e in &d.edges {
                *uses_of.entry(e).or_default() += 1;
                for &j in at.get(&(wall, e)).into_iter().flatten() {
                    if seen.insert(j) {
                        todo.push(j);
                    }
                }
            }
        }
        // A sheet with no edge used once is closed: a wall opened at a pinch whose pieces on
        // both faces are dropped (a hole's flat end within the zone of a bore, PF3189). Its
        // neighbours are the kept faces at its edges, where the mouth's lines meet them.
        let once: BTreeSet<EdgeId> = uses_of
            .iter()
            .filter(|&(_, &n)| n == 1)
            .map(|(&e, _)| e)
            .collect();
        let outline = if once.is_empty() {
            uses_of.into_keys().collect()
        } else {
            once
        };
        if let Some(faces) = faces {
            sheets.push((
                Sheet {
                    faces,
                    wall,
                    beside: BTreeSet::new(),
                    lone,
                    proved,
                },
                outline,
            ));
        }
    }
    for (face, edges) in uses {
        for (sheet, outline) in &mut sheets {
            if edges.iter().any(|e| outline.contains(e)) {
                sheet.beside.insert(face);
            }
        }
    }
    sheets.into_iter().map(|(s, _)| s).collect()
}

/// Whether each weld (PF2785, [`crate::weld`]) leaves one solid: the kept pieces of its two
/// faces (draft ids, `live` mapping each to the face of `body` it became) bound one solid
/// region between them. The weld's curve joins them by construction; a build that still
/// parts them is refused, never returned as two solids where the exact one is one.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the weld's faces where the pieces bound more
/// than one solid region, or none is found.
pub(crate) fn welds_held(
    body: &Brep,
    live: impl Fn(FaceId) -> FaceId,
    welds: &[(Vec<FaceId>, [FaceId; 2])],
) -> Result<(), BooleanError> {
    for (pieces, faces) in welds {
        let mut regions = BTreeSet::new();
        for face in pieces.iter().filter_map(|&f| body.face(live(f))) {
            for s in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
                let region = face.shell(s).region();
                if region.is_solid() {
                    regions.insert(region.id());
                }
            }
        }
        if regions.len() != 1 {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces: *faces },
            ));
        }
    }
    Ok(())
}

/// Whether dropping the `sheets` leaves the result one where it was one, read on the built
/// `body` (PF2784), `live` mapping a kept face to the face of `body` it became. A wall's
/// neighbours are the solid regions of the result beside it, across its outline: one, and it
/// was a skin of that solid; none, and it was a lump of its own, removed; two or more, and it
/// was the only bridge between them, the body split. A gap's are the void regions beside it:
/// none, and it was a void shell of its own, closed. By Brett's 12-12 ruling (PF3173,
/// amending the 12-10 ruling's (c)) geometry thinner than the resolution is gone: a lump or a
/// whole body removed (an empty result: the strip cubes' wedge, intersected, as the pin
/// answers) and a void shell closed are the answer, named where the build left them out,
/// where the sheet is proved under the zone ([`Sheet::proved`]; ruling (e): nothing at or
/// above the resolution is removed, and a recorded accuracy does not widen it,
/// thin-review-2); an unproved one is refused. So is a body split by a wall's opening:
/// built as the solids either side where the sheet is proved, else refused
/// `ThinnerThanResolution` (PF3319, Brett 12-12 ruling (b)). A lone piece's sheet
/// ([`Sheet::lone`], `PF2867`) beside two solids stays as built (the pin's grooved-target
/// wedge cuts, #22878/#21931, keep a groove sliver on the wedge's plane, the cut two
/// leftovers).
///
/// A face beside a sheet that a later stage collapsed as a lens or a strip is read as the
/// face across that took its place (`live`), one of its own shell, so with the same regions
/// either side (PF2857: the screw's crevice beside its hole's film). One that `live` does not
/// lead to a face of the body is refused the same way, never read as fewer neighbours.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] as above.
pub(crate) fn sheets_held(
    body: &Brep,
    live: impl Fn(FaceId) -> FaceId,
    sheets: &[Sheet],
) -> Result<(), BooleanError> {
    // An empty result splits nothing: every sheet in it went with the rest, a body removed
    // whole, which only a sheet proved under the zone may remove (thin-review-2).
    let empty = body.faces().next().is_none();
    for sheet in sheets.iter().filter(|s| s.wall) {
        let refused =
            || BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: sheet.faces });
        if empty {
            if !sheet.proved {
                return Err(refused());
            }
            continue;
        }
        let mut regions = BTreeSet::new();
        for &f in &sheet.beside {
            let face = body.face(live(f)).ok_or_else(refused)?;
            for s in [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back] {
                let region = face.shell(s).region();
                if region.is_solid() {
                    regions.insert(region.id());
                }
            }
        }
        // A lump removed whole, or a body split in two or more (PF3319, Brett 12-12 ruling
        // (b): the bridge is gone, the solids either side built apart, each valid, the
        // film's record naming it), needs its sheet proved under the zone; a lone piece's
        // sheet beside two solids stays as built.
        let removes = regions.is_empty() || (regions.len() > 1 && !sheet.lone);
        if removes && !sheet.proved {
            return Err(refused());
        }
    }
    Ok(())
}

/// A cylinder's or cone's axis (its origin and the direction `v` runs along), its radius at
/// `v = 0` and its slope (`0` for a cylinder); `None` for any other surface.
fn round_axis(s: &Surface) -> Option<(Point3, Vec3, f64, f64)> {
    match s {
        Surface::Cylinder(c) => Some((
            c.frame().origin(),
            c.frame().z().as_vec(),
            c.radius().mm(),
            0.0,
        )),
        Surface::Cone(c) => Some((
            c.frame().origin(),
            c.frame().z().as_vec() * c.sense().sign(),
            c.radius().mm(),
            c.slope(),
        )),
        _ => None,
    }
}

/// What [`film_bound`] reads.
#[derive(Debug, Clone, Copy, PartialEq)]
struct FilmBound {
    /// The largest distance, with rounding.
    bound: f64,
    /// The rounding `bound` carries.
    rounding: f64,
}

/// The largest distance from any point of `b`'s surface inside `within` to `a`'s surface,
/// with rounding, where the two are cylinders or cones, balls, planes or procedural revolutions
/// of one generator within the coincidence reach of `ops`; `None` for any other
/// pair, whose film is not bounded here.
///
/// Two cylinders or cones (PF3318; axes `LA`, `LB` along the directions `v` runs, radii
/// `rX + kX vX` at the heights `vX` along them, `k = 0` for a cylinder): a point `q` of `b`'s
/// is `rB + kB vB` from `LB`, so within `rB + kB vB + |c LA|` of `LA` (`c` its foot on `LB`)
/// and at least `rB + kB vB - |f LB|` (`f` its foot on `LA`). So `rho - rA - kA vA`, `rho`
/// its distance from `LA`, is at most the larger of the two lines' distances from each other
/// over the heights `within` spans on each (a point's distance from a line is convex along
/// another line, so read at the heights' ends) plus `|(rB + kB vB) - (rA + kA vA)|`, affine in
/// `q`, so largest at a corner of `within`. Times `cos aA = 1 / (1 + kA^2)^(1/2)`, that bounds
/// `q`'s distance from `a`'s generator line in `q`'s half-plane, which lies in `a`'s surface
/// where `q` is on the apex's open side; past the apex's plane by `d` (`(rA + kA vA) / |kA|`
/// below zero at a corner, or at `b`'s apex where all of `b`'s nappe climbs from it along
/// `a`'s opening) the nearest point of the nappe is at most `d` farther. Two cylinders:
/// `|rA - rB|` plus the lines' distance. Two planes: `a`'s height of `within`'s corners, an
/// affine function's largest over the box; with `toward` (a direction off `a`'s plane), only
/// the heights on that side. `toward` is read for two planes only.
fn film_bound(
    ops: Operands<'_>,
    a: &Surface,
    b: &Surface,
    within: &scx_num::extent3d::Extent3d,
    toward: Option<Vec3>,
) -> Option<FilmBound> {
    let corners = within.corners();
    let reach = corners
        .iter()
        .flat_map(|c| [c.x.abs(), c.y.abs(), c.z.abs()])
        .fold(0.0_f64, f64::max);
    let rounding = COORD_ROUNDINGS * f64::EPSILON * reach * 4.0;
    let height = |o: Point3, z: Vec3| {
        corners
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                let h = (*c - o).dot(z);
                (lo.min(h), hi.max(h))
            })
    };
    match (a, b) {
        (Surface::Cylinder(_) | Surface::Cone(_), Surface::Cylinder(_) | Surface::Cone(_)) => {
            let (Some((oa, za, ra, ka)), Some((ob, zb, rb, kb))) = (round_axis(a), round_axis(b))
            else {
                return None;
            };
            let off = |o: Point3, z: Vec3, (p, d): (Point3, Vec3)| {
                let (lo, hi) = height(o, z);
                [lo, hi]
                    .into_iter()
                    .map(|t| (o + z * t - p).cross(d).length())
                    .fold(0.0_f64, f64::max)
            };
            let apart = off(ob, zb, (oa, za)).max(off(oa, za, (ob, zb)));
            // The radii's difference at `within`'s corners (affine), the least radius of `a`'s
            // there (below zero past its apex), and the terms' magnitude for their rounding.
            let (mut wider, mut least, mut size) = (0.0_f64, f64::INFINITY, reach);
            for c in &corners {
                let (va, vb) = ((*c - oa).dot(za), (*c - ob).dot(zb));
                let (at_a, at_b) = (ra + ka * va, rb + kb * vb);
                wider = wider.max((at_b - at_a).abs());
                least = least.min(at_a);
                // A cylinder's radius is read as stored: the lines' rounding only.
                for (r, k, v) in [(ra, ka, va), (rb, kb, vb)] {
                    if k != 0.0 {
                        size = size.max(r.abs() + (k * v).abs() + v.abs());
                    }
                }
            }
            // `within` holds `b`'s face grown by its records, so its corners may stand past
            // `a`'s apex where no point of `b`'s does: where every generator of a cone `b`
            // climbs along `a`'s opening direction (their least climb, `cos(aB + t)` with `t`
            // the angle between the openings, past the normal's rounding), `a`'s radius at
            // `b`'s apex is the least it takes over all of `b`'s nappe, and so bounds `least`
            // from below too: the smaller depth past the apex holds.
            if ka != 0.0 && kb != 0.0 {
                let (open_a, open_b) = (za * ka.signum(), zb * kb.signum());
                let cos_b = 1.0 / scx_num::fmath::hypot(kb, 1.0);
                let climb = cos_b * (open_a.dot(open_b) - kb.abs() * open_a.cross(open_b).length());
                if climb > NORMAL_ROUNDING {
                    let apex_b = ob + zb * (-rb / kb);
                    let va = (apex_b - oa).dot(za);
                    least = least.max(ra + ka * va);
                    let inf = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
                    size = size.max(inf(apex_b) + (rb / kb).abs() + ra.abs() + (ka * va).abs());
                }
            }
            let rounding = COORD_ROUNDINGS * f64::EPSILON * size * 4.0;
            let cos = 1.0 / scx_num::fmath::hypot(ka, 1.0);
            // A cylinder has no apex; a cone's corners past it by `-least / |kA|`, read with
            // the rounding of that quotient.
            let (past, rounding) = if ka == 0.0 {
                (0.0, rounding)
            } else {
                (
                    (-least / ka.abs()).max(0.0),
                    rounding * (1.0 + 1.0 / ka.abs()),
                )
            };
            Some(FilmBound {
                bound: cos * (wider + apart) + past + rounding,
                rounding,
            })
        }
        // Two balls (centres `cA`, `cB`): a point of `b`'s is `rB` from `cB`, so within
        // `rB + |cA cB|` of `cA` and at least `rB - |cA cB|`: off `a`'s by at most
        // `|rA - rB| + |cA cB|` (PF3173).
        (Surface::Sphere(sa), Surface::Sphere(sb)) => Some(FilmBound {
            bound: (sa.radius().mm() - sb.radius().mm()).abs()
                + sa.frame().origin().distance(sb.frame().origin())
                + rounding,
            rounding,
        }),
        (Surface::Plane(pa), Surface::Plane(_)) => {
            let (o, n) = (pa.frame().origin(), pa.frame().z().as_vec());
            let (lo, hi) = height(o, n);
            // One side only (`toward`, [`pair_depth`]): the heights on that side of `a`'s
            // plane, none where `within` lies wholly on the other.
            let far = one_side(lo, hi, toward.map(|u| u.dot(n)));
            Some(FilmBound {
                bound: far + rounding,
                rounding,
            })
        }
        // Two revolutions of one generator (PF8463: a spindle less itself slid 5e-6 along its
        // axis): every point of `b`'s has its pair on `a`'s within the twins' own bound, read in
        // intervals, whatever part of them `within` holds. Asked within the coincidence reach: a
        // generator is paired with the other either way along it, the first within the tolerance
        // taken, and only the true pairing is within that.
        // perf: two generators' control nets read once, per coincident pair of such walls
        // whose film a lost solid asks for.
        (Surface::Procedural(_), Surface::Procedural(_)) => {
            let (ta, tb) = (turning(a)?, turning(b)?);
            let twin =
                revolution_twin(&ta.revolution, &tb.revolution, ops.coincidence(None, None))?;
            Some(FilmBound {
                bound: twin.gap + ta.gap + tb.gap + rounding,
                rounding,
            })
        }
        _ => None,
    }
}

/// Whether the face beside a lying edge and the face whose boundary edge it runs along
/// ([`Beside`]) leave the line opposite ways at `at`, their natural normals there `[na, nb]`
/// (`a`'s face's, then `b`'s): each lies on its own side of the line, so nothing lies between
/// them. Both directions lie in the faces' common tangent plane square to the line, so they
/// agree or oppose; read at the point the lying edge is asked at, as the feet are. One foot on
/// the other edge.
///
/// # Errors
///
/// The edge search's budget and stop, and [`BooleanUnsupported::Nurbs`] for a NURBS edge
/// whose weights are not all positive.
fn abut(
    ops: Operands<'_>,
    beside: Beside,
    tangent: Vec3,
    at: Point3,
    [na, nb]: [Vec3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = beside.side.other();
    let Some(edge) = ops.of(other).edge(beside.edge) else {
        return Err(BooleanError::Defect(BooleanDefect::Build));
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    budget.charge(1)?;
    let t = curve
        .invert_within(at, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => nurbs_at(edge.id(), other, NurbsSite::CurveSearch),
        })?
        .foot()
        .at;
    let Some(along) = curve.tangent_dir(t, Approach::Above) else {
        return Ok(false);
    };
    let (n_own, n_other) = match beside.side {
        Side::A => (na, nb),
        Side::B => (nb, na),
    };
    let leave_own = n_own.cross(tangent) * beside.own.sign();
    let leave_other = n_other.cross(along.as_vec()) * beside.other.sign();
    Ok(leave_own.dot(leave_other) < 0.0)
}

/// The operands' faces stage 4 found coincident with a face of the other side over a patch,
/// `a`'s then `b`'s: the only faces a result cell of no volume can be bounded by (see
/// [`encloses_volume`]).
pub(crate) fn near_faces(ff: &FaceFace) -> BTreeSet<(Side, FaceId)> {
    ff.coincident
        .iter()
        .flat_map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])])
        .collect()
}

/// Defect unless every solid region of `body` encloses a certified volume above the cube of
/// its resolution: its shells' signed volumes, each refined until it excludes zero, sum above
/// it. A region whose shell scx-mass cannot read (a face with no series form) is passed: the
/// guard answers only where the enclosure does.
///
/// A closed shell encloses no volume only where its faces lie within coincidence of each
/// other over patches: faces that cross transversally, or meet tangentially along a curve or
/// at a point, bound a cell of some volume (a sliver at a tangent contact is
/// [`thin_at_contacts`]' to refuse). So a region is asked only where every face of its shells
/// is `near` (its draft face's operand face is one of [`near_faces`], or it has none); a
/// region with a face that is not is passed unasked, which keeps the guard's cost (a sign
/// enclosure per shell) off every Boolean but those whose result is all coincident faces.
///
/// # Errors
///
/// [`BooleanDefect::NoVolume`]; [`BooleanDefect::Build`] where scx-mass's two enclosures of a
/// shell contradict each other ([`MassDefect::RangesApart`]); the budget and the stop flag.
pub(crate) fn encloses_volume(
    body: &Brep,
    near: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = body.resolution().zone().mm();
    let floor = zone * zone * zone;
    let mut scratch = scx_brep::op::Scratch::new();
    for region in body.regions().filter(|r| r.is_solid()) {
        if !region
            .shells()
            .all(|s| s.faces().all(|(f, _)| near(f.id())))
        {
            continue;
        }
        let no_volume = || {
            BooleanError::Defect(BooleanDefect::NoVolume {
                region: region.id(),
            })
        };
        let mut hi = 0.0;
        for shell in region.shells() {
            match scx_mass::volume_signed(body, shell.id(), &mut scratch, budget, stop) {
                Ok(v) if v.sign == Sign::Zero => return Err(no_volume()),
                Ok(v) => hi += v.hi,
                Err(MassError::Unsupported(MassUnsupported::SignUndecided { .. })) => {
                    return Err(no_volume());
                }
                Err(MassError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(MassError::Cancelled) => return Err(BooleanError::Cancelled),
                // Two enclosures that contradict each other: no sign, and no body to pass.
                Err(MassError::Defect(MassDefect::RangesApart)) => {
                    return Err(BooleanError::Defect(BooleanDefect::Build));
                }
                Err(_) => return Ok(()),
            }
        }
        if hi <= floor {
            return Err(no_volume());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{
        Along, Membership, Reading, Side, flat_off_wall, line_end_from, section_off_round,
    };
    use scx_brep::FaceId;
    use scx_curve::{Curve, Line};
    use scx_num::expansion::Expansion;
    use scx_num::frame::{AXIS_TOLERANCE, Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Plane};

    const ZONE: f64 = 1e-5;

    fn along(more: f64) -> Along {
        Along {
            faces: [FaceId::from_raw(0), FaceId::from_raw(1)],
            section: false,
            more,
            bend: f64::INFINITY,
            depth: [None; 3],
            rounding: [0.0; 3],
            wall: false,
            mid_wall: false,
            at: Point3::ORIGIN,
        }
    }

    /// The most the rectangle `x` either side of a wall of radius `r` and 2000 long along z,
    /// on the plane `gap` past the wall's nearest ruling, stands off the wall, all of it moved
    /// by `at`.
    fn off_wall(r: f64, gap: f64, x: f64, long: f64, at: Vec3) -> f64 {
        let at = Point3::ORIGIN + at;
        let side = Frame::new(at, Vec3::Y, Vec3::X).unwrap();
        let axis = Frame::new(at + Vec3::Y * (r + gap), Vec3::Z, Vec3::X).unwrap();
        let wall = Cylinder::new(axis, Length::from_mm(r), Sense::Forward).unwrap();
        let corners =
            [(-x, 0.0), (x, 0.0), (x, long), (-x, long)].map(|(x, z)| at + Vec3::new(x, 0.0, z));
        let edges: [Curve; 4] = core::array::from_fn(|i| {
            Curve::Line(Line::through(corners[i], corners[(i + 1) % 4]).unwrap())
        });
        let ends: Vec<_> = edges.iter().flat_map(|e| [(e, 0.0), (e, 1.0)]).collect();
        flat_off_wall(&Plane::new(side), &wall, &ends).unwrap()
    }

    /// PF7222: a strip over the zone everywhere, by 1e-12 at its nearest, is not proved under
    /// it: the bound is no less than the distance. One ending where the wall parts from its
    /// plane by the zone is under it by `Z^2 / R`, 4e-12, and is proved so 1000 mm out too.
    #[test]
    fn a_strip_beside_a_wall_is_bounded_from_above() {
        let over = off_wall(25.0, 1.000_000_1e-5, 1e-5, 2000.0, Vec3::ZERO);
        assert!((1.000_000_1e-5..1.000_01e-5).contains(&over), "{over:e}");
        for at in [Vec3::ZERO, Vec3::new(1000.0, -2000.0, 500.0)] {
            for (gap, under) in [(0.0, true), (-5e-6, true), (5e-6, true), (1e-11, false)] {
                // the ruling where the wall stands the zone off the plane
                let d = if gap == 1e-11 { ZONE } else { ZONE - gap };
                let x = (d * (50.0 - d)).sqrt();
                let bound = off_wall(25.0, gap, x, 10.0, at);
                assert_eq!(bound < ZONE, under, "{gap:e} at {at:?}: {bound:e}");
                let true_gap = scx_num::fmath::hypot(x, 25.0 + gap) - 25.0;
                assert!(bound >= true_gap - 1e-14, "{bound:e} for {true_gap:e}");
            }
        }
    }

    /// PF7222: a triangle on the plane y = 0 beside a wall of radius 0.125 whose tip is `w` past
    /// the wall's nearest ruling, 2000 mm out. By the edges' stored numbers the tip stands
    /// `sqrt(R^2 + w^2) - R` off the wall, over the zone by 2.9e-16. `2000 + w` rounds to a
    /// place nearer the wall, under the zone by 8e-16: the tip is not to be formed there.
    #[test]
    fn a_tip_far_out_is_read_from_its_edges_numbers() {
        let (r, w) = (0.125, 0.001_581_170_452_567_307_4);
        let base = Point3::new(2000.0, 0.0, 0.0);
        let side = Frame::new(base, Vec3::Y, Vec3::X).unwrap();
        let axis = Frame::new(base + Vec3::Y * r, Vec3::Z, Vec3::X).unwrap();
        let wall = Cylinder::new(axis, Length::from_mm(r), Sense::Forward).unwrap();
        let top = base + Vec3::Z * 0.01;
        let edges = [
            Line::new(base, Vec3::new(w, 0.0, 0.005)),
            Line::new(top, Vec3::new(w, 0.0, -0.005)),
            Line::through(base, top),
        ]
        .map(|l| Curve::Line(l.unwrap()));
        let ends: Vec<_> = edges.iter().flat_map(|e| [(e, 0.0), (e, 1.0)]).collect();
        let bound = flat_off_wall(&Plane::new(side), &wall, &ends).unwrap();
        assert!((ZONE..ZONE + 1e-14).contains(&bound), "{bound:e}");
        // the tip formed in world coordinates stands under the zone
        let rounded = edges[0].point(1.0).x - 2000.0;
        assert!(
            scx_num::fmath::hypot(r, rounded) - r < ZONE - 5e-16,
            "{rounded:e}"
        );
    }

    /// A straight NURBS edge is read from its control points: over knots far from 0 the line
    /// [`Curve::as_line`] makes of it starts a long way off and misses its ends by 1e-10.
    #[test]
    fn a_straight_nurbs_edge_ends_at_its_control_points() {
        let (p, q) = ([2000.0, 0.1, 0.0], [2000.3, 0.7, 5.0]);
        let knots = scx_nurbs::KnotVector::new(1, vec![1e6, 1e6, 1e6 + 1.0, 1e6 + 1.0]).unwrap();
        let edge = Curve::Nurbs(
            scx_nurbs::NurbsCurve::new(knots, vec![p, q], None)
                .unwrap()
                .into(),
        );
        let o = Point3::new(2000.0, 0.0, 0.0);
        for (t, end) in [(1e6, p), (1e6 + 1.0, q)] {
            let got = line_end_from(&edge, t, o).unwrap().to_array();
            let want = (Point3::from_array(end) - o).to_array();
            for (g, w) in got.into_iter().zip(want) {
                assert!(g.lo <= w && w <= g.hi && g.hi - g.lo < 3e-14, "{g:?} {w}");
            }
        }
    }

    /// PF7222 (t2 1231P): a frame whose x and z are each as long as a frame takes them, so its y,
    /// their cross product, is 1 + 8.53 ulps long: the wall stands that far out along y, more
    /// than [`AXIS_TOLERANCE`] of the radius. The section's own bound covers it, and so does the
    /// bound of a strip square to y; both are compared in exact arithmetic.
    #[test]
    fn a_wall_whose_y_is_longer_than_its_stored_axes_is_bounded_from_above() {
        let x = Vec3::new(0.959_182_298_509_667, 0.282_788_469_046_589_8, 0.0);
        let z = Vec3::Z * (1.0 + 4.0 * f64::EPSILON);
        let frame = Frame::from_axes(Point3::ORIGIN, x, z).unwrap();
        let y = frame.y().as_vec();
        let square = |e: &Expansion| e.mul(e);
        let long = |v: Vec3| {
            let [x, y, z] = v.to_array().map(|c| square(&Expansion::of(c)));
            x.add(&y).add(&z)
        };
        // whether 1 + `by` is at least y's length
        let reaches = |by: f64| {
            let to = Expansion::of(1.0).add(&Expansion::of(by));
            square(&to).sub(&long(y)).sign() >= 0
        };
        let off = section_off_round(&frame);
        assert!(!reaches(AXIS_TOLERANCE), "the frame shows nothing");
        assert!(reaches(off) && off < 2.0 * AXIS_TOLERANCE, "{off:e}");

        // a strip on the plane square to y, 1.5e-5 inside the wall there
        let r = 128.0;
        let wall = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let foot = Point3::ORIGIN + y * (r * (1.0 - f64::from(f32::EPSILON)));
        let plane = Plane::new(Frame::new(foot, y, Vec3::Z).unwrap());
        let edge = Curve::Line(Line::new(foot, Vec3::Z).unwrap());
        let bound = flat_off_wall(&plane, &wall, &[(&edge, 0.0), (&edge, 1.0)]).unwrap();
        // the foot's distance from the axis, from below
        let at = (foot - Point3::ORIGIN).length() * (1.0 - 2.0 * f64::EPSILON);
        assert!(
            long(foot - Point3::ORIGIN)
                .sub(&square(&Expansion::of(at)))
                .sign()
                >= 0
        );
        let reach = square(&Expansion::of(bound).add(&Expansion::of(at)));
        let wall_out = long(y).mul(&Expansion::of(r * r));
        assert!(reach.sub(&wall_out).sign() >= 0, "{bound:e}");
        assert!(bound < 1.526e-5, "{bound:e}");
    }

    /// Only a wall kept elsewhere, a standing past and a reading within the film and the
    /// feet's rounding bound the height where read; every other reading bounds nothing there
    /// (thin-review-5).
    #[test]
    fn only_readings_that_use_the_feet_distance_bound_the_height() {
        let kept = |m: Membership| m == Membership::A;
        let lost = |kind| Reading::Lost {
            kind,
            depth: 3e-6,
            side: None,
        };
        assert_eq!(Along::height(lost(Membership::A), kept), Some(3e-6));
        assert_eq!(
            Along::height(Reading::Beyond { by: 2e-6 }, kept),
            Some(-2e-6)
        );
        assert_eq!(
            Along::height(Reading::Within { height: 1e-13 }, kept),
            Some(1e-13)
        );
        assert_eq!(Along::height(lost(Membership::B), kept), None);
        assert_eq!(Along::height(Reading::Clear, kept), None);
        assert_eq!(Along::height(Reading::Pinched { depth: 1e-6 }, kept), None);
        let film = Reading::Film {
            owner: Side::A,
            bound: 1e-6,
        };
        assert_eq!(Along::height(film, kept), None);
    }

    /// thin-review-5's worst shape: a plane edge face, a cylinder the other face, the edge
    /// yawed (1.01 zone over the half length) and pitched (0.6 zone). The start is cleared by
    /// the normals' turn (the yaw), though the pitch makes it the deepest place, ~1.02 zone;
    /// the middle reads 0.42 zone and the end stands within the feet's rounding. Read as
    /// within the rounding at the start, the bound was 0.80 zone: pinched above the
    /// resolution. The start now bounds nothing, so the bound falls back to the middle and
    /// `more`, over the true wall and the zone.
    #[test]
    fn a_start_cleared_before_its_feet_distance_is_read_bounds_no_wall() {
        let more = 1.18 * ZONE;
        let kept = |_: Membership| true;
        let mut a = along(more);
        let readings = [
            Reading::Clear,
            Reading::Lost {
                kind: Membership::A,
                depth: 0.42 * ZONE,
                side: None,
            },
            Reading::Within { height: 1e-13 },
        ];
        for (slot, r) in a.depth.iter_mut().zip(readings) {
            *slot = Along::height(r, kept);
        }
        let bound = a.bound(more);
        assert!(bound >= 1.02 * ZONE, "{bound:e}");
        assert!(bound >= ZONE, "{bound:e}: would be pinched");
        // As filled before (the start read as within the rounding): under the true wall.
        a.depth[0] = Some(1e-13);
        assert!(a.bound(more) < 1.02 * ZONE);
    }

    /// PF8251: each reading is held to the reach less its own feet's rounding: a middle whose
    /// spread bounds the wall borrows no larger rounding from an end, nor from one that gave no
    /// height.
    #[test]
    fn a_reading_borrows_no_rounding_from_another() {
        let mut a = along(0.2 * ZONE);
        a.depth = [None, Some(ZONE), None];
        a.rounding = [0.5 * ZONE, 1e-15, 0.5 * ZONE];
        assert!(a.nominal(a.more) >= 1.19 * ZONE);
        a.depth = [Some(ZONE), Some(ZONE), Some(3.0 * ZONE)];
        assert!(a.nominal(a.more) >= 1.19 * ZONE);
        a.rounding = [1e-15; 3];
        a.depth = [Some(ZONE + 1e-15); 3];
        a.bend = 0.0;
        assert!((a.nominal(a.more) - ZONE).abs() < 1e-18);
        assert!(a.bound(a.more) > ZONE);
    }

    /// PF12662: along a ruling of an extruded net a wall is as high all along, on a turned net too;
    /// across it, it may rise by the way moved; a ruled net that is no extrusion, by however little
    /// past rounding, and one of three rows bound nothing.
    #[test]
    fn a_wall_along_an_extruded_net_is_as_high_all_along() {
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        let turned = Frame::new(
            Point3::new(3.7, -1.3, 5.1),
            Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0),
            Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0),
        )
        .unwrap();
        let flat = |ends: usize| {
            let mut knots = vec![0.0; ends + 1];
            knots.extend(vec![1.0; ends + 1]);
            KnotVector::new(ends, knots).unwrap()
        };
        let t = Extent1d::new(0.0, 10.0).unwrap();
        for f in [Frame::WORLD, turned] {
            let wall = |heights: &[f64], twist: f64| {
                let points = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]]
                    .iter()
                    .flat_map(|&[x, y]| {
                        heights
                            .iter()
                            .map(move |&z| f.to_world(Point3::new(x, y + twist * x * z, z)))
                            .map(|p| p.to_vec().to_array())
                    })
                    .collect();
                let net = Net::new(3, heights.len(), points).unwrap();
                Surface::from(
                    NurbsSurface::new(flat(2), flat(heights.len() - 1), net, None).unwrap(),
                )
            };
            let spread = |way: Vec3, s: &Surface| {
                let line = Curve::Line(Line::new(f.origin(), way).unwrap());
                let Surface::Nurbs(n) = s else {
                    return f64::NAN;
                };
                let told = super::extruded_along(
                    n,
                    &mut scx_num::budget::Budget::unlimited(),
                    &scx_num::budget::Stop::new(),
                );
                super::line_spread(&line, t, line.point(t.mid()), &[(s, told.unwrap())])
            };
            let straight = wall(&[0.0, 10.0], 0.0);
            assert!(spread(f.z().as_vec(), &straight) <= 1e-8);
            let across = spread(f.x().as_vec(), &straight);
            assert!((across - 5.0).abs() <= 1e-7, "{across}");
            assert!(spread(f.z().as_vec(), &wall(&[0.0, 10.0], 1e-7)).is_infinite());
            assert!(spread(f.z().as_vec(), &wall(&[0.0, 5.0, 10.0], 0.0)).is_infinite());
        }
    }

    /// PF3439: a line tangent to a fillet's cylinder (radius 2) square to its axis, as the
    /// corpus's filleted boxes 1e-4 apart lie, its height off the cylinder `sqrt(4 + x^2) - 2`
    /// along it. Between the readings at its ends and middle the height (signed either way)
    /// stands no more than `line_bend` off the chord through them (sampled densely), and not loosely (within
    /// twice the true largest rise); read as the boxes' 1e-3 piece is (0 at its tangent end,
    /// a quarter at the middle, 2.5e-7 at the far end, the lean's spread 5e-4 over the zone),
    /// the wall is bounded under the zone. A piece through the axis, or a cone, bounds nothing.
    #[test]
    fn a_wall_curving_along_a_straight_contact_is_bounded_by_its_bend() {
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::{Cylinder, Plane, Surface};
        let cyl = Surface::Cylinder(
            Cylinder::new(
                Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let plane = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(2.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        let line =
            Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let height = |x: f64| scx_num::fmath::hypot(2.0, x) - 2.0;
        for length in [1e-3, 1e-2, 0.5] {
            let t = Extent1d::new(0.0, length).unwrap();
            let bend = super::line_bend(&line, t, line.point(t.mid()), &[&plane, &cyl]);
            let h = 0.5 * length;
            // The height off the cylinder curves one way, the signed wall either way (which
            // surface it is measured from): its rise over the chord either way.
            let mut rise: f64 = 0.0;
            for (x0, x1) in [(0.0, h), (h, length)] {
                for k in 0..=200 {
                    let x = x0 + (x1 - x0) * f64::from(k) / 200.0;
                    let chord = height(x0) + (height(x1) - height(x0)) * (x - x0) / (x1 - x0);
                    rise = rise.max((height(x) - chord).abs());
                }
            }
            assert!(rise <= bend, "{length}: rise {rise:e} over bend {bend:e}");
            assert!(
                bend <= 2.0 * rise + 1e-15,
                "{length}: bend {bend:e} loose, rise {rise:e}"
            );
        }
        let t = Extent1d::new(0.0, 1e-3).unwrap();
        let mut a = along(5e-4);
        a.bend = super::line_bend(&line, t, line.point(t.mid()), &[&plane, &cyl]);
        a.depth = [Some(4e-13), Some(6.25e-8), Some(2.5e-7)];
        let bound = a.bound(5e-4);
        assert!((2.5e-7..ZONE).contains(&bound), "{bound:e}");
        // Read at its middle alone, or without a bend, it stays over the zone, as before.
        a.depth = [None, Some(6.25e-8), None];
        assert!(a.bound(5e-4) >= ZONE);
        a.depth = [Some(4e-13), Some(6.25e-8), Some(2.5e-7)];
        a.bend = f64::INFINITY;
        assert!(a.bound(5e-4) >= ZONE);
        // A piece through the cylinder's axis has no bound on its bend.
        let across =
            Curve::Line(Line::new(Point3::new(-1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let t = Extent1d::new(0.0, 2.0).unwrap();
        assert!(super::line_bend(&across, t, across.point(t.mid()), &[&cyl]).is_infinite());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod clear_of_tests {
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::clear_of;

    /// The patch of the plane x + y = 0 with z from `z[0]` to `z[1]`, 1 to either side of the
    /// z axis, its plane's origin at `o`.
    fn patch(o: Point3, z: [f64; 2]) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let corners = [(z[0], -1.0), (z[1], -1.0), (z[1], 1.0), (z[0], 1.0)]
            .map(|(z, w)| Point3::new(w, -w, z));
        let at = corners.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let ends = [[0, 1], [1, 2], [2, 3], [3, 0]];
        let uses: Vec<_> = ends
            .iter()
            .map(|&[a, b]| {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(corners[a], corners[b] - corners[a]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [at[a], at[b]])).unwrap();
                (e, Sense::Forward)
            })
            .collect();
        let frame = Frame::new(o, Vec3::new(1.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        d.finish(&doc).unwrap().0
    }

    /// A run nearly along the plane crosses it at 513/1025 of its length, z = 0.0250244. From an
    /// origin 2^30 away the subtraction loses the 2^-24 that makes it so: the heights read equal
    /// and opposite, past rounding, and one rounded crossing is at z = 0.025, under a patch the
    /// run goes through.
    #[test]
    fn a_run_nearly_along_a_face_is_clear_of_it_only_where_all_its_crossing_is() {
        let far = f64::from(1 << 30);
        let a = Point3::new(-1.0 / 32_768.0 - 1.0 / 16_777_216.0, 0.0, 0.0);
        let b = Point3::new(1.0 / 32_768.0, 0.0, 0.05);
        for o in [Point3::ORIGIN, Point3::new(far, -far, 0.0)] {
            for (z, clear) in [([0.02502, 0.04], false), ([0.035, 0.04], true)] {
                let body = patch(o, z);
                let f = body.faces().next().unwrap();
                assert_eq!(clear_of(f, a, b), clear, "{o:?} {z:?}");
                assert_eq!(clear_of(f, b, a), clear, "{o:?} {z:?} reversed");
            }
        }
    }
}

/// Row PF10296: what is asked of a wall at a near touch ([`film_at_near_touch`]).
#[cfg(test)]
mod near_touch_tests {
    use scx_brep::Document;
    use scx_brep::UvSide::{Inside, Near, Outside};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::{cylinder, sphere};

    use super::{boundary_size, stands};
    use crate::error::BooleanError;
    use crate::{BooleanOp, boolean};

    /// A place outside either face is on no wall between them, whatever is told of the other; one
    /// not told of a face that may hold it is no answer.
    #[test]
    fn a_place_not_told_is_no_witness() {
        for reached in [Inside, Near] {
            assert_eq!(stands([Some(reached), Some(Inside)]), Some(true));
            assert_eq!(stands([Some(Near), Some(reached)]), Some(true));
            assert_eq!(stands([Some(reached), Some(Outside)]), Some(false));
            assert_eq!(stands([None, Some(reached)]), None);
            assert_eq!(stands([Some(reached), None]), None);
        }
        assert_eq!(stands([None, Some(Outside)]), Some(false));
        assert_eq!(stands([Some(Outside), None]), Some(false));
        assert_eq!(stands([None, None]), None);
    }

    /// A boundary is charged by the pieces it is enclosed in, its splines' points among them, as
    /// they are counted: a limit or a stop ends it.
    #[test]
    fn a_long_boundary_is_charged_as_it_is_counted() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&at(0.0, 0.0), Length::from_mm(10.0), &doc)
            .unwrap()
            .body;
        let [r, h] = [5.0, 30.0].map(Length::from_mm);
        let post = cylinder(&at(5.0 - 1e-5, -15.0), r, h, &doc).unwrap().body;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let part = boolean(&ball, &post, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body;
        let mut most = 0;
        for face in part.faces() {
            let mut all = Budget::unlimited();
            let size = boundary_size(face, &mut all, &stop).unwrap();
            assert_eq!(size, all.used());
            assert!(
                size > face.uses().count() as u64,
                "splines are counted by their points"
            );
            for grant in [0, 1, size - 1] {
                let got = boundary_size(face, &mut Budget::new(grant), &stop);
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{grant}"
                );
            }
            let set = Stop::new();
            set.set();
            let got = boundary_size(face, &mut Budget::unlimited(), &set);
            assert!(matches!(got, Err(BooleanError::Cancelled)));
            most = most.max(size);
        }
        assert!(most > 100, "{most}");
    }
}

/// PF12662: what the guard reads of a net and of a rim is paid for, and the limit and the stop are told as
/// what they are.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]
mod paid_tests {
    use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_testkit::bodies::made::block;

    use super::{Extrusions, extruded_along, lying_cap};
    use crate::cells::{Faces, Labels, Membership, Rule};
    use crate::error::BooleanError;
    use crate::faceface::Lying;
    use crate::geom::{Operands, Side};

    /// `count` rulings from `(x, x^2, 0)` to `(x, x^2, 10)`, the weights 1, 2, 3 in turn and one of each
    /// ruling's pair, but for the last one's second, `late` more.
    fn wall(count: usize, late: f64) -> NurbsSurface<3> {
        let last = count - 1;
        let mut around = vec![0.0; 2];
        around.extend((1..last).map(|k| k as f64));
        around.extend([last as f64; 2]);
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..count {
            let (x, w) = (k as f64 / last as f64, (k % 3 + 1) as f64);
            points.extend([[x, x * x, 0.0], [x, x * x, 10.0]]);
            weights.extend([w, if k == last { w + late } else { w }]);
        }
        NurbsSurface::new(
            KnotVector::new(1, around).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(count, 2, points).unwrap(),
            Some(Net::new(count, 2, weights).unwrap()),
        )
        .unwrap()
    }

    /// Every ruling is read, the last one too, for a unit each 64 begun; a grant one short ends it, and so
    /// does a stop. What was told is kept, "none" too, and what was not finished is not.
    #[test]
    fn a_long_row_of_rulings_is_paid_for_as_it_is_read() {
        let stop = Stop::new();
        for count in [8_usize, 256, 32_769] {
            let cost = count.div_ceil(64) as u64;
            for late in [0.0, 0.01] {
                let n = wall(count, late);
                let mut all = Budget::unlimited();
                let told = extruded_along(&n, &mut all, &stop).unwrap();
                assert_eq!(all.used(), cost, "{count} {late}");
                assert_eq!(told.is_some(), late == 0.0, "{count} {late}: {told:?}");
                if let Some((axis, off)) = told {
                    assert!(
                        (axis - Vec3::Z).length() <= 1e-15 && off <= 1e-13,
                        "{off:e}"
                    );
                }

                let on = (Side::B, FaceId::from_raw(3));
                let mut kept = Extrusions::default();
                let short = kept.of(on, &n, &mut Budget::new(cost - 1), &stop);
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{short:?}"
                );
                let set = Stop::new();
                set.set();
                let ended = kept.of(on, &n, &mut Budget::unlimited(), &set);
                assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
                let mut once = Budget::new(cost);
                for _ in 0..3 {
                    assert_eq!(kept.of(on, &n, &mut once, &stop).unwrap(), told);
                }
                assert_eq!(once.used(), cost);
            }
        }
    }

    /// A net of three rows is no extrusion and is not read.
    #[test]
    fn a_net_that_is_not_ruled_costs_nothing() {
        let flat = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..3).flat_map(|i| (0..3).map(move |j| [f64::from(i), 0.0, f64::from(j)]));
        let net = Net::new(3, 3, points.collect()).unwrap();
        let n = NurbsSurface::new(flat(), flat(), net, None).unwrap();
        let mut none = Budget::new(0);
        assert_eq!(extruded_along(&n, &mut none, &Stop::new()).unwrap(), None);
    }

    /// The face of `body` at `x`, and its edge at `z`.
    fn side(body: &Brep, x: f64, z: f64) -> (FaceId, EdgeId) {
        let on = |p: Point3| (p.x - x).abs() < 1e-7;
        let ends = |e: scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].map(|t| curve.point(t))
            }
            EdgeShape::Collapsed => panic!("a block's edge"),
        };
        let face = body
            .faces()
            .find(|f| f.uses().all(|u| ends(u.edge()).into_iter().all(on)))
            .unwrap();
        let at = |p: Point3| (p.z - z).abs() < 1e-7;
        let edge = face
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| ends(*e).into_iter().all(at))
            .unwrap();
        (face.id(), edge.id())
    }

    /// Two blocks end to end, the upper one's side 3e-6 out: the lower one's top edge lies 3e-6 off that
    /// side at its rim. The cap is that distance, the rim given or found by the scan of the side's
    /// boundary. With any grant less than its work, or the stop set, the limit or the stop is told, never a
    /// wall with no bound.
    #[test]
    fn a_rim_s_cap_is_told_or_the_limit_is() {
        let doc = Document::default();
        let made = |x: f64, z: f64| {
            let at = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            block(&at, [4.0, 5.0, 3.0].map(Length::from_mm), &doc)
                .unwrap()
                .body
        };
        let (a, b) = (made(0.0, 0.0), made(3e-6, 3.0));
        let ((own, edge), (face, rim)) = (side(&a, 4.0, 3.0), side(&b, 4.0 + 3e-6, 3.0));
        let Some(EdgeShape::Curve { interval, .. }) = a.edge(edge).map(scx_brep::Edge::shape)
        else {
            panic!("a line")
        };
        let solid = |m: Membership| m != Membership::NONE;
        let rule = Rule {
            solid: &solid,
            faces: Faces::Boundary,
        };
        let ops = Operands { a: &a, b: &b };
        let zone = a.resolution().zone().mm();
        for along in [Some(rim), None] {
            let l = Lying {
                side: Side::A,
                edge,
                face,
                t: *interval,
                along,
                ends: [0, 1],
            };
            let cap = |budget: &mut Budget, stop: &Stop| {
                lying_cap(ops, &l, own, zone, &rule, Labels::PLAIN, budget, stop)
            };
            let mut all = Budget::unlimited();
            let told = cap(&mut all, &Stop::new()).unwrap();
            assert!((2.9e-6..4e-6).contains(&told), "{along:?}: {told:e}");
            assert!(all.used() > 0, "{along:?}");
            for grant in 0..all.used() {
                let short = cap(&mut Budget::new(grant), &Stop::new());
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{along:?} {grant}: {short:?}"
                );
            }
            let set = Stop::new();
            set.set();
            let ended = cap(&mut Budget::unlimited(), &set);
            assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
        }
    }
}
