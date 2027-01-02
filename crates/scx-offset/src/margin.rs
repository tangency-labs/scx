// Written for solidcorex. Apache-2.0.
//! How far past its face a NURBS face's offset net must reach (row `PT80`, the pin's
//! `offset_executive::reach::extension_reach`; its `extended_by_margin` is
//! [`scx_surface::extend_by_margin`], shared with the face replacement's, row `PT80c`).
//!
//! A face offset by `d` along its outward normal `n` and a neighbour offset by `e` along
//! `m` meet on the line where `x . n = d` and `x . m = e`. Its foot on the face's tangent
//! plane, measured from the edge along the face's outward binormal `w` (away from the face,
//! square to the edge), is the signed reach `beta (m . w)` with
//! `beta = (e - c d) / (1 - c^2)`, `c = n . m` (`d / (1 + c)` for equal offsets). Faces
//! folded back on each other (`c` near `-1`, equal offsets) or tangent (`c` near `1`) within
//! the tangency angle add nothing: their offsets do not meet near the edge.
//!
//! At a corner the two edges' reach lines `x . w1 = r1`, `x . w2 = r2` cross at
//! `|a w1 + b w2|` from the vertex, `a = (r1 - g r2) / (1 - g^2)`, `b = (r2 - g r1) /
//! (1 - g^2)`, `g = w1 . w2`; edges that run on within the tangency angle make no corner
//! and the larger reach stands.
//!
//! The face's reach is the largest of these over each edge sampled at [`EDGE_SAMPLES`]
//! intervals and over every corner, and its margin is that plus the offset's own length
//! (the pin's `record_extension_reach`). A face with no neighbour (every edge a seam or a
//! lamina edge) has none: its offset meets no other.
//!
//! **Per side.** [`extension_margins`] also says how much of the margin each side of the
//! face's box needs: the reach and the offset where a section meets that side, nothing where
//! none does (the 12-06 ruling OFFSET MARGIN SIZED BY THE MEETS). Its one exact step is the
//! test that a neighbour moves alike along the edge (`|d n - e m|` within the zone, each
//! along its outward normal): their offsets then touch along the edge's image `x + d n`,
//! which lies over the edge itself in the face's `uv`, and the join moves the edge there
//! (`crate::smooth::moved_edges`), so that side needs no room at all. So does a side whose
//! spline edges the join carries near-tangent (row `PF2212`, `crate::smooth::near_tangent`:
//! a net beside a plane, cylinder or sphere, same distance, normals within the pin's
//! tangent-sector angle): the carried edge lies over the edge in `uv` too, its gap from the
//! net recorded. So does a station of a spline edge between two nets at a tangent sector,
//! moved by one signed distance, whose signed reach lies on the face, at most the zone past
//! the edge (row `PF5741`, [`crate::smooth::tangent_sector_nets`]): the two offsets cross
//! there, inside both faces' boxes, and the section finds them. Where the reach lies past
//! the edge the offsets part, and the station keeps its parting as any met edge's, and room
//! for the crossing: twice its reach and the zone, not the offset's length, where every met
//! station of the use (and of both uses at a corner) is such a pair. The angle alone cannot
//! tell an inset from a parting (the same pair, offset the other way, parts); the sign of
//! the reach does. The read is made at the stations and owes
//! `Owed::PartedSampled` as the parting read does. Grown by the whole wall past such sides,
//! a form's star-point corner took a continuation that turns back on itself within half a
//! millimetre of the corner, Natural or Ruled alike, and the shell was refused there
//! (SolidCraft's refit form box, walls 3 to 7, whose edges' offsets cross within about
//! 1.7e-6 per millimetre of wall of their images). The pin has one margin for every side.
//!
//! **An inset corner.** A corner's reach above is the distance of its offset corner's foot
//! from the vertex, whichever way it lies. Past a side, [`extension_margins`] counts it only
//! where the foot lands off the face: an inset's corners move into the face (both reach lines
//! run inside a convex corner, `r1, r2 <= 0`, and inside one of them at a reflex corner),
//! and a foot on the face needs no room past it, only the offset (the 12-07 ruling on row
//! `PF1908`; the pin's one margin counts the distance). The edges' own reaches still count as
//! they are. Only a corner between two moving neighbours is read so: at an open edge or an
//! unmoved neighbour the section runs on past the vertex along that neighbour, and the corner
//! keeps its distance (#21215 shelled 2 and 6 left a section unresolved without it).
//!
//! **A touch end.** Where a met edge ends at a station whose faces move alike (the two offsets
//! touch there, as the tube's and the flare's rounds do where both are tangent to a side), the
//! reach read at that end is about nothing, yet the section runs on from its touch end nearly
//! tangent, as far as its curvatures take it: no station reads that run. So the sides at such a
//! corner, the met edge's own and its neighbour's, take the face's whole margin, the pin's one
//! value for every side (#21215 shelled 2 and 6, where less left the section of the tube's and
//! the flare's top rounds unresolved at their touch end). That is the pin's sizing there, not a
//! proved bound on the run: like every reach here it sizes the net only (**Sampled** below).
//! A corner whose met uses are all tangent sectors between two nets (row `PF5741`) takes no
//! such margin: their sections cross within the reach read at each station of the edge's
//! image along its whole length, the ends included, and run on past no end of it.
//!
//! **Where offsets part.** A met edge whose signed reach lies past it, off the face, by more
//! than the zone at some station is one where the neighbour's offset parts from the face's own
//! (a join by extension: a shell grown away from a concave edge, an inward offset of a convex
//! one): the face's continuation past that side fills the gap and is part of the result.
//! [`Margins::parted`] names those sides; the meets continue them Ruled, as the pin
//! (`crate::meets`, row PF2409). Read at the same stations, so a parting that peaks between
//! them within the zone at each is missed and its side goes on Natural: the read owes
//! [`Owed::PartedSampled`](scx_num::cert::Owed::PartedSampled) (a certified enclosure of the
//! reach along the edge, row PF2977) wherever it was made ([`Margins::parted_read`]). The pin
//! makes no such read: it continues every side Ruled.
//!
//! **An edge's own side.** The binormal at an edge's end is read from the edge's tangent inside it
//! ([`crate::stations::edge_tangent`]). The curve itself may go on round a corner there: the
//! outline of a loft's section is one curve over all its sides. Read past the end, the next side's
//! tangent made the two reach lines at that corner nearly parallel: on a square lofted to a circle
//! three of four like walls were asked for a margin of 9.6 walls in place of 2, their continuation
//! was refused, and the shell with it (#2713, row `PF14085`).
//!
//! **Sampled.** The reach is read at stations, as the pin reads it: a sector angle that
//! peaks between stations is not seen. It sizes the net and nothing else. The net is
//! certified over whatever it covers, and an edge that runs past it is refused by the
//! replacement as a gap, so a short margin costs a refusal, never a wrong body.

use std::collections::BTreeMap;

use scx_brep::{EdgeShape, Face, FaceId, FaceSide, UseGeom};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::SideMargins;

/// The intervals each edge is sampled at (the pin's `EDGE_SAMPLES`).
pub(crate) const EDGE_SAMPLES: u32 = scx_surface::MARGIN_STATIONS;

/// The angle within which two faces, or two edges at a corner, are tangent
/// ([`scx_surface::MARGIN_ANGLE`]).
pub(crate) const TANGENT_ANGLE: f64 = scx_surface::MARGIN_ANGLE;

/// One end of an edge use: its signed reach and outward binormal, and whether its two faces
/// move alike there (`alike`, as [`extension_margins`] reads it; false for a seam or a lamina
/// edge).
#[derive(Clone, Copy, Debug)]
struct End {
    reach: f64,
    outward: Vec3,
    alike: bool,
    /// The face's unit natural normal there (the loop turns left about it).
    natural: Vec3,
    /// Whether the neighbour there moves (is offset): only a corner between two moving
    /// neighbours is read for where its foot lands; an open or unmoved one keeps the
    /// unsigned corner reach.
    moves: bool,
}

/// The signed reach past an edge of a face with outward normal `own_n` offset by `own`,
/// whose neighbour has outward normal `other_n` and is offset by `other`, the face's
/// outward binormal being `outward` (module docs); zero where the offsets do not meet.
fn signed_reach(
    own_n: Vec3,
    other_n: Vec3,
    outward: Vec3,
    own: f64,
    other: f64,
    tangent_sine: f64,
) -> f64 {
    let c = own_n.dot(other_n);
    let sine_squared = (tangent_sine * tangent_sine).max(EFF_ZERO);
    #[allow(clippy::float_cmp)] // the same asked offset, not a computed value
    let beta = if own == other {
        // 1 + c is about the square of the angle off opposite, halved
        let den = 1.0 + c;
        if den <= 0.5 * sine_squared {
            return 0.0;
        }
        own / den
    } else {
        let den = 1.0 - c * c;
        if den <= sine_squared {
            return 0.0;
        }
        (other - c * own) / den
    };
    beta * other_n.dot(outward)
}

/// The distance from a vertex of the crossing of the reach lines of the edges meeting
/// there, `into` ending at it and `out` starting (module docs).
fn corner_reach(into: End, out: End, tangent_sine: f64) -> f64 {
    let g = into.outward.dot(out.outward);
    let det = 1.0 - g * g;
    if det <= (tangent_sine * tangent_sine).max(EFF_ZERO) {
        return into.reach.abs().max(out.reach.abs());
    }
    let a = (into.reach - g * out.reach) / det;
    let b = (out.reach - g * into.reach) / det;
    (a * a + b * b + 2.0 * a * b * g).max(0.0).sqrt()
}

/// Whether the foot of the offset corner where `into` ends and `out` starts lands on the face
/// near the vertex (module docs, "An inset corner"). The foot `p` lies on both reach lines,
/// `p . w1 = r1` and `p . w2 = r2`, and the face near the vertex is the part of the tangent
/// plane inside both edges (`x . w <= 0`) at a convex corner, inside either at a reflex one,
/// and inside the one line where the edges run on within the tangency angle. A cusp (edges
/// folding back within the angle) is read as off the face.
fn corner_on_face(into: End, out: End, tangent_sine: f64) -> bool {
    if !(into.moves && out.moves) {
        return false;
    }
    let (r1, r2) = (into.reach, out.reach);
    let g = into.outward.dot(out.outward);
    if 1.0 - g * g <= (tangent_sine * tangent_sine).max(EFF_ZERO) {
        return g > 0.0 && r1 <= 0.0 && r2 <= 0.0;
    }
    // The loop turns left about the normal at a convex corner, and so do the binormals.
    let convex = into.outward.cross(out.outward).dot(into.natural) > 0.0;
    if convex {
        r1 <= 0.0 && r2 <= 0.0
    } else {
        r1 <= 0.0 || r2 <= 0.0
    }
}

/// The sign that turns `face`'s natural normal outward from its material: `-1` where the
/// front is solid (the executive's `along`, `offsets_by`).
pub(crate) fn outward_sign(face: Face<'_>) -> f64 {
    if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    }
}

/// The unit natural normal of `face` at the image of edge parameter `t` on `geom`.
fn normal_at(face: Face<'_>, geom: &UseGeom, t: f64) -> Option<Vec3> {
    let UseGeom::Pcurve { curve, .. } = geom else {
        return None;
    };
    let n = face
        .surface()
        .normal(curve.point(t), [Approach::Above; 2])?;
    Some(n.as_vec())
}

/// How far past `face` its offset's surface must reach for its neighbours' offsets to meet
/// it (module docs): `None` for a face with no neighbour. `distances` holds each moved
/// face's offset along its outward normal; a face not in it stays where it is.
pub(crate) fn extension_margin(face: Face<'_>, distances: &BTreeMap<FaceId, f64>) -> Option<f64> {
    extension_margins(face, distances, 0.0).map(|m| m.all)
}

/// A face's extension margin, and the part of it each side of its box needs
/// ([`extension_margins`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Margins {
    /// The face's margin (the pin's, one for every side): the largest reach and the offset.
    pub(crate) all: f64,
    /// Past each side of the face's box: the largest reach of the meets on that side and the
    /// offset; 0 past a side whose edges are met by no section.
    pub(crate) sides: SideMargins,
    /// The sides (in the pin's `BoxSide::ALL` order) holding an edge where the neighbour's
    /// offset parts from the face's own (module docs, "Where offsets part"): the continuation
    /// past such a side is part of the result.
    pub(crate) parted: [bool; 4],
    /// Whether [`Self::parted`] was read at all: some met edge's neighbour is offset too, so
    /// a side could part. The read is sampled (module docs, "Where offsets part"); the caller
    /// notes `Owed::PartedSampled` on the face when it is.
    pub(crate) parted_read: bool,
}

/// Which sides of a face's box a use's stations lie on: all four for one that leaves the
/// sides (an edge inside a trimmed face's box).
#[derive(Debug, Clone, Copy)]
struct OnSides([bool; 4]);

impl OnSides {
    const ALL: Self = Self([true; 4]);
    const NONE: Self = Self([false; 4]);

    /// The sides of `fb` every point of `uvs` lies on, to a millionth of the box across; all
    /// four where they lie on none.
    fn of(fb: Extent2d, uvs: &[Point2]) -> Self {
        let (u, v) = (fb.x_interval(), fb.y_interval());
        let (su, sv) = (1.0e-6 * u.length(), 1.0e-6 * v.length());
        let on = |f: &dyn Fn(Point2) -> bool| !uvs.is_empty() && uvs.iter().all(|&p| f(p));
        let sides = [
            on(&|p| (p.x - u.min()).abs() <= su),
            on(&|p| (p.x - u.max()).abs() <= su),
            on(&|p| (p.y - v.min()).abs() <= sv),
            on(&|p| (p.y - v.max()).abs() <= sv),
        ];
        if sides.contains(&true) {
            Self(sides)
        } else {
            Self::ALL
        }
    }

    fn or(self, other: Self) -> Self {
        let [a, b, c, d] = self.0;
        let [e, f, g, h] = other.0;
        Self([a || e, b || f, c || g, d || h])
    }
}

/// Raises the margin of each side `on` holds to `m`.
fn raise(sides: &mut SideMargins, on: OnSides, m: f64) {
    let [a, b, c, d] = on.0;
    for (yes, side) in [
        (a, &mut sides.u_min),
        (b, &mut sides.u_max),
        (c, &mut sides.v_min),
        (d, &mut sides.v_max),
    ] {
        if yes {
            *side = side.max(m);
        }
    }
}

/// One edge use's stations, read for the margins.
struct UseReach {
    /// The ends' reach and outward binormal, in the loop's order.
    ends: (End, End),
    /// Its largest reach.
    reach: f64,
    /// Whether a section meets it: it has a neighbour whose move differs from the face's own
    /// at some station by more than `zone` (`w = d n`, each along its outward normal).
    met: bool,
    /// Whether the neighbour's offset parts from the face's own there: a station met, whose
    /// neighbour is offset too, where the signed reach lies past the edge, off the face, by
    /// more than `zone`.
    parts: bool,
    /// Whether every station a section meets is a tangent sector between two nets moved by
    /// one signed distance (row `PF5741`): its room is its own reach, not the offset's length.
    local: bool,
    /// The sides of the face's box it lies on.
    on: OnSides,
}

/// The signed reach of a tangent sector between two nets (row `PF5741`): the foot, on the
/// face's tangent plane along its outward binormal `w`, of the line where the planes
/// `x . n = d` and `x . m = e` cross (`n`, `m` the outward unit normals, `d` = `own`, `e` =
/// `other`). On the first plane `x = d n + r w + s b`, `b` along the edge, square to both
/// normals (the edge lies on both faces), so `r (m . w) = e - d (m . n)`, and `1 - m . n = |n - m|^2 / 2`
/// keeps the small angle's cancellation out: `r = ((e - d) + d |n - m|^2 / 2) / (m . w)`.
/// For equal distances it is [`signed_reach`]'s `d (m . w) / (1 + c)`. `None` where the
/// division cannot resolve `r` to `zone` (`m . w` about nothing against the distances'
/// rounding).
fn sector_reach(n: Vec3, m: Vec3, w: Vec3, own: f64, other: f64, zone: f64) -> Option<f64> {
    let mw = m.dot(w);
    if mw.abs() * zone <= EFF_ZERO * (own.abs() + other.abs()) {
        return None;
    }
    let r = ((other - own) + 0.5 * own * (n - m).length_squared()) / mw;
    r.is_finite().then_some(r)
}

/// The room past a side for a reach `r` read at a tangent sector between two nets (row
/// `PF5741`): the crossing's foot lies `r` past the edge on the face's tangent plane; twice
/// that and the zone allow for the face's turn under it. A short room costs a refusal (module
/// docs, "Sampled"), never a wrong body.
fn sector_room(r: f64, zone: f64) -> f64 {
    2.0 * r + zone
}

/// [`extension_margin`] (as `all`) and how much of it each side of the face's box needs
/// (`sides`): the largest reach at the stations and corners on that side, plus the offset,
/// past a side with a use some section meets; nothing past a side whose every use is a seam,
/// a lamina edge, or an edge whose two faces move alike along it to `zone` (their offsets
/// touch along the edge's image, which lies over the edge in the face's own `uv`, and the join
/// moves it there rather than meeting it, `crate::smooth::moved_edges`). A use whose stations
/// leave the box's sides counts for all four, and a corner for the sides of both its uses. A
/// corner where a met use ends at a station its faces move alike at (a touch end, module docs)
/// gives the sides of both its uses the whole margin. `None` for a face with no neighbour.
pub(crate) fn extension_margins(
    face: Face<'_>,
    distances: &BTreeMap<FaceId, f64>,
    zone: f64,
) -> Option<Margins> {
    let own = distances.get(&face.id()).copied().unwrap_or(0.0);
    let tangent_sine = fmath::sin(TANGENT_ANGLE);
    let own_sign = outward_sign(face);
    let fb = face.uv_box();
    let mut reach = 0.0_f64;
    let mut met = false;
    let mut sides = SideMargins::default();
    // The sides at a corner where a section ends at a touch: they take the whole margin.
    let mut touched = OnSides::NONE;
    let mut parted = OnSides::NONE;
    let mut parted_read = false;
    for lp in face.loops() {
        let mut uses: Vec<UseReach> = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // A seam's other use is on the face itself (its offset runs on across), a lamina
            // edge has none: neither has a neighbour to meet.
            let other = edge.uses().find(|o| o.face().id() != face.id());
            // Whether the join may carry it near-tangent (row `PF2212`: a spline between a
            // net and a plane, cylinder or sphere).
            let near = other.is_some_and(|o| {
                crate::smooth::near_tangent_kinds(curve, face.surface(), o.face().surface())
            });
            // Whether it is a spline between two nets (row `PF5741`): at a tangent sector it
            // needs no room where its offsets cross on the face, read station by station.
            let nets = other.is_some_and(|o| {
                crate::smooth::tangent_sector_nets(curve, face.surface(), o.face().surface())
            });
            let forward = u.sense() == Sense::Forward;
            let (lo, hi) = (interval.min(), interval.max());
            let mut first = None;
            let mut last = None;
            let mut use_reach = 0.0_f64;
            let mut use_met = false;
            let mut use_parts = false;
            let mut use_local = true;
            let mut uvs = Vec::new();
            for i in 0..=EDGE_SAMPLES {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(EDGE_SAMPLES);
                let Some(natural) = normal_at(face, u.geom(), t) else {
                    continue;
                };
                if let UseGeom::Pcurve { curve, .. } = u.geom() {
                    uvs.push(curve.point(t));
                }
                // The face lies to the left of its loop about its natural normal.
                // Read from inside the edge: the outline of a loft's section is one curve over all
                // its sides and turns its corner at the edge's end.
                let Some(ahead) = crate::stations::edge_tangent((curve, *interval), t) else {
                    continue;
                };
                let run = if forward { ahead } else { -ahead };
                let Some(into) = natural.cross(run).normalized() else {
                    continue;
                };
                let outward = -into.as_vec();
                let end = match other {
                    None => End {
                        reach: 0.0,
                        outward,
                        alike: false,
                        natural,
                        moves: false,
                    },
                    Some(o) => {
                        met = true;
                        let of = o.face();
                        let Some(m) = normal_at(of, o.geom(), t) else {
                            continue;
                        };
                        let e = distances.get(&of.id()).copied().unwrap_or(0.0);
                        let (n_own, n_other) = (natural * own_sign, m * outward_sign(of));
                        // `zone` 0 (the pin's one margin) counts every neighbour as met.
                        let alike = e != 0.0 && (n_own * own - n_other * e).length() <= zone;
                        // A near-tangent spline carried by the join is not met either (row
                        // `PF2212`, `crate::smooth::near_tangent`).
                        let sector = e != 0.0
                            && zone > 0.0
                            && crate::smooth::near_tangent(n_own * own, n_other * e, zone);
                        // Between two nets at a tangent sector, moved by one signed distance
                        // to the zone, the offsets cross where the tangent planes' reach says
                        // ([`sector_reach`], which `signed_reach` leaves 0 inside the margin
                        // angle unless the distances are identical): on the face (at most the
                        // zone past the edge) the section is found inside both boxes and the
                        // station needs no room; past it they part, and the station keeps its
                        // room and its parting (row `PF5741`). The angle alone cannot tell:
                        // the same pair parts one way and insets the other. A reach the
                        // division cannot resolve to the zone is no pair: ordinary room.
                        let sector_r = (nets && sector && (own - e).abs() <= zone)
                            .then(|| sector_reach(n_own, n_other, outward, own, e, zone))
                            .flatten();
                        let pair = sector_r.is_some();
                        let reach = sector_r.unwrap_or_else(|| {
                            signed_reach(n_own, n_other, outward, own, e, tangent_sine)
                        });
                        let inset = pair && reach <= zone;
                        let carried = alike || (near && sector) || inset;
                        use_met |= !carried;
                        use_local &= carried || pair;
                        // Offsets part only where the neighbour is offset too: an open
                        // (removed) or unmoved neighbour keeps its own surface, which the
                        // continuation meets as it is (the joined slot loft's open top).
                        use_parts |= !carried && e != 0.0 && reach > zone;
                        // An inset read at stations is a parting read too: one that peaks
                        // past the zone between them is missed (`Owed::PartedSampled`).
                        parted_read |= (!carried || inset) && e != 0.0;
                        End {
                            reach,
                            outward,
                            alike,
                            natural,
                            moves: e != 0.0,
                        }
                    }
                };
                use_reach = use_reach.max(end.reach.abs());
                first.get_or_insert(end);
                last = Some(end);
            }
            reach = reach.max(use_reach);
            if let (Some(a), Some(b)) = (first, last) {
                uses.push(UseReach {
                    ends: if forward { (a, b) } else { (b, a) },
                    reach: use_reach,
                    met: use_met,
                    parts: use_parts,
                    local: use_local,
                    on: fb.map_or(OnSides::ALL, |fb| OnSides::of(fb, &uvs)),
                });
            }
        }
        for x in &uses {
            if x.met {
                let room = if x.local {
                    sector_room(x.reach, zone)
                } else {
                    x.reach + own.abs()
                };
                raise(&mut sides, x.on, room);
            }
            if x.met && x.parts {
                parted = parted.or(x.on);
            }
        }
        // Each use's end meets the next one's start: the loop closes.
        let next = uses.iter().cycle().skip(1);
        for (a, b) in uses.iter().zip(next) {
            let corner = corner_reach(a.ends.1, b.ends.0, tangent_sine);
            reach = reach.max(corner);
            // Both uses' met stations are tangent sectors between two nets (row `PF5741`):
            // their sections are read along their whole length, within their reach of the
            // edges' images, and run on from no touch end.
            let local = (!a.met || a.local) && (!b.met || b.local);
            if a.met || b.met {
                // A foot on the face needs no room past it (module docs, "An inset corner").
                let past = if corner_on_face(a.ends.1, b.ends.0, tangent_sine) {
                    0.0
                } else {
                    corner
                };
                let room = if local {
                    sector_room(past, zone)
                } else {
                    past + own.abs()
                };
                raise(&mut sides, a.on.or(b.on), room);
            }
            if !local && ((a.met && a.ends.1.alike) || (b.met && b.ends.0.alike)) {
                touched = touched.or(a.on.or(b.on));
            }
        }
    }
    let all = reach + own.abs();
    raise(&mut sides, touched, all);
    met.then_some(Margins {
        all,
        sides,
        parted: parted.0,
        parted_read,
    })
}

/// The sides of `face`'s box its use of `edge` lies on, read at the margins' stations
/// ([`EDGE_SAMPLES`]): all four for one that leaves the sides, none where the face has no
/// such use or no box.
pub(crate) fn use_sides(face: Face<'_>, edge: scx_brep::EdgeId) -> [bool; 4] {
    let Some(fb) = face.uv_box() else {
        return [false; 4];
    };
    let mut on = OnSides::NONE;
    for lp in face.loops() {
        for u in lp.uses().filter(|u| u.edge().id() == edge) {
            let (EdgeShape::Curve { interval, .. }, UseGeom::Pcurve { curve, .. }) =
                (u.edge().shape(), u.geom())
            else {
                continue;
            };
            let (lo, hi) = (interval.min(), interval.max());
            let uvs: Vec<Point2> = (0..=EDGE_SAMPLES)
                .map(|i| curve.point(lo + (hi - lo) * f64::from(i) / f64::from(EDGE_SAMPLES)))
                .collect();
            on = on.or(OnSides::of(fb, &uvs));
        }
    }
    on.0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(x: f64, y: f64, z: f64) -> Vec3 {
        let v = Vec3::new(x, y, z);
        v * (1.0 / v.length())
    }

    /// The square of 16 (one outline curve over its four sides) lofted 8 up to the circle of radius
    /// 10, its walls moved 1.2 in and its caps open: the four walls are turns of each other and get
    /// one margin, 2 walls and a little. Three got 9.6, by the next side's tangent at their corner.
    #[test]
    fn like_walls_of_a_loft_get_one_margin() {
        use scx_brep::Document;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_make::loft::{Loft, LoftRules, Section, loft};
        use scx_num::budget::Stop;
        use scx_num::frame::Frame;
        use scx_num::vector3d::Point3;
        use scx_planar::Segment;
        let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let corners =
            [(-8.0, -8.0), (8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)].map(|(x, y)| Point2::new(x, y));
        let mut next = corners;
        next.rotate_left(1);
        let sides = corners
            .iter()
            .zip(&next)
            .map(|(&a, &b)| Segment::line(a, b));
        let sections = [
            Section::new(level(0.0), sides.collect()).with_joins(vec![false; 4]),
            Section::new(
                level(8.0),
                vec![Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward)],
            )
            .with_joins(vec![false]),
        ];
        let d = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let body = loft(&sections, &Loft::new(LoftRules::for_new_loft()), &mut cx)
            .unwrap()
            .body;
        let walls: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)))
            .collect();
        assert_eq!(walls.len(), 4);
        let distances = walls.iter().map(|f| (f.id(), -1.2)).collect();
        for &f in &walls {
            let m = extension_margins(f, &distances, 1e-5).unwrap();
            assert!((m.all - 2.416).abs() < 1e-3, "{:?}: {m:?}", f.id());
        }
    }

    /// Two degree (1, 2) nets on -1 <= y <= 1 joined along the curved edge x = 0 (row
    /// `PF5741`, the reviewer's pair): left z = 0.01 y^2 - 0.002 x on [-1, 0], right
    /// z = 0.01 y^2 + 0.002 x on [0, 1], both normals up (within 0.23 degrees of each other).
    fn creased_pair() -> scx_brep::Brep {
        creased_pair_of(0.002)
    }

    /// [`creased_pair`] with slopes `-slope` and `+slope`.
    fn creased_pair_of(slope: f64) -> scx_brep::Brep {
        use scx_brep::Document;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::budget::Stop;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let patch = |x0: f64, x1: f64, slope: f64| {
            let mut pts = Vec::new();
            for x in [x0, x1] {
                for (y, z) in [(-1.0, 0.01), (0.0, -0.01), (1.0, 0.01)] {
                    pts.push([x, y, z + slope * x]);
                }
            }
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(2, 3, pts).unwrap(),
                None,
            )
            .unwrap()
        };
        let d = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let a = scx_make::nurbs_sheet(patch(-1.0, 0.0, -slope), None, &mut cx)
            .unwrap()
            .body;
        let b = scx_make::nurbs_sheet(patch(0.0, 1.0, slope), None, &mut cx)
            .unwrap()
            .body;
        scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, &mut cx)
            .unwrap()
            .done
            .body
    }

    /// Moved down 3 (against the normals) the pair's offsets part, at least 0.012 apart: the
    /// side on the edge keeps its parting and room for the crossing, twice its reach (about
    /// 0.006) and the zone, not the offset's 3; the corners give the free sides at its ends
    /// the same. Moved up 3 they cross under the edge's image, on both faces: no side needs
    /// room. Both reads are sampled (row `PF5741`).
    #[test]
    fn a_creased_pair_of_nets_parts_one_way_and_insets_the_other() {
        let body = creased_pair();
        assert_eq!(body.faces().len(), 2);
        for face in body.faces() {
            let mut distances = BTreeMap::new();
            for d in [-3.0, 3.0] {
                for f in body.faces() {
                    distances.insert(f.id(), d);
                }
                let m = extension_margins(face, &distances, 1e-5).unwrap();
                let s = [m.sides.u_min, m.sides.u_max, m.sides.v_min, m.sides.v_max];
                let parted: Vec<usize> = (0..4).filter(|&i| m.parted[i]).collect();
                assert!(m.parted_read, "{d}");
                if d < 0.0 {
                    assert_eq!(parted.len(), 1, "{d}: {parted:?}");
                    let r = s[parted[0]];
                    assert!((0.0120..0.01202).contains(&r), "{d}: room {r}");
                    assert!(s.iter().all(|&x| x <= r), "{d}: {s:?}");
                } else {
                    assert!(
                        s.iter().all(|&x| x == 0.0) && parted.is_empty(),
                        "{d}: {s:?}"
                    );
                }
            }
        }
    }

    /// The rooms of each face of `body` (by id), moved by `moves` (by id): the face's one parted
    /// side's room, `None` where no side parts. Every face has `parted_read` and no side
    /// bigger than its parted one.
    fn rooms_by_face(
        body: &scx_brep::Brep,
        moves: &BTreeMap<FaceId, f64>,
    ) -> BTreeMap<FaceId, Option<f64>> {
        let mut rooms = BTreeMap::new();
        for face in body.faces() {
            let m = extension_margins(face, moves, 1e-5).unwrap();
            let s = [m.sides.u_min, m.sides.u_max, m.sides.v_min, m.sides.v_max];
            let parted: Vec<usize> = (0..4).filter(|&i| m.parted[i]).collect();
            assert!(m.parted_read && parted.len() <= 1, "{moves:?}: {parted:?}");
            let room = parted.first().map(|&i| s[i]);
            assert!(
                s.iter().all(|&x| x <= room.unwrap_or(0.0)),
                "{moves:?}: {s:?}"
            );
            rooms.insert(face.id(), room);
        }
        rooms
    }

    /// The pair moved down by distances unequal within the zone parts as at equal ones (the
    /// reviewer's rows, row `PF5741`): one ulp apart, each face's edge side takes 0.01201; 5e-6
    /// apart, the face moved further takes less, the other more (0.00951 and 0.01451), each
    /// whichever face is moved by which. Before the tangent planes' reach both read 0. The room
    /// is read by the move on each face (`want[0]` for the face moved -3, `want[1]` for the
    /// other), in both face orders, so the right numbers on the wrong faces fail.
    ///
    /// Derivation (`sector_reach`, `sector_room`): at the middle station the unit normals are
    /// `(+-s, 0, 1) / sqrt(1 + s^2)`, `|n - m|^2 = 4 s^2 / (1 + s^2)`, the binormal `w` along
    /// `(1, 0, -s)` gives `m . w = -2 s / (1 + s^2)`; with `s = 0.002`, `|n - m|^2 = 1.6e-5`,
    /// `m . w = -0.004`. A face moved by `d` whose neighbour is moved by `e` has
    /// `r = ((e - d) + d |n - m|^2 / 2) / (m . w)` and room `2 r + zone` (zone 1e-5): for
    /// `d = -3`, `e = -2.999995`, `r = (5e-6 - 2.4e-5) / -0.004 = 0.00475`, room 0.00951; for
    /// `d = -2.999995`, `e = -3`, `r = (-5e-6 - 2.4e-5) / -0.004 = 0.00725`, room 0.01451. At
    /// equal moves `r = -3 * -0.004 / 2 = 0.006`, room 0.01201.
    #[test]
    fn a_creased_pair_moved_unequally_within_the_zone_still_parts() {
        let body = creased_pair();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        for (second, want) in [
            (-2.999_999_999_999_999_6, [0.01201, 0.01201]),
            (-2.999_995, [0.009_51, 0.014_51]),
        ] {
            for order in [[0, 1], [1, 0]] {
                let moves: BTreeMap<FaceId, f64> =
                    [(ids[order[0]], -3.0), (ids[order[1]], second)].into();
                let rooms = rooms_by_face(&body, &moves);
                for (k, w) in want.into_iter().enumerate() {
                    let r = rooms[&ids[order[k]]].expect("parted");
                    assert!(
                        (r - w).abs() < 2e-7,
                        "{second} {order:?} move {k}: {rooms:?}"
                    );
                }
            }
        }
    }

    /// One-sided (reviewer's row, `PF5795`): with slopes +-0.0004 the pair moved by -3 and
    /// -2.999995 parts on one face only, the one moved the less; the other's offset crosses on
    /// the face, so it needs no room. A sign reversal of the distance difference gives the
    /// faces the other way about, or both a room, and fails here.
    ///
    /// Derivation: as above, `|n - m|^2 = 4 s^2 / (1 + s^2) = 6.4e-7`, `m . w = -2 s / (1 + s^2)
    /// = -0.0008` at the middle station. Face moved -3 (neighbour -2.999995):
    /// `r = (5e-6 - 3 * 6.4e-7 / 2) / -0.0008 = 4.04e-6 / -0.0008 = -0.00505`, behind the edge, on
    /// the face: no parting, no room. Face moved -2.999995 (neighbour -3):
    /// `r = (-5e-6 - 9.6e-7) / -0.0008 = 0.00745`, room `2 r + 1e-5 = 0.01491`.
    /// The largest reach is at the box's ends
    /// `y = +-1`, where the surfaces' normals lean 0.02 in `y` and the edge's tangent with
    /// them (the same formula with the leaning `n`, `m`, `w`: `m . w` grows by 1.3e-4
    /// relatively): `r = 0.00745101`, room 0.01491202. (At `s = 0.002` the middle station is
    /// the largest, and the rooms above hold to 1e-8.)
    #[test]
    fn a_creased_pair_one_side_parts_the_other_does_not() {
        let body = creased_pair_of(0.0004);
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        for order in [[0, 1], [1, 0]] {
            let moves: BTreeMap<FaceId, f64> =
                [(ids[order[0]], -3.0), (ids[order[1]], -2.999_995)].into();
            let rooms = rooms_by_face(&body, &moves);
            assert_eq!(rooms[&ids[order[0]]], None, "{order:?}: {rooms:?}");
            let r = rooms[&ids[order[1]]].expect("the second face parts");
            assert!((r - 0.014_912_02).abs() < 2e-7, "{order:?}: {rooms:?}");
        }
    }

    #[test]
    fn a_use_lies_on_the_sides_its_stations_lie_on() {
        let fb = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
        let p = Point2::new;
        // along the least u
        let on = OnSides::of(fb, &[p(0.0, 0.0), p(1e-9, 1.0), p(0.0, 2.0)]);
        assert_eq!(on.0, [true, false, false, false]);
        // a corner stands on two sides
        assert_eq!(
            OnSides::of(fb, &[p(1.0, 2.0)]).0,
            [false, true, false, true]
        );
        // inside the box, or no stations: all four
        assert_eq!(OnSides::of(fb, &[p(0.0, 0.0), p(0.5, 1.0)]).0, [true; 4]);
        assert_eq!(OnSides::of(fb, &[]).0, [true; 4]);
    }

    #[test]
    fn a_margin_raises_only_its_sides() {
        let mut m = SideMargins::default();
        raise(&mut m, OnSides([true, false, false, false]), 2.0);
        raise(&mut m, OnSides([true, false, false, true]), 1.0);
        assert_eq!(
            m,
            SideMargins {
                u_min: 2.0,
                u_max: 0.0,
                v_min: 0.0,
                v_max: 1.0
            }
        );
        let both = OnSides([true, false, false, false]).or(OnSides([false, false, true, false]));
        assert_eq!(both.0, [true, false, true, false]);
    }

    #[test]
    fn a_right_angle_reaches_the_offset() {
        // A floor (normal +z) and a wall (normal +x) at the edge along y; the floor's
        // outward binormal is +x. Each offset by d: the meeting is d past the edge.
        let r = signed_reach(Vec3::Z, Vec3::X, Vec3::X, 2.0, 2.0, 0.0);
        assert!((r - 2.0).abs() < 1e-12);
    }

    #[test]
    fn an_edge_of_interior_angle_a_reaches_d_cot_half_a() {
        // The floor's outward binormal +x; the wall at interior angle a to the floor, its
        // outward normal turned a - 90 degrees from +x towards +z.
        let d = 1.5;
        for deg in [20.0_f64, 45.0, 60.0, 90.0, 135.0] {
            let a = deg.to_radians();
            let m = unit(fmath::sin(a), 0.0, -fmath::cos(a));
            let r = signed_reach(Vec3::Z, m, Vec3::X, d, d, fmath::sin(TANGENT_ANGLE));
            let want = d / fmath::tan(0.5 * a);
            assert!(
                (r - want).abs() < 1e-12 * want.abs().max(1.0),
                "{deg}: {r} {want}"
            );
        }
    }

    #[test]
    fn an_unmoved_neighbour_square_to_the_face_reaches_nothing() {
        // The wall stays: the floor's offset plane meets it on the edge's own line.
        let r = signed_reach(Vec3::Z, Vec3::X, Vec3::X, 2.0, 0.0, 0.0);
        assert!(r.abs() < 1e-12);
    }

    #[test]
    fn folded_and_tangent_faces_reach_nothing() {
        let ts = fmath::sin(TANGENT_ANGLE);
        // a knife edge: normals opposite
        assert_eq!(signed_reach(Vec3::Z, -Vec3::Z, Vec3::X, 1.0, 1.0, ts), 0.0);
        // tangent faces offset apart
        assert_eq!(signed_reach(Vec3::Z, Vec3::Z, Vec3::X, 1.0, 2.0, ts), 0.0);
    }

    #[test]
    fn a_square_corner_reaches_the_diagonal() {
        // Two edges at a right corner, each reaching d: the corner is d sqrt 2 off.
        let into = End {
            reach: 1.0,
            outward: Vec3::X,
            alike: false,
            natural: Vec3::Z,
            moves: true,
        };
        let out = End {
            reach: 1.0,
            outward: Vec3::Y,
            alike: false,
            natural: Vec3::Z,
            moves: true,
        };
        let r = corner_reach(into, out, fmath::sin(TANGENT_ANGLE));
        assert!((r - 2.0_f64.sqrt()).abs() < 1e-12);
    }

    fn end(reach: f64, outward: Vec3) -> End {
        End {
            reach,
            outward,
            alike: false,
            natural: Vec3::Z,
            moves: true,
        }
    }

    #[test]
    fn an_inset_corner_lands_on_the_face() {
        let ts = fmath::sin(TANGENT_ANGLE);
        // A convex right corner (the loop turns left about +z: binormal -y, then +x).
        let (w1, w2) = (-Vec3::Y, Vec3::X);
        assert!(corner_on_face(end(-2.0, w1), end(-2.0, w2), ts));
        assert!(corner_on_face(end(-2.0, w1), end(0.0, w2), ts));
        assert!(!corner_on_face(end(2.0, w1), end(2.0, w2), ts));
        assert!(!corner_on_face(end(-2.0, w1), end(1.0, w2), ts));
        // The triangle's 45 degree corner: the foot of an inset by 2 lies inside both edges,
        // 2 (2 + sqrt 2) = 6.83 along each from the vertex.
        let h = unit(1.0, 1.0, 0.0);
        assert!(corner_on_face(end(-2.0, -Vec3::Y), end(-2.0, h), ts));
        // A reflex corner (the loop turns right): on the face where either line is inside.
        let (into, out) = (end(-2.0, Vec3::X), end(1.0, -Vec3::Y));
        assert!(into.outward.cross(out.outward).dot(Vec3::Z) < 0.0);
        assert!(corner_on_face(into, out, ts));
        assert!(!corner_on_face(end(1.0, Vec3::X), end(1.0, -Vec3::Y), ts));
        // Edges running on: one line, the foot on the face only inside it.
        let on = unit(1.0, 1e-4, 0.0);
        assert!(corner_on_face(end(-1.0, Vec3::X), end(-3.0, on), ts));
        assert!(!corner_on_face(end(-1.0, Vec3::X), end(3.0, on), ts));
        // A cusp (folding back): read as off the face.
        assert!(!corner_on_face(end(-1.0, Vec3::X), end(-1.0, -on), ts));
    }

    #[test]
    fn edges_running_on_make_no_corner() {
        let into = End {
            reach: 1.0,
            outward: Vec3::X,
            alike: false,
            natural: Vec3::Z,
            moves: true,
        };
        let out = End {
            reach: 3.0,
            outward: unit(1.0, 1e-4, 0.0),
            alike: false,
            natural: Vec3::Z,
            moves: true,
        };
        assert_eq!(corner_reach(into, out, fmath::sin(TANGENT_ANGLE)), 3.0);
    }
}
