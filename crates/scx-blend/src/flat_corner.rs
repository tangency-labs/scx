// Written for solidcorex. Apache-2.0.
//! Two picked edges of a narrow flat that are one corner (row `PF3962`, ruled by the owner
//! 12-14).
//!
//! **The case.** A vertical edge of a block broken by a narrow flat at 45 degrees (a hair-thin
//! chamfer nobody sees), and both edges of the flat rounded at `r` in one ask: the user means
//! "round this corner at `r`", one round tangent to the two side faces across the corner,
//! which takes the flat with it. Two rounds cut one by one do not build that: each is wider
//! than the flat ([`crate::Overflow::Off`]) and the crease trim refuses them as changing the same
//! faces ([`crate::RollWhy::Interacts`]); the pin fails to sew them (pin 1dd23931a8, probe in
//! research 88 `PF3962`). Rule B's `A ∩ B` (two crossing bands tied) is no answer either: it
//! holds only where the two bands' other faces are parallel (the owner's 12-14 Q1 (a)).
//!
//! **Read** ([`find`]), from closed forms before anything is built: a plane face `F` with one
//! loop of four line edges, two opposite of which, `e1` and `e2`, are asked as circular rounds
//! (radii `r1`, `r2`, one ask or two) or as equal chord chamfers (setback `d`), `F` meeting a
//! plane `A` at `e1` and a plane `B` at `e2`, both edges convex and parallel; the two picks'
//! bands on `F` overlap, so they cannot be cut side by side: `w < r1 tan(α1/2) + r2
//! tan(α2/2)` (`α` the turn between `F`'s and the side's outward normals), or `w < 2d`. Where
//! the bands fit, the picks are two blends, answered as before. `A` and `B` meet at an angle
//! (parallel planes hold no corner: rule B's case), along a line parallel to the edges, the
//! virtual corner `K`.
//!
//! - **Rounds** (rows `PF3962`, `PF4027`, `PF4029`): one round across the corner at the
//!   larger radius `r` (the owner's 12-14 ruling: the smaller pick is named,
//!   [`NotHonoured::CornerAtLarger`]). Where the bands overlap, its axis lies at least `r`
//!   inside `F`'s plane, so the round lies wholly behind `F` and takes it whole: at equal radii
//!   the two conditions are one (the two rounds' centres and the corner round's meet at the
//!   width where the bands just meet, `2 r tan(α/2)` at a symmetric flat, `0.83 r` at a 45
//!   degree flat on a square corner), so the corner round runs up to the width where the two
//!   rounds meet as one round, and the result goes on smoothly into two rounds past it, with
//!   no refused width between. The round's feet, `r cot(θ/2)` from `K` (`θ` the angle between
//!   `A` and `B`), lie on `A` and `B` themselves: the strip of each between its picked edge
//!   and the foot line holds no other edge of the face (each a line), so the round runs on the
//!   two side faces and nowhere else. A rib whose top is the flat and whose drafted walls meet
//!   far past the body (1 degree: the feet 57 mm down, past the walls) answers as before; one
//!   whose walls meet within reach (10 or 30 degrees) is rounded as its pointed twin is.
//! - **Chamfers**, only where one plane is asked for ([`ChamfersMeet::OnePlane`], row `PF8849`: else
//!   each stands alone, [`crate::swallowed`]; row `PF4028`, reading A of the owner's 12-14 ruling): one chamfer across
//!   the corner, set back `d` from the flat's own edges along `A` and `B` (measured from what
//!   is there, not from the cut-off corner `K`): the two-distance chamfer of `K`, its setbacks
//!   `d` plus each edge's distance from `K`. Its feet lie on `A` and `B` (the same strip test).
//!   The chamfer's plane cuts off the triangle (`K`, feet), which holds the sliver (`K`,
//!   `e1`, `e2`), so it takes the flat whole at any width where the bands overlap. Past
//!   `w = 2d` the two chamfers fit and are cut as asked; the two results differ there (one
//!   plane against two), as the reading asks.
//!
//! `A` and `B` share no edge before the flat goes, so its deletion leaves them one, the
//! corner.
//!
//! **Built.** The flat is deleted, `A` and `B` closing to their sharp corner
//! (`scx_local::delete_faces`, the four-neighbour collapse), and that corner's edge is blended
//! in the asks' place. Because the flat separates the corner from what the blend leaves (the
//! round's axis behind `F`, its feet on `A` and `B` past `e1` and `e2`; the chamfer's feet past
//! them), the material the deletion adds (the sliver between `F` and the corner) lies inside
//! what the blend takes: the result is the body less the corner's region, no point outside the
//! body. The asked edges' intent carries to the blend in their place (07 §12 rule 2), the
//! larger round's pick answering. The flat is reported gone:
//! [`scx_brep::op::WarningKind::FeatureRemoved`] on `F` with [`Removal::Rounded`] and a
//! record: its area, and bound 0, since the result is exact (the sliver the deletion adds is
//! taken whole by the blend, so nothing moves the volume from the exact one).
//!
//! **A side narrower than the corner's round** (row `PF13149`). Beside the flat stands a narrow face, and
//! the round's foot lies past that face's far edge ([`far_edge`]). It is a corner all the same, and its
//! round does there what one picked at `K` does where far edges are kept
//! ([`crate::EdgeOverflow::KeepEdges`]): it rests on the far edge and touches the other side. The picks'
//! bands are then the kept rounds' ([`Beside::band`]), so the one round begins at the radius where the
//! two meet as one there too. Read before the rounds that keep an edge are cut each alone
//! ([`over_far_edge`]): cut so, the first left the second no flat to stand on. Bands that take the flat
//! exactly are two rounds, there and wherever two bands are read against a flat ([`Fit`]). Under
//! [`crate::EdgeOverflow::RollPast`] two unlike rounds that each fit the face beside their own edge are
//! one of the larger radius that rolls on past the far edge, as one picked at `K` does (row `PF14577`,
//! [`over`]). Where one is wider by itself than that face, they are refused by name, or, where the face is
//! narrower than the flat, answered as before, as two of one size are: the shape a design drawn with it has. Not taken where the one ball would have to rest on a far edge of both sides, where a far edge is
//! picked itself, or in a run of several flats.
//!
//! **A run of flats** (row `PF7483`). Where the bands overlap on several flats in a row, each
//! beside the next across a picked edge ([`Run`]), the picks are one corner only where the
//! faces either side of the whole run make one that a ball of the round's radius fits, clear
//! of every flat ([`Run::one_corner`]); the flats then go one at a time. A pentagon's uprights
//! rounded past its inner circle have no such corner (the run closes on itself, or turns too
//! far): no ball rests on two of its sides clear of the rest, each round stands on its own and
//! neighbours are trimmed by each other where they cross, `A ∩ B` ([`each_alone`], built by the
//! insert's tie of crossing bands). The pin (`run_out::plan_past_swallowed_edges`) cuts every
//! run of more than one strip so.
//!
//! **Ends picked too** (row `PF7484`, the pin's `blend::consume`). An end edge of the flat may
//! be asked as well (a cube's corner over a small cut of its upright: the top's front, cut and
//! right edges and the cut's two uprights), at the rounds' own radius, where the end face's
//! edges either side of it are asked at that radius too: the corner's round then runs into
//! theirs as the uncut corner's does. The rounds of those edges only take more away, so the
//! sliver still lies in what is taken, and the end edge's own round would take nothing the
//! corner's leaves: its axis too lies `r` behind the flat, in front of the corner's. That pick
//! goes with the flat, answered by the corner as the flat's other picks are.
//!
//! **A flat of an earlier chamfer between two picks** (row `PF8950`, the pin's
//! `blend::fill_past_flat`, #38369). At a step's foot one inside edge and two outside ones meet.
//! With one outside edge chamfered before, its flat `F` stands between the other two, which then
//! share no vertex: chamfered now, each ended on `F`'s plane, and the fill stopped there with a
//! small tetrahedron of the floor left open beside it, unsaid. [`earlier`] reads such a corner,
//! where the three chamfers' flats meet on the fill's own flat, strictly between its two edges
//! (an earlier flat wider than that ends both picks, as before). `F` then goes as a flat corner's
//! does, and its edge is chamfered again at the setbacks `F` stood at, beside the picks: the
//! mitre the three make in one call. `F` keeps its name in the changes and is not reported made.
//! The pin joins the tetrahedron on after its chamfers instead; the bodies are the same, but
//! where an equal pick's rail runs through `F`'s own corner the picks alone do not trim here.
//! Read from planes and lines, so a flat drawn in a sketch is read as a chamfer's. Where a pick is
//! an edge of `F` itself, on the side or at its top, it would go with `F`, and without the cure the
//! notch stays open: refused by name ([`InsertError::FlatPicked`]), as is any other pick the
//! deletion does not leave the edge it was. A pick on `F`'s floor or wall edge is answered as before.
//!
//! **Not taken** (the blend answers as before): a round on one edge and a chamfer on the other,
//! unequal chamfers, conic chamfers, concave flats, curved faces, a flat with an end
//! edge asked but as above, turn rules or setbacks on the picks, or a corner whose sliver
//! another face reaches into deeper than the deletion's section tolerance, twice the resolution
//! (row `PF4058`; shallower, the deletion closes the corner over it). An end face the flat
//! stands on (a concave end, as a column on a base) is taken, square to the edges or not: the
//! deletion closes the corner on it, or refuses by name where its patches run into the base
//! (as on main from about 0.1 rad of slope), never the silent normal path. A curved end face
//! the flat stands in (a trough bending up toward it, or a curved face not read in closed
//! form) is not taken: the deletion's patches run into the base it rises to. A flat whose end
//! edge is a curve (its end face curved across the flat: a column on a hump not running along
//! the flat, or under a dome, row `PF4148`) is taken as one with straight ends: the sliver's
//! end there reaches the edge's farthest point along the edges, and the record's area is
//! enclosed by the flat's width times its reach. Declined, the hump corner went down the
//! normal path to a Full-clean wrong body with no warning (`th 45`, R1/1.5, rel 1.9e-3 to
//! 3.2e-3). A curved end edge whose enclosure reaches across the edges past the strip between
//! them (a coin standing proud of the flat, row `PF4237`) is not taken: the flat is no longer
//! in the strip that bound and the sliver assume. An end face that collapses to a point over
//! the corner (a sphere's pole, a cone's apex, a horn torus's or a procedural revolution's
//! pole, [`Surface::pole_lines`]) is not taken: the deletion cannot carry a face through it.
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Mm, NotHonoured, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::corner::{BlendOptions, ChamfersMeet};
use crate::edge_reach::{Found, Framed};
use crate::flat::{pay, pay_boundary};
use crate::kept_first::Walk;
use crate::plan::Character;
use crate::runout::{depth_rounding, outward};
use crate::{Bend, BlendAsk, Chamfer, InsertError, Size};

/// A narrow flat whose two asked edges are one corner ([`find`]).
#[derive(Debug, Clone)]
pub(crate) struct FlatCorner {
    /// The flat.
    pub flat: FaceId,
    /// Its two asked edges: the one whose pick the corner's blend answers for (the larger
    /// round's, row `PF4027`), and the other.
    pub edges: [EdgeId; 2],
    /// The two faces either side, `sides[i]` across the flat's edge `edges[i]`.
    pub sides: [FaceId; 2],
    /// The corner's blend: its size (a chamfer's setbacks measured from the flat's edges,
    /// `PF4028`) and section.
    pub size: Size,
    /// The corner blend's section.
    pub section: Section,
    /// The smaller round's pick, rounded at the larger radius (`PF4027`): its edge and the
    /// radius asked on it.
    pub smaller: Option<(EdgeId, f64)>,
    /// The flat's end edges asked too, which go with it (row `PF7484`).
    pub ends: Vec<EdgeId>,
    /// The record of the flat's removal: its area, bound 0 (the result is exact).
    pub removed: Removed,
    /// One side is too narrow for the round's foot: its far edge holds the round (row `PF13149`), or it rolls
    /// on past that (row `PF14577`).
    pub far: bool,
}

/// What a side narrower than the corner's round is to it (row `PF13149`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FarSide {
    /// Its far edge holds the round.
    Kept,
    /// The round rolls on past its far edge: for two unlike ones, [`over`] (row `PF14577`).
    Past,
    /// No side of a corner.
    None,
}

/// What an asked edge of a flat is asked as, where [`find`] reads it.
#[derive(Debug, Clone, Copy)]
enum Pick {
    /// A circular round of this radius.
    Round(f64),
    /// A chord chamfer set back this far along both faces.
    Chamfer(f64),
}

/// A line edge's point, its unit direction and its length.
type Line = (Point3, Vec3, f64);

/// A line edge's point and unit direction, within `tol`.
pub(crate) fn line(body: &Brep, e: EdgeId, tol: f64) -> Option<Line> {
    match line_paid(body, e, tol, || Ok::<_, core::convert::Infallible>(())) {
        Ok(line) => line,
        Err(never) => match never {},
    }
}

/// [`line`], with `each` asked before each pole of a spline is read ([`Curve::line_within_paid`]).
///
/// # Errors
///
/// `each`'s, at once.
pub(crate) fn line_paid<E>(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    each: impl FnMut() -> Result<(), E>,
) -> Result<Option<Line>, E> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let Some((p, d)) = curve.line_within_paid(*interval, tol, each)? else {
        return Ok(None);
    };
    let len = (edge.end().point() - edge.start().point()).length();
    let n = d.length();
    Ok((n > 0.0).then(|| (p, d / n, len)))
}

/// The lines of a body's edges, as the closed forms here read them.
pub(crate) struct Lines<'a> {
    body: &'a Brep,
    tol: f64,
    paid: Option<Paid<'a>>,
    /// A flat and the two picks on it whose bands overlap by more than `tol`, and by no more than the
    /// coordinates are known to there ([`Fit::Untold`]).
    untold: Option<(FaceId, [EdgeId; 2])>,
    /// A flat and two unlike picks on it, the larger first, that are one corner whose round is not built
    /// ([`Over::Refused`]).
    unbuilt: Option<(FaceId, [EdgeId; 2])>,
}

/// What [`Lines`] that are paid for keep: what pays, the splines read, each once, and what ended the read.
struct Paid<'a> {
    walk: Walk<'a>,
    read: BTreeMap<EdgeId, Option<Line>>,
    ended: Option<InsertError>,
}

impl<'a> Lines<'a> {
    /// Lines within `tol`, not paid for.
    pub(crate) const fn free(body: &'a Brep, tol: f64) -> Self {
        Self {
            body,
            tol,
            paid: None,
            untold: None,
            unbuilt: None,
        }
    }

    /// Lines within `tol`, a spline's poles paid for by `walk`. Where that ends every spline is no line
    /// from there on, and [`Self::ended`] says so: nothing read with them counts then.
    const fn paid(body: &'a Brep, tol: f64, walk: Walk<'a>) -> Self {
        Self {
            body,
            tol,
            paid: Some(Paid {
                walk,
                read: BTreeMap::new(),
                ended: None,
            }),
            untold: None,
            unbuilt: None,
        }
    }

    /// The line of `e` ([`line`]).
    fn of(&mut self, e: EdgeId) -> Option<Line> {
        let shape = self.body.edge(e)?.shape();
        let spline = matches!(
            shape,
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        );
        let Some(Paid { walk, read, ended }) = self.paid.as_mut().filter(|_| spline) else {
            return line(self.body, e, self.tol);
        };
        if ended.is_some() {
            return None;
        }
        if let Some(known) = read.get(&e) {
            return *known;
        }
        match line_paid(self.body, e, self.tol, || walk.step()) {
            Ok(line) => {
                read.insert(e, line);
                line
            }
            Err(x) => {
                *ended = Some(x);
                None
            }
        }
    }

    /// `n` more items are about to be read.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, one that ended a line's read too.
    fn steps(&mut self, n: usize) -> Result<(), InsertError> {
        let Some(paid) = &mut self.paid else {
            return Ok(());
        };
        paid.ended.take().map_or_else(|| paid.walk.steps(n), Err)
    }

    /// `n` more items are about to be read, `None` where the budget is spent or a stop is set:
    /// [`Self::steps`] says which next.
    fn pay(&mut self, n: usize) -> Option<()> {
        let Some(Paid { walk, ended, .. }) = &mut self.paid else {
            return Some(());
        };
        if ended.is_none() {
            *ended = walk.steps(n).err();
        }
        ended.is_none().then_some(())
    }

    /// Says so where a flat was read on which two rounds and one cannot be told apart, unless one of its
    /// picks turns onto another edge by name (`turned`), which is no such corner.
    ///
    /// # Errors
    ///
    /// [`InsertError::FlatTouch`], and [`InsertError::FlatPast`] where the corner's one round is not built.
    fn told(&mut self, turned: impl Fn(EdgeId) -> bool) -> Result<(), InsertError> {
        if let Some((face, edges)) = self.unbuilt.take()
            && !edges.iter().any(|&e| turned(e))
        {
            return Err(InsertError::FlatPast { face, edges });
        }
        match self.untold.take() {
            Some((face, edges)) if !edges.into_iter().any(turned) => {
                Err(InsertError::FlatTouch { face, edges })
            }
            _ => Ok(()),
        }
    }

    /// Whether a read of a line ended before it was through.
    fn ended(&self) -> bool {
        self.paid.as_ref().is_some_and(|p| p.ended.is_some())
    }
}

/// The two faces of `e`, `None` unless it has exactly two distinct ones.
pub(crate) fn two_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    body.edge_face_pair(e).filter(|[a, b]| a != b)
}

/// What `e` is asked as, where its ask is a circular round of one radius or a chord chamfer
/// of one setback.
fn pick_of(asks: &[BlendAsk], e: EdgeId) -> Option<Pick> {
    pick_in(asks.iter().find(|a| a.edges.contains(&e))?)
}

/// What the edges of `ask` are asked as ([`pick_of`]).
fn pick_in(ask: &BlendAsk) -> Option<Pick> {
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(Pick::Round(r.mm())),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(Pick::Chamfer(d.mm())),
        _ => None,
    }
}

/// `tan(α/2)` for the turn `α` between unit normals `a` and `b`: a round of radius `r` on
/// their edge reaches `r tan(α/2)` across either face.
fn half_turn_tan(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length() / (1.0 + a.dot(b))
}

/// How far a round comes across a flat, and what rounding may move that by.
#[derive(Debug, Clone, Copy)]
struct Band {
    wide: f64,
    off: f64,
}

impl Band {
    /// The band of a round of radius `r` that touches both faces, of outward normals `side` and `flat`, the
    /// flat `w` wide, the coordinates read to `rounding`. Either face stands off its plane by no more than that
    /// over its own width, the side being at least as wide as the band, and the angle between them by both.
    fn rolled(r: f64, (side, flat): (Vec3, Vec3), w: f64, rounding: f64) -> Self {
        let t = half_turn_tan(side, flat);
        let wide = r * t;
        let turn = rounding / w + if wide > 0.0 { rounding / wide } else { 0.0 };
        Self {
            wide,
            off: rounding + 0.5 * r * (1.0 + t * t) * turn,
        }
    }
}

/// How two rounds stand on a flat.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fit {
    /// Side by side.
    Two,
    /// They overlap.
    One,
    /// They overlap by more than the tolerance, which rounding may be the whole of.
    Untold,
}

impl Fit {
    /// The bands of two rounds on a flat `w` wide, the coordinates read to `rounding`. Bands that take the
    /// flat exactly fit: a plane and the net of it read the two sides of that apart by roundings, and the two
    /// rounds and the one across the flat may differ by a good deal there (row `PF13149`). What rounding may
    /// move is taken for that up to `tol`; past it, it could hide an overlap of the design.
    fn of(w: f64, [a, b]: [Band; 2], rounding: f64, tol: f64) -> Self {
        let over = a.wide + b.wide - w;
        let slack = a.off + b.off + rounding;
        if over <= slack.min(tol) {
            Self::Two
        } else if over <= slack {
            Self::Untold
        } else {
            Self::One
        }
    }
}

/// A line's point in a section, the line's ends, and how far another direction would move the point.
#[derive(Debug, Clone, Copy)]
struct Read {
    at: Point3,
    ends: [Point3; 2],
    loose: f64,
}

impl Read {
    /// The stored point of `line`, in the section through it.
    fn stored((p, d, long): Line) -> Self {
        Self {
            at: p,
            ends: [p, p + d * long],
            loose: 0.0,
        }
    }
}

/// The normal of a flat in a section that crosses it along the unit `across`, by its plane's `n`: square to
/// the way between its own edges there. The plane of a net leans off that by the rounding of the whole
/// face's size over its width, which on a long narrow one is much more than the edges are off by.
fn in_section(n: Vec3, across: Vec3) -> Option<Vec3> {
    Some((n - across * n.dot(across)).normalized()?.into())
}

/// The point of `line` in the plane through `to` square to the unit `t`: where a section reads it. Past the
/// line's ends it hangs on the line's direction. A line that runs along `t` as stored has the same place in
/// the section wherever it is read; another parts from that by its lean over the way past its ends.
fn beside(to: Point3, (p, d, long): Line, t: Vec3) -> Option<Read> {
    let along = t.dot(d);
    if along == 0.0 {
        return None;
    }
    let s = t.dot(to - p) / along;
    Some(Read {
        at: p + d * s,
        ends: [p, p + d * long],
        loose: d.cross(t).length() * (-s).max(s - long).max(0.0),
    })
}

/// How far rounding may move the points of a section, each read on its line ([`beside`]), along the section's
/// two unit directions `dirs`. Their differences are worked with, so the rounding of the sums
/// ([`depth_rounding`]) is that of the part's own size, `sizes` and the lines' lengths among it, however far
/// out it stands: the planes beside the lines are read over all of their length.
/// The stored coordinates are rounded where they are: each is a frame's origin and three products added up
/// (`gamma(4)`). Either counts by its share in the directions: what runs along the lines counts for nothing
/// where the section is square to an axis, and by its share where they lean.
fn rounding_in(dirs: [Vec3; 2], points: &[Read], sizes: [f64; 2]) -> f64 {
    let Some(first) = points.first() else {
        return depth_rounding(sizes[0].max(sizes[1]));
    };
    let (mut most, mut wide, mut loose) = (Vec3::ZERO, Vec3::ZERO, 0.0_f64);
    let larger = |a: Vec3, b: Vec3| {
        let of = |a: f64, b: f64| a.max(b.abs());
        Vec3::new(of(a.x, b.x), of(a.y, b.y), of(a.z, b.z))
    };
    for q in points {
        for p in [q.at, q.ends[0], q.ends[1]] {
            most = larger(most, p - Point3::ORIGIN);
            wide = larger(wide, p - first.at);
        }
        loose = loose.max(q.loose);
    }
    let seen = |m: Vec3| {
        let share = |a: Vec3| a.x.abs() * m.x + a.y.abs() * m.y + a.z.abs() * m.z;
        share(dirs[0]).max(share(dirs[1]))
    };
    let sums = depth_rounding(sizes.into_iter().fold(seen(wide), f64::max));
    sums + scx_num::certified::gamma(4) * seen(most) + loose
}

/// The first narrow flat of `body` whose two asked edges are one corner (module docs), or
/// `None`.
///
/// # Errors
///
/// [`InsertError::FlatTouch`] where the picks' rounds on a flat may overlap or touch.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    resolution: Resolution,
) -> Result<Option<FlatCorner>, InsertError> {
    let tol = resolution.approx().mm();
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let turned = |e: EdgeId| opts.edge_turns.iter().any(|t| t.edge == e);
    let mut lines = Lines::free(body, tol);
    for &e1 in &asked {
        if pick_of(asks, e1).is_none() {
            continue;
        }
        let Some(faces) = two_faces(body, e1) else {
            continue;
        };
        for flat in faces {
            let found = flat_at(
                &mut lines,
                asks,
                &asked,
                flat,
                e1,
                (opts.chamfers_meet, FarSide::None),
                (resolution.zone().mm(), resolution.xsect().mm()),
            );
            lines.told(turned)?;
            if let Some(found) = found
                && !found.edges.iter().chain(&found.ends).any(|&e| turned(e))
            {
                return Ok(Some(found));
            }
        }
    }
    Ok(None)
}

/// A flat between a picked inside edge and a picked outside one (module docs).
#[derive(Debug, Clone)]
pub(crate) struct EarlierFlat {
    /// The flat.
    pub(crate) flat: FaceId,
    /// The faces it was cut from: the inside edge's wall, then the outside edge's side.
    pub(crate) sides: [FaceId; 2],
    /// The chamfer it is of their corner, its first distance along the wall.
    pub(crate) size: Size,
    /// A picked edge of the flat itself, on the side or at its top, that would go with it.
    pub(crate) picked: Option<EdgeId>,
}

/// A plane by a point on it and its normal.
type At = (Point3, Vec3);

/// The point three planes meet in, solved about `near`; `None` where they meet in none.
fn meet([p, q, r]: [At; 3], near: Point3) -> Option<Point3> {
    let (qr, rp, pq) = (q.1.cross(r.1), r.1.cross(p.1), p.1.cross(q.1));
    let det = p.1.dot(qr);
    // unit normals: a corner flatter than this holds no point worth the name (the pin's CORNER)
    if det.is_nan() || det.abs() <= 1e-9 {
        return None;
    }
    let off = |s: At| (s.0 - near).dot(s.1);
    Some(near + (qr * off(p) + rp * off(q) + pq * off(r)) / det)
}

/// The part of `to` square to the unit `n`, of length 1.
fn square(to: Vec3, n: Vec3) -> Option<Vec3> {
    (to - n * to.dot(n)).normalized().map(Vec3::from)
}

/// The first flat of an earlier chamfer that stands between two picks whose chamfers meet past it
/// (module docs), or `None`.
pub(crate) fn earlier(
    body: &Brep,
    asks: &[BlendAsk],
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EarlierFlat>, crate::PlanError> {
    let mut bend = |e: EdgeId, d: f64| match crate::plan::character(body, e, d, budget, stop) {
        Ok(Character::Sharp(b)) => Ok(Some(b)),
        Err(x @ (crate::PlanError::Exhausted(_) | crate::PlanError::Stopped)) => Err(x),
        Ok(_) | Err(_) => Ok(None),
    };
    let mut chamfers: Vec<(EdgeId, f64)> = Vec::new();
    // (any other pick is blended beside them)
    let picks: Vec<EdgeId> = asks.iter().flat_map(|a| &a.edges).copied().collect();
    for &e in &picks {
        if let Some(Pick::Chamfer(d)) = pick_of(asks, e) {
            chamfers.push((e, d));
        }
    }
    if chamfers.len() < 2 {
        return Ok(None);
    }
    for &(e, d) in &chamfers {
        for at_end in [false, true] {
            for swapped in [false, true] {
                // the shape first, from planes and lines alone; how its edges bend after
                let read = earlier_at(
                    body,
                    (&picks, &chamfers),
                    (e, d),
                    [at_end, swapped],
                    resolution,
                );
                let Some((found, [low, wall_side, flat_side, convex])) = read else {
                    continue;
                };
                let (inside, outside) = (Some(Bend::Concave), Some(Bend::Convex));
                if bend(e, d)? == inside
                    && bend(low, d)? == inside
                    && bend(wall_side, d)? == outside
                    && bend(flat_side, d)? == outside
                    && bend(convex, d)? == outside
                {
                    return Ok(Some(found));
                }
            }
        }
    }
    Ok(None)
}

/// [`earlier`] past one end of the pick `e` chamfered `d`, its first face the floor or, `swapped`,
/// its second; with the flat's edges on the floor, on the wall and on the side, and the other
/// pick.
fn earlier_at(
    body: &Brep,
    (picks, chamfers): (&[EdgeId], &[(EdgeId, f64)]),
    (e, d): (EdgeId, f64),
    [at_end, swapped]: [bool; 2],
    resolution: Resolution,
) -> Option<(EarlierFlat, [EdgeId; 4])> {
    let tol = resolution.approx().mm();
    let asked = |e: EdgeId| chamfers.iter().find(|c| c.0 == e).map(|c| c.1);
    let ([f0, f1], edge) = (two_faces(body, e)?, body.edge(e)?);
    let (floor, wall) = if swapped { (f1, f0) } else { (f0, f1) };
    let (v, back) = if at_end {
        (edge.end(), edge.start())
    } else {
        (edge.start(), edge.end())
    };
    // the two edges beside `x` at `v`, the one on `f` first
    let others = |v: scx_brep::Vertex<'_>, x: EdgeId, f: FaceId| -> Option<[EdgeId; 2]> {
        let all: Vec<EdgeId> = v
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&o| o != x)
            .collect();
        let [a, b] = *all.as_slice() else {
            return None;
        };
        let on = |o| two_faces(body, o).map(|fs| fs.contains(&f));
        match (on(a)?, on(b)?) {
            (true, false) => Some([a, b]),
            (false, true) => Some([b, a]),
            _ => None,
        }
    };
    let [low, wall_side] = others(v, e, floor)?;
    let flat = side(body, floor, low)?;
    if flat == wall
        || !two_faces(body, wall_side)?.contains(&wall)
        || side(body, wall, wall_side)? != flat
    {
        return None;
    }
    let along_low = body.edge(low)?;
    let far = if along_low.start().id() == v.id() {
        along_low.end()
    } else {
        along_low.start()
    };
    let [convex, flat_side] = others(far, low, floor)?;
    let beside = side(body, floor, convex)?;
    if [floor, wall, flat].contains(&beside)
        || !two_faces(body, flat_side)?.contains(&flat)
        || side(body, flat, flat_side)? != beside
        // a pick on the flat's floor or wall edge has the flat between two picks of its own: as before
        || picks.contains(&low)
        || picks.contains(&wall_side)
    {
        return None;
    }
    let dc = asked(convex)?;
    // the flat is one loop of four lines
    let ring: Vec<EdgeId> = match body.face(flat)?.loops().collect::<Vec<_>>().as_slice() {
        [l] => l.uses().map(|u| u.edge().id()).collect(),
        _ => return None,
    };
    let [high] = *(ring.iter().copied())
        .filter(|x| ![low, wall_side, flat_side].contains(x))
        .collect::<Vec<_>>()
        .as_slice()
    else {
        return None;
    };
    if ring.len() != 4 {
        return None;
    }
    for x in [e, low, wall_side, flat_side, convex, high] {
        line(body, x, tol)?;
    }
    let normal = |f: FaceId| outward(body, f);
    let (up, n_w, n_f, n_s) = (
        normal(floor)?,
        normal(wall)?,
        normal(flat)?,
        normal(beside)?,
    );
    let (at, far_at) = (v.point(), far.point());
    let out: Vec3 = (at - back.point()).normalized()?.into();
    // the fill's flat (its floor runs out before the wall, its wall up from the floor) and the
    // cut's (each face runs back from the edge)
    let plane = |p: Point3, a: Vec3, b: Vec3, t: Vec3, d: f64| -> Option<At> {
        Some((p + a * d, t.cross(b - a).normalized()?.into()))
    };
    let along_cut = line(body, convex, tol)?.1;
    let fill = plane(at, square(n_w, up)?, square(up, n_w)?, out, d)?;
    let cut = plane(far_at, -square(n_s, up)?, -square(up, n_s)?, along_cut, dc)?;
    let (ground, level) = ((at, up), (at, n_f));
    let on_flat = meet([fill, level, ground], at)?;
    let on_cut = meet([fill, cut, ground], at)?;
    let meets = meet([cut, level, ground], at)?;
    let top = meet([fill, cut, level], at)?;
    // the three flats meet above the floor and before the wall, inside the side; the fill's rail
    // runs from the flat's plane to the other pick's rail, both within their edges; and that rail
    // leaves the floor short of the flat's far end. The pin also asks that it leave the floor no
    // further back than the inside edge's end (picks no larger than the earlier chamfer), which
    // its tetrahedron needs and the mitre does not
    let low_line = (far_at - at).normalized().map(Vec3::from)?;
    let on_low = |p: Point3| (p - at).dot(low_line);
    let length = |a: Point3, b: Point3| (a - b).length();
    let cut_edge = body.edge(convex)?;
    let holds = (top - at).dot(up) > tol
        && (top - at).dot(n_w) > tol
        && (top - far_at).dot(n_s) < -tol
        && (on_cut - on_flat).dot(out) > tol
        && (on_cut - at).dot(n_f) > tol
        && (at - on_flat).dot(out) < length(at, back.point()) - tol
        && length(on_cut, far_at) < length(cut_edge.start().point(), cut_edge.end().point()) - tol
        && on_low(on_flat) < -tol
        && on_low(meets) < length(far_at, at) - tol;
    if !holds {
        return None;
    }
    // the corner the flat was cut from, and how far each of its edges stands from it
    let k = meet([(at, n_w), (far_at, n_s), ground], at)?;
    let t: Vec3 = n_w.cross(n_s).normalized()?.into();
    let legs = [at, far_at].map(|p| {
        let off = p - k;
        (off - t * off.dot(t)).length()
    });
    // the sliver the flat's deletion fills is clear of the rest of the body
    let cap = side(body, flat, high)?;
    let mut lines = Lines::free(body, tol);
    let sliver = Sliver::new(
        &mut lines,
        (flat, n_f),
        [(at, n_w), (far_at, n_s)],
        (k, t),
        [low, high],
        (resolution.zone().mm(), resolution.xsect().mm()),
    )?;
    if sliver.met(&mut lines, &[flat, wall, beside, floor, cap])? {
        return None;
    }
    let [first, second] = legs.map(Length::from_mm);
    let size = Size::Chamfer(if (legs[0] - legs[1]).abs() <= tol {
        Chamfer::Equal(first)
    } else {
        Chamfer::Distances {
            first,
            second,
            along: wall,
        }
    });
    let sides = [wall, beside];
    Some((
        EarlierFlat {
            flat,
            sides,
            size,
            picked: [flat_side, high].into_iter().find(|x| picks.contains(x)),
        },
        [low, wall_side, flat_side, convex],
    ))
}

/// The side face across `e` from `flat`.
fn side(body: &Brep, flat: FaceId, e: EdgeId) -> Option<FaceId> {
    let [x, y] = two_faces(body, e)?;
    Some(if x == flat { y } else { x })
}

/// The flat corner of two asked rounds whose round, picked at the corner, is to rest on the far edge of a
/// side narrower than it (module docs, row `PF13149`), or under [`crate::EdgeOverflow::RollPast`], of two
/// unlike ones, rolls on past it ([`over`], row `PF14577`), or `None`. The flats are read in the edges' order,
/// so the answer does not hang on the picks'.
///
/// # Errors
///
/// A spent budget or a stop, and [`InsertError::FlatTouch`] where the rounds on a flat may overlap or touch
/// or [`InsertError::FlatPast`] where their one round is not built.
// perf: PF13149: a map of the asked rounds and two loops of up to four edges for each; the closed forms of
// `flat_at` only where the bands of two overlap on a flat of four edges; each spline read there once, by its
// poles
pub(crate) fn over_far_edge(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    resolution: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FlatCorner>, InsertError> {
    let tol = resolution.approx().mm();
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let narrow = if opts.edge_overflow == crate::EdgeOverflow::RollPast {
        FarSide::Past
    } else {
        FarSide::Kept
    };
    let mut lines = Lines::paid(body, tol, Walk::new(budget, stop));
    let mut asked: Vec<EdgeId> = Vec::new();
    let mut rounds: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for a in asks {
        for &e in &a.edges {
            lines.steps(1)?;
            asked.push(e);
            if let (Size::Radius(r), Section::Circle) = (&a.size, a.section) {
                rounds.insert(e, r.mm());
            }
        }
    }
    for (&e1, &r1) in &rounds {
        lines.steps(1)?;
        for flat in two_faces(body, e1).into_iter().flatten() {
            lines.steps(4)?;
            let Some((e2, r2)) = across_four(body, flat, e1)
                .filter(|&g| g > e1)
                .and_then(|g| Some((g, *rounds.get(&g)?)))
            else {
                continue;
            };
            let over = bands_overlap(&mut lines, flat, [(e1, r1), (e2, r2)]);
            // a line's read that ended says so before its answer counts
            lines.steps(0)?;
            if over != Some(true) {
                continue;
            }
            // what the read of one flat looks at: the asks for each edge of its two sides, and every
            // face of the body for the sliver
            let sides = [side(body, flat, e1), side(body, flat, e2)];
            let edges: usize = (sides.into_iter().flatten())
                .filter_map(|f| body.face(f))
                .flat_map(|f| f.loops().map(|l| l.uses().len()))
                .sum();
            lines.steps(edges.saturating_mul(asked.len()))?;
            lines.steps(body.faces().len())?;
            let found = flat_at(
                &mut lines,
                asks,
                &asked,
                flat,
                e1,
                (opts.chamfers_meet, narrow),
                (resolution.zone().mm(), resolution.xsect().mm()),
            );
            lines.steps(0)?;
            lines.steps(opts.edge_turns.len())?;
            lines.told(|e| opts.edge_turns.iter().any(|t| t.edge == e))?;
            let Some(found) = found.filter(|f| f.far) else {
                continue;
            };
            let mut picks = found.edges.iter().chain(&found.ends);
            if !picks.any(|&e| opts.edge_turns.iter().any(|t| t.edge == e)) {
                return Ok(Some(found));
            }
        }
    }
    Ok(None)
}

/// Whether two asked rounds stand across a face of four edges from one another with a net among that face
/// and theirs: only then are the nets' planes worth reading for a corner ([`over_far_edge`]).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn nets_beside(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut walk = Walk::new(budget, stop);
    let mut rounds: BTreeSet<EdgeId> = BTreeSet::new();
    for a in asks {
        for &e in &a.edges {
            walk.step()?;
            if matches!((&a.size, a.section), (Size::Radius(_), Section::Circle)) {
                rounds.insert(e);
            }
        }
    }
    let net = |f: FaceId| {
        let face = body.face(f);
        face.is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    for &e in &rounds {
        walk.step()?;
        let Some(on) = two_faces(body, e) else {
            continue;
        };
        for flat in on {
            walk.steps(4)?;
            if let Some(g) = across_four(body, flat, e).filter(|g| rounds.contains(g))
                && (on.into_iter().any(net) || side(body, flat, g).is_some_and(net))
            {
                // [`nets`] reads the asked edges' lines next
                for &e in asks.iter().flat_map(|a| &a.edges) {
                    if let Some(EdgeShape::Curve { curve, .. }) =
                        body.edge(e).map(scx_brep::Edge::shape)
                    {
                        walk.steps(crate::edge_reach::poles(curve))?;
                    }
                }
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The edge across the face `flat` from its edge `e`, where one loop of four edges bounds it.
fn across_four(body: &Brep, flat: FaceId, e: EdgeId) -> Option<EdgeId> {
    let face = body.face(flat)?;
    let mut loops = face.loops();
    let only = loops.next()?;
    if loops.next().is_some() || only.uses().len() != 4 {
        return None;
    }
    let ring: Vec<EdgeId> = only.uses().map(|u| u.edge().id()).collect();
    let i = ring.iter().position(|&x| x == e)?;
    ring.get((i + 2) % 4).copied()
}

/// Whether rounds of these radii on two edges of the plane `flat` overlap on it, rolled past what may
/// lie beyond its neighbours, or may: where they do not, the kept ones do not either.
fn bands_overlap(
    lines: &mut Lines<'_>,
    flat: FaceId,
    [(e, r), (g, s)]: [(EdgeId, f64); 2],
) -> Option<bool> {
    let body = lines.body;
    let n = outward(body, flat)?;
    let n_e = outward(body, side(body, flat, e)?)?;
    let n_g = outward(body, side(body, flat, g)?)?;
    let near = lines.of(e)?;
    let (p, t, _) = near;
    let q = beside(p, lines.of(g)?, t)?;
    let to = q.at - p;
    let off = to - t * to.dot(t);
    let w = off.length();
    let n = in_section(n, off / w)?;
    let rounding = rounding_in([off / w, n], &[Read::stored(near), q], [r, s]);
    let bands = [(r, n_e), (s, n_g)].map(|(r, m)| Band::rolled(r, (m, n), w, rounding));
    Some(Fit::of(w, bands, rounding, lines.tol) != Fit::Two)
}

/// A ball resting on a point of a far edge and touching a plane: where its axis runs and how far along
/// the plane it touches (row `PF13149`).
struct Rest {
    /// A point of the axis.
    axis: Point3,
    /// How far along the plane from the far edge, in the direction asked, the ball touches it.
    along: f64,
}

impl Rest {
    /// The ball of radius `r` through `far` that touches the plane through `at` with outward normal `n`
    /// from inside, on the side of `far` that `along` points to; `None` where it does not reach.
    fn of(far: Point3, (at, n): (Point3, Vec3), along: Vec3, r: f64) -> Option<Self> {
        // the far edge's depth under the plane
        let deep = n.dot(at - far);
        let reach = deep * (2.0 * r - deep);
        if deep <= 0.0 || reach <= 0.0 {
            return None;
        }
        let long = reach.sqrt();
        Some(Self {
            axis: far + n * (deep - r) + along * long,
            along: long,
        })
    }
}

/// The end faces and the edges' direction a side is read with.
type Strip<'a> = (&'a [FaceId], Vec3);

/// One side of a flat with a round asked on its edge (row `PF13149`).
struct Beside {
    side: FaceId,
    /// The asked edge, its point in the section read and the radius asked.
    edge: EdgeId,
    at: Point3,
    r: f64,
    /// The side's outward normal.
    n: Vec3,
    /// Across the flat, and across the side, from the edge.
    on_flat: Vec3,
    on_side: Vec3,
    /// How far across the flat the round comes that touches both faces.
    rolled: f64,
}

impl Beside {
    /// `axis` is the corner round's touching both sides, `k` the corner and `t` the edges' direction.
    /// The way across the side is square to `t` by the directions alone: read from `k` to the round's foot it
    /// would lean by their rounding, which a long side multiplies.
    fn new(
        (side, edge, at, own): (FaceId, EdgeId, Point3, f64),
        (n, n_f): (Vec3, Vec3),
        on_flat: Vec3,
        (axis, k, t): (Point3, Point3, Vec3),
    ) -> Option<Self> {
        let across = Vec3::from(n.cross(t).normalized()?);
        let on_side = if across.dot(axis - k) < 0.0 {
            -across
        } else {
            across
        };
        Some(Self {
            side,
            edge,
            at,
            r: own,
            n,
            on_flat,
            on_side,
            rolled: own * half_turn_tan(n, n_f),
        })
    }

    /// Whether a round's foot line through `foot` lies on the side ([`feet_on`]).
    fn holds(&self, lines: &mut Lines<'_>, (caps, t): Strip<'_>, foot: Point3) -> Option<bool> {
        let of = (t, self.on_side);
        feet_on(lines, (self.side, self.edge), caps, of, foot)
    }

    /// The far edge short of the foot line through `foot`, in its pieces ([`far_edge`]), and its point in the
    /// section. The pieces' line runs from the first end of them all to the last: one short piece alone
    /// says its own direction only as well as its ends are rounded.
    fn far(
        &self,
        lines: &mut Lines<'_>,
        (caps, t): Strip<'_>,
        foot: Point3,
    ) -> Option<(Vec<EdgeId>, Read)> {
        let of = (t, self.on_side);
        let far = far_edge(lines, (self.side, self.edge), caps, of, foot)?;
        lines.pay(far.len())?;
        let mut line = lines.of(*far.first()?)?;
        if far.len() > 1 {
            let (mut lo, mut hi) = ((f64::INFINITY, line.0), (f64::NEG_INFINITY, line.0));
            for &e in &far {
                let (p, d, long) = lines.of(e)?;
                for q in [p, p + d * long] {
                    let s = t.dot(q - self.at);
                    if s < lo.0 {
                        lo = (s, q);
                    }
                    if s > hi.0 {
                        hi = (s, q);
                    }
                }
            }
            let run = hi.1 - lo.1;
            let long = run.length();
            line = (lo.1, (long > 0.0).then(|| run / long)?, long);
        }
        Some((far, beside(self.at, line, t)?))
    }

    /// How far across the flat, `w` wide, the side's own round comes, which keeps the side's far edge too
    /// where it is wider than the side.
    fn band(
        &self,
        lines: &mut Lines<'_>,
        (n_f, w): (Vec3, f64),
        rounding: f64,
        strip: Strip<'_>,
    ) -> Option<Band> {
        let foot = self.at + self.on_side * self.rolled;
        if self.holds(lines, strip, foot)? {
            return Some(Band::rolled(self.r, (self.n, n_f), w, rounding));
        }
        let (_, read) = self.far(lines, strip, foot)?;
        let far = read.at;
        let rest = |deeper: f64| {
            let far = far - n_f * deeper;
            Rest::of(far, (self.at, n_f), self.on_flat, self.r).map(|x| x.along)
        };
        let to = self.at - far;
        // the far edge's depth under the flat, and its place along it: both in one section, so the flat's
        // turn counts over the way between them there and not along the edges
        let here = Read {
            at: self.at,
            ends: [self.at; 2],
            loose: 0.0,
        };
        let rounding = rounding.max(rounding_in([self.on_flat, n_f], &[here, read], [self.r; 2]));
        let off = rounding * (1.0 + to.length() / w);
        let long = rest(0.0)?;
        let moved = [-off, off].map(|d| rest(d).map_or(long, |x| (x - long).abs()));
        Some(Band {
            wide: long - self.on_flat.dot(to),
            off: off + moved[0].max(moved[1]),
        })
    }

    /// Whether the corner's round of radius `r`, about `axis` where it touches both sides, rests on this
    /// side's far edge and touches the side `other`, the two rounds asked meeting on the flat (its normal,
    /// a point of it and its width), read to `rounding`. `None` too, and noted in `lines`, where rounding
    /// may be all that they meet by.
    fn rests(
        &self,
        lines: &mut Lines<'_>,
        other: &Self,
        asked: &[EdgeId],
        (flat, n_f, on, w): (FaceId, Vec3, Point3, f64),
        (axis, r, rounding): (Point3, f64, f64),
        strip: Strip<'_>,
    ) -> Option<bool> {
        let (far, read) = self.far(lines, strip, axis + self.n * r)?;
        if far.iter().any(|e| asked.contains(e)) {
            return Some(false);
        }
        let mut band = |s: &Self| s.band(lines, (n_f, w), rounding, strip);
        let fit = Fit::of(w, [band(self)?, band(other)?], rounding, lines.tol);
        if fit == Fit::Two {
            return Some(false);
        }
        let rest = Rest::of(read.at, (other.at, other.n), other.on_side, r)?;
        // behind the flat, as the round at the corner is: it takes the flat whole
        if n_f.dot(rest.axis - on) > -r + lines.tol {
            return Some(false);
        }
        let holds = other.holds(lines, strip, rest.axis + other.n * r)?;
        if holds && fit == Fit::Untold {
            lines.untold = Some((flat, [self.edge, other.edge]));
            return None;
        }
        Some(holds)
    }
}

/// What two unlike rounds on a flat are that roll past a far edge ([`over`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Over {
    /// Each is cut as it was asked: one of them runs past the far edge of a face narrower than the flat by
    /// itself, or they are no corner within reach.
    AsAsked,
    /// One round of the larger radius: each asked one fits the face beside its own edge, and only the
    /// corner's runs past a far edge.
    Larger,
    /// One round too, which is not built: an asked one is wider by itself than the face beside it, and that
    /// face no narrower than the flat.
    Refused,
}

/// Reads [`Over`] off the faces beside a flat, `short` where the corner's round comes past a side's far
/// edge; `leans` where the two sides meet sharper than a right angle; `flat` the flat's two edges, the way
/// across it from the first, and the radii. `None` where a line of them is not read.
fn over(
    lines: &mut Lines<'_>,
    sides: &[Beside; 2],
    short: [bool; 2],
    leans: bool,
    (edges, across, sizes): ([Read; 2], Vec3, [f64; 2]),
    strip: Strip<'_>,
) -> Option<Over> {
    // the walls of a rib, which may meet far outside the part
    if short == [true; 2] && leans {
        return Some(Over::AsAsked);
    }
    let flat = width(&edges[0], &edges[1], across, sizes);
    let mut out = Over::Larger;
    for (s, own) in sides.iter().zip(&edges) {
        let foot = s.at + s.on_side * s.rolled;
        if s.holds(lines, strip, foot)? {
            continue;
        }
        out = Over::Refused;
        // narrower only where rounding cannot make it so: a tie is refused. (A face with more than one line
        // in the way has no one width, and is not called narrow)
        if let Some((_, far)) = s.far(lines, strip, foot)
            && width(own, &far, s.on_side, sizes)[1] < flat[0]
        {
            return Some(Over::AsAsked);
        }
    }
    Some(out)
}

/// The least and the most that the line `to` lies from `from` along the unit `way`, over both lines' ends and
/// where the section reads them, with what rounding may move either by ([`rounding_in`]).
fn width(from: &Read, to: &Read, way: Vec3, sizes: [f64; 2]) -> [f64; 2] {
    let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in [from.at, from.ends[0], from.ends[1]] {
        for q in [to.at, to.ends[0], to.ends[1]] {
            let wide = way.dot(q - p);
            least = least.min(wide);
            most = most.max(wide);
        }
    }
    let off = 2.0 * rounding_in([way; 2], &[*from, *to], sizes);
    [least - off, most + off]
}

/// [`find`] at one flat `flat` of asked edge `e1`.
fn flat_at(
    lines: &mut Lines<'_>,
    asks: &[BlendAsk],
    asked: &[EdgeId],
    flat: FaceId,
    e1: EdgeId,
    (meet, narrow): (ChamfersMeet, FarSide),
    (zone, reach): (f64, f64),
) -> Option<FlatCorner> {
    let (body, tol) = (lines.body, lines.tol);
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let ring: Vec<EdgeId> = face.loops().next()?.uses().map(|u| u.edge().id()).collect();
    let [a, b, c, d] = ring.as_slice() else {
        return None;
    };
    let ring = [*a, *b, *c, *d];
    let i = ring.iter().position(|&x| x == e1)?;
    let e2 = *ring.get((i + 2) % 4)?;
    let ends = [*ring.get((i + 1) % 4)?, *ring.get((i + 3) % 4)?];
    if e2 == e1 {
        return None;
    }
    // the opposite edge is asked, as the same kind
    let (p1, p2) = (pick_of(asks, e1)?, pick_of(asks, e2)?);
    let (sa, sb) = (side(body, flat, e1)?, side(body, flat, e2)?);
    // the flat's other edges are not asked, or run into the corner as its rounds do
    let gone: Vec<EdgeId> = ends.into_iter().filter(|e| asked.contains(e)).collect();
    if !gone
        .iter()
        .all(|&e| end_rolls(lines, asks, flat, e, ([sa, sb], [p1, p2])) == Some(true))
    {
        return None;
    }
    // the end faces, across the flat's two other edges: the corner's blend runs out through
    // them, as the pointed twin's does, square to the edges or not (row PF4057)
    let caps = [side(body, flat, ends[0])?, side(body, flat, ends[1])?];
    if caps.iter().any(|c| [flat, sa, sb].contains(c)) {
        return None;
    }
    if sa == sb || sa == flat || sb == flat || share_edge(body, sa, sb)? {
        return None;
    }
    // several flats in a row are one corner, or each pick stands alone (row PF7483)
    let run = Run::of(lines, asks, flat, [e1, e2])?;
    if run.flats.len() > 1 && (narrow == FarSide::Kept || !run.one_corner(lines, asks)?) {
        return None;
    }
    let (n_f, n_a, n_b) = (outward(body, flat)?, outward(body, sa)?, outward(body, sb)?);
    let (q1, t1, len1) = lines.of(e1)?;
    let (p2_at, t2, len2) = lines.of(e2)?;
    // parallel edges: the far one's direction off the near one's within tol over its length
    if t1.cross(t2).length() * len1.max(len2) > tol {
        return None;
    }
    // each edge convex: the flat runs from it behind the other face's plane
    let q2_read = beside(q1, (p2_at, t2, len2), t1)?;
    let q2 = q2_read.at;
    let across = q2 - q1;
    let off = across - t1 * across.dot(t1);
    let w = off.length();
    if n_a.dot(off) >= -tol || n_b.dot(-off) >= -tol {
        return None;
    }
    // the corner line, where A and B meet, and the line r inside both, each where it crosses
    // the plane square to the edges at q1 (one 3 x 3 solve by Cramer's rule, about q1: far from the
    // origin the section keeps its own digits); A and B
    // parallel hold no corner
    let den = n_a.dot(n_b.cross(t1));
    // (parallel too where they part by no more than the tolerance over the flat, as two nets put
    // on their planes do by their roundings: the corner would be as far off as those say)
    if den.abs() * len1.max(len2).max(w) <= tol {
        return None;
    }
    let at = |ha: f64, hb: f64| -> Point3 { q1 + (n_b.cross(t1) * ha + t1.cross(n_a) * hb) / den };
    let (ha, hb) = (0.0, n_b.dot(q2 - q1));
    let k = at(ha, hb);
    let mut far = None;
    let (mut past, mut unbuilt) = (false, false);
    let blend = match (p1, p2) {
        (Pick::Round(r1), Pick::Round(r2)) => {
            // the two rounds' bands on the flat overlap: they cannot be cut side by side
            // (where they fit, they are two rounds, answered as before). Where they overlap
            // the corner's round at the larger radius lies wholly behind the flat (its axis
            // r inside the flat's plane: both hold, or neither, where the bands just meet),
            // so it takes the flat whole, up to the width where the two rounds meet as one
            // (rows PF3962, PF4029)
            let n_f = in_section(n_f, off / w)?;
            let read = [Read::stored((q1, t1, len1)), q2_read];
            let rounding = rounding_in([off / w, n_f], &read, [r1, r2]);
            let bands = [(r1, n_a), (r2, n_b)].map(|(r, n)| Band::rolled(r, (n, n_f), w, rounding));
            let fit = Fit::of(w, bands, rounding, tol);
            if fit == Fit::Two {
                return None;
            }
            let r = r1.max(r2);
            let x = at(ha - r, hb - r);
            // the axis behind the flat, which the overlap gives; read within tol, which
            // only rounding moves it by
            if n_f.dot(x - q1) > -r + tol {
                return None;
            }
            // the round's feet, at r from its axis on A and on B (r cot(θ/2) from the
            // virtual corner k), on the two side faces themselves (row PF3962, ruled 12-14)
            let across = off / w;
            let sides = [
                Beside::new((sa, e1, q1, r1), (n_a, n_f), across, (x, k, t1))?,
                Beside::new((sb, e2, q2, r2), (n_b, n_f), -across, (x, k, t1))?,
            ];
            let strip = (caps.as_slice(), t1);
            let mut short = [false; 2];
            for (short, s) in short.iter_mut().zip(&sides) {
                // a side that is itself a flat of the run goes next (row PF7483): the run's
                // corner has its feet on the faces past them all
                *short = !run.flats.contains(&s.side) && !s.holds(lines, strip, x + s.n * r)?;
            }
            if short.contains(&true) {
                // a side is narrower than the round (row PF13149): one ball rests on one far edge
                let [a, b] = &sides;
                let mut on = |i: usize, s: &Beside, o: &Beside| {
                    short.get(i) == Some(&true)
                        && s.rests(lines, o, asked, (flat, n_f, q1, w), (x, r, rounding), strip)
                            == Some(true)
                };
                match narrow {
                    FarSide::None => return None,
                    FarSide::Kept => {
                        far = match [on(0, a, b), on(1, b, a)] {
                            [true, false] => Some(e1),
                            [false, true] => Some(e2),
                            _ => return None,
                        };
                    }
                    // rolled past: what the two unlike rounds are, by the widths beside the flat (row PF14577)
                    FarSide::Past => {
                        if run.flats.len() > 1 || (r1 - r2).abs() <= tol {
                            return None;
                        }
                        let leans = n_a.dot(n_b) < -tol;
                        match over(lines, &sides, short, leans, (read, across, [r1, r2]), strip)? {
                            Over::AsAsked => return None,
                            Over::Larger => past = true,
                            Over::Refused => unbuilt = true,
                        }
                    }
                }
            }
            if far.is_none() && fit == Fit::Untold {
                lines.untold = Some((flat, [e1, e2]));
                return None;
            }
            Corner::Round { r1, r2 }
        }
        // each stands alone unless one plane is asked for (row PF8849, Brett D159)
        (Pick::Chamfer(_), Pick::Chamfer(_)) if meet.is_ridge() => return None,
        (Pick::Chamfer(d1), Pick::Chamfer(d2)) => {
            // equal chamfers whose bands on the flat overlap (each sets back d along it):
            // one chamfer across the corner, set back d from the flat's own edges on A and B
            // (reading A, the owner's 12-14 ruling, row PF4028)
            if (d1 - d2).abs() > tol || w >= d1 + d2 {
                return None;
            }
            let mut setbacks = [0.0; 2];
            for (s, (side, e, q)) in setbacks.iter_mut().zip([(sa, e1, q1), (sb, e2, q2)]) {
                // the edge's distance from the corner, along its side square to the edges
                let to = q - k;
                let out = to - t1 * to.dot(t1);
                let at_edge = out.length();
                if at_edge <= 0.0 {
                    return None;
                }
                let foot = k + out * ((at_edge + d1) / at_edge);
                if !feet_on(lines, (side, e), &caps, (t1, foot - k), foot)? {
                    return None;
                }
                *s = at_edge + d1;
            }
            Corner::Chamfer {
                first: setbacks[0],
                second: setbacks[1],
            }
        }
        _ => return None,
    };
    // the sliver between the flat and the corner, which the flat's deletion fills, is clear
    // of the rest of the body: a corner pointing into another arm of the part is no corner
    // the deletion can close, and the picks are answered as before (row PF4058)
    let sliver = Sliver::new(
        lines,
        (flat, n_f),
        [(q1, n_a), (q2, n_b)],
        (k, t1),
        ends,
        (zone, reach),
    )?;
    if sliver.met(lines, &[flat, sa, sb, caps[0], caps[1]])? {
        return None;
    }
    // a curved end face that collapses to a point over the corner (a sphere's pole or a
    // cone's apex above `K`, a procedural revolution's generator end on its axis: every pole
    // `Surface::pole_lines` lists, row PF4237): the deletion's face carried over the sliver
    // would run through that point, which it cannot bound (`PoleNeedsEdge`, a defect), so the
    // read declines and the picks are answered as on main (row PF4148)
    for cap in caps {
        if body
            .face(cap)?
            .surface()
            .pole_lines()
            .into_iter()
            .flatten()
            .any(|p| sliver.over(p.point))
        {
            return None;
        }
    }
    if unbuilt {
        let larger_first = match blend {
            Corner::Round { r1, r2 } if r2 > r1 => [e2, e1],
            _ => [e1, e2],
        };
        lines.unbuilt = Some((flat, larger_first));
        return None;
    }
    let straight = ends.iter().all(|&e| lines.of(e).is_some());
    let removed = Removed {
        how: Removal::Rounded,
        // a trapezoid (its two asked edges parallel, its ends lines), its ends square to
        // them or not; with a curved end (on a hump or under a dome, row PF4148) at most
        // its width times its reach along the edges, which encloses it
        area: if straight {
            w * (len1 + len2) / 2.0
        } else {
            w * (sliver.span.1 - sliver.span.0)
        },
        // exact: the sliver between the flat and the corner is inside what the blend
        // takes, so the volume stands nowhere off the exact one
        bound: 0.0,
        owed: None,
    };
    let (edges, sides, size, section, smaller) = match blend {
        // the larger answers for the corner, however near the two are; of two equal ones that whose far
        // edge holds the corner's round
        Corner::Round { r1, r2 } if r2 > r1 || (far == Some(e2) && r2 >= r1) => (
            [e2, e1],
            [sb, sa],
            Size::Radius(Length::from_mm(r2)),
            Section::Circle,
            (r2 > r1).then_some((e1, r1)),
        ),
        Corner::Round { r1, r2 } => (
            [e1, e2],
            [sa, sb],
            Size::Radius(Length::from_mm(r1)),
            Section::Circle,
            (r1 > r2).then_some((e2, r2)),
        ),
        Corner::Chamfer { first, second } => (
            [e1, e2],
            [sa, sb],
            Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(first),
                second: Length::from_mm(second),
                along: sa,
            }),
            Section::Chord,
            None,
        ),
    };
    Some(FlatCorner {
        flat,
        edges,
        sides,
        size,
        section,
        smaller,
        ends: gone,
        removed,
        far: far.is_some() || past,
    })
}

/// Whether the end edge `e` of `flat`, asked beside its two picks (`picks`, whose other faces
/// are `sides`), runs into their corner as the uncut corner's rounds do (row `PF7484`): all
/// rounds of one radius, `e` convex on a plane end face, and that face's edges with both
/// sides, at the ends of `e`, asked at the same radius.
fn end_rolls(
    lines: &mut Lines<'_>,
    asks: &[BlendAsk],
    flat: FaceId,
    e: EdgeId,
    (sides, picks): ([FaceId; 2], [Pick; 2]),
) -> Option<bool> {
    let (body, tol) = (lines.body, lines.tol);
    let Some(Pick::Round(r)) = pick_of(asks, e) else {
        return Some(false);
    };
    let same = |p: Pick| matches!(p, Pick::Round(x) if (x - r).abs() <= tol);
    if !picks.into_iter().all(same) {
        return Some(false);
    }
    let cap = side(body, flat, e)?;
    let n = outward(body, cap)?;
    let (at, _, _) = lines.of(e)?;
    // the flat runs from `e` behind the end face's plane
    let deepest = body
        .face(flat)?
        .loops()
        .flat_map(|l| l.uses().map(|u| n.dot(u.start().point() - at)))
        .fold(0.0, f64::min);
    if deepest >= -tol {
        return Some(false);
    }
    let edge = body.edge(e)?;
    let corners = [edge.start().id(), edge.end().id()];
    Some(sides.into_iter().all(|s| {
        body.edges().any(|g| {
            let of: Vec<FaceId> = g.fins().map(|f| f.face).collect();
            of.len() == 2
                && of.contains(&s)
                && of.contains(&cap)
                && (corners.contains(&g.start().id()) || corners.contains(&g.end().id()))
                && pick_of(asks, g.id()).is_some_and(same)
        })
    }))
}

/// Whether the bands of asked edges `e` and `g` on the plane face `f` overlap: both rounds or
/// both chord chamfers, on parallel convex lines, `f` narrower between them than the two
/// bands together ([`flat_at`]'s read).
fn overlap(
    lines: &mut Lines<'_>,
    asks: &[BlendAsk],
    f: FaceId,
    [e, g]: [EdgeId; 2],
) -> Option<bool> {
    let body = lines.body;
    let n = outward(body, f)?;
    let n_e = outward(body, side(body, f, e)?)?;
    let n_g = outward(body, side(body, f, g)?)?;
    let picks = [pick_of(asks, e)?, pick_of(asks, g)?];
    let read = [lines.of(e)?, lines.of(g)?];
    Some(overlap_on(picks, read, [n, n_e, n_g], 0.0, lines.tol))
}

/// [`overlap`] of two picks on their edges' lines, with the outward normals of the shared face and of the
/// face past each edge, each size read `more` larger than asked.
fn overlap_on(
    [p, q]: [Pick; 2],
    [(at_e, t, len_e), (at_g, u, len_g)]: [Line; 2],
    [n, n_e, n_g]: [Vec3; 3],
    more: f64,
    tol: f64,
) -> bool {
    if t.cross(u).length() * len_e.max(len_g) > tol {
        return false;
    }
    let across = at_g - at_e;
    let off = across - t * across.dot(t);
    if n_e.dot(off) >= -tol || n_g.dot(-off) >= -tol {
        return false;
    }
    let bands = match (p, q) {
        (Pick::Round(r), Pick::Round(s)) => {
            (r + more) * half_turn_tan(n_e, n) + (s + more) * half_turn_tan(n_g, n)
        }
        (Pick::Chamfer(d), Pick::Chamfer(c)) => d + c + 2.0 * more,
        _ => return false,
    };
    off.length() < bands
}

/// How many asked edges are looked at for one unit where only their faces' kinds are read.
const A_UNIT: usize = 64;

/// An asked edge as [`nets`] reads it, once.
struct Asked {
    edge: EdgeId,
    /// The first ask that names it, and what it is asked as there.
    ask: usize,
    pick: Pick,
    faces: [FaceId; 2],
    line: Line,
    /// How far its ends may stand off, by its record.
    accuracy: f64,
}

impl Asked {
    /// The asked edges that are lines between two faces, each once. None where no face beside an asked edge
    /// is a net: that is told in one pass over the edges, a unit for each [`A_UNIT`] of them, as
    /// [`crate::closed_rim`]'s. Else one unit for each, and one for each pole of a spline read as a line.
    fn beside_nets(
        body: &Brep,
        asks: &[BlendAsk],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Self>, InsertError> {
        let edges =
            || (asks.iter().enumerate()).flat_map(|(k, a)| a.edges.iter().map(move |&e| (k, e)));
        let mut any = false;
        for (k, (_, e)) in edges().enumerate() {
            if (k + 1) % A_UNIT == 0 {
                pay(1, budget, stop)?;
            }
            any = two_faces(body, e)
                .into_iter()
                .flatten()
                .any(|f| is_net(body, f));
            if any {
                break;
            }
        }
        let mut out = Vec::new();
        let mut named = BTreeSet::new();
        for (ask, edge) in edges().filter(|_| any) {
            pay(1, budget, stop)?;
            if !named.insert(edge) {
                continue;
            }
            out.extend(Self::read(body, asks, (ask, edge), tol, budget, stop)?);
        }
        Ok(out)
    }

    /// The edge of `asks[ask]` read, one unit for each pole of a spline; `None` where it is no line between
    /// two faces, or asked as neither pick.
    fn read(
        body: &Brep,
        asks: &[BlendAsk],
        (ask, edge): (usize, EdgeId),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let (Some(pick), Some(faces), Some(x)) = (
            asks.get(ask).and_then(pick_in),
            two_faces(body, edge),
            body.edge(edge),
        ) else {
            return Ok(None);
        };
        let line = line_paid(body, edge, tol, || pay(1, budget, stop))?;
        Ok(line.map(|line| Self {
            edge,
            ask,
            pick,
            faces,
            line,
            accuracy: crate::chain::accuracy(body, x),
        }))
    }
}

/// Whether face `f` is on a net.
fn is_net(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// What one reading of the nets ([`nets`]) reads of whole faces: each face's corners and the plane on them
/// once in that reading, however many asked edges the face has. A blend may read its nets twice.
#[derive(Default)]
struct Faces {
    flats: crate::flat::Flats,
    corners: BTreeMap<FaceId, Corners>,
    /// The outward normals [`Self::normal`] gave, a face with none too.
    normals: BTreeMap<FaceId, Option<Vec3>>,
}

impl Faces {
    /// The corners of face `f`, paid for before the first read ([`pay_boundary`]) and free from then on.
    fn corners(
        &mut self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Corners, InsertError> {
        if let Some(known) = self.corners.get(&f) {
            return Ok(*known);
        }
        if let Some(face) = body.face(f) {
            pay_boundary(face, budget, stop)?;
        }
        let read = Corners::of(body, f);
        self.corners.insert(f, read);
        Ok(read)
    }

    /// The outward normal of face `f` where it is a plane or a net proved one: of the plane of its own
    /// corners where they have one, as the nets' planes are set ([`set_on_vertices`]).
    fn normal(
        &mut self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3>, InsertError> {
        if let Some(known) = self.normals.get(&f) {
            return Ok(*known);
        }
        let corners = self.corners(body, f, budget, cx.stop)?;
        let n = self.flats.outward(body, f, budget, cx)?;
        let n = n.map(|n| corners.normal(n));
        self.normals.insert(f, n);
        Ok(n)
    }
}

/// The pairs of `picks` with a face in common, by that face.
fn pairs(on: &BTreeMap<FaceId, Vec<usize>>) -> impl Iterator<Item = (FaceId, [usize; 2])> {
    on.iter().flat_map(|(&f, at)| {
        let after = |k: usize| at.iter().skip(k + 1);
        (at.iter().enumerate()).flat_map(move |(k, &i)| after(k).map(move |&j| (f, [i, j])))
    })
}

/// Whether the bands of one of `pairs` of `picks` overlap, or meet within the edges' accuracy, on the
/// face given with the pair, a net among that face and the two past the edges.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: one unit for each pair, before it is read; whole faces are read once (`Faces`)
fn any_overlap(
    body: &Brep,
    picks: &[Asked],
    pairs: impl Iterator<Item = (FaceId, [usize; 2])>,
    faces: &mut Faces,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    for (f, [i, j]) in pairs {
        pay(1, budget, cx.stop)?;
        let (Some(e), Some(g)) = (picks.get(i), picks.get(j)) else {
            continue;
        };
        let ((_, t, long), (_, u, other)) = (e.line, g.line);
        if !e.faces.iter().chain(&g.faces).any(|&f| is_net(body, f))
            || t.cross(u).length() * long.max(other) > tol
            // two edges between the same two faces are read on the first
            || e.faces.iter().find(|f| g.faces.contains(f)) != Some(&f)
        {
            continue;
        }
        let past = |on: [FaceId; 2]| on.into_iter().find(|&x| x != f);
        let (Some(a), Some(b)) = (past(e.faces), past(g.faces)) else {
            continue;
        };
        let mut normal = |x: FaceId| faces.normal(body, x, budget, cx);
        let (Some(n), Some(n_e), Some(n_g)) = (normal(f)?, normal(a)?, normal(b)?) else {
            continue;
        };
        // bands that meet within the edges' accuracy too: the face between is taken at its
        // limit ([`crate::taken_whole`], row `PF7618`). Its own test allows some roundings
        // more than that accuracy; read twice as wide this one always holds first
        let more = 2.0 * e.accuracy.max(g.accuracy);
        if overlap_on([e.pick, g.pick], [e.line, g.line], [n, n_e, n_g], more, tol) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// An asked edge beside a flat, as [`bands_meet`] reads it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct AskedBeside {
    pick: Pick,
    line: Line,
    /// The outward normal of the face past it.
    past: Vec3,
}

impl AskedBeside {
    /// The edge `e` of `ask`, the face past it having the outward normal `past`; one unit for each pole of a
    /// spline. `None` where it is no line within `tol`, or asked as neither a round nor an equal chamfer.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn of(
        body: &Brep,
        ask: &BlendAsk,
        (e, past): (EdgeId, Vec3),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Some(pick) = pick_in(ask) else {
            return Ok(None);
        };
        let line = line_paid(body, e, tol, || pay(1, budget, stop))?;
        Ok(line.map(|line| Self { pick, line, past }))
    }
}

/// Whether the bands of the asked edges `a` and `b` on a flat of outward normal `n` overlap or meet within
/// `tol`. A round that keeps the far edge of a side too narrow for its foot comes no further across the flat
/// than one on a side as wide as it needs, so its band is counted in full.
pub(crate) fn bands_meet(n: Vec3, [a, b]: [&AskedBeside; 2], tol: f64) -> bool {
    let normals = [n, a.past, b.past];
    overlap_on([a.pick, b.pick], [a.line, b.line], normals, tol, tol)
}

/// The nets to put on the planes they are before `asks` are read (row `PF7483`): where the
/// bands of two asked edges overlap, or meet within the edges' accuracy, on a face they share and one of the faces read there is a
/// NURBS face proved a plane, every such face round the asked edges. Everything that reads
/// overlapping bands ([`find`], [`each_alone`], the insert's tie of crossing bands) reads
/// planes, so a body on nets answers as the body does. So too where one band is as wide as its face
/// beside an end face that runs on ([`as_wide_as_its_face`], row `PF8754`), and where a boss, a hole or a
/// pocket on one of an asked edge's two faces comes into its band ([`feature_in_band`], row `PF8697`): what
/// keeps it ([`crate::keep_features`]) reads planes. Empty elsewhere, and with promotion disabled
/// ([`crate::flat::Flats::plane`] reads no net then): the nets then stay.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: the lines of the asked edges beside a net; its recognition only where two of them on
// one face are parallel, or where a face beside a net has an inner loop, whose edges are read
// against the band: their boxes, and the curves of those whose boxes come over it
pub(crate) fn nets(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<OnNets, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let net = |f: FaceId| is_net(body, f);
    let picks = Asked::beside_nets(body, asks, tol, budget, cx.stop)?;
    if picks.is_empty() {
        return Ok(OnNets::default());
    }
    let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        for f in p.faces {
            on.entry(f).or_default().push(i);
        }
    }
    let mut faces = Faces::default();
    let all = || asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if any_overlap(body, &picks, pairs(&on), &mut faces, budget, cx)? {
        let mut planes = faces.flats.round_edges(body, &all(), budget, cx)?;
        // the plane nearest a net that bulges within the tolerance stands off the net's corners, and the
        // edges put on it move by as much: whether two bands that just take the flat fit is then read
        // off another flat. A face that cannot be set on its corners keeps that plane
        set_on_vertices(body, &mut planes, &mut faces, budget, cx)?;
        return Ok(OnNets {
            planes,
            else_refused: None,
        });
    }
    for pick in &picks {
        let on_e = pick.faces;
        if !on_e.into_iter().any(net) {
            continue;
        }
        let wide = as_wide_as_its_face(body, pick, &mut faces, budget, cx)?;
        let Some(wide) = wide else { continue };
        let else_refused = wide.untold.then_some(wide.undecided);
        let edges_of = |f: FaceId| {
            body.face(f)
                .into_iter()
                .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        };
        // where both faces are used up, the faces past the far edges the rails come to rest on, too
        let far = on_e.into_iter().filter(|_| wide.both).flat_map(edges_of);
        let all = asks
            .iter()
            .flat_map(|a| a.edges.iter().copied())
            .chain(far)
            .collect();
        let mut planes = faces.flats.round_edges(body, &all, budget, cx)?;
        if wide.loose {
            planes = Vec::new();
        }
        let unset = set_on_vertices(body, &mut planes, &mut faces, budget, cx)?;
        // one that cannot be set there leaves the closed form nothing to read a width by that is not told
        // from the face's. A width that is told is read off the edge's own two faces alone (row
        // PF9280): with those set, any other that cannot be stays the net it is, one past the far edges of
        // a blend as wide as both (row PF9125) among them
        let own = on_e.iter().any(|f| unset.contains(f));
        if own || (else_refused.is_some() && !unset.is_empty()) {
            planes.clear();
        } else {
            planes.retain(|(f, _)| !unset.contains(f));
        }
        if planes.is_empty() && else_refused.is_none() {
            // a width that is told, and no planes to read it by: a feature in the band asks for them
            break;
        }
        return Ok(OnNets {
            planes,
            else_refused,
        });
    }
    // after the width: a blend as wide as its face with a feature in its band is held to both rules
    let asked: BTreeSet<EdgeId> = all();
    let mut inner: BTreeMap<FaceId, Vec<scx_brep::Loop<'_>>> = BTreeMap::new();
    for pick in &picks {
        let on = pick.faces;
        if !on.iter().any(|&f| net(f)) {
            continue;
        }
        for f in on {
            if let Entry::Vacant(new) = inner.entry(f) {
                new.insert(inner_loops(body, &asked, f, budget, cx.stop)?);
            }
        }
        let loops = on.map(|f| inner.get(&f).map_or(&[][..], Vec::as_slice));
        if loops.iter().all(|l| l.is_empty()) {
            continue;
        }
        let [Some(a), Some(b)] = [
            faces.flats.outward(body, on[0], budget, cx)?,
            faces.flats.outward(body, on[1], budget, cx)?,
        ] else {
            continue;
        };
        if feature_in_band(body, pick, (loops, [a, b]), tol, budget, cx.stop)? {
            return Ok(OnNets {
                planes: faces.flats.round_edges(body, &all(), budget, cx)?,
                else_refused: None,
            });
        }
    }
    Ok(OnNets::default())
}

/// The inner loops of `f` with no asked edge: a boss's foot or the mouth of a hole or pocket. The
/// outer loop, a record's first, is none of these: an edge asked round a boss's foot or a basin's
/// rim has it all round.
///
/// # Errors
///
/// A spent budget or a stop: one unit for each use of an inner loop, before it is read.
fn inner_loops<'a>(
    body: &'a Brep,
    asked: &BTreeSet<EdgeId>,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<scx_brep::Loop<'a>>, InsertError> {
    let mut out = Vec::new();
    for l in body.face(f).into_iter().flat_map(|f| f.loops().skip(1)) {
        pay(l.uses().len() as u64, budget, stop)?;
        if l.uses().all(|u| !asked.contains(&u.edge().id())) {
            out.push(l);
        }
    }
    Ok(out)
}

/// Whether the band of the asked line edge reaches one of `loops`, those inside its two faces ([`inner_loops`]),
/// planes facing out along the normals given: an edge of the loop comes over the rectangle
/// between the edge's ends and as wide as the band ([`overlap_on`]'s), or within `tol` of it. A
/// box in the world's axes grows as the body turns, so an edge's box only shows that it does not.
///
/// # Errors
///
/// A spent budget or a stop.
fn feature_in_band(
    body: &Brep,
    pick: &Asked,
    (loops, [a, b]): ([&[scx_brep::Loop<'_>]; 2], [Vec3; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (e, (at, along, len)) = (pick.edge, pick.line);
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let width = match pick.pick {
        Pick::Round(r) => r * half_turn_tan(a, b),
        Pick::Chamfer(d) => d,
    };
    for ((f, loops), out) in pick.faces.into_iter().zip(loops).zip([a, b]) {
        if loops.is_empty() {
            continue;
        }
        pay(uses_of(body, f), budget, stop)?;
        // the band's frame: along the edge's chord, into the face, off the face. A fitted edge is a
        // line within `tol`, but its tangent at an end may point well off the chord. The face lies
        // to its loop's left about its own normal, which runs into a solid in front of it
        let frame = body.face(f).and_then(|face| {
            let u = face.uses().find(|u| u.edge().id() == e)?;
            let solid = face.shell(FaceSide::Front).region().is_solid();
            let with = u.start().id() == edge.start().id();
            let off = if solid == with { -out } else { out };
            Frame::new(at, off, along)
        });
        let Some(frame) = frame else {
            continue;
        };
        for u in loops.iter().flat_map(|l| l.uses()) {
            if edge_over(&u.edge(), &frame, [len, width], tol, budget, stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether edge `x` comes over the rectangle from `frame`'s origin to `size` in its plane, or
/// within `tol` of it: a straight one clipped by the four sides, any other by enclosures of its
/// pieces ([`Framed::least`]). An edge that is not read does.
///
/// # Errors
///
/// A spent budget or a stop.
fn edge_over(
    x: &scx_brep::Edge<'_>,
    frame: &Frame,
    size: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    budget.charge(1)?;
    let clear = |lo: f64, hi: f64, size: f64| hi < -tol || lo > size + tol;
    if let Some(over) = x.bounding_box() {
        let at = over.corners().map(|p| frame.to_local(p));
        let span = |of: fn(&Point3) -> f64| {
            let of = at.iter().map(of);
            (
                of.clone().fold(f64::INFINITY, f64::min),
                of.fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let ((x0, x1), (y0, y1)) = (span(|p| p.x), span(|p| p.y));
        if clear(x0, x1, size[0]) || clear(y0, y1, size[1]) {
            return Ok(false);
        }
    }
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return Ok(true);
    };
    curve_over(curve, *interval, frame, size, tol, budget, stop)
}

/// [`edge_over`] of the edge's curve.
///
/// # Errors
///
/// A spent budget or a stop.
fn curve_over(
    curve: &Curve,
    interval: Extent1d,
    frame: &Frame,
    size: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    // one that is a line only within `tol` is read by its own pieces: its chord may miss by less
    // than the curve stands off it
    let clear = |lo: f64, hi: f64, size: f64| hi < -tol || lo > size + tol;
    if matches!(curve, Curve::Line(_)) {
        let [p, q] = [interval.min(), interval.max()].map(|t| frame.to_local(curve.point(t)));
        // the part of the segment, 0 to 1, between each pair of sides
        let (mut from, mut to) = (0.0_f64, 1.0_f64);
        for (p, q, size) in [(p.x, q.x, size[0]), (p.y, q.y, size[1])] {
            if clear(p.min(q), p.max(q), size) {
                return Ok(false);
            }
            if p != q {
                let [s, t] = [-tol, size + tol].map(|side| (side - p) / (q - p));
                from = from.max(s.min(t));
                to = to.min(s.max(t));
            }
        }
        return Ok(from <= to);
    }
    let Some(seen) = Framed::of(curve, interval, frame) else {
        return Ok(true);
    };
    let found = seen.least(tol, budget, stop, |_, _, piece| {
        let [[x0, x1], [y0, y1], _] = piece.spans;
        let mid = piece.mid;
        if clear(x0, x1, size[0]) || clear(y0, y1, size[1]) {
            Found::Clear
        } else if clear(mid.x, mid.x, size[0]) || clear(mid.y, mid.y, size[1]) {
            Found::Above(0.0)
        } else {
            Found::At(0.0)
        }
    })?;
    Ok(found.is_some())
}

/// What [`nets`] reads of the asked edges beside nets.
#[derive(Default)]
pub(crate) struct OnNets {
    /// The faces to put on planes first, each with its plane.
    pub(crate) planes: crate::flat::OnPlanes,
    /// The refusal where they are not put there: a blend the stored numbers do not tell from one as
    /// wide as its face. The trace reads that width off the net along the edge, and one that leans
    /// there within the tolerance reads it some 1e-5 off, on neither side by name.
    pub(crate) else_refused: Option<InsertError>,
}

/// A blend as wide as its face, near enough ([`as_wide_as_its_face`]).
#[allow(clippy::struct_excessive_bools)] // independent readings of one blend
struct Wide {
    /// The stored numbers do not tell its width from the face's.
    untold: bool,
    /// It is as wide as both its faces at once (row `PF9125`).
    both: bool,
    /// One face's end is near its foot where its end face runs on ([`crate::runout::far_ends`]).
    short: bool,
    /// An edge made there could be loose by the whole zone (row `PF9207`): no planes then, so the blend is
    /// refused.
    loose: bool,
    /// The refusal of a blend whose rail is not told from the face's far end.
    undecided: InsertError,
}

/// Row `PF8754`: the plane `p` proved for the net of face `f` set on the face's own vertices where they all
/// lie on one plane to the rounding of the coordinates, through the outermost of them (`by_vertices`,
/// [`Corners::facing`]). A plane read from a net is good to the approximation tolerance, not to the last place: it stands a
/// place or two off the vertices, or leans by some 1e-12. The face beside it, still as deep, is then
/// narrower than the band by that much, and the closed form on planes, strict to the last place, left a
/// shelf.
///
/// The vertices say nothing of the net between them: the plane is taken only where the whole face's net
/// is proved within the tolerance of it, and on its side ([`crate::flat::holds_net`]). `None` where it is
/// not, and where the vertices give no plane.
fn through_its_vertices(
    body: &Brep,
    f: FaceId,
    by_vertices: Option<(Point3, Vec3)>,
    p: &Plane,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Plane>, InsertError> {
    let Some((at, out)) = by_vertices else {
        return Ok(None);
    };
    let z = if p.frame().z().as_vec().dot(out) < 0.0 {
        -out
    } else {
        out
    };
    let Some(on) = Frame::new(at, z, p.frame().x().as_vec()).map(Plane::new) else {
        return Ok(None);
    };
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    let holds = crate::flat::holds_net(body, f, &on, acc, budget, cx.stop)?;
    Ok(holds.then_some(on))
}

/// Sets each of `planes` on its face's own vertices ([`through_its_vertices`]): the faces where that is not
/// proved, which keep the plane they had.
///
/// # Errors
///
/// A spent budget or a stop.
fn set_on_vertices(
    body: &Brep,
    planes: &mut crate::flat::OnPlanes,
    faces: &mut Faces,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, InsertError> {
    let mut unset = Vec::new();
    for (f, s) in planes {
        let corners = faces.corners(body, *f, budget, cx.stop)?;
        let (Surface::Plane(p), Some(n)) = (&*s, faces.flats.outward(body, *f, budget, cx)?) else {
            continue;
        };
        match through_its_vertices(body, *f, corners.facing(n), p, budget, cx)? {
            Some(set) => *s = Surface::Plane(set),
            None => unset.push(*f),
        }
    }
    Ok(unset)
}

/// A face's vertices, as its plane is read from them.
#[derive(Debug, Clone, Copy)]
struct Corners {
    /// How far the farthest of them is from the origin.
    size: f64,
    /// Where they all lie on one plane to the rounding of the coordinates: its unit normal and the outermost
    /// of them along it, for either side. It says nothing of the surface between them.
    plane: Option<[(Point3, Vec3); 2]>,
}

impl Corners {
    /// Those of face `f`, not paid for ([`Faces::corners`]).
    fn of(body: &Brep, f: FaceId) -> Self {
        let uses = body.face(f).into_iter().flat_map(scx_brep::Face::uses);
        let points: Vec<Point3> = uses.map(|u| u.start().point()).collect();
        let size = points
            .iter()
            .fold(0.0_f64, |m, q| m.max(q.to_vec().length()));
        Self {
            size,
            plane: plane_of_vertices(&points, depth_rounding(size)),
        }
    }

    /// The outermost of them and their plane's unit normal out of the solid, on the side of `n`, one of the
    /// face's own.
    fn facing(&self, n: Vec3) -> Option<(Point3, Vec3)> {
        let [one, other] = self.plane?;
        Some(if one.1.dot(n) < 0.0 { other } else { one })
    }

    /// The normal of [`Self::facing`], `n` itself where they have no plane.
    fn normal(&self, n: Vec3) -> Vec3 {
        self.facing(n).map_or(n, |(_, z)| z)
    }
}

/// The plane `points` all lie on to `rounding`: for either side the outermost of them, and its unit normal.
fn plane_of_vertices(points: &[Point3], rounding: f64) -> Option<[(Point3, Vec3); 2]> {
    let farthest = |from: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|a, b| from(*a).total_cmp(&from(*b)))
    };
    // three vertices far apart
    let &o = points.first()?;
    let a = farthest(&|q| (q - o).length())?;
    let b = farthest(&|q| (q - a).length())?;
    let c = farthest(&|q| (b - a).cross(q - a).length())?;
    let z = (b - a).cross(c - a).normalized()?.as_vec();
    if !points.iter().all(|q| (*q - a).dot(z).abs() <= rounding) {
        return None;
    }
    let outermost = |z: Vec3| farthest(&|q| (q - a).dot(z)).map(|at| (at, z));
    Some([outermost(z)?, outermost(-z)?])
}

/// How many uses the loops of face `f` have.
fn uses_of(body: &Brep, f: FaceId) -> u64 {
    let loops = body.face(f).into_iter().flat_map(scx_brep::Face::loops);
    loops.map(|l| l.uses().len() as u64).sum()
}

/// Whether a vertex of `face` lies more than `by` past `foot`, straight across the face from `at` on the
/// edge: the face's far end is then no nearer, as [`ends_at`] and [`crate::runout::far_ends`] read it. One
/// unit for each use looked at, which ends at the first such vertex.
fn goes_on(
    body: &Brep,
    face: FaceId,
    [at, foot]: [Point3; 2],
    by: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let over = foot - at;
    let width = over.length();
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        pay(1, budget, stop)?;
        if (u.start().point() - at).dot(over) / width - width > by {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Row `PF8754`: whether the band of the asked edge `e`, along `t` between its faces `on`, is as wide
/// as one of them, near enough, where its end face runs on ([`crate::runout::far_ends`]). Whether such a
/// blend takes the face whole and goes on down past it, or stops, is told in closed form on planes.
/// `None` where it is not; else whether the stored numbers tell its width from the face's, and the refusal
/// where they do not ([`OnNets::else_refused`]).
///
/// The width is read twice, by the faces' normals at the edge and by the planes of their vertices: a net
/// within the tolerance of its plane may lean along the edge by some 1e-6, and a round reads its width by
/// that angle, though both faces are proved planes and the round is exactly as wide as one.
///
/// So too where the band is as wide as both its faces at once, by either reading (row `PF9125`: a chamfer or
/// round of 10 on a part 10 high and 10 wide); the flag says so. Traced on nets each rail lies on its face's
/// far edge, and rounding alone said at which boundary it left: the blend was refused, kept strips the check
/// does not settle or ended on a shelf. The planes' rule takes both whole ([`crate::trace`]'s `rests`). A
/// foot past the end by more than rounding is refused too where the nets cannot be put on planes.
// perf: the faces' normals at the edge's middle and their vertices, read once for all the picks on a face;
// a face that goes on past a foot is told by the first vertex that shows it, and read whole only where none
// does. They are proved flat only where the band is that wide
fn as_wide_as_its_face(
    body: &Brep,
    asked: &Asked,
    faces: &mut Faces,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Wide>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let (e, on, pick, (_, t, _)) = (asked.edge, asked.faces, asked.pick, asked.line);
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    if !crate::runout::proved_convex(body, e, edge.start().id()) {
        return Ok(None);
    }
    let at = edge.start().point().midpoint(edge.end().point());
    let normal = |f: FaceId, budget: &mut Budget| match scx_bodyq::outward_normal_near(
        body, f, at, budget, cx.stop,
    ) {
        Ok(n) => Ok(n),
        Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(InsertError::Exhausted(Exhausted { limit }))
        }
        Err(_) => Ok(None),
    };
    let [a, b] = on;
    let (Some(n), Some(m)) = (normal(a, budget)?, normal(b, budget)?) else {
        return Ok(None);
    };
    let corners = [
        faces.corners(body, a, budget, cx.stop)?,
        faces.corners(body, b, budget, cx.stop)?,
    ];
    let feet = |n: Vec3, m: Vec3| {
        let width = match pick {
            Pick::Round(r) => r * half_turn_tan(n, m),
            Pick::Chamfer(d) => d,
        };
        // into each face from the edge, away from the other's outside
        let foot = |own: Vec3, other: Vec3| {
            let x = own.cross(t);
            let into = if x.dot(other) > 0.0 { -x } else { x };
            at + into * (width / into.length())
        };
        [foot(n, m), foot(m, n)]
    };
    // row PF9125: a foot short of the end by up to twice what the planes' rule takes for the far end, so
    // this holds wherever that does. A foot past the end counts as far as a trace takes it for one on the
    // edge there: up to its tolerance, that itself included ([`crate::trace`]'s `foot_on_boundary`), and by
    // the rounding of the depth more, read here and there from other numbers. A round of 10 + 4.996e-6 on
    // a column's nets, left to the trace, ended on the shelf with nothing said
    let zone = cx.doc.resolution().zone().mm();
    let size = corners[0].size.max(corners[1].size);
    let rounding = depth_rounding(size);
    let reach = [2.0 * tol.max(zone), tol + rounding];
    let (mut near, mut both, mut untold, mut owed) = (None, None, None, None);
    let mut loose = false;
    let on_vertices = feet(corners[0].normal(n), corners[1].normal(m));
    // a net 7e-6 off that leans at the edge reads a foot up to 3e-5 short: one its face's vertices show
    // past all a trace takes is past it, and the blend is the trace's
    // no reading of the far end below takes one farther past the foot than this
    let by = |foot: Point3| {
        let size = size.max(at.to_vec().length() + foot.to_vec().length());
        reach[0].max(depth_rounding(size))
    };
    let mut whole = [false; 2];
    let mut past = false;
    for ((f, foot), whole) in on.into_iter().zip(on_vertices).zip(&mut whole) {
        *whole = !goes_on(body, f, [at, foot], by(foot), budget, cx.stop)?;
        if *whole {
            pay(uses_of(body, f), budget, cx.stop)?;
            past |= ends_at(body, f, at, foot, [f64::INFINITY, reach[1]]).is_none();
        }
    }
    for (feet, whole) in [(feet(n, m), None), (on_vertices, Some(whole))] {
        let whole = if let Some(known) = whole {
            known
        } else {
            let [p, q] = feet;
            [
                !goes_on(body, a, [at, p], by(p), budget, cx.stop)?,
                !goes_on(body, b, [at, q], by(q), budget, cx.stop)?,
            ]
        };
        if whole == [false; 2] {
            continue;
        }
        // both faces' vertices, here and in `far_ends`
        pay(2 * (uses_of(body, a) + uses_of(body, b)), budget, cx.stop)?;
        let ends =
            crate::runout::far_ends(body, &e.into(), on, (at, feet), true, tol, budget, cx.stop)
                .map_err(|x| match x {
                    crate::TraceError::Exhausted(x) => InsertError::Exhausted(x),
                    _ => InsertError::Stopped,
                })?;
        let ended = on
            .into_iter()
            .zip(feet)
            .map(|(f, foot)| ends_at(body, f, at, foot, reach))
            .collect::<Option<Vec<_>>>();
        for (short, far) in ended.into_iter().flatten().filter(|_| !past) {
            both = both.or(Some(far));
            // past the end on nets that cannot be set on planes, the blend could end on a shelf there.
            // How far past an edge may be made is another matter: on planes too it is loose by as much
            // as the foot is past, and the check holds an edge to the zone. The two part only where the
            // rounding is a good part of the zone, some 1e8 out
            let too_loose = loose_by_the_zone(short, rounding, zone);
            if too_loose || short < -rounding {
                untold = untold.or(Some(far));
            }
            loose |= too_loose;
        }
        for far in ends.owing(&mut owed) {
            near = near.or(Some(far.side));
            if feet.get(far.rail).is_none_or(|&p| far.untold(p)) {
                untold = untold.or(Some(far.side));
            }
        }
    }
    // Retry, declared (RD18): a normal refused on the way, read as the pin reads it, decides here whether
    // the nets are put on planes
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    let flat = (near.is_some() || both.is_some())
        && faces.flats.outward(body, a, budget, cx)?.is_some()
        && faces.flats.outward(body, b, budget, cx)?.is_some();
    let ask = asked.ask;
    let side = near.or(both);
    Ok(side.filter(|_| flat).map(|side| Wide {
        untold: untold.is_some(),
        both: both.is_some(),
        short: near.is_some(),
        loose,
        undecided: InsertError::Plan(crate::PlanError::Trace {
            ask,
            cause: crate::TraceError::Undecided {
                edge: e,
                boundary: untold.unwrap_or(side),
            },
        }),
    }))
}

/// Row `PF9280`: the refusal of a plan that has a chain off its face from the start ([`Overflow::Off`]),
/// where the width of that chain's blend is told from its face's and short of it
/// ([`as_wide_as_its_face`]), or not told at all. `None` for any other plan.
///
/// The width is read by the faces' normals at the edge. The ball touches the net at its foot, by the
/// face's far end: a net raised at its middle leans there the other way, and carries the foot past the
/// end by up to some 1e-5, within the tolerance the net is a plane by. The two readings contradict each
/// other, so neither says on which side of the end the rail runs. A route for a blend wider than its
/// face then caps it where the end face ends and leaves a shelf there.
///
/// Such nets are put on their planes first ([`nets`]); this is for those that are not there.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: only for a plan with such a chain beside a net: the reads of `as_wide_as_its_face` again
pub(crate) fn off_untold(
    body: &Brep,
    plan: &crate::Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut faces = Faces::default();
    // the first ask that names each edge, read where a chain asks for it
    let mut named: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for o in plan.overflows() {
        let crate::Overflow::Off { edge, .. } = *o else {
            continue;
        };
        pay(1, budget, cx.stop)?;
        let on = two_faces(body, edge);
        if !on.into_iter().flatten().any(|f| is_net(body, f)) {
            continue;
        }
        if named.is_empty() {
            for (k, a) in asks.iter().enumerate() {
                for &e in &a.edges {
                    pay(1, budget, cx.stop)?;
                    named.entry(e).or_insert(k);
                }
            }
        }
        let Some(&ask) = named.get(&edge) else {
            continue;
        };
        let Some(asked) = Asked::read(body, asks, (ask, edge), tol, budget, cx.stop)? else {
            continue;
        };
        // a band as wide as both its faces, its width told, is the trace's: nothing contradicts it
        let wide = as_wide_as_its_face(body, &asked, &mut faces, budget, cx)?;
        if let Some(wide) = wide.filter(|w| w.short || w.untold) {
            return Ok(Some(wide.undecided));
        }
    }
    Ok(None)
}

/// Whether an edge made at a foot `short` of the far end (negative past it), read to `rounding`, could be
/// loose by the whole `zone` (row `PF9207`).
fn loose_by_the_zone(short: f64, rounding: f64, zone: f64) -> bool {
    rounding - short >= zone
}

/// Where `foot`, the place of a band's foot straight across `face` from `at` on the edge, lies at the
/// face's far end, short of it by at most `short` or past it by at most `past` (row `PF9125`): how far it
/// is short, and the edge there. Read at the face's vertices.
/// Only which faces are looked at rests on it: the planes' own rules decide the body.
fn ends_at(
    body: &Brep,
    face: FaceId,
    at: Point3,
    foot: Point3,
    [short, past]: [f64; 2],
) -> Option<(f64, EdgeId)> {
    let over = foot - at;
    let width = over.length();
    let depth = |p: Point3| (p - at).dot(over) / width;
    let (mut most, mut far) = (0.0_f64, None);
    for u in body.face(face)?.uses() {
        let [a, b] = [u.start().point(), u.end().point()].map(depth);
        most = most.max(a).max(b);
        if far.is_none_or(|(d, _)| a.min(b) > d) {
            far = Some((a.min(b), u.edge().id()));
        }
    }
    let left = most - width;
    let (_, far) = far?;
    (-past..=short).contains(&left).then_some((left, far))
}

/// The flats in a row on each of which the bands of two asked edges overlap, each flat beside
/// the next across one of those edges (row `PF7483`).
struct Run {
    /// The flats.
    flats: Vec<FaceId>,
    /// The asked edges the run ends on, each with the face past it; `None` where the run
    /// closes on itself.
    past: Option<[(EdgeId, FaceId); 2]>,
}

impl Run {
    /// The run through `flat`, on which the bands of its asked edges `edges` overlap.
    fn of(
        lines: &mut Lines<'_>,
        asks: &[BlendAsk],
        flat: FaceId,
        edges: [EdgeId; 2],
    ) -> Option<Self> {
        let body = lines.body;
        let mut flats = vec![flat];
        let mut past = Vec::with_capacity(2);
        for mut e in edges {
            let mut at = side(body, flat, e)?;
            while let Some(g) = Self::next(lines, asks, at, e) {
                if flats.contains(&at) {
                    return Some(Self { flats, past: None });
                }
                flats.push(at);
                e = g;
                at = side(body, at, e)?;
            }
            past.push((e, at));
        }
        let [a, b] = past.as_slice() else {
            return None;
        };
        Some(Self {
            flats,
            past: Some([*a, *b]),
        })
    }

    /// The other asked edge of `f` whose band overlaps that of `e` on it.
    fn next(lines: &mut Lines<'_>, asks: &[BlendAsk], f: FaceId, e: EdgeId) -> Option<EdgeId> {
        lines
            .body
            .face(f)?
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .find(|&g| g != e && overlap(lines, asks, f, [e, g]) == Some(true))
    }

    /// Whether the run is one corner: the faces past it meet in a convex corner, and the ball
    /// of the largest radius asked, resting on both, lies behind every flat with its feet on
    /// those two faces. Closed form. Chamfers of more than one flat are no such corner: their
    /// setbacks from the flat's own edges ([`Corner::Chamfer`]) name one flat.
    fn one_corner(&self, lines: &mut Lines<'_>, asks: &[BlendAsk]) -> Option<bool> {
        let (body, tol) = (lines.body, lines.tol);
        let Some([(e, a), (g, b)]) = self.past else {
            return Some(false);
        };
        if a == b || share_edge(body, a, b)? {
            return Some(false);
        }
        // the largest radius asked on the run's edges, and the faces at its ends
        let (mut r, mut caps) = (0.0_f64, Vec::new());
        for &f in &self.flats {
            for u in body
                .face(f)?
                .loops()
                .flat_map(|l| l.uses().collect::<Vec<_>>())
            {
                let id = u.edge().id();
                let across = side(body, f, id)?;
                if across == a || across == b || self.flats.contains(&across) {
                    match pick_of(asks, id)? {
                        Pick::Round(x) => r = r.max(x),
                        Pick::Chamfer(_) => return Some(false),
                    }
                } else {
                    caps.push(across);
                }
            }
        }
        let (n_a, n_b) = (outward(body, a)?, outward(body, b)?);
        let (at_a, t, _) = lines.of(e)?;
        let (at_b, _, _) = lines.of(g)?;
        // each face runs from the run behind the other's plane
        let away = |n: Vec3, m: Vec3| {
            let d = n.cross(t);
            if d.dot(m) > 0.0 { -d } else { d }
        };
        let first = |x: EdgeId| {
            self.flats
                .iter()
                .find(|&&f| side(body, f, x).is_some())
                .and_then(|&f| outward(body, f))
        };
        if away(n_a, first(e)?).dot(n_b) >= 0.0 || away(n_b, first(g)?).dot(n_a) >= 0.0 {
            return Some(false);
        }
        let den = n_a.dot(n_b.cross(t));
        if den.abs() <= f64::EPSILON {
            return Some(false);
        }
        let of = |p: Point3| p - Point3::ORIGIN;
        let meet = |inside: f64| {
            let (ha, hb) = (n_a.dot(of(at_a)) - inside, n_b.dot(of(at_b)) - inside);
            let along = n_a.cross(n_b) * t.dot(of(at_a));
            Point3::ORIGIN + (n_b.cross(t) * ha + t.cross(n_a) * hb + along) / den
        };
        let (k, axis) = (meet(0.0), meet(r));
        for &f in &self.flats {
            let on = body.face(f)?.loops().next()?.uses().next()?.start().point();
            if outward(body, f)?.dot(axis - on) > -r + tol {
                return Some(false);
            }
        }
        for (face, edge, n) in [(a, e, n_a), (b, g, n_b)] {
            let foot = axis + n * r;
            if !feet_on(lines, (face, edge), &caps, (t, foot - k), foot)? {
                return Some(false);
            }
        }
        Some(true)
    }
}

/// Row `PF7483`: whether the bands of asked edges `edges`, overlapping on the plane face
/// `flat`, are of a run of flats that is no one corner ([`Run::one_corner`]), so that each
/// round (or chamfer) stands alone and neighbours are trimmed where they cross, `A ∩ B`. As
/// the pin's plan asks (`run_out::plan_past_swallowed_edges`): the faces past `flat` make a
/// convex corner (past parallel or closing ones the size is refused as too large), and no
/// other asked edge ends where these do (a ball corner is no crossing of two rounds).
///
/// Two chamfers that are to meet in a ridge (`meet`, row `PF8849`) stand alone on one flat too, and
/// whatever the faces past it do.
pub(crate) fn each_alone(
    body: &Brep,
    asks: &[BlendAsk],
    flat: FaceId,
    edges: [EdgeId; 2],
    meet: ChamfersMeet,
    tol: f64,
) -> bool {
    let read = || -> Option<bool> {
        let mut lines = Lines::free(body, tol);
        let [e, g] = edges;
        if !overlap(&mut lines, asks, flat, edges)? {
            return Some(false);
        }
        let ridge = meet.is_ridge() && matches!(pick_of(asks, e)?, Pick::Chamfer(_));
        let n = outward(body, flat)?;
        let n_e = outward(body, side(body, flat, e)?)?;
        let n_g = outward(body, side(body, flat, g)?)?;
        let (_, t, _) = lines.of(e)?;
        let away = |m: Vec3| {
            let d = m.cross(t);
            if d.dot(n) > 0.0 { -d } else { d }
        };
        if !ridge && (away(n_e).dot(n_g) >= -f64::EPSILON || away(n_g).dot(n_e) >= -f64::EPSILON) {
            return Some(false);
        }
        for x in edges {
            let edge = body.edge(x)?;
            let ends = [edge.start().id(), edge.end().id()];
            let met = asks.iter().flat_map(|a| &a.edges).any(|&o| {
                o != x
                    && body.edge(o).is_some_and(|o| {
                        ends.contains(&o.start().id()) || ends.contains(&o.end().id())
                    })
            });
            if met {
                return Some(false);
            }
        }
        if ridge {
            return Some(true);
        }
        let run = Run::of(&mut lines, asks, flat, edges)?;
        Some(run.flats.len() > 1 && run.one_corner(&mut lines, asks) != Some(true))
    };
    read() == Some(true)
}

/// The blend [`flat_at`] reads across a corner.
#[derive(Debug, Clone, Copy)]
enum Corner {
    /// Rounds of radius `r1` on the first edge and `r2` on the second.
    Round { r1: f64, r2: f64 },
    /// A chamfer set back `first` along the first side, `second` along the second, from the
    /// corner.
    Chamfer { first: f64, second: f64 },
}

/// The sliver between a narrow flat and its virtual corner (row `PF4058`): the prism over the
/// triangle of the flat's two asked edges' lines and the corner line, between the end planes
/// (each an end face's plane, or the plane square to the edges through the flat's farthest
/// point that way where the end face is curved), as half-spaces `n . x <= h`. Also the space
/// between a corner face and the sharp corner of its three sides (row `PF8547`,
/// [`crate::corner_face`]).
pub(crate) struct Sliver {
    /// The half-spaces: `A`'s and `B`'s planes, the flat's (outside it), the two ends'; a
    /// corner's three sides and the plane of the face's vertices (outside it).
    sides: Vec<(Vec3, f64)>,
    /// Its corners: the asked edges' and the corner's lines at each end plane; a corner's
    /// vertex and its face's.
    corners: Vec<Point3>,
    /// Its own frame, from the body alone: the corner `K`, `z` along the edges, `x` the
    /// flat's outward normal. A face read by its box is boxed in it, so the read does not
    /// depend on where the part stands in the world.
    frame: Frame,
    /// The map from world coordinates to [`Self::frame`]'s.
    local: Affine,
    /// The resolution (the zone): what a face's box is grown by, and the side of the least
    /// area a face's piece inside the sliver keeps to meet it (thinner than the resolution is
    /// gone, the owner's 12-12 ruling).
    zone: f64,
    /// The deletion's section tolerance (twice the zone): a face reaching into the sliver no
    /// deeper lies on the planes the deletion extends to `K` within the tolerance it reads
    /// them to, so it closes the corner over it (main builds those exactly, and refuses by
    /// name deeper); only a face reaching in deeper meets the sliver (fix round 4 of row
    /// PF4057).
    reach: f64,
    /// The flat's reach along the edges from `K`, least and most (`t . (x - K)` over its
    /// boundary): its vertices', and a curved end edge's enclosure (row `PF4148`).
    span: (f64, f64),
}

impl Sliver {
    /// The sliver of the flat `(flat, n_f)` whose asked edges' lines `asked` are `(q, n)` (a point and
    /// their side face's outward normal) and whose virtual corner is `(k, t)`, its end edges
    /// `ends` (lines, or curves on a curved end face); `None` where an end face is parallel
    /// to the edges or a curved end edge cannot be enclosed.
    fn new(
        lines: &mut Lines<'_>,
        (flat, n_f): (FaceId, Vec3),
        asked: [(Point3, Vec3); 2],
        (k, t): (Point3, Vec3),
        ends: [EdgeId; 2],
        (zone, reach): (f64, f64),
    ) -> Option<Self> {
        let body = lines.body;
        let [(q1, n_a), (q2, n_b)] = asked;
        let along = |p: Point3| t.dot(p - Point3::ORIGIN);
        let verts: Vec<Point3> = body
            .face(flat)?
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
            .collect();
        // the flat's middle, inside the sliver's end planes
        let mid = verts
            .iter()
            .fold(Vec3::ZERO, |a, p| a + (*p - Point3::ORIGIN))
            / 4.0;
        let mid = Point3::ORIGIN + mid;
        let frame = Frame::new(k, t, n_f)?;
        let local = frame.to_affine().inverse()?;
        // the strip between the asked edges' lines, across them (`y` in the sliver's frame)
        let (y1, y2) = (local.apply(q1).y, local.apply(q2).y);
        let span = span(lines, flat, &local, (y1.min(y2), y1.max(y2)))?;
        let mut planes = [(Vec3::ZERO, 0.0); 2];
        for (plane, end) in planes.iter_mut().zip(ends) {
            let cap = side(body, flat, end)?;
            let q = body.edge(end)?.start().point();
            *plane = if let Some(n) = outward(body, cap) {
                (n, n.dot(q - Point3::ORIGIN))
            } else {
                // a curved end face the flat stands on that bends up toward it (a trough the
                // column stands in): the deletion's patches of A and B run into the base it
                // rises to (`PatchIntersectsFace`, R 8 to 25 under a 0.6 flat), so the read
                // declines and the picks are answered as on main (fix round 4 of PF4057)
                if trough(body, cap, end, mid, n_f)? {
                    return None;
                }
                // the end face curved: the plane square to the edges through the flat's
                // farthest point on this end's side, its vertices or a curved end edge's
                // (on a hump, or under a dome whose edge bulges past its vertices: row
                // PF4148)
                let at_k = along(k);
                if along(q) >= along(mid) {
                    (t, at_k + span.1)
                } else {
                    (-t, -(at_k + span.0))
                }
            };
            // a concave end (the flat stands on the end face, as a column on a base): the
            // face's outward normal points into the sliver, so the sliver keeps the other
            // side of its plane, square to the edges or not (the deletion closes the corner
            // on it, or refuses by name: row PF4057's fix round)
            if plane.0.dot(mid - Point3::ORIGIN) > plane.1 {
                *plane = (-plane.0, -plane.1);
            }
            if plane.0.dot(t).abs() <= f64::EPSILON {
                return None;
            }
        }
        let mut corners = [[Point3::ORIGIN; 3]; 2];
        for (row, (n, h)) in corners.iter_mut().zip(planes) {
            for (c, p) in row.iter_mut().zip([q1, q2, k]) {
                *c = p + t * ((h - n.dot(p - Point3::ORIGIN)) / n.dot(t));
            }
        }
        let face = |n: Vec3, p: Point3| (n, n.dot(p - Point3::ORIGIN));
        Some(Self {
            sides: vec![
                face(n_a, q1),
                face(n_b, q2),
                face(-n_f, q1),
                planes[0],
                planes[1],
            ],
            corners: corners.into_iter().flatten().collect(),
            frame,
            local,
            zone,
            reach,
            span,
        })
    }

    /// The space between the sharp corner `k` of three planes of outward normals `n` and the
    /// plane through `at`, a point on each of its edges (row `PF8547`); `None` where the three
    /// points lie on one line.
    pub(crate) fn of_corner(
        k: Point3,
        n: [Vec3; 3],
        at: [Point3; 3],
        (zone, reach): (f64, f64),
    ) -> Option<Self> {
        let [p, q, r] = at;
        let up = (q - p).cross(r - p);
        let size = up.length();
        (size > 0.0).then_some(())?;
        // out of the space is away from the corner
        let up = if up.dot(k - p) > 0.0 { -up } else { up } / size;
        let frame = Frame::new(k, up, q - p)?;
        let face = |n: Vec3, p: Point3| (n, n.dot(p - Point3::ORIGIN));
        Some(Self {
            sides: vec![face(n[0], k), face(n[1], k), face(n[2], k), face(up, p)],
            corners: vec![k, p, q, r],
            frame,
            local: frame.to_affine().inverse()?,
            zone,
            reach,
            span: (0.0, 0.0),
        })
    }

    /// Whether `p` lies over the sliver's triangle, at any height along the edges: inside
    /// `A`'s, `B`'s and the flat's planes, grown by the zone.
    fn over(&self, p: Point3) -> bool {
        self.sides
            .iter()
            .take(3)
            .all(|&(n, h)| n.dot(p - Point3::ORIGIN) <= h + self.zone)
    }

    /// The signed area, about `n`, of the polygon `pts` clipped to the sliver shrunk by
    /// [`Self::reach`] (Sutherland-Hodgman: one half-space at a time keeps a polygon's sense).
    fn clipped_area(&self, pts: &[Point3], n: Vec3) -> f64 {
        let mut poly = pts.to_vec();
        for &(m, h) in &self.sides {
            let d = |p: Point3| m.dot(p - Point3::ORIGIN) - (h - self.reach);
            let mut next = Vec::with_capacity(poly.len() + 1);
            for (i, &p) in poly.iter().enumerate() {
                let Some(&q) = poly.get((i + 1) % poly.len()) else {
                    break;
                };
                let (dp, dq) = (d(p), d(q));
                if dp <= 0.0 {
                    next.push(p);
                }
                if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
                    next.push(p + (q - p) * (dp / (dp - dq)));
                }
            }
            poly = next;
            if poly.len() < 3 {
                return 0.0;
            }
        }
        let o = poly.first().copied().unwrap_or(Point3::ORIGIN);
        poly.iter()
            .zip(poly.iter().skip(1))
            .map(|(a, b)| n.dot((*a - o).cross(*b - o)))
            .sum::<f64>()
            / 2.0
    }

    /// Whether a face of `body` but `skip` runs into the sliver; `None` where a face cannot
    /// be read. A plane face of line edges is read exactly: the face less its holes, clipped
    /// to the sliver shrunk by [`Self::reach`], keeps more than the zone squared of area.
    /// Any other face is read by its box in the sliver's own frame (its surface carried there
    /// and enclosed over the face's uv, grown by the zone): one whose box overlaps the
    /// sliver's by more than four zones along every axis (the deletion's own box gate), and
    /// that no side of the sliver shrunk by the reach and the zone keeps out, is taken as
    /// meeting it. Neither read depends on the world frame.
    pub(crate) fn met(&self, lines: &mut Lines<'_>, skip: &[FaceId]) -> Option<bool> {
        let (body, zone) = (lines.body, self.zone);
        let world = Extent3d::hull(self.corners.iter().copied())?;
        let own = Extent3d::hull(self.corners.iter().map(|p| self.frame.to_local(*p)))?;
        // the sides in the sliver's frame: n . x <= h is n' . x' <= h - n . o
        let o = self.frame.origin() - Point3::ORIGIN;
        let sides: Vec<(Vec3, f64)> = self
            .sides
            .iter()
            .map(|&(n, h)| (self.frame.dir_to_local(n), h - n.dot(o)))
            .collect();
        for face in body.faces() {
            if lines.ended() {
                return None;
            }
            if skip.contains(&face.id()) {
                continue;
            }
            let exact = matches!(face.surface(), Surface::Plane(_))
                && face
                    .loops()
                    .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                    .all(|e| lines.of(e).is_some());
            if exact {
                // a face whose box keeps clear of the sliver's box is not read further (a
                // sound skip: the exact read below finds no area there either)
                if apart(face.bounding_box()?, world, zone) {
                    continue;
                }
                let Surface::Plane(plane) = face.surface() else {
                    return None;
                };
                // the face less its holes, clipped to the sliver: area left means it runs in
                let n = Vec3::from(plane.frame().z());
                let area: f64 = face
                    .loops()
                    .map(|l| {
                        let pts: Vec<Point3> = l.uses().map(|u| u.start().point()).collect();
                        self.clipped_area(&pts, n)
                    })
                    .sum();
                if area.abs() > zone * zone {
                    return Some(true);
                }
            } else {
                // a plane face with curved edges keeps out where the sliver's corners all lie
                // strictly on one side of its plane (the sliver is their hull), however its box
                // falls: a slab's side wall 20 mm off, turned 45 degrees to the sliver's frame,
                // has a box over the whole sliver (row PF4148, a column on an R60 hump)
                if let Surface::Plane(plane) = face.surface() {
                    let n = Vec3::from(plane.frame().z());
                    let h = n.dot(plane.frame().origin() - Point3::ORIGIN);
                    let d = self.corners.iter().map(|c| n.dot(*c - Point3::ORIGIN) - h);
                    let (lo, hi) = d.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x), hi.max(x))
                    });
                    if lo > 0.0 || hi < 0.0 {
                        continue;
                    }
                }
                // perf: one surface carried into the sliver's frame and enclosed per face read
                // by its box (row PF4058 fix), only on the flat-corner read
                // a box overlap under four zones is below the resolution, as the deletion's
                // own box gate reads it (boxes grown by the zone overlap by twice it where
                // two faces only touch): the deletion closes the corner over such a face
                let bx = self.own_box(face)?;
                if apart(bx, own, 4.0 * zone) {
                    continue;
                }
                let kept_out = sides.iter().any(|&(n, h)| {
                    bx.corners()
                        .iter()
                        .all(|c| n.dot(*c - Point3::ORIGIN) >= h - zone - self.reach)
                });
                if !kept_out {
                    return Some(true);
                }
            }
        }
        Some(false)
    }

    /// A box holding `face` in the sliver's frame: its surface carried there by
    /// [`Self::local`] (an exact image, `Surface::transformed`), enclosed over the face's uv
    /// enclosure mapped along, grown by its rim's records and the resolution as
    /// `Face::bounding_box` grows its world box. `None` where it cannot be enclosed.
    fn own_box(&self, face: scx_brep::Face<'_>) -> Option<Extent3d> {
        let (surface, map) = face.surface().transformed(&self.local).ok()?;
        let uv = face.uv_enclosure()?;
        let (lo, hi) = (uv.min(), uv.max());
        let uv = Extent2d::hull(
            [
                Point2::new(lo.x, lo.y),
                Point2::new(hi.x, lo.y),
                Point2::new(lo.x, hi.y),
                Point2::new(hi.x, hi.y),
            ]
            .map(|p| map.apply(p)),
        )?;
        let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
        surface.box_over(uv)?.expanded(rim + self.zone)
    }
}

/// Whether the curved end face `cap`, met by the flat along its end edge `end` (a line), is a
/// trough the flat stands in: an end face the flat stands on (its outward normal at the end
/// edge's middle points over the flat, toward `mid`) that bends toward that normal across the
/// edge (along the flat's outward normal `n_f`, carried into its tangent plane). Read in
/// closed form on a cylinder, cone, sphere or torus (the foot of the edge's middle is the
/// kind's own closed form); any other curved face is taken as one (`true`), so the read
/// declines where it cannot tell. `None` where a face, edge or normal is missing.
fn trough(body: &Brep, cap: FaceId, end: EdgeId, mid: Point3, n_f: Vec3) -> Option<bool> {
    const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
    let face = body.face(cap)?;
    let s = face.surface();
    if !matches!(
        s,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return Some(true);
    }
    let edge = body.edge(end)?;
    let (a, b) = (edge.start().point(), edge.end().point());
    let m = a + (b - a) * 0.5;
    // the analytic kinds' foot is their closed form: no budget is read
    let at = s
        .invert(m, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?
        .foot()
        .at;
    let n = s.normal(at, ABOVE)?.as_vec();
    // the face's outward normal is the surface's where the solid lies behind it
    let sign = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    if (n * sign).dot(mid - m) <= 0.0 {
        return Some(false);
    }
    let bend = s.normal_curvature(at, ABOVE, n_f - n * n_f.dot(n))?;
    Some(bend.along * sign > 0.0)
}

/// The least and most `z` over the boundary of `flat` in the frame `local` maps into (`z` along
/// the flat's edges): a line edge's ends, a curved edge's enclosure carried there exactly
/// ([`scx_curve::Curve::transformed`], [`scx_curve::Curve::enclose_over`]). `None` where an
/// edge or its image is missing, or where the boundary's enclosure reaches across the edges
/// (along `y`) past the strip `strip` between the asked edges' lines by more than `tol`.
///
/// The second is the read's own limit (row `PF4237`): the record's area with a curved end, the
/// width times this reach, holds the flat only while it stays in the strip, and the sliver's
/// prism is the strip's. A curved end bulging out past an asked edge's line (a coin standing
/// proud of the flat's plane, its disk merged with the flat) holds area outside both: true
/// area 6.11 against a width times reach of about 3.8. Taken, the deletion refused it by name
/// or failed on it (`Pcurves(Winds)`); declined, the picks are answered as before.
fn span(
    lines: &mut Lines<'_>,
    flat: FaceId,
    local: &Affine,
    strip: (f64, f64),
) -> Option<(f64, f64)> {
    let (body, tol) = (lines.body, lines.tol);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut across_lo, mut across_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for l in body.face(flat)?.loops() {
        for u in l.uses() {
            let edge = u.edge();
            let ((a, b), (c, d)) = if lines.of(edge.id()).is_some() {
                let (p, q) = (
                    local.apply(edge.start().point()),
                    local.apply(edge.end().point()),
                );
                ((p.z.min(q.z), p.z.max(q.z)), (p.y.min(q.y), p.y.max(q.y)))
            } else {
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return None;
                };
                let (image, shift) = curve.transformed(local).ok()?;
                let over = shift.extent(*interval)?;
                let p = image.enclose_over(over.min(), over.max());
                ((p.z.lo, p.z.hi), (p.y.lo, p.y.hi))
            };
            lo = lo.min(a);
            hi = hi.max(b);
            across_lo = across_lo.min(c);
            across_hi = across_hi.max(d);
        }
    }
    (lo <= hi && across_lo >= strip.0 - tol && across_hi <= strip.1 + tol).then_some((lo, hi))
}

/// Whether boxes `a` and `b` keep apart, or overlap by no more than `zone`, along some axis.
fn apart(a: Extent3d, b: Extent3d, zone: f64) -> bool {
    let (al, ah, bl, bh) = (a.min(), a.max(), b.min(), b.max());
    [
        (al.x, ah.x, bl.x, bh.x),
        (al.y, ah.y, bl.y, bh.y),
        (al.z, ah.z, bl.z, bh.z),
    ]
    .into_iter()
    .any(|(al, ah, bl, bh)| ah < bl + zone || al > bh - zone)
}

/// Whether faces `a` and `b` already share an edge, `None` where a face is missing.
fn share_edge(body: &Brep, a: FaceId, b: FaceId) -> Option<bool> {
    let face = body.face(a)?;
    Some(
        face.loops()
            .any(|l| l.uses().any(|u| u.edge().fins().any(|f| f.face == b))),
    )
}

/// Whether the round's foot line through `foot` (parallel to `t`) lies on the side face
/// `side`, which `e` bounds: the strip of `side` from `e` out to the foot line, over `e`'s
/// length, holds no other edge of the face but its edges with the end faces `caps`. `out`
/// points from the virtual corner to the foot (the foot's way in from `e`, in the side's
/// plane, square to `t`). An edge with an end face is where the blend runs out, as the pointed
/// twin's does: one not square to the edges (a top sloping from the flat) runs into the strip
/// and is no wall the feet stop at (row `PF4057`). Closed form: each other edge of `side` is a
/// line (`None`, no route, otherwise) clipped against the strip shrunk by `tol`. A foot on the
/// corner's side of `e` is off the face.
fn feet_on(
    lines: &mut Lines<'_>,
    (side, e): (FaceId, EdgeId),
    caps: &[FaceId],
    (t, out): (Vec3, Vec3),
    foot: Point3,
) -> Option<bool> {
    let (body, tol) = (lines.body, lines.tol);
    let n = out.length();
    if n <= 0.0 {
        return None;
    }
    let out = out / n;
    let edge = body.edge(e)?;
    let q0 = edge.start().point();
    let uv = |p: Point3| (t.dot(p - q0), out.dot(p - q0));
    let s = out.dot(foot - q0);
    if s < -tol {
        return Some(false);
    }
    let ue = t.dot(edge.end().point() - q0);
    let lo = (ue.min(0.0) + tol, tol);
    let hi = (ue.max(0.0) - tol, s - tol);
    if lo.0 >= hi.0 || lo.1 >= hi.1 {
        return Some(true);
    }
    for l in body.face(side)?.loops() {
        for u in l.uses() {
            lines.pay(1)?;
            let other = u.edge();
            if other.id() == e || other.fins().any(|f| caps.contains(&f.face)) {
                continue;
            }
            lines.of(other.id())?;
            let (p, q) = (uv(other.start().point()), uv(other.end().point()));
            if crosses(p, q, lo, hi) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The far edge of `side` across from its edge `e` where the foot line through `foot` lies past it
/// (row `PF13149`), in its pieces: what [`feet_on`] meets in the strip out to the foot line is one line
/// parallel to `e` that spans all of the strip. `None` where it is anything else.
fn far_edge(
    lines: &mut Lines<'_>,
    (side, e): (FaceId, EdgeId),
    caps: &[FaceId],
    (t, out): (Vec3, Vec3),
    foot: Point3,
) -> Option<Vec<EdgeId>> {
    let (body, tol) = (lines.body, lines.tol);
    let out = Vec3::from(out.normalized()?);
    let edge = body.edge(e)?;
    let q0 = edge.start().point();
    let uv = |p: Point3| (t.dot(p - q0), out.dot(p - q0));
    let ue = uv(edge.end().point()).0;
    let lo = (ue.min(0.0) + tol, tol);
    let hi = (ue.max(0.0) - tol, uv(foot).1 - tol);
    let (mut met, mut over, mut deep): (Vec<EdgeId>, f64, Option<f64>) = (Vec::new(), 0.0, None);
    for l in body.face(side)?.loops() {
        for u in l.uses() {
            lines.pay(1)?;
            let other = u.edge();
            if other.id() == e || other.fins().any(|f| caps.contains(&f.face)) {
                continue;
            }
            lines.of(other.id())?;
            let (p, q) = (uv(other.start().point()), uv(other.end().point()));
            if !crosses(p, q, lo, hi) {
                continue;
            }
            let at = *deep.get_or_insert(p.1);
            if (p.1 - at).abs() > tol || (q.1 - at).abs() > tol {
                return None;
            }
            over += p.0.max(q.0).min(hi.0) - p.0.min(q.0).max(lo.0);
            met.push(other.id());
        }
    }
    let gap = tol * f64::from(u32::try_from(met.len()).ok()?);
    (!met.is_empty() && over >= hi.0 - lo.0 - gap).then_some(met)
}

/// Whether the segment `p` to `q` meets the open box `lo` to `hi` (Liang-Barsky clipping).
fn crosses(p: (f64, f64), q: (f64, f64), lo: (f64, f64), hi: (f64, f64)) -> bool {
    let d = (q.0 - p.0, q.1 - p.1);
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (dk, room) in [
        (-d.0, p.0 - lo.0),
        (d.0, hi.0 - p.0),
        (-d.1, p.1 - lo.1),
        (d.1, hi.1 - p.1),
    ] {
        if dk.abs() < f64::MIN_POSITIVE {
            // parallel to this side: inside its half-plane or not at all
            if room <= 0.0 {
                return false;
            }
        } else {
            let at = room / dk;
            if dk < 0.0 {
                t0 = t0.max(at);
            } else {
                t1 = t1.min(at);
            }
        }
    }
    t0 < t1
}

/// The asks with `corner` asked in place of the flat's two edges, and each such ask's place
/// among `asks` (the flat's asked end edges, `found.ends`, go with it): the ask of `found.edges[0]` takes `corner` (as its own ask, in front of the
/// rest of its edges, where the corner's size is not the ask's: a chamfer's setbacks from
/// the corner), `found.edges[1]` goes from its ask, and an ask left with no edge goes.
pub(crate) fn asks_on(
    asks: &[BlendAsk],
    found: &FlatCorner,
    corner: EdgeId,
) -> (Vec<BlendAsk>, Vec<usize>) {
    let edges = found.edges;
    let mut out = Vec::with_capacity(asks.len() + 1);
    let mut places = Vec::with_capacity(asks.len() + 1);
    for (k, a) in asks.iter().enumerate() {
        let same = a.size == found.size && a.section == found.section;
        if !same && a.edges.contains(&edges[0]) {
            out.push(BlendAsk {
                edges: vec![corner],
                size: found.size.clone(),
                section: found.section,
            });
            places.push(k);
        }
        let picks: Vec<EdgeId> = a
            .edges
            .iter()
            .filter_map(|&e| {
                if e == edges[0] {
                    same.then_some(corner)
                } else if e == edges[1] || found.ends.contains(&e) {
                    None
                } else {
                    Some(e)
                }
            })
            .collect();
        if picks.is_empty() {
            continue;
        }
        out.push(BlendAsk {
            edges: picks,
            size: a.size.clone(),
            section: a.section,
        });
        places.push(k);
    }
    (out, places)
}

/// The edge of `body` between `sides`, the corner the flat's deletion closed.
pub(crate) fn corner_edge(body: &Brep, sides: [FaceId; 2]) -> Option<EdgeId> {
    let mut found = body.edges().filter(|e| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.len() == 2 && fs.contains(&sides[0]) && fs.contains(&sides[1])
    });
    let e = found.next()?;
    found.next().is_none().then_some(e.id())
}

/// The warnings of `found`: the flat gone with the corner's blend
/// ([`WarningKind::FeatureRemoved`]), and the smaller round's pick rounded at the larger
/// radius ([`NotHonoured::CornerAtLarger`], row `PF4027`).
pub(crate) fn warnings(found: &FlatCorner) -> Vec<Warning> {
    let mut out = vec![Warning {
        entity: Entity::Face(found.flat),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Rounded,
        },
    }];
    if let (Some((edge, asked)), Size::Radius(built)) = (found.smaller, &found.size) {
        out.push(Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger {
                    by: found.edges[0],
                    asked: Mm::new(asked),
                    built: Mm::new(built.mm()),
                },
            },
        });
    }
    out
}

/// [`InsertError::FlatCorner`] for the flat's deletion refused.
pub(crate) fn deleted(flat: FaceId, cause: scx_local::LocalError) -> InsertError {
    InsertError::FlatCorner { face: flat, cause }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flat::line_of;
    use scx_brep::Document;
    use scx_brep::UseGeom;
    use scx_brep::op::PlainCx;
    use scx_curve::{Curve2, Line2};
    use scx_make::Span;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Sense;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};

    /// Some 5e8 out the rounding of a depth is a good part of the zone: a foot 6.5e-6 past the end is in the
    /// window and could be loose by the zone, one 6e-6 past is in it and could not; at equality it could.
    #[test]
    fn a_foot_far_out_is_loose_by_the_zone_before_it_leaves_the_window() {
        let (tol, zone) = (5e-6, 1e-5);
        let rounding = depth_rounding(f64::from(1 << 29));
        assert!((rounding - 3.815e-6).abs() < 1e-9, "{rounding}");
        for (past, loose) in [(6.5e-6, true), (6e-6, false)] {
            assert!(past <= tol + rounding);
            assert_eq!(loose_by_the_zone(-past, rounding, zone), loose, "{past}");
        }
        let equal = rounding + 6.5e-6;
        assert!(loose_by_the_zone(-6.5e-6, rounding, equal));
        assert!(!loose_by_the_zone(-6.5e-6, rounding, equal.next_up()));
        assert!(loose_by_the_zone(-6.5e-6, rounding, equal.next_down()));
    }

    /// A 30 x 12 x 5 plate on nets with `hole` right through it, turned by `turn` about z, the
    /// top's edge along y = 0 asked round 1: how many faces go to their planes.
    fn on_planes(hole: Vec<Segment>, turn: f64) -> usize {
        flattened(hole, turn, 5.0, None)
    }

    /// The quadratic with these poles over 0 to 1.
    fn quadratic(poles: [Point3; 3]) -> Curve {
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = poles.map(Point3::to_array).to_vec();
        let curve = scx_nurbs::NurbsCurve::<3>::new(knots, poles, None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(curve))
    }

    /// [`on_planes`] with the edge along y = 0 at height `z` asked, written, where `hook` is given,
    /// as a quadratic whose middle pole stands `4 t` from its end `hook` along it and `t / 2` into
    /// the plate, `t` the approximation: a line within `t` whose tangent there turns by an eighth.
    fn flattened(hole: Vec<Segment>, turn: f64, z: f64, hook: Option<usize>) -> usize {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let corners = [[0.0, 0.0], [30.0, 0.0], [30.0, 12.0], [0.0, 12.0]];
        let region = Region::new(outline(&corners), vec![hole], doc.resolution()).unwrap();
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let plate = scx_make::extrude(&region, &frame, span, &mut cx)
            .unwrap()
            .body;
        let mut body = scx_bodyq::nurbs_twin(&plate, &[]).unwrap().body;
        let picked: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = frame.to_local(v.point());
                    p.y.abs() < 1e-9 && (p.z - z).abs() < 1e-9
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(picked.len(), 1);
        if let Some(hook) = hook {
            let edge = body.edge(picked[0]).unwrap();
            let ends = [edge.start(), edge.end()].map(scx_brep::Vertex::point);
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let t = doc.resolution().approx().mm();
            let along = (ends[1 - hook] - ends[hook]) / 30.0;
            let into = Vec3::new(-s, c, 0.0);
            let middle = ends[hook] + along * (4.0 * t) + into * (0.5 * t);
            let curve = quadratic([ends[0], middle, ends[1]]);
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            assert!(line_of(&curve, interval, t).is_some());
            let mut d = body.edit();
            d.edge_mut(picked[0]).unwrap().shape = EdgeShape::Curve { curve, interval };
            for f in faces {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let proofs = scx_brep::op::Proofs::Prove;
                d.write_pcurves_fitting(f, &doc, proofs, &mut budget, &stop)
                    .unwrap();
            }
            body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        }
        let asks = [BlendAsk {
            edges: picked,
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];
        nets(&body, &asks, &mut Budget::unlimited(), &mut cx)
            .unwrap()
            .planes
            .len()
    }

    fn outline(corners: &[[f64; 2]]) -> Vec<Segment> {
        let p = |i: usize| {
            let [x, y] = corners[i % corners.len()];
            Point2::new(x, y)
        };
        (0..corners.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect()
    }

    /// Row `PF8697`: only a hole the round's band reaches sends the nets to their planes, however
    /// the body is turned. The band is 1 wide. Turned by 45 degrees, the boxes in the world's axes
    /// of the holes that miss it come over it: the rectangle 2 past it, the circle 1.5 past it, and
    /// the two that miss it by less than a slanted side's or an arc's box shows.
    #[test]
    fn a_hole_counts_as_in_the_band_only_where_it_is() {
        let square = |y: f64| outline(&[[10.0, y], [20.0, y], [20.0, y + 1.0], [10.0, y + 1.0]]);
        let round = |y: f64| vec![Segment::circle(Point2::new(15.0, y), 2.0, Sense::Forward)];
        let slanted = |y: f64| outline(&[[10.0, y + 4.0], [15.0, y], [20.0, y + 4.0]]);
        for turn in [0.0, 0.3, core::f64::consts::FRAC_PI_4, 2.0] {
            for (what, hole, hit) in [
                ("a rectangle 2 past it", square(3.0), false),
                ("a rectangle across its edge", square(0.5), true),
                ("a circle 1.5 past it", round(4.5), false),
                ("a circle 0.01 past it", round(3.01), false),
                ("a circle 0.01 in it", round(2.99), true),
                ("a corner 0.01 past it", slanted(1.01), false),
                ("a corner 0.01 in it", slanted(0.99), true),
            ] {
                assert_eq!(on_planes(hole, turn) > 0, hit, "{what}, turned {turn}");
            }
        }
    }

    /// Row `PF8697`: the band runs along the picked edge's chord. A fitted edge's tangent at an end
    /// may turn off it by an eighth, and the band read along that misses a hole it holds or takes one
    /// beside it. The top's loop runs with the edge and the bottom's against it.
    #[test]
    fn a_band_runs_along_a_fitted_edge_s_chord() {
        let hole = |y: f64| outline(&[[15.0, y], [18.0, y], [18.0, y + 0.5], [15.0, y + 0.5]]);
        for z in [0.0, 5.0] {
            for hook in [None, Some(0), Some(1)] {
                for turn in [0.0, 0.3] {
                    for (y, hit) in [(0.25, true), (1.5, false)] {
                        let got = flattened(hole(y), turn, z, hook) > 0;
                        assert_eq!(got, hit, "hole at {y}, z {z}, hook {hook:?}, turn {turn}");
                    }
                }
            }
        }
    }

    /// Row `PF8697`: a loop's edge that is a line only within the tolerance counts by where it runs,
    /// not by its chord: the chord here misses the band by more than the tolerance either way.
    #[test]
    fn a_fitted_edge_beside_the_band_counts_by_its_curve() {
        let t = Document::default().resolution().approx().mm();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        for (off, hit) in [(1.3, true), (1.7, false)] {
            let y = 1.0 + off * t;
            for flip in [false, true] {
                let mut poles = [[10.0, y], [15.0, y - 0.99 * t], [20.0, y]]
                    .map(|[x, y]| Point3::new(x, y, 0.0));
                if flip {
                    poles.reverse();
                }
                let curve = quadratic(poles);
                assert!(line_of(&curve, interval, t).is_some());
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let size = [30.0, 1.0];
                let got = curve_over(&curve, interval, &Frame::WORLD, size, t, &mut budget, &stop);
                assert_eq!(got.unwrap(), hit, "{off}, flipped {flip}");
            }
        }
    }

    /// Row `PF8754`, t2's 1295Y: a 10 x 10 face on a biquadratic net flat but for its middle control, 4
    /// times as high as the net gets. Its vertices lie on one plane exactly; the plane is taken where the
    /// net is within the tolerance of 5e-6 of it, not where it is only within that of the plane read.
    #[test]
    fn a_plane_through_the_vertices_is_taken_only_where_the_net_keeps_to_it() {
        let doc = Document::default();
        let at = Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::block(
            &at,
            [10.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        );
        let b = made.unwrap().body;
        let top = |b: &Brep| {
            let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z.abs() < 1e-9);
            b.faces().find(on).unwrap().id()
        };
        for (control, taken) in [(0.0, true), (1e-5, true), (2.8e-5, false), (-2.8e-5, false)] {
            let points = (0..9)
                .map(|k| {
                    let (i, j) = (f64::from(k / 3), f64::from(k % 3));
                    [5.0 * i, 5.0 * j, if k == 4 { control } else { 0.0 }]
                })
                .collect();
            let knots =
                || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let net = Net::new(3, 3, points).unwrap();
            let s = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            let f = top(&b);
            let mut d = b.edit();
            d.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(s));
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            d.write_pcurves_fitting(f, &doc, scx_num::cert::Proofs::Prove, budget, &stop)
                .unwrap();
            let net = d.finish(&doc).unwrap().0;
            let mut plain = PlainCx::new();
            let cx = plain.cx(&doc);
            let mut flats = crate::flat::Flats::default();
            let read = flats.plane(&net, f, 0, budget, &cx).unwrap();
            let read = read.expect("the net is within the tolerance of the plane read");
            let n = flats.outward(&net, f, budget, &cx).unwrap().unwrap();
            let corners = Corners::of(&net, f).facing(n);
            assert_eq!(corners.unwrap().0.z, 0.0, "{control}");
            let set = through_its_vertices(&net, f, corners, &read, budget, &cx).unwrap();
            assert_eq!(set.is_some(), taken, "{control}");
        }
    }

    /// Row `PF8754`, t2's 1296N: a face that runs on past the end of its net, by 15 of 2^-26 of the net's
    /// width, lies on the end span continued. The plane of the vertices is taken where the net keeps to it
    /// there too, along either parameter: not where that span rises 7e-6 off it and is back on it at the
    /// face's edge, though the net itself keeps within 3.3e-6, nor where it turns back on itself in the plane.
    #[test]
    fn a_plane_through_the_vertices_is_taken_only_where_the_net_continued_keeps_to_it() {
        let d = scx_num::fmath::powi(2.0, -26);
        // 8 mm a side; the last span, 2^-26 long, runs from 8 (1 - d)
        let a = 8.0 * (1.0 - d);
        let straight = [0.0, a / 2.0, a, a + 4.0 * d, 8.0];
        // as far as 8 (1 + d) and back again
        let folded = [0.0, a / 2.0, a, a + 4.0 * d, a + 7.0 * d];
        let flat = [0.0; 5];
        let risen = [0.0, 0.0, 0.0, 1.75e-6, 3.281_25e-6];
        let past = 1.0 + 15.0 * d;
        for (what, long, rise, (end, size), taken) in [
            ("ends with the net", straight, risen, (1.0, 8.0), true),
            ("flat past it", straight, flat, (past, 8.0 * past), true),
            ("rises past it", straight, risen, (past, 8.0 * past), false),
            (
                "turns back past it",
                folded,
                flat,
                (past, a - 128.0 * d),
                false,
            ),
        ] {
            for swapped in [false, true] {
                let set = put_through_its_vertices((long, rise), (end, size), swapped);
                assert_eq!(set.is_some(), taken, "{what}, swapped {swapped}");
            }
        }
    }

    /// [`through_its_vertices`] for the top of a block, `size` by 8 and at z = 0, on a biquadratic net whose
    /// rows along its longer side stand at `long`, the middle one raised by `rise`, and whose last span is
    /// 2^-26 long; the face runs to the parameter `end` of it. That side is `v` where `swapped`.
    fn put_through_its_vertices(
        (long, rise): ([f64; 5], [f64; 5]),
        (end, size): (f64, f64),
        swapped: bool,
    ) -> Option<Plane> {
        let doc = Document::default();
        let d = scx_num::fmath::powi(2.0, -26);
        let kv = |k: Vec<f64>| scx_nurbs::KnotVector::new(2, k).unwrap();
        let longer = kv(vec![0.0, 0.0, 0.0, 1.0 - d, 1.0 - d, 1.0, 1.0, 1.0]);
        let short = kv(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let across = [0.0, 4.0, 8.0];
        let up = |i: usize, j: usize| if j == 1 { rise[i] } else { 0.0 };
        let s = if swapped {
            let at = |k: usize| [across[k / 5], long[k % 5], up(k % 5, k / 5)];
            let net = Net::new(3, 5, (0..15).map(at).collect()).unwrap();
            NurbsSurface::new(short, longer, net, None)
        } else {
            let at = |k: usize| [long[k / 3], across[k % 3], up(k / 3, k % 3)];
            let net = Net::new(5, 3, (0..15).map(at).collect()).unwrap();
            NurbsSurface::new(longer, short, net, None)
        };
        let (sizes, ends) = if swapped {
            ([8.0, size, 8.0], [1.0, end])
        } else {
            ([size, 8.0, 8.0], [end, 1.0])
        };
        let at = Frame::new(Point3::new(0.0, 0.0, -8.0), Vec3::Z, Vec3::X).unwrap();
        let made = scx_make::block(
            &at,
            sizes.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        );
        let b = made.unwrap().body;
        let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 0.0);
        let f = b.faces().find(on).unwrap().id();
        let Surface::Plane(top) = *b.face(f).unwrap().surface() else {
            panic!("a block's top is a plane");
        };
        // `finish` takes a use past the end only within its own accuracy, and the span that rises is steep
        let bound = std::sync::Arc::new(scx_num::cert::Recorded {
            acc: Accuracy::new(Length::from_mm(1e-4)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        });
        let mut draft = b.edit();
        let r = draft.face_mut(f).unwrap();
        for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                panic!("a block's use has a pcurve");
            };
            // each corner at its own corner of the parameters
            let corner = |t: f64| {
                let q = top.point(curve.point(t));
                let on = |x: f64, end: f64| if x < 4.0 { 0.0 } else { end };
                Point2::new(on(q.x, ends[0]), on(q.y, ends[1]))
            };
            let (from, to) = (corner(interval.min()), corner(interval.max()));
            let speed = (to - from) / (interval.max() - interval.min());
            let line = Line2::new(from - speed * interval.min(), speed).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: *interval,
            };
            u.bound = Some(std::sync::Arc::clone(&bound));
        }
        r.surface = Surface::Nurbs(std::sync::Arc::new(s.unwrap()));
        let net = draft.finish(&doc).unwrap().0;
        let budget = &mut Budget::unlimited();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let mut flats = crate::flat::Flats::default();
        let read = flats.plane(&net, f, 0, budget, &cx).unwrap();
        let read = read.expect("the net is within the tolerance of a plane");
        let n = flats.outward(&net, f, budget, &cx).unwrap().unwrap();
        let corners = Corners::of(&net, f).facing(n);
        assert!(corners.is_some());
        through_its_vertices(&net, f, corners, &read, budget, &cx).unwrap()
    }

    /// The corner beside a narrow face, with `n` more uprights round the far side of the part asked too,
    /// is found on what its reading is granted, a longer list at the price of its length; one unit less
    /// and a stop end the read as themselves.
    #[test]
    fn a_corner_beside_a_narrow_face_is_read_at_the_price_of_the_picks() {
        // equal rounds that rest on the far edge, and unlike ones that roll past it as the larger (row PF14577)
        use crate::EdgeOverflow::{KeepEdges, RollPast};
        for (over, sizes) in [(KeepEdges, [6.0, 6.0]), (RollPast, [3.5, 8.0])] {
            let doc = Document::default();
            let used = [40_u32, 160].map(|n| {
                // a quarter of a circle of 20 in chords at the far corner
                let round = (0..=n).map(|i| {
                    let t = std::f64::consts::FRAC_PI_2 * f64::from(i) / f64::from(n);
                    let (s, c) = scx_num::fmath::sin_cos(t);
                    [5.0 + 20.0 * c, 5.0 + 20.0 * s]
                });
                let mut corners = vec![[3.6, 0.0], [25.0, 0.0]];
                corners.extend(round);
                corners.extend([[0.0, 25.0], [0.0, 3.5], [1.1, 0.9], [2.3, 0.3]]);
                let region = Region::new(outline(&corners), Vec::new(), doc.resolution()).unwrap();
                let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
                let mut plain = PlainCx::new();
                let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
                    .unwrap()
                    .body;
                let at = |x: f64, y: f64| {
                    let near = |p: Point3| (p.x - x).abs() + (p.y - y).abs() < 1e-9;
                    body.edges()
                        .find(|e| near(e.start().point()) && near(e.end().point()))
                        .unwrap()
                        .id()
                };
                let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
                    edges,
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                };
                let far = corners[3..=n as usize].iter().map(|p| at(p[0], p[1]));
                let pair = [at(1.1, 0.9), at(0.0, 3.5)];
                let [on_narrow, on_wall] = sizes;
                let asks = [
                    ask(far.collect(), 0.01),
                    ask(vec![pair[0]], on_narrow),
                    ask(vec![pair[1]], on_wall),
                ];
                let read = |grant: Option<u64>, stop: &Stop| {
                    let mut budget = grant.map_or_else(Budget::unlimited, Budget::new);
                    let opts = BlendOptions {
                        edge_overflow: over,
                        ..BlendOptions::default()
                    };
                    let found =
                        over_far_edge(&body, &asks, &opts, doc.resolution(), &mut budget, stop);
                    (found, budget.used())
                };
                let (found, used) = read(None, &Stop::new());
                let found = found.unwrap().unwrap();
                // the pick beside the narrow face answers for the corner
                let first = if over == RollPast {
                    [pair[1], pair[0]]
                } else {
                    pair
                };
                assert_eq!(found.edges, first);
                assert!(read(Some(used), &Stop::new()).0.unwrap().is_some());
                let (short, spent) = read(Some(used - 1), &Stop::new());
                assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
                assert_eq!(spent, used);
                let stop = Stop::new();
                stop.set();
                let (ended, spent) = read(None, &stop);
                assert_eq!(ended.unwrap_err().kind(), ErrorKind::Cancelled);
                assert_eq!(spent, 1);
                used
            });
            assert!(used[1] > used[0] && used[1] <= 5 * used[0], "{used:?}");
        }
    }

    /// #3864's part, an edge of it a spline of `n` poles along its line, and the corner's two picks.
    fn with_long_edge(doc: Document, place: Option<[f64; 3]>, n: u32) -> (Brep, [EdgeId; 2]) {
        let corners = [
            [3.6, 0.0],
            [25.0, 0.0],
            [25.0, 25.0],
            [0.0, 25.0],
            [0.0, 3.5],
            [1.1, 0.9],
            [2.3, 0.3],
        ];
        let region = Region::new(outline(&corners), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let at = |p: [f64; 3]| {
            let far = |e: &scx_brep::Edge<'_>| {
                let mid = e.start().point().midpoint(e.end().point());
                (mid - Point3::new(p[0], p[1], p[2])).length()
            };
            let near = body.edges().min_by(|a, b| far(a).total_cmp(&far(b)));
            near.unwrap().id()
        };
        let picks = [at([1.1, 0.9, 10.0]), at([0.0, 3.5, 10.0])];
        let Some(place) = place else {
            return (body, picks);
        };
        let long = at(place);
        let (a, b) = {
            let e = body.edge(long).unwrap();
            (e.start().point(), e.end().point())
        };
        let on = |i: u32| f64::from(i) / f64::from(n - 1);
        let mut knots = vec![0.0];
        knots.extend((0..n).map(on));
        knots.push(1.0);
        let poles = (0..n).map(|i| {
            let p = a + (b - a) * on(i);
            [p.x, p.y, p.z]
        });
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let curve = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
        let mut draft = body.edit();
        draft.edge_mut(long).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(std::sync::Arc::new(curve)),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, picks)
    }

    /// A pick, the narrow face's far edge, an edge of that face or the wall that no round comes to, and one of
    /// a face the corner has nothing to do with, each a long spline: every pole is paid for once, before it is
    /// read, a grant short of them is told as spent wherever it ends, and a stop as a stop.
    #[test]
    fn a_long_spline_is_paid_for_once_by_its_poles() {
        let doc = Document::default();
        let read = |(body, picks): &(Brep, [EdgeId; 2]), limit: u64, stop: &Stop| {
            let asks = [BlendAsk {
                edges: picks.to_vec(),
                size: Size::Radius(Length::from_mm(6.0)),
                section: Section::Circle,
            }];
            let mut budget = Budget::new(limit);
            let opts = BlendOptions::default();
            let found = over_far_edge(body, &asks, &opts, doc.resolution(), &mut budget, stop);
            (found, budget.used())
        };
        let go = Stop::new();
        let (found, plain) = read(&with_long_edge(doc, None, 2), u64::MAX, &go);
        assert!(found.unwrap().is_some());
        let places = [
            [1.1, 0.9, 10.0],
            [0.0, 3.5, 10.0],
            [2.3, 0.3, 10.0],
            [0.0, 25.0, 10.0],
            [25.0, 12.5, 20.0],
        ];
        for place in places {
            for n in [8_u32, 256, 32768] {
                let what = format!("{place:?}, {n} poles");
                let part = with_long_edge(doc, Some(place), n);
                let (found, used) = read(&part, u64::MAX, &go);
                assert!(found.unwrap().is_some(), "{what}");
                // 16 poles to a unit
                let poles = u64::from(n) / 16;
                assert!(
                    (plain + poles..=plain + poles + 1).contains(&used),
                    "{what}: {used}, not {plain} and {poles}"
                );
                for limit in [1, used / 2, used - 1] {
                    let (short, spent) = read(&part, limit, &go);
                    let short = short.unwrap_err().kind();
                    assert_eq!(short, ErrorKind::Exhausted, "{what}: {limit}");
                    assert_eq!(spent, limit + 1, "{what}");
                }
                assert!(read(&part, used, &go).0.unwrap().is_some(), "{what}");
            }
        }
        // a stop in the middle of a spline ends its read at the next pole
        let (body, [pick, _]) = with_long_edge(doc, Some(places[0]), 256);
        let mut left = 100;
        let ended = line_paid(&body, pick, 5e-6, || {
            left -= 1;
            if left == 0 {
                go.set();
            }
            go.check()
        });
        assert!(ended.is_err());
        assert_eq!(left, 0);
        let (ended, spent) = read(&(body, [pick; 2]), u64::MAX, &go);
        assert_eq!(ended.unwrap_err().kind(), ErrorKind::Cancelled);
        assert_eq!(spent, 1);
    }

    /// Bands that take the flat exactly fit on it, though the roundings of either side say they do not; a
    /// ten-millionth more does not.
    #[test]
    fn bands_that_take_the_flat_exactly_fit() {
        let (flat, side) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.8, 0.0, 0.6));
        let rounding = depth_rounding(25.0);
        for w in [2e-5, 0.1, 3.125, 25.0] {
            // half the turn's tangent is a half
            let bands =
                |r: f64| [r, 2.0 * w - r].map(|r| Band::rolled(r, (side, flat), w, rounding));
            let [a, b] = bands(w);
            assert!((a.wide + b.wide - w).abs() <= 1e-15 * w);
            for ulps in [-4.0, 0.0, 4.0] {
                assert!(
                    Fit::of(w - ulps * f64::EPSILON * w, [a, b], rounding, 5e-6) == Fit::Two,
                    "{w}"
                );
            }
            let more = w - 1e-7 * w.max(1.0);
            assert_eq!(Fit::of(more, [a, b], rounding, 5e-6), Fit::One, "{w}");
        }
    }

    /// Where the coordinates are known to less than the tolerance only an overlap that is under it counts as
    /// contact: one past it is told only where rounding is not the whole of it.
    #[test]
    fn an_overlap_past_the_tolerance_is_never_taken_for_contact() {
        let bands = [Band {
            wide: 1.0,
            off: 2e-5,
        }; 2];
        for (over, fit) in [
            (-1e-3, Fit::Two),
            (0.0, Fit::Two),
            (4e-6, Fit::Two),
            (6e-6, Fit::Untold),
            (5e-5, Fit::Untold),
            (7e-5, Fit::One),
        ] {
            assert_eq!(Fit::of(2.0 - over, bands, 2e-5, 5e-6), fit, "{over:e}");
        }
    }

    /// A coordinate along the lines puts nothing into a section square to them, and its share into one that
    /// leans; how far out the section stands counts by the stored coordinates' own rounding alone.
    #[test]
    fn what_runs_along_the_lines_does_not_round_the_section() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let dirs = [Vec3::new(0.6, -0.8, 0.0), Vec3::new(-0.8, -0.6, 0.0)];
        let of = |dirs, x: f64, z: f64| {
            let at = |dx: f64| Read::stored((Point3::new(x + dx, 1.0, z), up, 20.0));
            rounding_in(dirs, &[at(0.0), at(3.0)], [5.0, 2.0])
        };
        let near = of(dirs, 0.0, 0.0);
        assert!(near > depth_rounding(5.0) && near < 1.1 * depth_rounding(5.0));
        assert!((of(dirs, 0.0, 1e8) - near).abs() <= f64::EPSILON * near);
        // four units of 1e9 are 4.4e-7
        for (x, most) in [(5e3, 3e-12), (1e9, 3.6e-7), (-1e9, 3.6e-7)] {
            assert!(of(dirs, x, 0.0) < most, "{x:e}: {:e}", of(dirs, x, 0.0));
        }
        let leaning = [Vec3::new(0.8, 0.0, 0.6), Vec3::new(0.0, 1.0, 0.0)];
        assert!(of(leaning, 0.0, 1e8) > 0.59 * 4.4e-8);
        // and so does the lines' length
        let tall = |dirs| {
            let line = (Point3::new(3.0, 1.0, 0.0), up, 1e4);
            rounding_in(dirs, &[Read::stored(line)], [5.0, 2.0])
        };
        assert!(tall(dirs) < 1.1 * depth_rounding(5.0));
        assert!(tall(leaning) > 0.59 * depth_rounding(1e4));
        // a line that runs as the section's direction does has its place wherever it is read; one that
        // leans by 1e-9 has it to that much of the way past its ends
        let q = Point3::new(1.0, 2.0, 7.0);
        for (z, long, d, loose) in [
            (0.0, 5e-5, up, 0.0),
            (0.0, 20.0, Vec3::new(1e-9, 0.0, 1.0), 0.0),
            (0.0, 2.0, Vec3::new(1e-9, 0.0, 1.0), 5e-9),
            (20.0, 3.0, Vec3::new(1e-9, 0.0, -1.0), 1e-8),
            (6.0, 0.5, Vec3::new(1e-9, 0.0, -1.0), 1e-9),
        ] {
            let read = beside(q, (Point3::new(3.0, 1.0, z), d, long), up).unwrap();
            assert!((read.loose - loose).abs() < 1e-15, "{z} {long}: {read:?}");
        }
        // read from either end, a line has its point where the plane is
        let q = Point3::new(1.0, 2.0, 7.0);
        for (z, d) in [(0.0, up), (20.0, -up)] {
            let p = beside(q, (Point3::new(3.0, 1.0, z), d, 20.0), up).unwrap();
            assert_eq!(p.at, Point3::new(3.0, 1.0, 7.0));
        }
    }

    /// `points` extruded from 0 to `high`, less `holes`.
    fn upright(points: &[[f64; 2]], holes: Vec<Vec<Segment>>, high: f64) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline(points), holes, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(high));
        let mut plain = PlainCx::new();
        scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// The edge of `b` with its middle at `at`.
    fn with_middle(b: &Brep, at: [f64; 3]) -> EdgeId {
        let at = Point3::new(at[0], at[1], at[2]);
        let on = |e: &scx_brep::Edge<'_>| {
            let middle = e.start().point().midpoint(e.end().point());
            (middle - at).length() < 1e-9
        };
        b.edges().find(on).unwrap().id()
    }

    fn rounds(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
        [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }]
    }

    /// A plate 6 deep and 2 high with a row of `n` square holes of 2, 2 apart, its top a net: the top, and the
    /// top edge of each hole on one side asked at 0.1. The edges are parallel on one face and face the same
    /// way, so every pair of them is read and none overlap.
    fn perforated(n: u32) -> (Brep, FaceId, [BlendAsk; 1]) {
        let x = |i: u32| f64::from(4 * i);
        let hole = |i: u32| {
            let (p, q) = (2.0 + x(i), 4.0 + x(i));
            outline(&[[p, 2.0], [q, 2.0], [q, 4.0], [p, 4.0]])
        };
        let long = x(n) + 2.0;
        let around = [[0.0, 0.0], [long, 0.0], [long, 6.0], [0.0, 6.0]];
        let b = upright(&around, (0..n).map(hole).collect(), 2.0);
        let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 2.0);
        let top = b.faces().find(on).unwrap().id();
        let b = scx_bodyq::nurbs_twin_of(&b, &[top]).unwrap().body;
        let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z == 2.0);
        let top = b.faces().find(on).unwrap().id();
        assert!(is_net(&b, top));
        let picks = (0..n).map(|i| with_middle(&b, [3.0 + x(i), 2.0, 2.0]));
        let asks = rounds(picks.collect(), 0.1);
        (b, top, asks)
    }

    /// The asked edges on one face of many corners: each pair is one unit, each face's corners are read once
    /// for all of them, and the grant that takes is enough, one less is not, and a stop at any pair is heard.
    #[test]
    fn the_pairs_of_bands_on_one_face_read_its_corners_once() {
        let doc = Document::default();
        let rest = [32_u32, 128].map(|n| {
            let (b, top, asks) = perforated(n);
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let tol = doc.resolution().approx().mm();
            let free = &mut Budget::unlimited();
            let picks = Asked::beside_nets(&b, &asks, tol, free, cx.stop).unwrap();
            assert_eq!(picks.len(), n as usize);
            let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
            for (i, p) in picks.iter().enumerate() {
                for f in p.faces {
                    on.entry(f).or_default().push(i);
                }
            }
            let run = |limit: u64, stop_at: Option<usize>| {
                let (stop, mut budget) = (Stop::new(), Budget::new(limit));
                let mut plain = PlainCx::new();
                let mut cx = plain.cx(&doc);
                cx.stop = &stop;
                let seen = pairs(&on).enumerate().map(|(k, pair)| {
                    if stop_at == Some(k) {
                        stop.set();
                    }
                    pair
                });
                let faces = &mut Faces::default();
                let got = any_overlap(&b, &picks, seen, faces, &mut budget, &cx);
                (got, budget.used())
            };
            // the proof that the top is a plane is made once
            let mut proof = Budget::unlimited();
            let proved = Faces::default().flats.outward(&b, top, &mut proof, &cx);
            assert!(proved.unwrap().is_some());
            let n = u64::from(n);
            let pairs = n * (n - 1) / 2;
            // the top's corners and four for each hole's wall
            let want = pairs + (4 * n + 4) + 4 * n + proof.used();
            assert_eq!(run(u64::MAX, None), (Ok(false), want), "{n}");
            assert_eq!(run(want, None), (Ok(false), want), "{n}");
            let (short, _) = run(want - 1, None);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            for at in [0, pairs / 2, pairs - 1] {
                let (got, used) = run(u64::MAX, Some(at as usize));
                assert_eq!(got, Err(InsertError::Stopped), "{n}: {at}");
                assert!(used <= want - (pairs - at), "{n}: {at}: {used}");
            }

            // the whole reading: the widths and the holes in the bands after the pairs
            let read = |limit: u64, cx: &mut Cx<'_>| {
                let mut budget = Budget::new(limit);
                let got = nets(&b, &asks, &mut budget, cx).map(|on| on.planes.len());
                (got, budget.used())
            };
            let (got, all) = read(u64::MAX, &mut cx);
            assert_eq!(got, Ok(0));
            assert_eq!(read(all, &mut cx), (Ok(0), all));
            let (short, _) = read(all - 1, &mut cx);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            cx.stop = &stop;
            assert_eq!(read(u64::MAX, &mut cx), (Err(InsertError::Stopped), 0));
            all - pairs
        });
        // all but the pairs grows with the picks: four times as many
        assert!(rest[1] <= 4 * rest[0], "{rest:?}");
    }

    /// A face whose corners have no plane is read once too.
    #[test]
    fn corners_with_no_plane_are_paid_for_once() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let size = [3.0, 7.0].map(Length::from_mm);
        let b = scx_make::cylinder(&Frame::WORLD, size[0], size[1], cx);
        let b = b.unwrap().body;
        let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let wall = b.faces().find(wall).unwrap().id();
        let (mut faces, mut budget) = (Faces::default(), Budget::unlimited());
        for _ in 0..3 {
            let read = faces.corners(&b, wall, &mut budget, cx.stop).unwrap();
            assert!(read.plane.is_none());
            assert_eq!(budget.used(), 4);
        }
    }

    /// What [`nets`] took is part of the blend it is read for: in its report, and out of its budget. The
    /// least grant is that and what the blend takes past it; one less is exhausted.
    #[test]
    fn a_blend_pays_for_its_reading_of_the_nets() {
        use crate::insert::{blend_asked, blend_on_nets};
        use crate::plan::Earlier;
        let doc = Document::default();
        let opts = BlendOptions::default();
        let on = |limit: u64, f: &dyn Fn(&mut Cx<'_>) -> Result<u64, InsertError>| {
            let mut plain = PlainCx::with_budget(limit);
            let got = f(&mut plain.cx(&doc));
            got.map_err(|e| e.kind())
        };
        let read = |b: &Brep, asks: &[BlendAsk]| {
            let mut plain = PlainCx::new();
            let mut budget = Budget::unlimited();
            let got = nets(b, asks, &mut budget, &mut plain.cx(&doc)).unwrap();
            assert!(got.else_refused.is_none());
            (got.planes, budget.used())
        };
        let whole = |b: &Brep, asks: &[BlendAsk], cx: &mut Cx<'_>| {
            blend_asked(b, asks, &opts, Earlier::default(), cx).map(|m| m.done.report.work)
        };

        // nothing to put on planes
        let (b, _, asks) = perforated(4);
        let (planes, spent) = read(&b, &asks);
        assert!(planes.is_empty() && spent > 0);
        let past = |cx: &mut Cx<'_>| {
            let (none, earlier) = (OnNets::default(), Earlier::default());
            blend_on_nets(&b, &asks, &opts, none, earlier, cx).map(|m| m.done.report.work)
        };
        let work = on(u64::MAX, &past).unwrap();
        let blended = |cx: &mut Cx<'_>| whole(&b, &asks, cx);
        assert_eq!(on(u64::MAX, &blended), Ok(spent + work));
        // the least grant of what comes after the reading
        let (mut short, mut enough) = (0, 1_u64 << 40);
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            if on(mid, &past).is_ok() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        assert!(enough > spent, "{enough} {spent}");
        assert_eq!(on(spent + enough, &blended), Ok(spent + work));
        let one_short = on(spent + enough - 1, &blended);
        assert_eq!(one_short, Err(ErrorKind::Exhausted));
        // the reading itself one short: told so, its work in no report
        let mut plain = PlainCx::with_budget(spent - 1);
        let mut cx = plain.cx(&doc);
        let e = whole(&b, &asks, &mut cx).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted);
        assert!(cx.scratch.unreported() >= spent, "{e:?}");

        // two rounds that overlap on a narrow flat between nets: put on planes, and blended there
        let part = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 19.0],
            [19.0, 20.0],
            [0.0, 20.0],
        ];
        let b = scx_bodyq::nurbs_twin(&upright(&part, Vec::new(), 10.0), &[]);
        let b = b.unwrap().body;
        let picks = [[20.0, 19.0, 5.0], [19.0, 20.0, 5.0]].map(|at| with_middle(&b, at));
        let asks = rounds(picks.to_vec(), 3.0);
        let (planes, spent) = read(&b, &asks);
        assert!(!planes.is_empty());
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut put = Budget::unlimited();
        let tol = doc.resolution().approx().mm();
        let flat = cx.metered(&mut put, |cx| crate::flat::flatten(&b, &planes, tol, cx));
        let flat = flat.unwrap().0;
        let there = on(u64::MAX, &|cx| whole(&flat, &asks, cx)).unwrap();
        let all = on(u64::MAX, &|cx| whole(&b, &asks, cx)).unwrap();
        assert_eq!(all, spent + put.used() + there);
    }

    /// The routes a request of several picks is tried by, in order, and the last, which builds what the
    /// others leave.
    const ROUTES: [&str; 4] = ["corner", "kept", "feet", "ordinary"];

    /// `route` alone, on a context of its own: the work its report says, `None` where it finds nothing, and
    /// what it noted in the scratch.
    fn route_alone(route: &str, b: &Brep, asks: &[BlendAsk]) -> (Option<u64>, u64) {
        use crate::earlier_cut::CutEdges;
        use crate::insert::{far_edge_corner, feet_apart, feet_in_turns, picked_whole};
        use crate::plan::Earlier;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (opts, cut) = (keeping_several(), CutEdges::none());
        let past = BlendOptions {
            edge_overflow: crate::EdgeOverflow::FeetDecided,
            ..opts.clone()
        };
        let mut budget = Budget::unlimited();
        let made = cx.metered(&mut budget, |cx| match route {
            "corner" => far_edge_corner(b, asks, &opts, cx),
            "kept" => crate::kept_first::first(b, asks, &opts, cut, cx, |budget, cx| {
                feet_apart(b, asks, &opts, budget, cx)
            }),
            "feet" => feet_in_turns(b, asks, &opts, cut, cx),
            _ => picked_whole(b, asks, &past, Earlier::default(), cx).map(Some),
        });
        (made.unwrap().map(|m| m.done.report.work), budget.used())
    }

    /// The option a request of several picks that keeps edges is built with.
    fn keeping_several() -> BlendOptions {
        BlendOptions {
            edge_overflow: crate::EdgeOverflow::KeepGrooveRim,
            ..BlendOptions::default()
        }
    }

    /// The blend of `asks` is built by the route `by`; its report is that route's own and, beside it, what was
    /// spent before it: the reading for a low top and each route that found nothing. Nothing of it is noted
    /// in the scratch twice. Gives what the corner's reading took where it found nothing.
    fn reports_all_before(what: &str, b: &Brep, asks: &[BlendAsk], by: &str) -> u64 {
        let doc = Document::default();
        let opts = keeping_several();
        let mut plain = PlainCx::new();
        let mut low = Budget::unlimited();
        let none = crate::low_corner::plan(b, asks, &opts, &mut low, plain.cx(&doc).stop);
        assert!(none.unwrap().is_none(), "{what}");
        let (mut before, mut corner) = (low.used(), 0);
        for route in ROUTES {
            let (own, noted) = route_alone(route, b, asks);
            let Some(own) = own else {
                assert_ne!(route, by, "{what}: found nothing");
                before += noted;
                if route == "corner" {
                    corner = noted;
                }
                continue;
            };
            assert_eq!(route, by, "{what}");
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let cut = crate::earlier_cut::CutEdges::none();
            let made = crate::insert::blend_picked_once(b, asks, &opts, cut, &mut cx).unwrap();
            assert_eq!(made.done.report.work - own, before, "{what}: {own} its own");
            assert_eq!(
                cx.scratch.charged(),
                before + noted,
                "{what}: {noted} noted"
            );
            return corner;
        }
        panic!("{what}: no route builds");
    }

    /// `b` with the face all of whose edges lie on y = 0 as a net.
    fn front_a_net(b: &Brep) -> Brep {
        let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().y == 0.0);
        let front = b.faces().find(on).unwrap().id();
        scx_bodyq::nurbs_twin_of(b, &[front]).unwrap().body
    }

    /// The corner's reading that finds nothing is in the report of the route that builds after it, whichever
    /// that is, and is not added to a corner that builds itself.
    #[test]
    fn what_is_read_before_the_route_that_builds_is_in_the_report() {
        let at = |b: &Brep, p: [f64; 2]| with_middle(b, [p[0], p[1], 10.0]);
        let ask = |b: &Brep, picks: &[[f64; 2]], r: f64| {
            let [ask] = rounds(picks.iter().map(|&p| at(b, p)).collect(), r);
            ask
        };

        // a trough with arms 3 wide, each arm's outer edge at its end rounded by more: those keep the far
        // edge, and are built first. Picks on the front, a net, make the corner's reading longer
        let trough = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [37.0, 40.0],
            [37.0, 5.0],
            [3.0, 5.0],
            [3.0, 40.0],
            [0.0, 40.0],
        ];
        let b = front_a_net(&upright(&trough, Vec::new(), 20.0));
        let ends = [[0.0, 40.0], [40.0, 40.0]];
        let below: [&[[f64; 2]]; 3] = [&[], &[[0.0, 0.0]], &[[0.0, 0.0], [40.0, 0.0]]];
        for (large, by) in [(4.6, "kept"), (0.1, "ordinary")] {
            let read = below.map(|low| {
                let mut asks = vec![ask(&b, &ends, large)];
                if !low.is_empty() {
                    asks.push(ask(&b, low, 0.1));
                }
                let what = format!("trough, {large} above, {} below", low.len());
                reports_all_before(&what, &b, &asks, by)
            });
            assert!(read[0] < read[1] && read[1] < read[2], "{large}: {read:?}");
        }

        // a ledge 3 wide before a wall: the round of 5 on its edge keeps the wall's foot, and is built in a
        // turn of its own after the kept rounds found nothing either
        let ledge = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 30.0],
            [3.0, 30.0],
            [3.0, 10.0],
            [0.0, 10.0],
        ];
        let b = front_a_net(&upright(&ledge, Vec::new(), 20.0));
        let asks = [ask(&b, &[[0.0, 10.0]], 5.0), ask(&b, &[[40.0, 0.0]], 1.0)];
        assert!(reports_all_before("ledge", &b, &asks, "feet") > 0);

        // a narrow flat beside a face narrower than the round: the corner builds, on planes and on nets
        let narrow = [
            [3.6, 0.0],
            [25.0, 0.0],
            [25.0, 25.0],
            [0.0, 25.0],
            [0.0, 3.5],
            [1.1, 0.9],
            [2.3, 0.3],
        ];
        let planes = upright(&narrow, Vec::new(), 20.0);
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (what, b) in [("corner on planes", planes), ("corner on nets", nets)] {
            let asks = [ask(&b, &[[0.0, 3.5], [1.1, 0.9]], 8.0)];
            reports_all_before(what, &b, &asks, "corner");
        }
    }
}
