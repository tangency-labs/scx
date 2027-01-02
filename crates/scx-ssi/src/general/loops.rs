// Written for solidcorex. Apache-2.0.
//! Loop-free pairs, critical points and seeds (research 73 §4.4, §4.6, row SM5).
//!
//! For each pair of pieces that [`Candidates`] could not prove apart, [`Survey::examine`]
//! gives a [`Plan`]: a proof that the pair holds no closed loop of the intersection, or the
//! classified points that any loop in it must surround, and in either case the **seeds**,
//! the proved points where the intersection crosses the pieces' edges. Every curve of the
//! intersection in the pair then has a seed: an arc ends on an edge, and a loop crosses the
//! ray from a point it surrounds. Row SM7 marches from them.
//!
//! # The proofs
//!
//! With `N_A = S_u x S_v` over a piece of the first surface and `N_B` over one of the second,
//! each enclosed over its uv box ([`Patch`]: interval arithmetic on the piece's own formula):
//!
//! 1. **Sederberg-Meyers** ([`Loops::Monotone`]). With `P` the cross product of the normal
//!    boxes' middle directions, when `P . (N_A x N_B)` excludes 0 over the boxes, the tangent
//!    of every intersection curve (`N_A x N_B`) has a component along `P` of one sign, so
//!    `P . x` is strictly monotone along each curve: no closed loop, and no point where the
//!    normals are collinear (so no touch, node or tangent curve).
//! 2. **Graphs with no critical point** ([`Loops::NoCritical`]). Let `e` be the bisector of
//!    the two normal cones' axes and `π` a projection along `e`. When the 2 x 2 interval
//!    matrix `π [S_u S_v]` is regular over each piece (each a graph over the plane, `π . S`
//!    injective: the segment between two uv points maps by a matrix in that box), a closed
//!    loop in the pair projects to a Jordan curve whose inside both graphs cover. The height
//!    difference `h = k . (S_A - S_B)` along `k = e1 x e2` is 0 on it, so it has an interior
//!    extremum, where the tangent planes are parallel. Those points are the roots of
//!
//!    ```text
//!    e1 . (S_A(u, v) - S_B(s, t)) = 0,   e2 . (S_A - S_B) = 0,
//!    N_A . S_B,s = 0,                    N_A . S_B,t = 0,
//!    ```
//!
//!    solved over the two pieces by [`solve::roots`] (each root proved unique by Krawczyk). The
//!    normal cones (axis and a lower bound of the half-angle's cosine, by outward rounding,
//!    no `acos`) prove there are none when they are disjoint, without the solve.
//! 3. **Classified critical points** ([`Loops::Critical`]). Each root is classified by the
//!    gap `|S_A - S_B|` and the relative form `Q = II_A - C^T II_B C` (both along `N_A`, in
//!    the first surface's uv; `C` the map from it to the second's), whose definiteness is the
//!    Hessian's of `h`: [`CriticalKind`]. A loop surrounds a maximum of `h` above 0 or a
//!    minimum below it, so only those ([`CriticalKind::Extremum`] with `crossing`, and
//!    [`CriticalKind::Degenerate`]) are given a ray: the line of constant `v` from the point to
//!    the piece's edge, which every loop around the point crosses. Its roots are seeds.
//!    A contact with a definite form is a [`CriticalKind::Touch`] however wide a loop
//!    around it (04 11-30, SS4 thin lens): a loop that stays in the pair bounds a lens no
//!    deeper than the gap, the extreme of the offset along `e1 x e2` over it. A loop that
//!    leaves the pair is traced from the edges' seeds, and then answered instead of the
//!    touch it surrounds ([`Critical::lens`]): the pair's proof does not bound its depth.
//!
//! A pair none of these settle (a normal box spread past 90 degrees, a graph test that
//! fails) is split: the piece whose proof failed (the larger in 3D when both or neither
//! did) is halved across its longer side in 3D, and the halves [`Candidates`] proves apart
//! from the other piece are dropped. A pair whose pieces are both at the resolution is
//! [`SsiError::Unresolved`] there. A pair whose solve reaches the resolution (a critical
//! set that is not a point, such as a line along which the tangent planes are parallel:
//! no smaller pair isolates it) is refused where the solve stopped, unless halving it to the
//! resolution proves every part apart; the first part that is not ends it.
//!
//! # Valleys
//!
//! Along a curve where the surfaces touch (a cylinder lying on a plane, two curves of
//! intersection meeting tangentially) the critical system's roots are not isolated, and
//! near a contact of order above 2 (`h ~ w^4`) its equations stay within rounding of 0 over
//! a region much wider than the resolution: the solve sweeps either box by box to the
//! resolution, and is refused there after spending most of the budget. Before the solve,
//! [`Survey`] looks for such a contact (research 73, §22):
//!
//! 1. **A search**, unless an equation excludes 0 over the whole pair: Levenberg-Marquardt on
//!    the critical system from the middle of the pieces, bounded to them ([`descend`]: the
//!    Jacobian is singular along a valley, its variables' scales differ by orders of
//!    magnitude, and a contact along the pieces' common edge lies on their sides), until the
//!    point is a zero to rounding, stays put, the residual fails to halve on a few steps in
//!    a row, or a fixed number of steps. It proves nothing; a search that finds nothing
//!    leaves the solve to run.
//! 2. **A contact**: the gap at the point found, by interval arithmetic, is within the
//!    coincidence.
//! 3. **No isolating box**: over the box at the resolution around it (each side the floor over
//!    the partial's length), no equation excludes 0, so the solve cannot drop the box, and
//!    the relative form's determinant does not either, so Krawczyk cannot prove a unique root
//!    in it. A touch or a node, whose form is regular, is left to the solve.
//!
//! Such a point is a [`CriticalKind::Valley`]: `flat` when no entry of the form excludes 0
//! there (a contact of order above 2), refused as [`SingularKind::DegenerateForm`];
//! otherwise of order 2, refused as untraced (row SM7 marches a curve of contacts). The
//! pieces take their roles by their boxes ([`before`]), not by the operands', so the point is
//! the same bits under a swap. [`Survey::valleys`] runs the test on every candidate pair
//! first: a valley refuses the intersection, so its caller need not solve the pairs around
//! it.
//!
//! # Flat contacts
//!
//! A flat valley (no entry of the form excludes 0) may still be an isolated touch of order
//! above 2 (`h ~ w^4`, row PF1072). It is answered as a [`CriticalKind::Touch`] when three
//! things are proved ([`Survey::confined`]):
//!
//! 1. **A shallow box.** The box around the point whose sides reach at most `sqrt(tol size)`
//!    in space (a touch's reach, `size` the larger piece's) is clipped to the pair, and the
//!    height `k . (S_A - S_B)` over it is bounded by the mean value form from the point. At
//!    a contact of order 4 the partials along `k` are of order 3 in the distance, so the
//!    bound stays near the point's gap. It must be within the coincidence.
//! 2. **No critical point outside it.** The critical system is solved over the pair outside
//!    the box (eight slabs at most) within [`CONFINE`] boxes, and finds no root and no
//!    undecided box: away from the point the equations leave rounding behind.
//! 3. **No edge meets the other piece.** The pair's edges hold no seed.
//!
//! Both pieces are graphs across `k`. A loop of the pair then surrounds an extremum of the
//! height, a critical point, so one in the box, and bounds a lens no deeper than the box's
//! bound: the touch of a thin lens, as a definite form's is. An arc of the pair would end on
//! an edge, and there is none. A contact the box does not isolate (a line or ring of it, a
//! flat saddle whose curves leave the pair) keeps the refusal.
//!
//! # Apart before the solve
//!
//! Two offset nets a constant distance apart, or two faces leaving a smooth edge together,
//! have nearly parallel tangent planes over whole pieces: their slabs across the normals
//! overlap, and the critical system has no isolated roots there, so the solve sweeps the
//! pair box by box to the resolution (row `PF81`).
//!
//! Two NURBS faces that leave a straight edge together smoothly are apart, a strip's width from
//! the edge, by little more than the coincidence, and only along the one direction square to the
//! edge within the common tangent plane there. [`Candidates::apart_square`] tries the directions
//! square to the pieces' sides first, with the ranges of the pieces' own control points (row
//! `PF965`). Faces that leave a bent edge have no one such direction and go on (row `PF945`).
//!
//! So a pair is halved, at most [`APART_NODES`] times, each part dropped once
//! [`Candidates::apart`] proves it or the pieces' ranges along the direction between them
//! within their common tangent plane are further apart than the tolerance; the piece halved is
//! the one whose range along that direction its uv halves narrow most. A pair every part of
//! which is dropped has no intersection and gets no plan, whatever critical points it holds
//! (none of them is on the intersection, so none starts or surrounds a curve of it). The solve
//! has its own budget of [`TRIAL`] boxes, the trial; a pair with isolated critical points
//! (every crossing pair) finishes inside it and is answered as before. Neither method can be
//! told to go first: the walls of a bent tube and its bore (`968-loft-hollow-elbow`, row
//! PF700) are dropped in a few parts each, after 256 boxes of the trial when the trial ran
//! first, while on a pair of faces either side of a crease (row SD288) the descent below stops
//! at a real minimum of the gap, which halving cannot prove apart in its tries, and the solve
//! answers it in a few boxes. So the two are raced ([`Survey::race`]): rounds of halving and
//! of the solve, each on a budget that doubles from 1 and going on from where it stopped,
//! until one answers; once halving has failed, the solve has the rest of its trial. A pair the solve answers first gets the solve's plan
//! (no critical point, or the critical points found) where halving might later have proved
//! it apart; both are true of it. A pair where a descent finds a point of each piece within
//! the coincidence of the other's ([`Survey::meet`], row SD288) is not halved: no part holding
//! the two points is ever proved apart, so halving could only fail, after its tries. Then the
//! valley search runs, and the solve if the race did not run it.
//! The trial, the descent, the halving and the race are choices of method, not caps: the
//! intersection found never depends on them.
//!
//! # Split before the sweep
//!
//! Two surfaces a constant distance apart about one axis (a wall of revolution and its
//! shell's offset) have a whole circle of critical points, the distance between them, so the
//! solve of a pair that holds an arc of it sweeps the arc box by box to the resolution
//! (thousands of seconds for one eighth of a turn, row `PF1486`), and halving [`APART_NODES`]
//! times does not shrink the pieces below that distance. When the trial and the halving have
//! both failed, the search of the valleys runs from the middle of the pair: where it finds a
//! critical point whose gap is above the tolerance, and the larger piece is longer than that
//! gap (its box cannot then be proved apart from the other's), the pair is split as one no
//! proof settles, and its parts are surveyed again; parts smaller than the gap are dropped by
//! [`Candidates::apart`] or proved in their trial. A search that finds no point, or one within
//! the tolerance, leaves the pair to the solve as before. The split only changes which pairs
//! are asked, never what is answered: every part is surveyed by the same proofs.
//!
//! # Whole rulings beside the sweep
//!
//! A cone and a cylinder of its own bend, lying along one ruling but for a small turn about it,
//! have nearly parallel normals along the whole ruling and no critical point. The solve
//! excludes a box there once it is as narrow as their offset square to the ruling, and as it
//! halves the ruling too it takes the ruling's length over that offset in boxes (2.3 million
//! at a turn of 3e-6 over a length of 9, row PF7646). A cone's and a cylinder's normal turns
//! only across their rulings, so a sweep that has taken [`SWEEP`] boxes stands still while the
//! pair is halved across the rulings alone, each box holding them whole
//! ([`Survey::apart_by_rulings`]). A box is dropped where one of the normals' two equations excludes
//! 0 at one height of each piece, as it is or by its mean value form: `S_u x S_v` of a cone is its radius times a
//! vector of the angle alone, and so is `S_u`, and no radius is 0 over a graph, so what is not 0
//! at one height is not 0 at any. Or where the offset square to the ruling does over the whole box, which a move
//! along either ruling changes at second order. When every box is dropped the pair has no critical point,
//! which is what the sweep would prove; else the sweep goes on from where it stood.
//!
//! # A crest off the intersection
//!
//! A sheet whose crest line has its tangent planes parallel to the other surface's, away from
//! it (a parabolic sheet extruded along a line, against a plane: row PF2285), gives the
//! critical system a line of roots, not points, so the solve of a pair holding the crest stalls
//! at the resolution, and halving the whole pair never proves it apart, since it also holds
//! the crossings. The stalled box itself is then read: when a lower bound of the gap
//! `|S_A - S_B|` over it is above the tolerance, its critical points are off the intersection,
//! and while the larger piece is longer than that gap the pair is split as one no proof
//! settles, as in "Split before the sweep". The pieces near the crest shrink until their boxes
//! are proved apart from the other piece, and those near the crossings until their proofs
//! settle them. A box within the tolerance (a curve of contacts) keeps the refusal, and so
//! does a pair already no longer than the gap, which goes to the halving above. The split only
//! changes which pairs are asked, never what is answered.
//!
//! # Seeds
//!
//! Each piece's four edges (u low, u high, v low, v high: [`Side`]) are intersected with the
//! other piece by the same solver: three equations `S_A(tau) = S_B(s, t)` in three unknowns,
//! each root proved by Krawczyk, never a thresholded sample. Seeds are in a fixed order: by
//! pair, then surface (first, second), then side, then parameter. A seed whose enclosure
//! meets an earlier one's on both surfaces, or whose point is within the coincidence of an
//! earlier one's, is that seed (a corner, an edge two pairs share, or one point at both
//! ends of a seam), kept once, by the lower pair.
//!
//! # Edge touches
//!
//! Where an edge is tangent to the other surface (an iso circle of one cylinder grazing
//! another, row PF1256: the curve of intersection turns back at the edge there), its point
//! is a double root of the edge's system, which no Krawczyk box isolates, and the solve
//! stalls at the resolution. Such a box is decided by a second system ([`IsoTouch`]): the
//! line's points whose tangent lies in the other surface's tangent plane, with their
//! offsets along its normal. A touch is a simple root of it (the line and the surface bend
//! differently there). Its solve over the box about the stalled one whose sides reach a
//! touch's reach, `sqrt(tol size)` (as a flat contact's), within the edge's pair, must find
//! exactly one root, offset by no more than the coincidence, where the surfaces cross (their
//! normals apart: a point where they are tangent is a node or a touch, left to the critical
//! solve and the node judge): the height of the line over the surface then has one critical point in the
//! box, so the line meets the surface there at most twice, both within the box, and the
//! touch is the seed. Anything else keeps the refusal.
//!
//! A touch whose offset has a proved sign is not where the line meets the surface: it dips past
//! by the offset and comes back, or stays short. Its crossings are then the seeds (row PF6772),
//! each bracketed as below (one whose bracket still straddles a bound of the pieces where no
//! halving proves more, all of it within the coincidence, is at that bound), as a dip is its two crossings and not one contact: two ring tori of
//! tube 0.25, one's rim 5.7e-10 past the other between crossings 1.4e-4 apart, one of them the
//! corner of both windows, where the arc along it ends. Two within the coincidence are one seed
//! ([`Seed::same_as`]). Where a side's sign is not proved, or neither holds one, the touch is
//! the seed.
//!
//! The touch's box runs past the pair's pieces onto both surfaces' own continuations (the
//! NURBS piece's polynomial, an analytic kind's formula), not clipped at their sides: a line
//! grazing a surface right at its piece's side (a round's rail nearly tangent to a loft face
//! at that face's boundary, two roots 5e-5 apart: row PF2397) has its touch just past the
//! side, which a clipped box cannot isolate. A touch inside the pieces is the seed as above.
//! One past them is read against the pieces' bounds: on each side of it along the line the
//! foot's offset is strictly monotone (its only critical point in the box is the touch), so
//! its sign at the box's end decides whether that side holds a root, and halving at proved
//! signs brackets the root until the bracket's feet lie inside the pieces (the seed) or miss
//! them. One root inside is the seed; none decides the box empty; two (around a touch past
//! the pieces) keep the refusal. Where no sign is proved (the line's height beside the touch
//! within its rounding: the touch's offset is a few ulps, or the foot's is not decided),
//! the touch is read against the bound as a floor box at a bound is (below): it is the
//! edge's touch at that bound when its image lies within the edge's reach of the bound's
//! (row PF2475: a rail touching a face 3.5e-12 past the face's side, at an offset of 4e-14).
//!
//! # Floor boxes at a bound
//!
//! A floor box that is no touch but reaches a bound of the edge's pair is read against that
//! bound by its certified image (row PF2397, 12-09 ruling). Beside a side where the other
//! surface nearly collapses (a chamfer narrowing to a crease's top vertex: `|S_v|` 0.006
//! against `|S_u|` 45) a box narrow in space is wide in parameter, so Krawczyk cannot
//! isolate the root there, and whether it lies inside or just past the bound is not decided
//! in parameter, though it is in space. When the hull of the box's images on both surfaces
//! and of the bound's own image is no wider than the edge's reach, `sqrt(tol size)` (the
//! touch's), the root is decided at the bound: the seed is the box with that coordinate set
//! to the bound. Wider, the refusal stands. No allowance is added: the reach is the edge's
//! own.
//!
//! The boxes together are held to a reach too, a longer one (row PF9485). Where the line runs beside the
//! bound's own line (the border two swept walls share, each held on its net: the line weaves
//! across the wall by the fit's error, at a slope of 1e-6), every floor box along it crosses
//! the surface by that test and is within the reach alone, so each was one root: 150,000 to the
//! millimetre, a wall's length of them. Boxes at a bound that touch are one run. Where the
//! images of a run together are wider than the reach, its boxes isolate no root within the
//! reach, and the box is undecided ([`Runs`]). That is all it says: the boxes' hull may join two
//! across an empty corner, and its width is that of a cube about the images, so a wide run need
//! not be one unbroken line of roots. The first box of a run asks up front whether the line is
//! proved beside the bound's line, both within the pieces, for longer than the reach
//! ([`Iso::beside_bound`]): within half the resolution, where no floor box tells them apart.
//!
//! The reach of a run is `sqrt(tol size)` with `size` the length of the longer of the two whole
//! surfaces, not of the pieces (row PF10408). A line that touches the bound's line leaves it by its bend, `s^2 / 2 r` after `s`,
//! and the bend stays when the piece is halved: two rounds of radius 0.5 that part from one
//! wall edge stay within half the resolution of each other for 1.7e-3, and the reach of a piece
//! 0.04 long is 6.6e-4. It says only when to stop: a shared border shorter than it is taken as
//! one run, and a run within it is not proved to hold one root. Each box is still read by itself
//! against the pieces' own reach, and each root kept is its own box.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, ProvedRoot, krawczyk_region, newton};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::interval_box::{meets, within};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::interior;
use super::march::{self, Rule};
use super::patch::{ByBox, Expansions, Jet, Jet1, Near, Patch, dot, lift, mid};
use super::pieces::{Candidates, Keep, OFF_MIDDLE, PiecePair};
use super::solve::{self, Enclosed, Solving, System};
use super::touch_end::{self, TouchEnd};
use crate::error::{SingularKind, SsiError};

/// The pairs of two surfaces' pieces with what is needed to prove them loop-free and seed
/// them: [`Candidates`] and the two surfaces.
#[derive(Debug)]
pub struct Survey<'s> {
    found: Candidates<'s>,
    surfaces: [&'s Surface; 2],
    /// Each piece's jet over its whole uv box, by surface and box: the same piece is asked in
    /// every pair it is in (by the valleys, the proofs, the halving), and its jet is the same
    /// bits each time ([`Survey::whole_jet`]).
    jets: ByBox<Jet>,
    /// The most work units its pairs may take together ([`SURVEY_WORK`]).
    work: u64,
}

// A survey is shared across threads.
const _: () = {
    const fn shared<T: Send + Sync>() {}
    shared::<Survey<'static>>();
};

/// A judge of a pair the critical solve cannot resolve, given the part of it refused, the
/// refusal's point and size, charging the budget it is given: what stands there
/// ([`Survey::plans_with`], [`Judged`]).
pub(super) type Classify<'c> = &'c mut Judge<'c>;

/// The judge behind a [`Classify`], borrowed again for each pair.
pub(super) type Judge<'c> = dyn FnMut(&PiecePair, Point3, f64, &mut Budget) -> Judged + 'c;

/// What a [`Judge`] says of a pair the critical solve cannot resolve.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Judged {
    /// No proved crossing node is there: the refusal stands.
    Refused,
    /// The pair is a proved node's: it is passed over. A crease corner of both nets, a tacnode's
    /// contact, beside which the surfaces stay within the resolution of each other further than
    /// any reach about the point, or a stated node that answers for the whole of it.
    Node,
    /// The square is a stated node's, the pair more than it answers for: its halves are examined.
    Halve,
    /// A proved crossing at a smooth tangency, which stands for the parts proved to hold its own
    /// branches alone ([`Alone`]).
    About(Box<TouchEnd>),
}

/// A part passed over beside a proved crossing without a proof that it holds nothing but the
/// crossing's arms: it is too small to halve and no ball about the crossing that holds it is
/// proved. Its refusal's point and size. The sampled arm owes that as
/// `Owed::InteriorStart` does; Prove refuses it ([`Survey::plans_with`]'s caller).
#[derive(Clone, Copy, Debug)]
pub(super) struct Passed {
    pub(super) at: Point3,
    pub(super) size: Length,
}

/// What the survey left to the crossings it met: the one place that says what a crossing answers
/// for ([`Survey::beside`]).
#[derive(Debug, Default)]
pub(super) struct LeftOut {
    /// The first part passed over with no proof.
    pub(super) passed: Option<Passed>,
    /// The balls (middle and radius) whose parts were passed over: no seed was sought in one, so
    /// an arc that leaves the extents there ends unseeded ([`march::search`]).
    pub(super) unread: Vec<(Point3, f64)>,
    /// The largest ball proved about each place of a crossing, where a part was left to one.
    pub(super) proved: Vec<Proved>,
}

impl LeftOut {
    /// Leaves the part `p` to the crossing `t`, by a proof that holds it.
    fn leave(&mut self, p: &PiecePair, t: &Alone, surfaces: [&Surface; 2]) {
        self.unread.push((t.end.point, t.far(p)));
        let Some((reach, over)) = t.ball(t.place(p, surfaces)) else {
            return;
        };
        let ball = Proved {
            at: t.end.point,
            reach,
            over,
        };
        if !self.proved.contains(&ball) {
            self.proved.push(ball);
        }
    }
}

/// A ball inside which the intersection is proved to be a crossing's four arms alone, and the uv
/// boxes on the two surfaces it is proved over ([`touch_end::alone`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Proved {
    at: Point3,
    reach: f64,
    over: [Extent2d; 2],
}

impl Proved {
    /// Whether a meeting of the surfaces at `p`, at `uv` on them, is a point of the crossing's arms.
    pub(super) fn holds(&self, p: Point3, uv: [Point2; 2]) -> bool {
        (p - self.at).length() <= self.reach
            && (self.over.iter().zip(uv)).all(|(e, q)| e.contains_point(q, 0.0))
    }
}

/// A proved crossing on a pair, and the ball about it inside which the pair's intersection is
/// proved to be the crossing's own four arms ([`touch_end::alone`]), so a part inside it holds
/// nothing else.
#[derive(Clone, Debug)]
struct Alone {
    end: TouchEnd,
    /// Where the crossing stands on either surface: at its own parameters, and at the other end of a
    /// surface that closes there and records no period ([`touch_end::places`]).
    places: [Vec<Point2>; 2],
    /// The widest ball it answers for (row PF7767): the reach of a node's bound
    /// ([`march::node_reach`]), where a seed is not told from the node, but at most an eighth of the
    /// smaller piece (in a strip narrower than the reach both ends of an arm lie within it), and never
    /// under what the march takes for the node's own ([`march::NEAR`]). A wider ball may be proved, but
    /// the proof is of the surfaces' arms alone: a side of an extent may cut one of them in two in
    /// it, and the march needs the starts there.
    reach: f64,
    /// The largest ball proved so far about each place the crossing has in uv, and the uv boxes on
    /// the two surfaces it is proved over. A crossing on a periodic side's seam has a place at
    /// both ends of a window one period long, as has one where a surface with no period closes, and a
    /// part at either is held only by its own.
    balls: Vec<([Point2; 2], f64, [Extent2d; 2])>,
    /// Each place's own ball, of [`Self::reach`], asked for once: its uv boxes where it is
    /// proved.
    own: Vec<([Point2; 2], Option<[Extent2d; 2]>)>,
}

impl Alone {
    /// The farthest point of either piece of `p` from the crossing.
    fn far(&self, p: &PiecePair) -> f64 {
        [&p.a.bbox, &p.b.bbox]
            .iter()
            .map(|b| b.max_distance_to_point(self.end.point) * (1.0 + 8.0 * f64::EPSILON))
            .fold(0.0_f64, f64::max)
    }

    /// The crossing's parameters nearest the pieces of `p`.
    fn place(&self, p: &PiecePair, [sa, sb]: [&Surface; 2]) -> [Point2; 2] {
        let [pa, pb] = &self.places;
        let [ua, ub] = self.end.uv;
        let nearest = |s: &Surface, piece: &Extent2d, places: &[Point2], own: Point2| {
            let off = |q: &Point2| (*q - piece.mid()).length();
            (places.iter())
                .map(|&q| touch_end::nearest(s, piece, q))
                .min_by(|q, r| off(q).total_cmp(&off(r)))
                .unwrap_or(own)
        };
        [nearest(sa, &p.a.uv, pa, ua), nearest(sb, &p.b.uv, pb, ub)]
    }

    /// The largest ball proved about the crossing's place `uv`.
    fn ball(&self, uv: [Point2; 2]) -> Option<(f64, [Extent2d; 2])> {
        let ball = self.balls.iter().find(|(at, ..)| *at == uv);
        ball.map(|(_, r, boxes)| (*r, *boxes))
    }

    /// The uv boxes of the ball of [`Self::reach`] about the crossing's place `uv`, where it is
    /// proved.
    fn own_ball(
        &mut self,
        uv: [Point2; 2],
        surfaces: [&Surface; 2],
        res: f64,
    ) -> Option<[Extent2d; 2]> {
        if let Some((_, own)) = self.own.iter().find(|(at, _)| *at == uv) {
            return *own;
        }
        let own = self.prove(uv, self.reach, surfaces, res);
        self.own.push((uv, own));
        own
    }

    /// The uv boxes of the ball of radius `far` about the crossing's place `uv`, proved here.
    fn prove(
        &mut self,
        uv: [Point2; 2],
        far: f64,
        surfaces: [&Surface; 2],
        res: f64,
    ) -> Option<[Extent2d; 2]> {
        let end = TouchEnd { uv, ..self.end };
        let boxes = touch_end::alone(surfaces, &end, far, res)?;
        match self.balls.iter_mut().find(|(at, ..)| *at == uv) {
            Some(ball) if ball.1 < far => *ball = (uv, far, boxes),
            Some(_) => {}
            None => self.balls.push((uv, far, boxes)),
        }
        Some(boxes)
    }

    /// Whether both pieces of `p` are proved to hold the crossing's arms alone: they lie in the
    /// ball proved already, or in one just as large as they need, proved here, and none reaches
    /// past [`Self::reach`].
    fn holds(&mut self, p: &PiecePair, surfaces: [&Surface; 2], res: f64) -> bool {
        let far = self.far(p);
        if far > self.reach {
            return false;
        }
        let over = |boxes: &[Extent2d; 2]| {
            boxes
                .iter()
                .zip([&p.a.uv, &p.b.uv])
                .all(|(b, uv)| b.contains_point(uv.min(), 0.0) && b.contains_point(uv.max(), 0.0))
        };
        let uv = self.place(p, surfaces);
        let known = self.ball(uv);
        known.is_some_and(|(r, boxes)| far <= r && over(&boxes))
            || self
                .prove(uv, far, surfaces, res)
                .is_some_and(|boxes| over(&boxes))
    }

    /// Whether `p` is halved down to the crossing, not planned: it may hold the crossing itself, or both
    /// its pieces come within half of the crossing's own reach ([`Self::reach`]), where a ball
    /// that wide is proved, so that a part too small to halve lies in the ball. A start found that near
    /// is not told from the crossing, and an arc walked from one stalls there.
    fn about(&mut self, p: &PiecePair, surfaces: [&Surface; 2], res: f64) -> bool {
        if self.end.is_off(surfaces, [p.a.uv, p.b.uv]) {
            return false;
        }
        if self.meets(p, res) {
            return true;
        }
        let half = 0.5 * self.reach;
        if !self.meets(p, half) {
            return false;
        }
        let uv = self.place(p, surfaces);
        // Another sheet that comes back there is not the ball's.
        self.own_ball(uv, surfaces, res).is_some_and(|boxes| {
            (boxes.iter().zip([&p.a.uv, &p.b.uv])).all(|(b, uv)| b.overlaps(uv))
        })
    }

    /// Whether `p` is the crossing and nothing beside it, to the resolution `res`: no point of
    /// either piece is farther than that from the crossing.
    fn is_all_of(&self, p: &PiecePair, res: f64) -> bool {
        self.far(p) <= res
    }

    /// Whether both pieces of `p` come within `res` of the crossing.
    fn meets(&self, p: &PiecePair, res: f64) -> bool {
        [&p.a.bbox, &p.b.bbox]
            .iter()
            .all(|b| b.min_distance_to_point(self.end.point) <= res)
    }
}

/// One pair of pieces, settled: why it holds no loop (or which points a loop must surround)
/// and the seeds on its edges.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// The pair (a descendant, by halving, of one of [`Candidates::pairs`]).
    pub pair: PiecePair,
    /// The proof.
    pub loops: Loops,
    /// The points where the intersection crosses the pieces' edges, in order (module docs).
    pub seeds: Vec<Seed>,
    /// Whether the pair is part of one a crossing node was proved on ([`Alone`]): what it finds is asked
    /// of the answer, and marched only where the answer lacks it.
    pub about: bool,
}

/// Why a pair holds no closed loop, or where its loops can be.
#[derive(Clone, Debug, PartialEq)]
pub enum Loops {
    /// Sederberg-Meyers: every curve in the pair is strictly monotone along `along`, so
    /// none is closed and none has a singular point.
    Monotone {
        /// The direction (unnormalised).
        along: Vec3,
    },
    /// Both pieces are graphs across `across` and have no point with collinear normals:
    /// no closed loop and no singular point.
    NoCritical {
        /// The direction both pieces are graphs across (unnormalised: `e1 x e2`).
        across: Vec3,
    },
    /// Both pieces are graphs across `across`; these are all their points with collinear
    /// normals, and every closed loop in the pair surrounds one with a ray.
    Critical {
        /// As in [`Loops::NoCritical`].
        across: Vec3,
        /// The points, in the order of their first uv coordinate.
        points: Vec<Critical>,
    },
}

impl Loops {
    /// Whether the pair is proved to hold no closed loop.
    #[must_use]
    pub fn loop_free(&self) -> bool {
        match self {
            Self::Monotone { .. } | Self::NoCritical { .. } => true,
            Self::Critical { points, .. } => points.iter().all(|p| p.ray.is_empty()),
        }
    }
}

/// A point where the two pieces' normals are collinear, proved the only one in a box.
#[derive(Clone, Debug, PartialEq)]
pub struct Critical {
    /// The middle of the two surfaces' points.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// The distance between the two surfaces' points (its upper bound).
    pub gap: Length,
    /// What it is.
    pub kind: CriticalKind,
    /// The seeds on the ray from it (only for the kinds a loop can surround).
    pub ray: Vec<Seed>,
    /// The root's enclosure, `[u, v, s, t]`.
    enclosure: [Ivl; 4],
    /// A touch that a loop of the pair proved to surround it would be (a maximum proved
    /// above 0, a minimum proved below): its lens's depth is bounded by the gap only while
    /// the loop stays in the pair ([`Critical::lens`]).
    lens: bool,
    /// A valley of order 2 whose relative form at its point (not over its box) is
    /// indefinite beyond rounding: two branches cross there as far as the point shows
    /// ([`Critical::sampled_node`], row PF3963). False for every other kind.
    crossing: bool,
}

/// The kind of a collinear-normal point (73 §4.6): by whether the gap is within the
/// coincidence (a contact) and the relative form's definiteness.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CriticalKind {
    /// A contact with a definite form: an isolated touch, or a loop around it whose lens is
    /// no deeper than the coincidence (04 11-30, SS4 thin lens; [`Critical::lens`]).
    Touch,
    /// A contact with an indefinite form: two branches cross.
    Node,
    /// A contact whose form is singular within its bound: not built (73 §4.6).
    Singular(SingularKind),
    /// No contact, an indefinite form: a saddle of the height, which no loop surrounds alone.
    Saddle,
    /// A definite form and no touch: a maximum or minimum of the height. `crossing` when it
    /// lies on the far side of 0 (a maximum above, a minimum below), where a loop can surround
    /// it.
    Extremum {
        /// Whether a loop can surround it.
        crossing: bool,
    },
    /// No contact, a form singular within its bound: treated as a point a loop can surround.
    Degenerate,
    /// A contact the critical solve cannot isolate (module docs, "Valleys"): a point of the
    /// pair within the coincidence of the other piece, with a box around it at the
    /// resolution that no equation of the solve excludes and over which the relative form is
    /// singular within its bound. A tangent curve runs through it, or a contact of higher
    /// order sits there; neither is answered. Found before the solve, which would sweep along
    /// such a curve box by box to the resolution.
    Valley {
        /// Whether the relative form is zero within its bound there (no entry excludes 0):
        /// a contact of order above 2. Otherwise of order 2 (one direction curved apart).
        flat: bool,
    },
}

/// A proved point of the intersection on an edge of a piece (or on a ray).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seed {
    /// The point (on the surface whose edge it is).
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// Where it was found.
    pub site: Site,
    /// The root's uv enclosure on each surface.
    enclosure: [[Ivl; 2]; 2],
}

impl Seed {
    /// Whether two seeds are one point: their enclosures meet on both surfaces, or their
    /// points are within `tol` (the coincidence: one point across a seam, or two within the
    /// depth rule's reach, 04 R73).
    #[must_use]
    pub fn same_as(&self, o: &Self, tol: f64) -> bool {
        (meets(&self.enclosure[0], &o.enclosure[0]) && meets(&self.enclosure[1], &o.enclosure[1]))
            || within_tol(self.point, o.point, tol)
    }

    /// [`Self::same_as`], but for one beside a stated end of `ends` on another sheet where the other is
    /// not ([`touch_end::on_one_sheet`]).
    pub(super) fn is_one_with(
        &self,
        o: &Self,
        surfaces: [&Surface; 2],
        ends: &[TouchEnd],
        tol: f64,
    ) -> bool {
        self.same_as(o, tol)
            && touch_end::on_one_sheet(surfaces, ends, (self.point, self.uv), (o.point, o.uv))
    }

    /// A point found on the side of a patch by other means than the survey's solve (row
    /// PF693, the pin's boundary start points), as a seed: its enclosures are the point's
    /// parameters alone.
    pub(super) fn found(point: Point3, uv: [Point2; 2], site: Site) -> Self {
        let at = |p: Point2| [Ivl::from(p.x), Ivl::from(p.y)];
        Self {
            point,
            uv,
            site,
            enclosure: uv.map(at),
        }
    }
}

/// Where a seed was found.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Site {
    /// On an edge of the first surface's piece (0) or the second's (1).
    Edge {
        /// 0 or 1.
        surface: usize,
        /// Which edge.
        side: Side,
    },
    /// On the ray from a critical point, along the first surface's `u`.
    Ray,
    /// Inside both pieces of a pair the survey left undecided, by the pin's local solve from
    /// their middles ([`interior::start`](super::interior::start)).
    Interior,
}

/// An edge of a piece, in seed order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Side {
    /// `u` at its low end.
    ULow,
    /// `u` at its high end.
    UHigh,
    /// `v` at its low end.
    VLow,
    /// `v` at its high end.
    VHigh,
}

/// How [`Survey::plans_with`] seeds a pair (row PF3757): the arms of the decision site
/// `DecisionSite::MarchCert`, which the march's [`Rule`] carries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Seeding {
    /// Every edge of both pieces solved, each root proved (module docs, "Seeds"): the Prove arm.
    Proved,
    /// The sampled arm, as the pin finds its start points (`find_boundary_start_points_under`
    /// on the faces' sides, then `find_interior_curves`' local solve from each leaf pair's
    /// middles): the edges on the extents' rims are solved and proved as under
    /// [`Seeding::Proved`], the inner edges (knot lines and halvings) are not, and each pair
    /// is searched by the pin's local solve from its pieces' middles
    /// ([`interior::start`]) instead, after the march of the proved seeds and unless a curve
    /// found so far runs through the pair (`settled`, the pin's order, row PF4331). A curve
    /// that crosses a rim keeps its proved seed, and a loop around a critical point its
    /// ray's. Where that ray meets nothing in the pair (row PF9670), or a point solve finds a
    /// common normal of the two surfaces in it (row PF9787), a loop there leaves the pair and has
    /// the seeds of the pair's inner edges, which are solved too. Any other loop that crosses
    /// inner edges only is found where some pair's local solve lands on it. Neither that solve nor
    /// the common normal's is a proof, so an answer seeded so owes `Owed::InteriorStart`.
    Sampled,
}

impl Seeding {
    /// The seeding of the march's `rule`: [`Seeding::Sampled`] only under the sampled arm,
    /// whose [`Rule`] is made with the fork's licence alone.
    pub(super) const fn of(rule: Rule) -> Self {
        if rule.samples() {
            Self::Sampled
        } else {
            Self::Proved
        }
    }
}

impl<'s> Survey<'s> {
    /// The survey of `a` over `ae` and `b` over `be`: [`Candidates::new`] with the same
    /// arguments, and the two surfaces.
    ///
    /// # Errors
    ///
    /// As [`Candidates::new`].
    pub fn new(
        a: &'s Surface,
        ae: &Extent2d,
        b: &'s Surface,
        be: &Extent2d,
        acc: [Accuracy; 2],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        Self::new_kept(a, ae, b, be, acc, res, None, budget, stop)
    }

    /// [`Survey::new`] on [`Candidates::new_kept`]: each side's cells from `keep` where an
    /// earlier pair worked them out (row PF3428).
    ///
    /// # Errors
    ///
    /// As [`Candidates::new`].
    #[allow(clippy::too_many_arguments)]
    pub(super) fn new_kept(
        a: &'s Surface,
        ae: &Extent2d,
        b: &'s Surface,
        be: &Extent2d,
        acc: [Accuracy; 2],
        res: Resolution,
        keep: Keep<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        Ok(Self {
            found: Candidates::new_kept(a, ae, b, be, acc, res, keep, budget, stop)?,
            surfaces: [a, b],
            jets: ByBox::default(),
            work: SURVEY_WORK,
        })
    }

    /// The survey with `work` in place of [`SURVEY_WORK`], for a test of the limit itself.
    #[cfg(test)]
    pub(super) const fn with_work(mut self, work: u64) -> Self {
        self.work = work;
        self
    }

    /// The jet of surface `k`'s patch `patch` over the whole of the piece `uv`: what
    /// `patch.jet(ivl_u(uv), ivl_v(uv))` gives, worked out once per piece and kept (row
    /// PF2824: a piece is in many pairs, and each asked its jet again). `patch` is the one
    /// [`Patch::new`] gives for `uv`, so the surface and the box are the key.
    fn whole_jet(&self, k: usize, patch: &Patch<'_>, uv: &Extent2d) -> Option<Jet> {
        self.jets.get_or(k, uv, || patch.jet(ivl_u(uv), ivl_v(uv)))
    }

    /// The patches of `p`, their normal cones, and whether the cones are apart (the normals are
    /// nowhere parallel): `None` where a patch, its jet or a cone is not bounded.
    fn cones(&self, p: &PiecePair) -> Option<(Patch<'s>, Patch<'s>, [Cone; 2], bool)> {
        let [sa, sb] = self.surfaces;
        let (pa, pb) = (Patch::new(sa, &p.a.uv)?, Patch::new(sb, &p.b.uv)?);
        let ja = self.whole_jet(0, &pa, &p.a.uv)?;
        let jb = self.whole_jet(1, &pb, &p.b.uv)?;
        let (ca, cb) = (Cone::of(ja.normal())?, Cone::of(jb.normal())?);
        let apart = ca.apart_from(&cb);
        Some((pa, pb, [ca, cb], apart))
    }

    /// The pairs the proofs of apartness left.
    #[must_use]
    pub const fn candidates(&self) -> &Candidates<'s> {
        &self.found
    }

    /// The same, to drop pairs from ([`Candidates::leave_found`]).
    pub(super) const fn candidates_mut(&mut self) -> &mut Candidates<'s> {
        &mut self.found
    }

    /// Every candidate pair examined, in order, with seeds and critical points that an
    /// earlier plan already holds removed (module docs).
    ///
    /// # Errors
    ///
    /// As [`Survey::examine`].
    pub fn plans(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Plan>, SsiError> {
        self.planned(None, None, &[], Seeding::Proved, budget, stop)
    }

    /// [`Survey::plans`], with each pair whose critical solve refuses [`SsiError::Unresolved`]
    /// (and that halving does not prove apart) offered to `node` at the refusal's point and
    /// size: where `node` takes it (a proved crossing node, row PF1102), what the node holds of
    /// the pair ([`Alone`]) is passed over and the march meets the node from around it. The rest
    /// of the pair is halved down to the node and planned apart ([`Plan::about`]): a branch
    /// whose every seed lay in the pair was lost with it (row PF7767). Each pair is seeded as
    /// `seeding` says (row PF3757). What two plans have at one place is one seed or point, but where
    /// one of the ends `stated` tells the two sheets it stands on apart ([`touch_end::on_one_sheet`]).
    ///
    /// # Errors
    ///
    /// As [`Survey::plans`].
    pub(super) fn plans_with(
        &self,
        node: Classify<'_>,
        stated: &[TouchEnd],
        seeding: Seeding,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Plan>, LeftOut), SsiError> {
        let mut beside = LeftOut::default();
        let node = Some((node, &mut beside));
        let plans = self.planned(None, node, stated, seeding, budget, stop)?;
        Ok((plans, beside))
    }

    /// [`Survey::plans`], with each pair whose examination refuses [`SsiError::Unresolved`]
    /// set aside whole, in order, instead of refusing the survey (row PF1053 step 2: the pin
    /// searches such pairs from their middles, [`interior`](super::interior)).
    ///
    /// # Errors
    ///
    /// Those of [`Survey::plans`] but [`SsiError::Unresolved`] from a pair.
    pub fn plans_beside(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Plan>, Vec<PiecePair>), SsiError> {
        let mut aside = Vec::new();
        let plans = self.planned(Some(&mut aside), None, &[], Seeding::Proved, budget, stop)?;
        Ok((plans, aside))
    }

    /// The plans, with the undecided pairs in `aside` when it is given.
    fn planned(
        &self,
        mut aside: Option<&mut Vec<PiecePair>>,
        mut node: Option<(Classify<'_>, &mut LeftOut)>,
        stated: &[TouchEnd],
        seeding: Seeding,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Plan>, SsiError> {
        let tol = self.found.tolerance();
        let mut out: Vec<Plan> = Vec::new();
        // What the survey has left of its own limit.
        let mut left = self.work;
        for &pair in self.found.pairs() {
            let before = budget.used();
            let judge = node.as_mut().map(|(n, beside)| (&mut **n, &mut **beside));
            let examined = self.examined(&pair, judge, seeding, left, budget, stop);
            left = left.saturating_sub(budget.used() - before);
            let plans = match (examined, aside.as_deref_mut()) {
                (Err(SsiError::Unresolved { .. }), Some(a)) => {
                    a.push(pair);
                    continue;
                }
                (r, _) => r?,
            };
            for mut plan in plans {
                // A seed is left out only for one that is kept. Left out for another of its pair
                // that then goes for one of an earlier pair, a curve's end was lost to a seed
                // up to two coincidences from it (row PF6573).
                let mut kept: Vec<Seed> = Vec::with_capacity(plan.seeds.len());
                for s in plan.seeds {
                    // Nor for one of a pair a node held, which may not be marched.
                    let mut known = out
                        .iter()
                        .filter(|p| plan.about || !p.about)
                        .flat_map(|p| &p.seeds)
                        .chain(&kept);
                    if !known.any(|o| o.is_one_with(&s, self.surfaces, stated, tol)) {
                        kept.push(s);
                    }
                }
                plan.seeds = kept;
                if let Loops::Critical { points, .. } = &mut plan.loops {
                    points.retain(|c| {
                        !out.iter().any(|p| {
                            (plan.about || !p.about)
                                && match &p.loops {
                                    Loops::Critical { points, .. } => points.iter().any(|o| {
                                        let (p, q) = ((o.point, o.uv), (c.point, c.uv));
                                        (meets(&o.enclosure, &c.enclosure)
                                            || within_tol(o.point, c.point, tol))
                                            && touch_end::on_one_sheet(self.surfaces, stated, p, q)
                                    }),
                                    _ => false,
                                }
                        })
                    });
                }
                out.push(plan);
            }
        }
        Ok(out)
    }

    /// The seeds of the room check's sampled march (row PF3955): the pin's start points, in
    /// f64 as the pin finds them, on each candidate pair the cells' proofs left (the pin's
    /// leaf node pairs: a cell is a span of the surface, as a leaf of the pin's cache is a
    /// part of one, and the pairs left are those whose boxes meet). On each piece side that
    /// lies on its extent's rim, the side's local solve against the other piece
    /// ([`interior::rim_start`], the pin's `find_boundary_start_points_under`); then the
    /// local solve from the pieces' middles ([`interior::start`], `find_interior_curves`).
    /// No critical solve, no valley test and no proof of the rim crossings: a curve that no
    /// solve lands on is not found, as in the pin. Seeds at one point are one seed, as in
    /// [`Self::plans_with`].
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub(super) fn leaf_seeds(
        &self,
        stated: &[TouchEnd],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let tol = self.found.tolerance();
        let mut out: Vec<Seed> = Vec::new();
        let add = |s: Seed, out: &mut Vec<Seed>| {
            if !(out.iter()).any(|o| o.is_one_with(&s, self.surfaces, stated, tol)) {
                out.push(s);
            }
        };
        let (Some(ea), Some(eb)) = (self.found.extent(0), self.found.extent(1)) else {
            return Ok(out);
        };
        for p in self.found.pairs() {
            budget.charge(1)?;
            stop.check()?;
            for s in self.rim_starts(p) {
                add(s, &mut out);
            }
            if let Some((point, uv)) = interior::start(self.surfaces, [ea, eb], p, tol) {
                add(Seed::found(point, uv, Site::Interior), &mut out);
            }
        }
        Ok(out)
    }

    /// The pin's start points of `pair` on the extents' rims (`find_boundary_start_points_under`):
    /// for each side of either piece that lies on its extent's rim, that side's local solve
    /// against the other piece ([`interior::rim_start`]). Not a proof: a crossing no solve
    /// lands on is not found.
    pub(super) fn rim_starts(&self, pair: &PiecePair) -> Vec<Seed> {
        let tol = self.found.tolerance();
        let (Some(ea), Some(eb)) = (self.found.extent(0), self.found.extent(1)) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for (on, (piece, extent)) in [(&pair.a.uv, ea), (&pair.b.uv, eb)].into_iter().enumerate() {
            for side in [Side::ULow, Side::UHigh, Side::VLow, Side::VHigh] {
                let (along_u, at, rim) = match side {
                    Side::ULow => (false, piece.x_min(), extent.x_min()),
                    Side::UHigh => (false, piece.x_max(), extent.x_max()),
                    Side::VLow => (true, piece.y_min(), extent.y_min()),
                    Side::VHigh => (true, piece.y_max(), extent.y_max()),
                };
                // The rims of the extents only: the pin's boundary curves.
                if at != rim {
                    continue;
                }
                if let Some((point, uv)) =
                    interior::rim_start(self.surfaces, [ea, eb], pair, (on, along_u, at), tol)
                {
                    out.push(Seed::found(point, uv, Site::Edge { surface: on, side }));
                }
            }
        }
        out
    }

    /// The valleys of the candidate pairs (module docs, "Valleys"), whose cones are not apart,
    /// in the pairs' order. A pair whose patch or normal cone is not bounded is passed over:
    /// [`Survey::plans`] halves it and seeks the valley in its halves.
    ///
    /// A valley refuses the intersection whatever the other pairs hold, so a caller that
    /// refuses on one need not survey the rest (whose critical solves sweep the near-zero
    /// region around the valley box by box): the refusal is then the least of these points,
    /// which is the same under a swap of the operands.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per pair for the box test and
    /// one per step of the search.
    pub fn valleys(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Critical>, SsiError> {
        let mut out = Vec::new();
        for p in self.found.pairs() {
            let Some((pa, pb, [ca, cb], false)) = self.cones(p) else {
                continue;
            };
            if let Some(c) = self.valley(p, &pa, &pb, [&ca, &cb], budget, stop)?
                && matches!(c.kind, CriticalKind::Valley { .. })
            {
                out.push(c);
            }
        }
        Ok(out)
    }

    /// The candidate pairs where the two normals may be parallel: those whose normal cones
    /// are not apart, or are not bounded. The tangent curve pass seeds from their middles
    /// (the pin's node pairs passed over for parallel normals).
    pub(super) fn parallel_pairs(&self) -> impl Iterator<Item = &PiecePair> {
        self.found
            .pairs()
            .iter()
            .filter(move |p| self.cones(p).is_none_or(|(.., apart)| !apart))
    }

    /// The plans of `pair`: one, or one per descendant where the pair must be halved (a
    /// normal box too wide for a proof), depth first, lower half first.
    ///
    /// Charges one unit per pair tried and one per box of the solver, polling `stop` after
    /// each charge.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where a pair or a solver box at the resolution is undecided
    /// (a tangency on an edge, a curve of critical points, a coincident patch);
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub fn examine(
        &self,
        pair: PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Plan>, SsiError> {
        self.examined(&pair, None, Seeding::Proved, self.work, budget, stop)
    }

    /// [`Survey::examine`], with a refused pair offered to `node` ([`Survey::plans_with`]), on
    /// at most `left` units: past them it is [`SsiError::Ceiling`] at the part being examined.
    fn examined(
        &self,
        pair: &PiecePair,
        mut node: Option<(&mut Judge<'_>, &mut LeftOut)>,
        seeding: Seeding,
        left: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Plan>, SsiError> {
        // Where the caller has less than the survey's own limit the part ends there, and charging
        // what it did is the caller's exhaustion, which names the caller's limit.
        let mut own = budget.part(left);
        let mut stands: Vec<Alone> = Vec::new();
        let mut out = Vec::new();
        let mut stack = vec![(*pair, false)];
        while let Some((p, mut about)) = stack.pop() {
            let judge = node.as_mut().map(|(n, beside)| (&mut **n, &mut **beside));
            let made = out.len();
            let from = (&mut stands, about);
            let parts = self.part(&p, judge, from, seeding, &mut out, &mut own, stop);
            for plan in out.iter_mut().skip(made) {
                plan.about = about;
            }
            let parts = parts.map(|(parts, stood)| {
                about |= stood;
                parts
            });
            match parts {
                Ok(parts) => stack.extend(parts.into_iter().rev().map(|p| (p, about))),
                Err(e) => {
                    budget.charge(own.charged().min(left))?;
                    return Err(match e {
                        SsiError::Budget(_) => p.ceiling(),
                        e => e,
                    });
                }
            }
        }
        budget.charge(own.charged())?;
        Ok(out)
    }

    /// One part `p` of a pair [`Survey::examined`] takes: its plan put in `out` where it has
    /// one, else the parts to examine in its place, in order, and whether
    /// they are parts about a crossing (one of `stands`, the pair's proved so far, where `about` says `p` is one already, or one proved
    /// here).
    fn part(
        &self,
        p: &PiecePair,
        node: Option<(&mut Judge<'_>, &mut LeftOut)>,
        (stands, about): (&mut Vec<Alone>, bool),
        seeding: Seeding,
        out: &mut Vec<Plan>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<PiecePair>, bool), SsiError> {
        budget.charge(1)?;
        stop.check()?;
        let alone = |parts: Vec<PiecePair>| Ok((parts, false));
        // A crossing proved on the pair stands for the parts proved to hold its arms alone (row
        // PF7255). A part that holds the crossing and more is halved, not planned (its solve
        // would stop at the crossing again); the others are examined as any part is, so the
        // seeds where the crossing's arms leave the pair are found. Taken whole, a pair whose
        // crossing is on the border of both extents gave the march no seed at all.
        let floor = self.found.floor();
        // Only a part of one refused for the crossing (`about`): any other is planned first, as its
        // seeds are the march's own, not asked of its answer ([`Plan::about`]).
        if about
            && let Some(t) = stands
                .iter_mut()
                .find_map(|t| t.about(p, self.surfaces, floor).then_some(t))
        {
            let (at, size) = (t.end.point, Length::from_mm(t.end.err));
            return self.beside(p, t, node.map(|(_, b)| b), (at, size), budget, stop);
        }
        // Pieces of very different sizes are evened before the plan (row PF1546).
        if let Some(children) = self.evened(p, budget, stop)? {
            return alone(children);
        }
        match self.plan(p, seeding, budget, stop) {
            Ok(Ok(Some(plan))) => out.push(plan),
            // Proved apart by halving before the critical solve: no plan.
            Ok(Ok(None)) => {}
            Ok(Err(which)) => return alone(self.split(p, which, budget, stop)?),
            // A solve that reached the resolution (a critical set that is not isolated,
            // such as a line where the tangent planes are parallel): no smaller pair
            // isolates it, so the pair is refused unless halving proves it apart.
            Err(e @ SsiError::Unresolved { .. }) => match self.apart_or(p, e, budget, stop) {
                Err(e @ SsiError::Unresolved { at, size }) => {
                    let Some((judge, beside)) = node else {
                        return Err(e);
                    };
                    if let Some(t) = stands
                        .iter_mut()
                        .find_map(|t| t.holds(p, self.surfaces, floor).then_some(t))
                    {
                        beside.leave(p, t, self.surfaces);
                        return alone(Vec::new());
                    }
                    let judged = judge(p, at, size.mm(), budget);
                    // The judge answers no when the work ran out in it: that is what ended the
                    // part, not the refusal.
                    budget.charge(0)?;
                    match judged {
                        Judged::Refused => return Err(e),
                        Judged::Node => {}
                        Judged::Halve => {
                            let parts = self.halved_to(p, judge, (at, size.mm()), budget, stop)?;
                            return alone(parts);
                        }
                        // perf: SD row asked (PF7255, PF7767): the parts beside a crossing are
                        // surveyed, where the pair was dropped whole.
                        Judged::About(end) => {
                            let same = |o: &Alone| o.end.point.distance(end.point) <= floor;
                            let k = stands.iter().position(same).unwrap_or(stands.len());
                            if k == stands.len() {
                                stands.push(self.stand(&end, p));
                            }
                            let Some(t) = stands.get_mut(k) else {
                                return Err(e);
                            };
                            return self.beside(p, t, Some(beside), (at, size), budget, stop);
                        }
                    }
                }
                r => r?,
            },
            Err(e) => return Err(e),
        }
        alone(Vec::new())
    }

    /// The crossing `end`, met on `p`, before any ball about it is proved.
    fn stand(&self, end: &TouchEnd, p: &PiecePair) -> Alone {
        let tol = self.found.tolerance();
        let (_, cap) = march::node_reach(tol, end.point.max_dimension());
        let part = 0.125 * p.a.bbox.max_length().min(p.b.bbox.max_length());
        let own = march::NEAR * end.err.max(self.found.floor());
        let places = [0, 1].map(|k: usize| {
            let [ua, ub] = end.uv;
            let uv = if k == 0 { ua } else { ub };
            match (self.surfaces.get(k), self.found.extent(k)) {
                (Some(s), Some(e)) => touch_end::places(s, e, uv, self.found.floor()),
                _ => vec![uv],
            }
        });
        Alone {
            end: *end,
            places,
            reach: cap.min(part).max(own),
            balls: Vec::new(),
            own: Vec::new(),
        }
    }

    /// The part `p` about the crossing `t`, refused at `at` to `size`: none where `t` answers for all of
    /// it, by a ball proved about it ([`Alone::holds`]) or because `p` is the crossing to the
    /// resolution; else its halves. One that does not halve either is passed over with no proof, which
    /// `beside` keeps, and refused where none is given.
    fn beside(
        &self,
        p: &PiecePair,
        t: &mut Alone,
        beside: Option<&mut LeftOut>,
        (at, size): (Point3, Length),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<PiecePair>, bool), SsiError> {
        let floor = self.found.floor();
        if !t.holds(p, self.surfaces, floor) {
            match self.split(p, larger(p), budget, stop) {
                Err(SsiError::Unresolved { .. }) if t.is_all_of(p, floor) => {}
                // Farther than that and not halved: its halves have no box.
                Err(e @ SsiError::Unresolved { .. }) => {
                    let Some(beside) = beside else {
                        return Err(e);
                    };
                    beside.passed.get_or_insert(Passed { at, size });
                    beside.unread.push((t.end.point, t.far(p)));
                    return Ok((Vec::new(), true));
                }
                parts => return Ok((parts?, true)),
            }
        }
        if let Some(beside) = beside {
            beside.leave(p, t, self.surfaces);
        }
        Ok((Vec::new(), true))
    }

    /// The parts of `p`, whose undecided square of middle `at` and size `size` is a stated node's
    /// ([`Judged::Halve`]), in order: the larger piece halved, and each half that holds the square
    /// again, until the node answers for it. The halves beside it are parts as they are.
    // perf: a judge's test a level, 17 levels for a round of 0.25; the critical solve is asked only of
    // the parts returned, not of each half on the way (0.1G each there).
    ///
    /// # Errors
    ///
    /// As [`Survey::split`], [`SsiError::Unresolved`] where the resolution is reached first.
    fn halved_to(
        &self,
        p: &PiecePair,
        judge: &mut Judge<'_>,
        (at, size): (Point3, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PiecePair>, SsiError> {
        let halves = |q: &PiecePair, budget: &mut Budget| {
            let wider = q.b.bbox.max_length() > q.a.bbox.max_length();
            self.split(q, usize::from(wider), budget, stop)
        };
        let mut out = Vec::new();
        let mut left = halves(p, budget)?;
        left.reverse();
        while let Some(q) = left.pop() {
            let holds = [&q.a, &q.b].iter().all(|x| x.bbox.contains_point(at, 0.0));
            let on = holds && judge(&q, at, size, budget) == Judged::Halve;
            if on {
                left.extend(halves(&q, budget)?.into_iter().rev());
            } else {
                out.push(q);
            }
        }
        Ok(out)
    }

    /// The plan of one pair (`None` when halving proves it apart before the critical
    /// solve), or the piece (0 or 1) to split when it has none.
    fn plan(
        &self,
        p: &PiecePair,
        seeding: Seeding,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Option<Plan>, usize>, SsiError> {
        let [sa, sb] = self.surfaces;
        let Some(pa) = Patch::new(sa, &p.a.uv) else {
            return Ok(Err(0));
        };
        let Some(pb) = Patch::new(sb, &p.b.uv) else {
            return Ok(Err(1));
        };
        let mut loops = match self.loops(p, &pa, &pb, budget, stop)? {
            Ok(Some(l)) => l,
            Ok(None) => return Ok(Ok(None)),
            Err(which) => return Ok(Err(which)),
        };
        if let Loops::Critical { points, .. } = &mut loops {
            // A valley's pair is refused whatever its edges hold, and an edge the valley
            // crosses is tangent to the other piece there (a double root its solve sweeps
            // along): no seeds are sought.
            if points
                .iter()
                .any(|c| matches!(c.kind, CriticalKind::Valley { .. }))
            {
                return Ok(Ok(Some(Plan {
                    pair: *p,
                    loops,
                    seeds: Vec::new(),
                    about: false,
                })));
            }
            for c in points.iter_mut() {
                if c.may_surround() {
                    c.ray = self.ray(p, &pa, &pb, c.uv[0], budget, stop)?;
                }
            }
        }
        // The nodes the critical solve proved in the pair: an edge through one has a double
        // root there, which is the node's (row PF3656).
        let nodes: Vec<([Ivl; 4], Point3)> = match &loops {
            Loops::Critical { points, .. } => points
                .iter()
                .filter(|c| c.kind == CriticalKind::Node)
                .map(|c| (c.enclosure, c.point))
                .collect(),
            _ => Vec::new(),
        };
        // Under [`Seeding::Sampled`] the pair's interior start (the pin's local solve from its
        // middles) is not taken here: `settled` searches the plans' pairs
        // one at a time after the march of these seeds, passing over those a curve found runs
        // through, as the pin's `find_interior_curves_from_node_pairs` does (row PF4331).
        //
        // A loop no pair holds whole crosses their edges alone, and no local solve from the pieces'
        // middles need land on it. The pair's inner edges are solved too, as under
        // [`Seeding::Proved`], for either of two reasons, as each misses loops the other finds:
        // - A critical point a loop may surround has a ray that meets nothing in the pair, so a
        //   loop about it leaves the pair: a lens two rods share across a knot line, a millimetre
        //   wide in pieces of twenty (row PF9670).
        // - A point solve finds a common normal of the surfaces in the pair. The critical points
        //   are of the height along each pair's own direction, and where the common normal is on
        //   a corner of the pieces each pair's lies just outside it, in the next, whose own lies
        //   outside that: a lens of a ball and a cylinder at a corner of the ball's pieces (row
        //   PF9787). The solve may miss a place the critical points show.
        // perf: a few point solves for each pair whose normals may be parallel and whose rays do
        // not tell already, and eight edge solves for one with either reason, those the Prove arm
        // makes for every pair.
        let leaves = || {
            matches!(&loops, Loops::Critical { points, .. }
                if points.iter().any(|c| c.may_surround() && c.ray.is_empty()))
        };
        let holds = || !matches!(loops, Loops::Monotone { .. }) && self.common_normal(p).is_some();
        let seeding = match seeding {
            Seeding::Sampled if leaves() || holds() => Seeding::Proved,
            s => s,
        };
        let seeds = self.edges(p, &pa, &pb, &nodes, seeding, budget, stop)?;
        Ok(Ok(Some(Plan {
            pair: *p,
            loops,
            seeds,
            about: false,
        })))
    }

    /// The place in the pair where one line is normal to both surfaces, on its edges included
    /// and those within the tolerance of them ([`interior::common_normal`], a point solve: `None`
    /// is no proof that there is none). Not sought where the normals are proved nowhere parallel.
    fn common_normal(&self, p: &PiecePair) -> Option<[Point2; 2]> {
        if self.cones(p).is_some_and(|(.., apart)| apart) {
            return None;
        }
        let e = [self.found.extent(0)?, self.found.extent(1)?];
        interior::common_normal(self.surfaces, e, p, self.found.tolerance())
    }

    /// The starts of a loop about the common normal of the two surfaces in a pair set aside with
    /// no plan ([`Survey::common_normal`]; none where it holds none): on the ray from it, which a
    /// loop inside the pair crosses, and on the edges of both pieces, which one leaving it
    /// crosses. A place just past an edge of the first piece has no ray: the ray is of the piece's
    /// own formula, which past a knot is not the surface. No solve from the pieces' middles need
    /// land on either, and where the pair's search finds another curve nothing tells that a loop
    /// beside it was lost (row PF9780).
    /// Neither the place nor what a solve leaves undecided is a proof: the answer owes
    /// `Owed::InteriorStart`.
    // perf: a few point solves for each pair whose normals may be parallel, and a ray's and the
    // edges' solves, at most [`TRIAL`] boxes each, for one that holds such a place; only in the
    // search of pairs set aside.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub(super) fn loop_starts(
        &self,
        p: &PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let [sa, sb] = self.surfaces;
        let (Some([from, _]), Some(pa), Some(pb)) = (
            self.common_normal(p),
            Patch::new(sa, &p.a.uv),
            Patch::new(sb, &p.b.uv),
        ) else {
            return Ok(Vec::new());
        };
        let mut out = Vec::new();
        for on_ray in [true, false] {
            let on_piece = (p.a.uv.x_min()..=p.a.uv.x_max()).contains(&from.x)
                && (p.a.uv.y_min()..=p.a.uv.y_max()).contains(&from.y);
            if on_ray && !on_piece {
                continue;
            }
            let mut own = budget.part(TRIAL);
            let got = if on_ray {
                self.ray(p, &pa, &pb, from, &mut own, stop)
            } else {
                self.edges(p, &pa, &pb, &[], Seeding::Proved, &mut own, stop)
            };
            // Where the caller has less than the trial's units, running out is the caller's.
            budget.charge(own.charged().min(TRIAL))?;
            match got {
                Ok(seeds) => out.extend(seeds),
                Err(SsiError::Unresolved { .. } | SsiError::Budget(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(out)
    }

    /// `Ok` when every part of `pair` is proved apart by halving it (the larger piece first)
    /// down to the resolution, else `refusal`: the first part, depth first, that reaches the
    /// resolution unproved ends it, so a pair holding a contact costs one descent.
    fn apart_or(
        &self,
        pair: &PiecePair,
        refusal: SsiError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SsiError> {
        let mut stack = vec![*pair];
        while let Some(p) = stack.pop() {
            match self.split(&p, larger(&p), budget, stop) {
                Ok(children) => stack.extend(children.into_iter().rev()),
                Err(SsiError::Unresolved { .. }) => return Err(refusal),
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }

    /// The children of `pair` that are not proved apart: piece `which` halved (the other
    /// when it is at the resolution) across the uv direction it is longer in, in 3D.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where `pair` lies when neither piece can be halved;
    /// [`SsiError::Budget`] and [`SsiError::Stopped`] (one unit per child).
    fn split(
        &self,
        p: &PiecePair,
        which: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PiecePair>, SsiError> {
        for w in [which, 1 - which] {
            if let Some(out) = self.split_on(p, w, budget, stop)? {
                return Ok(out);
            }
        }
        Err(p.unresolved())
    }

    /// The children of `pair` that are not proved apart with piece `w` halved, as
    /// [`Survey::split`] halves it; `None` when that piece is at the resolution or its side
    /// does not split in `f64`.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where `pair` lies when a half's box cannot be enclosed;
    /// [`SsiError::Budget`] and [`SsiError::Stopped`] (one unit per child).
    fn split_on(
        &self,
        p: &PiecePair,
        w: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<PiecePair>>, SsiError> {
        let piece = if w == 0 { p.a } else { p.b };
        if piece.bbox.max_length() <= self.found.floor() {
            return Ok(None);
        }
        let Some(halves) = self
            .surfaces
            .get(w)
            .zip(self.found.extent(w))
            .and_then(|(s, e)| halves(s, &piece.uv, e))
        else {
            return Ok(None);
        };
        let mut out = Vec::with_capacity(2);
        for uv in halves {
            budget.charge(1)?;
            stop.check()?;
            let made = if w == 0 {
                self.found.piece_of_a(uv)
            } else {
                self.found.piece_of_b(uv)
            };
            let Some(h) = made else {
                return Err(p.unresolved());
            };
            let child = if w == 0 {
                PiecePair::new(h, p.b)
            } else {
                PiecePair::new(p.a, h)
            };
            if !self.found.apart(&child) {
                out.push(child);
            }
        }
        Ok(Some(out))
    }

    /// The children of `pair` with its larger piece (by box) halved, when that piece is more
    /// than twice the other's size, so that a halving leaves it no smaller than the other
    /// (row PF1546); `None` when it is not, or cannot be halved.
    ///
    /// A pair of a coarse piece and a fine one (a loft's span against a fitted offset's)
    /// otherwise goes to its plan, whose critical solve over the coarse piece sweeps it down
    /// to the fine piece's scale, and halves it there only for the halves to sweep again, once
    /// for every fine piece the coarse one is paired with. Evened, most parts are dropped by
    /// [`Candidates::apart`] on the way down, before any plan. A choice of route decided from
    /// the sizes alone, up front; the plans then answer the same pieces of the same surfaces.
    ///
    /// # Errors
    ///
    /// As [`Survey::split_on`].
    fn evened(
        &self,
        p: &PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<PiecePair>>, SsiError> {
        let (la, lb) = (p.a.bbox.max_length(), p.b.bbox.max_length());
        if la.max(lb) <= 2.0 * la.min(lb) {
            return Ok(None);
        }
        self.split_on(p, larger(p), budget, stop)
    }

    /// Whether the pair `h` halves, which reached the critical solve, is proved apart by halving
    /// it, trying at most `nodes` parts in all (module docs, "Apart before the solve"): every
    /// part is apart by [`Candidates::apart`] or across the pieces' common tangent plane.
    /// `Some(true)` when every part is dropped; `Some(false)` when a part cannot be split, and
    /// `None` when the next part, or the halves of this one with the parts left, would pass
    /// `nodes`: neither is a proof, and the pair is left to the solve as before. After `None`,
    /// `h` holds the parts left, this one again, so a later call with more parts goes on
    /// exactly as one call with those parts from the start would: the parts are tried in one
    /// fixed order the count only cuts short.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per part tried and per child.
    /// A part whose halves would pass `nodes` is tried again when the halving goes on, and
    /// charged again.
    fn apart_by_halving(
        &self,
        h: &mut Halving,
        nodes: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, SsiError> {
        while let Some(p) = h.parts.pop() {
            if h.tried >= nodes {
                h.parts.push(p);
                return Ok(None);
            }
            h.tried += 1;
            budget.charge(1)?;
            stop.check()?;
            if self.found.apart(&p) {
                continue;
            }
            if h.across.is_some_and(|t| self.found.apart_along(&p, t)) {
                continue;
            }
            // The parts left and this one's two halves would take more tries than are left,
            // so the pair is left to the solve unsplit (the solve answers it either way).
            if h.tried + h.parts.len() + 2 > nodes {
                h.parts.push(p);
                h.tried -= 1;
                return Ok(None);
            }
            let children = match h.across.and_then(|t| self.halves_across(&p, t)) {
                Some(c) => c,
                None => match self.split(&p, larger(&p), budget, stop) {
                    Ok(c) => c,
                    Err(SsiError::Unresolved { .. }) => return Ok(Some(false)),
                    Err(e) => return Err(e),
                },
            };
            h.parts.extend(children.into_iter().rev());
        }
        Ok(Some(true))
    }

    /// Whether a point of each piece of `pair` is found within the coincidence of the other's:
    /// Gauss-Newton on `S_A(u, v) - S_B(s, t)` from the pieces' middles (the least-norm step
    /// of the three equations in four unknowns, each step clamped into the pieces' uv), until
    /// the certified distance between the two points (interval jets, rounded up) is at most
    /// the coincidence, or a step fails to halve the residual [`PATIENCE`] times in a row, or
    /// leaves the point where it is, or after [`DESCENT`] steps. One unit per step.
    ///
    /// `true` is a proof that [`Survey::apart_by_halving`] cannot prove the pair apart: every
    /// proof of [`Candidates::apart`] and [`Candidates::apart_along`] drops a pair only when
    /// its pieces are apart by more than the coincidence in the reals, and every part halving
    /// makes holds the part of each piece that holds its point, so that part pair is never
    /// dropped. It is decided first because it costs a few jets where halving a crossing pair
    /// takes its [`APART_NODES`] tries, each a NURBS split (row SD288). `false` proves nothing:
    /// halving is raced against the trial solve ([`Survey::race`]).
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    fn meet(&self, p: &PiecePair, budget: &mut Budget, stop: &Stop) -> Result<bool, SsiError> {
        let [sa, sb] = self.surfaces;
        let tol = self.found.tolerance();
        let rects = [
            ivl_u(&p.a.uv),
            ivl_v(&p.a.uv),
            ivl_u(&p.b.uv),
            ivl_v(&p.b.uv),
        ];
        let mut x = rects.map(Ivl::mid);
        let mut last = f64::INFINITY;
        let mut slow = 0_usize;
        for _ in 0..DESCENT {
            budget.charge(1)?;
            stop.check()?;
            let (Some(pa), Some(pb)) = (
                Patch::at(sa, Point2::new(x[0], x[1])),
                Patch::at(sb, Point2::new(x[2], x[3])),
            ) else {
                return Ok(false);
            };
            let (Some(ja), Some(jb)) = (
                pa.jet(Ivl::from(x[0]), Ivl::from(x[1])),
                pb.jet(Ivl::from(x[2]), Ivl::from(x[3])),
            ) else {
                return Ok(false);
            };
            let d = ja.p - jb.p;
            if d.norm().hi <= tol {
                return Ok(true);
            }
            let f = mid(d);
            let residual = f.dot(f);
            if residual > 0.5 * last {
                slow += 1;
                if slow >= PATIENCE {
                    return Ok(false);
                }
            } else {
                slow = 0;
            }
            last = last.min(residual);
            // The Jacobian's columns: S_u, S_v, -T_s, -T_t.
            let cols = [mid(ja.su), mid(ja.sv), -mid(jb.su), -mid(jb.sv)];
            // J J^T (3 x 3, symmetric) by columns, with a Levenberg term as in `descend`.
            let [mut m0, mut m1, mut m2] = cols.iter().fold([Vec3::ZERO; 3], |[a, b, c], k| {
                [a + *k * k.x, b + *k * k.y, c + *k * k.z]
            });
            let scale = m0.x.max(m1.y).max(m2.z);
            if !(scale.is_finite() && scale > 0.0) {
                return Ok(false);
            }
            m0.x += 1e-12 * scale;
            m1.y += 1e-12 * scale;
            m2.z += 1e-12 * scale;
            let m = [m0, m1, m2].map(|c| [c.x, c.y, c.z]);
            let Some(inv) = m.inverse_of_columns() else {
                return Ok(false);
            };
            // y = (J J^T)^-1 f, step = -J^T y.
            let y = inv.map(|row| row[0] * f.x + row[1] * f.y + row[2] * f.z);
            let mut moved = false;
            for ((n, c), r) in x.iter_mut().zip(cols).zip(rects) {
                let old = *n;
                *n = (old - (c.x * y[0] + c.y * y[1] + c.z * y[2])).clamp(r.lo, r.hi);
                if !n.is_finite() {
                    return Ok(false);
                }
                moved |= (*n - old).abs() > 4.0 * f64::EPSILON * old.abs().max(1.0);
            }
            if !moved {
                return Ok(false);
            }
        }
        Ok(false)
    }

    /// The children of `pair` with one piece halved in the uv direction whose partial along
    /// `t` spreads its range along `t` most (the mean-value form's width), each child kept
    /// unless [`Candidates::apart`] drops it; `None` when no piece can be halved there.
    fn halves_across(&self, p: &PiecePair, t: Vec3) -> Option<Vec<PiecePair>> {
        let lt = lift(t);
        let mut best: Option<(f64, usize, bool)> = None;
        for (k, piece) in [p.a, p.b].iter().enumerate() {
            let s = self.surfaces.get(k)?;
            if piece.bbox.max_length() <= self.found.floor() {
                continue;
            }
            let Some(j) = Patch::new(s, &piece.uv).and_then(|pa| self.whole_jet(k, &pa, &piece.uv))
            else {
                continue;
            };
            let (du, dv) = (
                piece.uv.x_interval().length(),
                piece.uv.y_interval().length(),
            );
            for (spread, along_u) in [
                (dot(j.su, lt).mag() * du, true),
                (dot(j.sv, lt).mag() * dv, false),
            ] {
                if spread.is_finite() && best.is_none_or(|(b, _, _)| spread > b) {
                    best = Some((spread, k, along_u));
                }
            }
        }
        let (_, k, along_u) = best?;
        let piece = if k == 0 { p.a } else { p.b };
        let (lo, hi, m) = (piece.uv.min(), piece.uv.max(), piece.uv.mid());
        let halves = if along_u {
            if !(lo.x < m.x && m.x < hi.x) {
                return None;
            }
            [
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ]
        } else {
            if !(lo.y < m.y && m.y < hi.y) {
                return None;
            }
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ]
        };
        let mut out = Vec::with_capacity(2);
        for uv in halves {
            let child = if k == 0 {
                PiecePair::new(self.found.piece_of_a(uv)?, p.b)
            } else {
                PiecePair::new(p.a, self.found.piece_of_b(uv)?)
            };
            if !self.found.apart(&child) {
                out.push(child);
            }
        }
        Some(out)
    }

    /// The proof for one pair, or the piece (0 or 1) to split when there is none.
    fn loops(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Option<Loops>, usize>, SsiError> {
        let (ja, jb) = match (
            self.whole_jet(0, pa, &p.a.uv),
            self.whole_jet(1, pb, &p.b.uv),
        ) {
            (Some(ja), Some(jb)) => (ja, jb),
            (None, Some(_)) => return Ok(Err(0)),
            (Some(_), None) => return Ok(Err(1)),
            (None, None) => return Ok(Err(larger(p))),
        };
        let (na, nb) = (ja.normal(), jb.normal());
        let (ca, cb) = match (Cone::of(na), Cone::of(nb)) {
            (Some(ca), Some(cb)) => (ca, cb),
            (None, Some(_)) => return Ok(Err(0)),
            (Some(_), None) => return Ok(Err(1)),
            (None, None) => return Ok(Err(larger(p))),
        };
        // Sederberg-Meyers along the axes' cross product.
        let along = ca.axis.cross(cb.axis);
        if along.length_squared() > 0.0 {
            let d = dot(lift(along), na.cross(nb));
            if excludes_zero(d) {
                return Ok(Ok(Some(Loops::Monotone { along })));
            }
        }
        // Graphs across the axes' bisector.
        let sign = if ca.axis.dot(cb.axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let Some(e) = (ca.axis + cb.axis * sign).normalized() else {
            return Ok(Err(larger(p)));
        };
        let (e1, e2) = across(e.as_vec());
        match (graph(&ja, e1, e2), graph(&jb, e1, e2)) {
            (true, true) => {}
            (false, true) => return Ok(Err(0)),
            (true, false) => return Ok(Err(1)),
            (false, false) => return Ok(Err(larger(p))),
        }
        let across = e1.cross(e2);
        if ca.apart_from(&cb) {
            return Ok(Ok(Some(Loops::NoCritical { across })));
        }
        // Pieces either side of a straight shared side (module docs, "Apart before the solve").
        budget.charge(1)?;
        if self.found.apart_square(p) {
            return Ok(Ok(None));
        }
        // Apart by halving (module docs, "Apart before the solve", row PF700): a pair proved
        // apart has no intersection, whatever critical points the solve would find, and no
        // valley either: a valley is two points of the pieces within the coincidence, which no
        // part proved apart (by more than the coincidence) can hold.
        // A pair with a point of each piece within the coincidence of the other's cannot be
        // proved apart, so halving is not run on it; any other is raced against the trial
        // solve (row SD288).
        let met = self.meet(p, budget, stop)?;
        let start = [
            ivl_u(&p.a.uv),
            ivl_v(&p.a.uv),
            ivl_u(&p.b.uv),
            ivl_v(&p.b.uv),
        ];
        let sys = Crit::of_pair(*pa, *pb, e1, e2, start, &(ja, jb));
        let floor = self.found.floor();
        let size = p.a.bbox.max_length().max(p.b.bbox.max_length());
        let mut stalled = None;
        let raced = if met {
            None
        } else {
            match self.race(p, e.as_vec(), &sys, start, &mut stalled, budget, stop)? {
                Raced::Apart => return Ok(Ok(None)),
                Raced::Trial(tried, past) => Some((tried, past)),
            }
        };
        if let Some(c) = self.valley(p, pa, pb, [&ca, &cb], budget, stop)? {
            return Ok(Ok(Some(Loops::Critical {
                across,
                points: vec![c],
            })));
        }
        let (tried, past) = if let Some(t) = raced {
            t
        } else {
            // The trial solve (module docs, "Apart before the solve"); where the caller has less
            // than the trial's units, running out is the caller's.
            let mut trial = budget.part(TRIAL);
            let tried = self.critical_roots(&sys, start, &mut stalled, &mut trial, stop);
            budget.charge(trial.charged().min(TRIAL))?;
            let past = matches!(tried, Err(SsiError::Budget(_)));
            (tried, past)
        };
        let roots = match tried {
            Err(SsiError::Budget(_)) if past => {
                // Pieces larger than the gap at a critical point the search finds cannot be
                // proved apart by their boxes, so the pair is halved (module docs, "Split
                // before the sweep").
                if let Some(gap) = self.critical_gap(&sys, &start, budget, stop)?
                    && size > gap.max(floor)
                {
                    return Ok(Err(larger(p)));
                }
                match self.swept(&sys, start, &mut stalled, budget, stop) {
                    Err(SsiError::Unresolved { .. })
                        if stalled.is_some_and(|gap: f64| size > gap.max(floor)) =>
                    {
                        return Ok(Err(larger(p)));
                    }
                    r => r?,
                }
            }
            // A stalled box whose critical points are proved off the intersection, in pieces
            // larger than that gap (module docs, "A crest off the intersection", row PF2285).
            Err(SsiError::Unresolved { .. })
                if stalled.is_some_and(|gap: f64| size > gap.max(floor)) =>
            {
                return Ok(Err(larger(p)));
            }
            r => r?,
        };
        if roots.is_empty() {
            return Ok(Ok(Some(Loops::NoCritical { across })));
        }
        let tol = self.found.tolerance();
        let mut points = Vec::with_capacity(roots.len());
        for r in roots {
            let Some(c) = classify(&sys, &r, tol) else {
                return Ok(Err(larger(p)));
            };
            points.push(c);
        }
        Ok(Ok(Some(Loops::Critical { across, points })))
    }

    /// Halving and the trial solve of `pair` raced (module docs, "Apart before the solve", row
    /// SD288): in rounds `k = 1, 2, 4, ...`, [`Survey::apart_by_halving`] up to `k` tries in
    /// all, then the critical solve up to `k` boxes in all ([`solve::roots_going_on`]), each
    /// going on from where its last round stopped; once halving has failed at its
    /// [`APART_NODES`] tries, the solve has the rest of its whole [`TRIAL`]. [`Raced::Apart`]
    /// when halving proves the pair apart; else the solve's outcome, as the trial's, once it
    /// has one: its roots, which answer the pair, or a refusal or [`TRIAL`] boxes spent, after
    /// which halving is tried to its last try before the outcome is kept. Both methods search
    /// in a fixed order the budget only cuts short, so a run that answers answers as one run
    /// on the whole budget would: what the race keeps is what either method alone gives.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: every unit of every round is charged.
    #[allow(clippy::too_many_arguments)]
    fn race(
        &self,
        pair: &PiecePair,
        bisector: Vec3,
        sys: &Crit<'_>,
        start: [Ivl; 4],
        stalled: &mut Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Raced, SsiError> {
        // perf: each method goes on from where its last round stopped, so the race costs at
        // most about twice the cheaper method's own cost (plus the part a halving round puts
        // back), against the sum of both when one runs first (row SD288).
        let mut halving = Some(Halving::new(pair, bisector));
        let mut solving = Solving::new(start);
        // The boxes the solve has taken in earlier rounds.
        let mut spent = 0;
        let mut k: u64 = 1;
        loop {
            if let Some(h) = &mut halving {
                let nodes = usize::try_from(k).map_or(APART_NODES, |k| k.min(APART_NODES));
                match self.apart_by_halving(h, nodes, budget, stop)? {
                    Some(true) => return Ok(Raced::Apart),
                    Some(false) => halving = None,
                    None if nodes == APART_NODES => halving = None,
                    None => {}
                }
            }
            let n = if halving.is_some() {
                k.min(TRIAL)
            } else {
                TRIAL
            };
            // Where the caller has less than the round's units, running out is the caller's.
            let mut trial = budget.part(n - spent);
            let tried = self.critical_roots_going_on(&mut solving, sys, stalled, &mut trial, stop);
            budget.charge(trial.charged().min(n - spent))?;
            let out = matches!(tried, Err(SsiError::Budget(_)));
            if out && n < TRIAL {
                spent = n;
                k *= 2;
                continue;
            }
            if let Some(h) = &mut halving
                && tried.is_err()
                && self.apart_by_halving(h, APART_NODES, budget, stop)? == Some(true)
            {
                return Ok(Raced::Apart);
            }
            return Ok(Raced::Trial(tried, out));
        }
    }

    /// The critical system's roots over `start`, as [`solve::roots`]; a box at the resolution
    /// that the solve cannot decide is refused as there, with `stalled` set to a lower bound of
    /// the gap `|S_A - S_B|` over it when that bound is above the tolerance (module docs, "A
    /// crest off the intersection"). The bound is read from the box alone: no other box is
    /// solved and the refusal is kept.
    fn critical_roots(
        &self,
        sys: &Crit<'_>,
        start: [Ivl; 4],
        stalled: &mut Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<ProvedRoot<4>>, SsiError> {
        self.critical_roots_going_on(&mut Solving::new(start), sys, stalled, budget, stop)
    }

    /// [`Survey::critical_roots`] carried on from where `solving` stopped
    /// ([`solve::roots_going_on`]).
    fn critical_roots_going_on(
        &self,
        solving: &mut Solving<4>,
        sys: &Crit<'_>,
        stalled: &mut Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<ProvedRoot<4>>, SsiError> {
        let tol = self.found.tolerance();
        *stalled = None;
        solve::roots_going_on(solving, sys, self.found.floor(), budget, stop, |x, _| {
            *stalled = sys.jets(x).and_then(|(a, b)| {
                let gap = (a.p - b.p).norm().lo;
                (gap.is_finite() && gap > tol).then_some(gap)
            });
            Ok(None)
        })
    }

    /// [`Survey::critical_roots`] of a pair past its trial, with [`Survey::apart_by_rulings`]
    /// asked once the sweep has taken [`SWEEP`] boxes without an answer. The sweep goes on
    /// from where it stopped, so what it answers is what one run gives.
    fn swept(
        &self,
        sys: &Crit<'_>,
        start: [Ivl; 4],
        stalled: &mut Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<ProvedRoot<4>>, SsiError> {
        let mut solving = Solving::new(start);
        // Where the caller has less than the sweep's part, running out is the caller's.
        let mut part = budget.part(SWEEP);
        let tried = self.critical_roots_going_on(&mut solving, sys, stalled, &mut part, stop);
        budget.charge(part.charged().min(SWEEP))?;
        if !matches!(tried, Err(SsiError::Budget(_))) {
            return tried;
        }
        // perf: at most RULINGS boxes on top of the SWEEP taken, a sixteenth, where it proves nothing.
        if self.apart_by_rulings(sys, start, budget, stop)? {
            return Ok(Vec::new());
        }
        self.critical_roots_going_on(&mut solving, sys, stalled, budget, stop)
    }

    /// Whether two cones or cylinders are proved to have no critical point over `start`, in at
    /// most [`RULINGS`] boxes (module docs, "Whole rulings beside the sweep"). `false` proves
    /// nothing. Both pieces are graphs across one direction, so no radius over them is 0.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per box.
    fn apart_by_rulings(
        &self,
        sys: &Crit<'_>,
        start: [Ivl; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let ruled = |s: &&Surface| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
        if !self.surfaces.iter().all(ruled) {
            return Ok(false);
        }
        let mut stack = vec![start];
        for _ in 0..RULINGS {
            let Some(x) = stack.pop() else {
                return Ok(true);
            };
            budget.charge(1)?;
            stop.check()?;
            let m = x.map(Ivl::mid);
            // The normals' two equations at one height of each piece: another scales them only.
            let [u, _, s, _] = x;
            let one = [u, Ivl::from(m[1]), s, Ivl::from(m[3])];
            let (Some(at), Some(normals), Some(over)) =
                (sys.over(&m.map(Ivl::from)), sys.over(&one), sys.over(&x))
            else {
                return Ok(false);
            };
            // The offset square to the first surface's ruling in the plane of `e1` and `e2`,
            // which neither ruling moves much.
            let [_, [a1, a2, ..], ..] = at.columns;
            let square = [-a2.mid(), a1.mid(), 0.0, 0.0];
            if normals.f.iter().skip(2).any(|f| excludes_zero(*f))
                || [[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 0.0]]
                    .iter()
                    .any(|r| solve::apart_by(r, &at, &normals, &m, &one))
                || over.f.iter().any(|f| excludes_zero(*f))
                || solve::apart_by(&square, &at, &over, &m, &x)
            {
                continue;
            }
            // Across the rulings only.
            let halves = solve::halve_by(&x, |i, side| {
                (i % 2 == 0).then(|| over.columns.get(i).map(|c| solve::reach(side, c)))?
            });
            let Some([lo, hi]) = halves else {
                return Ok(false);
            };
            stack.push(hi);
            stack.push(lo);
        }
        Ok(stack.is_empty())
    }

    /// A lower bound of the gap `|S_A - S_B|` at a critical point the search finds from the
    /// middle of the pair, when it is above the tolerance (module docs, "Split before the
    /// sweep"); `None` when the search finds none, or one within the tolerance (a contact,
    /// left to the solve as before). One unit per step of the search.
    fn critical_gap(
        &self,
        sys: &Crit<'_>,
        start: &[Ivl; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, SsiError> {
        let Some(x) = descend(sys, start, budget, stop)? else {
            return Ok(None);
        };
        let Some((a, b)) = sys.jets(&x.map(Ivl::from)) else {
            return Ok(None);
        };
        let gap = (a.p - b.p).norm().lo;
        Ok((gap.is_finite() && gap > self.found.tolerance()).then_some(gap))
    }

    /// The valley of a pair (module docs, "Valleys"), or `None` when none is proved: the
    /// critical solve then runs.
    fn valley(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        cones: [&Cone; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Critical>, SsiError> {
        // The pieces in an order fixed by their boxes, not by the operands': the search, the
        // proof and the point are then the same bits under a swap.
        let swap = before(&p.b.bbox, &p.a.bbox);
        let [ca, cb] = cones;
        let (pf, ps, uf, us, cf, cs) = if swap {
            (pb, pa, &p.b.uv, &p.a.uv, cb, ca)
        } else {
            (pa, pb, &p.a.uv, &p.b.uv, ca, cb)
        };
        let sign = if cf.axis.dot(cs.axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let Some(e) = (cf.axis + cs.axis * sign).normalized() else {
            return Ok(None);
        };
        let (e1, e2) = across(e.as_vec());
        let start = [ivl_u(uf), ivl_v(uf), ivl_u(us), ivl_v(us)];
        let (kf, ks) = if swap { (1, 0) } else { (0, 1) };
        let sys = match (self.whole_jet(kf, pf, uf), self.whole_jet(ks, ps, us)) {
            (Some(jf), Some(js)) => Crit::of_pair(*pf, *ps, e1, e2, start, &(jf, js)),
            _ => Crit::new(*pf, *ps, e1, e2),
        };
        // No valley where an equation excludes 0 over the whole pair: the solve drops it in
        // its first box. One unit, as the solve's box.
        budget.charge(1)?;
        if sys
            .over(&start)
            .is_none_or(|en| en.f.iter().any(|f| excludes_zero(*f)))
        {
            return Ok(None);
        }
        let Some(x) = descend(&sys, &start, budget, stop)? else {
            return Ok(None);
        };
        // A contact: the two points within the coincidence.
        let Some((a, b)) = sys.jets(&x.map(Ivl::from)) else {
            return Ok(None);
        };
        let gap = (a.p - b.p).norm();
        if gap.hi.partial_cmp(&self.found.tolerance()) == Some(core::cmp::Ordering::Greater)
            || !gap.hi.is_finite()
        {
            return Ok(None);
        }
        // The box around it at the resolution: each side the floor over its partial's length.
        let floor = self.found.floor();
        let reach = |len: Ivl| 0.5 * floor / len.hi;
        let [x0, x1, x2, x3] = x;
        let [s0, s1, s2, s3] = start;
        let side = |m: f64, r: f64, within: Ivl| -> Option<Ivl> {
            (r.is_finite() && r > 0.0)
                .then(|| Ivl::new((m - r).max(within.lo), (m + r).min(within.hi)))
        };
        let (Some(b0), Some(b1), Some(b2), Some(b3)) = (
            side(x0, reach(a.su.norm()), s0),
            side(x1, reach(a.sv.norm()), s1),
            side(x2, reach(b.su.norm()), s2),
            side(x3, reach(b.sv.norm()), s3),
        ) else {
            return Ok(None);
        };
        let around = [b0, b1, b2, b3];
        // The solve could neither drop that box nor prove a root in it: no equation excludes
        // 0, and the relative form (whose determinant is the Jacobian's, up to factors that
        // the graph test keeps from 0) is singular within its bound.
        let Some(en) = sys.over(&around) else {
            return Ok(None);
        };
        if en.f.iter().any(|f| excludes_zero(*f)) {
            return Ok(None);
        }
        let Some((ja, jb)) = sys.jets(&around) else {
            return Ok(None);
        };
        let [q11, q12, q22] = relative_form(&ja, &jb, lift(e1), lift(e2));
        if excludes_zero(q11 * q22 - q12 * q12) {
            return Ok(None);
        }
        let flat = ![q11, q12, q22].into_iter().any(excludes_zero);
        // The form at the point alone (the box's bound holds 0): indefinite there when its
        // determinant's enclosure is below 0, the crossing directions the pin's singular point
        // split reads (`split_curves_at_singular_points`, the null lines of the forms'
        // difference) existing at the point.
        let crossing = !flat && {
            let [p11, p12, p22] = relative_form(&a, &b, lift(e1), lift(e2));
            (p11 * p22 - p12 * p12).hi < 0.0
        };
        // A flat valley whose critical points lie in a box within a touch's reach is a touch
        // (module docs, "Flat contacts", row PF1072).
        let confined = if flat {
            let size = p.a.bbox.max_length().max(p.b.bbox.max_length());
            let lens = Lens {
                sys: &sys,
                start,
                x,
                at: (a, b),
                reach: (self.found.tolerance() * size).sqrt(),
            };
            self.confined(p, pa, pb, &lens, budget, stop)?
        } else {
            None
        };
        let (pf_at, ps_at) = (a.mid(), b.mid());
        let (uv_f, uv_s) = (Point2::new(x0, x1), Point2::new(x2, x3));
        let (kind, depth, box4, lens) = match confined {
            Some((u, depth)) => (CriticalKind::Touch, depth, u, true),
            None => (CriticalKind::Valley { flat }, gap.hi, around, false),
        };
        let [b0, b1, b2, b3] = box4;
        let (uv, enclosure) = if swap {
            ([uv_s, uv_f], [b2, b3, b0, b1])
        } else {
            ([uv_f, uv_s], box4)
        };
        Ok(Some(Critical {
            point: pf_at + (ps_at - pf_at) * 0.5,
            uv,
            gap: Length::from_mm(round_up(depth)),
            kind,
            ray: Vec::new(),
            enclosure,
            lens,
            crossing: crossing && !lens,
        }))
    }

    /// The box around a flat valley that holds every critical point of the pair, with the
    /// lens depth it bounds (module docs, "Flat contacts"); `None` where the box's depth
    /// exceeds the coincidence, a critical point lies outside it or is undecided there, or an
    /// edge of the pair meets the other piece.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: the shell's solves (at most
    /// [`CONFINE`] boxes) and the edges' are charged.
    fn confined(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        lens: &Lens<'_, '_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([Ivl; 4], f64)>, SsiError> {
        let Some((u, depth)) = lens.depth() else {
            return Ok(None);
        };
        if depth > self.found.tolerance() {
            return Ok(None);
        }
        // The edges first: a curve of contacts that leaves the pair meets them, and their
        // solves are one dimension fewer than the shell's.
        match self.edges(p, pa, pb, &[], Seeding::Proved, budget, stop) {
            Ok(seeds) if seeds.is_empty() => {}
            Ok(_) | Err(SsiError::Unresolved { .. }) => return Ok(None),
            Err(e) => return Err(e),
        }
        let floor = self.found.floor();
        // One budget of CONFINE boxes for the whole shell; where the caller has less, running out
        // is the caller's, by the charge after it.
        let mut shell_budget = budget.part(CONFINE);
        let mut decided = true;
        for slab in shell(&lens.start, &u) {
            match solve::roots(lens.sys, slab, floor, &mut shell_budget, stop) {
                Ok(r) if r.is_empty() => {}
                Ok(_) | Err(SsiError::Unresolved { .. } | SsiError::Budget(_)) => {
                    decided = false;
                    break;
                }
                Err(e) => {
                    budget.charge(shell_budget.charged())?;
                    return Err(e);
                }
            }
        }
        budget.charge(shell_budget.charged())?;
        if !decided {
            return Ok(None);
        }
        Ok(Some((u, depth)))
    }

    /// The seeds on the pieces' edges, in order (module docs), one place once for each edge it is
    /// on ([`Self::planned`] keeps one); under [`Seeding::Sampled`] on the edges along the
    /// extents' rims only.
    #[allow(clippy::too_many_arguments)]
    fn edges(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        nodes: &[([Ivl; 4], Point3)],
        seeding: Seeding,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let mut out: Vec<Seed> = Vec::new();
        for (surface, (own, other), (ou, ov)) in [
            (0, (pa, pb), (&p.a.uv, &p.b.uv)),
            (1, (pb, pa), (&p.b.uv, &p.a.uv)),
        ] {
            for side in [Side::ULow, Side::UHigh, Side::VLow, Side::VHigh] {
                let (along_u, fixed, range) = match side {
                    Side::ULow => (false, ou.min().x, ivl_v(ou)),
                    Side::UHigh => (false, ou.max().x, ivl_v(ou)),
                    Side::VLow => (true, ou.min().y, ivl_u(ou)),
                    Side::VHigh => (true, ou.max().y, ivl_u(ou)),
                };
                let sys = Iso::new(*own, along_u, fixed, *other);
                let start = [range, ivl_u(ov), ivl_v(ov)];
                let (floor, tol) = (self.found.floor(), self.found.tolerance());
                let size = p.a.bbox.max_length().max(p.b.bbox.max_length());
                // The nodes on this edge's line, each as a root of the edge's system: only on
                // an edge inside the surface's extent (a knot line or a halving). On a rim the
                // edge's roots beside a node are where its arms leave the extent, the rim seeds
                // the march ends them at, and are kept.
                let inner = self.found.extent(surface).is_some_and(|e| {
                    let (lo, hi) = if along_u {
                        (e.y_min(), e.y_max())
                    } else {
                        (e.x_min(), e.x_max())
                    };
                    lo < fixed && fixed < hi
                });
                // perf: PF3757, the sampled arm leaves the inner edges' certified solves (28.7%
                // of F24's boolean under Sample with the rest of the survey) to the pin's local
                // solve from the pair's middles.
                if inner && seeding == Seeding::Sampled {
                    continue;
                }
                let on_edge: Vec<([Ivl; 3], Point3)> = nodes
                    .iter()
                    .filter(|_| inner)
                    .filter_map(|(e, at)| Some((node_on_edge(e, surface, along_u, fixed)?, *at)))
                    .collect();
                let mut at_node: Vec<[Ivl; 3]> = Vec::new();
                let mut parted: Vec<([Ivl; 3], Vec<[Ivl; 3]>)> = Vec::new();
                let mut runs = Runs::new((tol * size.max(self.found.length())).sqrt());
                let touch = |x: &[Ivl; 3], budget: &mut Budget| {
                    // A box at the resolution whose line lies within `NEAR` coincidences of a
                    // node the critical solve proved on the edge (row PF3656: a saddle's node
                    // on a knot line, the edge's double root there, or the two near roots of
                    // branches passing within the coincidence): its roots are taken as the
                    // node's arms, which the march leaves the node along, so the node stands
                    // for the box and no seed is taken from it. A crossing there is within
                    // `NEAR` coincidences of the node, where the march takes an end as at it
                    // ([`super::march::NEAR`]).
                    let reach = march::NEAR * tol;
                    let near = |at: Point3| {
                        sys.curve_jet(x[0])
                            .is_some_and(|c| within_of(c.p, at, reach))
                    };
                    if let Some((n, at)) = on_edge.iter().find(|(_, at)| near(*at)) {
                        at_node.push(*n);
                        // The node stands for the whole box about it whose images on both
                        // surfaces lie within the same reach ([`Iso::node_region`]), so the
                        // solve skips the other boxes there rather than halving each down to
                        // the floor to be taken here one by one.
                        // perf: an edge solve that refused here on main (the pair then taken
                        // whole) now finishes and the march leaves the node: +24.3% on
                        // cyl_torus `a_square_pair_at_its_node_gap_...` (SD428).
                        return Ok(Some(ProvedRoot {
                            root: *n,
                            region: sys.node_region(n, x, *at, reach),
                        }));
                    }
                    let sizes = [tol, size];
                    let decided =
                        sys.floor_box(x, &start, floor, sizes, &mut runs, budget, stop)?;
                    Ok(decided.map(|d| {
                        if !d.crossings.is_empty() {
                            parted.push((d.at.root, d.crossings));
                        }
                        d.at
                    }))
                };
                let found = solve::roots_deciding(&sys, start, floor, budget, stop, touch)?;
                for r in found {
                    // The node is no seed: the march leaves it from the plan's node.
                    if at_node.iter().any(|n| meets(n, &r.root)) {
                        continue;
                    }
                    let site = Site::Edge { surface, side };
                    // A touch the line dips past is its crossings (module docs, "Edge touches").
                    let crossings = parted
                        .iter()
                        .filter(|(at, _)| *at == r.root)
                        .flat_map(|(_, c)| c);
                    let before = out.len();
                    out.extend(crossings.filter_map(|&root| {
                        let region = r.region;
                        sys.seed(&ProvedRoot { root, region }, surface, site)
                    }));
                    if out.len() == before {
                        out.extend(sys.seed(&r, surface, site));
                    }
                }
            }
        }
        Ok(out)
    }

    /// The seeds on the ray from `from` along the first surface's `u` to its piece's edge.
    fn ray(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        from: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let [u, v] = [from.x, from.y];
        let end = p.a.uv.max().x;
        if u.partial_cmp(&end) != Some(core::cmp::Ordering::Less) {
            return Ok(Vec::new());
        }
        let sys = Iso::new(*pa, true, v, *pb);
        let start = [Ivl::new(u, end), ivl_u(&p.b.uv), ivl_v(&p.b.uv)];
        let mut out = Vec::new();
        for r in solve::roots(&sys, start, self.found.floor(), budget, stop)? {
            out.extend(sys.seed(&r, 0, Site::Ray));
        }
        Ok(out)
    }
}

impl Critical {
    /// Whether it is a touch at the deepest point of a thin lens: a loop of the pair
    /// surrounds it, no deeper than its gap (module docs, "Classified critical points").
    /// When a traced loop surrounds it all the same, that loop leaves the pair, and the
    /// loop is answered instead.
    #[must_use]
    pub const fn lens(&self) -> bool {
        self.lens
    }

    /// The Sample arm's reading of a valley of order 2 whose relative form at its point is
    /// indefinite (row PF3963): a crossing node, as the pin's traces pass through it and are
    /// split there (`split_curves_at_singular_points`), whose arms the march traces from it. `None` for every other point. The box's form is singular
    /// within its bound, so the crossing is sampled at the point: the answer owes
    /// `Owed::SampledNode`.
    #[must_use]
    pub(super) fn sampled_node(&self) -> Option<Self> {
        (self.kind == CriticalKind::Valley { flat: false } && self.crossing).then(|| Self {
            kind: CriticalKind::Node,
            crossing: false,
            ..self.clone()
        })
    }

    /// Whether a loop can surround it (it is given a ray).
    #[must_use]
    pub fn may_surround(&self) -> bool {
        matches!(
            self.kind,
            CriticalKind::Extremum { crossing: true } | CriticalKind::Degenerate
        )
    }
}

/// A normal cone: an axis and a lower bound of the cosine of its half-angle (positive: the
/// half-angle is under 90 degrees).
struct Cone {
    axis: Vec3,
    cos: f64,
}

impl Cone {
    /// The cone of the normal box `n`: its middle direction, and `(axis . n)_lo / (|axis| |n|)_hi`
    /// rounded down. `None` when that is not positive.
    fn of(n: Vec3<Ivl>) -> Option<Self> {
        let axis = mid(n).normalized()?.as_vec();
        let a = lift(axis);
        let num = dot(a, n);
        let den = Ivl::from(a.norm().hi) * Ivl::from(n.norm().hi);
        if num.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !den.is_finite() {
            return None;
        }
        let cos = (Ivl::from(num.lo) / Ivl::from(den.hi)).lo;
        (cos > 0.0).then_some(Self { axis, cos })
    }

    /// Whether no direction of this cone is parallel to one of `o` or its opposite: the
    /// angle between the axes (folded to at most 90 degrees) exceeds the sum of the
    /// half-angles, `|cos theta|_hi < (c_a c_b - s_a s_b)_lo` with `s = sqrt(1 - c^2)`
    /// rounded up.
    fn apart_from(&self, o: &Self) -> bool {
        let (a, b) = (lift(self.axis), lift(o.axis));
        let cos_theta = (dot(a, b) / (a.norm() * b.norm())).mag();
        let one = Ivl::from(1.0);
        let (ca, cb) = (Ivl::from(self.cos), Ivl::from(o.cos));
        let sa = (one - ca * ca).sqrt();
        let sb = (one - cb * cb).sqrt();
        let bound = (ca * cb - sa * sb).lo;
        cos_theta.is_finite() && cos_theta < bound
    }
}

/// The pair's piece with the larger box (0 or 1).
fn larger(p: &PiecePair) -> usize {
    usize::from(p.a.bbox.max_length() < p.b.bbox.max_length())
}

/// The two parts of a piece across the uv direction it is longer in, in 3D (by the first
/// partials' magnitudes at its middle; by uv width where they cannot be enclosed). A curve
/// along a cut lies on an edge of both parts, where no edge solve isolates its seeds, and
/// curves along a patch's middle are common (row PF961), so the cuts are kept off it: a
/// piece holding the point [`OFF_MIDDLE`] of the way across `whole` (the surface's extent in
/// the survey) strictly inside is cut there, and every other piece at its middle. The cuts
/// are then the middles of the two parts of the extent either side of that point: off the
/// extent's middle and its dyadic fractions, and still nested alike on two surfaces over
/// matching extents (a fixed fraction of every piece leaves no such grid, and the pairs
/// along a shared edge doubled). `None` when the cut does not split the side in `f64`.
fn halves(s: &Surface, uv: &Extent2d, whole: &Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi, m) = (uv.min(), uv.max(), uv.mid());
    let (wlo, whi) = (whole.min(), whole.max());
    // perf: SD58 (PF961): the moved grid costs some surveys more pieces (turned-back
    // shared-edge walls at back 1e-4: 592k -> 1.44M units; others fell, 1.18M -> 721k at -1e-4).
    // The point off the extent's middle where it lies strictly inside `a..b`, else the middle.
    let cut = |a: f64, b: f64, wa: f64, wb: f64| {
        let p = (1.0 - OFF_MIDDLE) * wa + OFF_MIDDLE * wb;
        if a < p && p < b { p } else { 0.5 * (a + b) }
    };
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    let speed = Patch::new(s, uv)
        .and_then(|p| p.jet(Ivl::from(m.x), Ivl::from(m.y)))
        .map(|j| (j.su.norm().hi, j.sv.norm().hi))
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .unwrap_or((1.0, 1.0));
    if speed.0 * du >= speed.1 * dv {
        let c = cut(lo.x, hi.x, wlo.x, whi.x);
        (lo.x < c && c < hi.x).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, c, hi.y),
                Extent2d::from_bounds(c, lo.y, hi.x, hi.y),
            ]
        })
    } else {
        let c = cut(lo.y, hi.y, wlo.y, whi.y);
        (lo.y < c && c < hi.y).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, c),
                Extent2d::from_bounds(lo.x, c, hi.x, hi.y),
            ]
        })
    }
    .and_then(|[a, b]| Some([a?, b?]))
}

/// Two directions spanning the plane across `e` (any two, as long as they are independent;
/// the proofs use them as given).
fn across(e: Vec3) -> (Vec3, Vec3) {
    let (x, y, z) = (e.x.abs(), e.y.abs(), e.z.abs());
    let pick = if x <= y && x <= z {
        Vec3::X
    } else if y <= z {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let e1 = e
        .cross(pick)
        .normalized()
        .map_or(pick, scx_num::math::UnitVec3::as_vec);
    (e1, e.cross(e1))
}

/// Whether `π [S_u S_v]` is a regular interval matrix over the jet's box: the projection of
/// the piece onto the plane of `e1`, `e2` is injective (module docs).
fn graph(j: &Jet, e1: Vec3, e2: Vec3) -> bool {
    let (a, b) = (lift(e1), lift(e2));
    let det = dot(a, j.su) * dot(b, j.sv) - dot(a, j.sv) * dot(b, j.su);
    excludes_zero(det)
}

/// The most steps of the valley search ([`descend`]). A bound on a search, not on a proof:
/// a search that stops short proves nothing and the critical solve runs as before.
const DESCENT: usize = 64;

/// The direction from the second piece's box to the first's within the pieces' common
/// tangent plane (`bisector`, the bisector of the axes of their normal cones, taken out),
/// unit; `None` when the boxes lie mostly along it (one piece above the other: the slabs
/// across the normals are the proof there).
fn across_plane(p: &PiecePair, bisector: Vec3) -> Option<Vec3> {
    let d = p.a.bbox.mid() - p.b.bbox.mid();
    let t = d - bisector * d.dot(bisector);
    if t.length_squared() < 0.25 * d.length_squared() {
        return None;
    }
    Some(t.normalized()?.as_vec())
}

/// A halving of a pair in progress ([`Survey::apart_by_halving`]): the parts left, the last tried first.
struct Halving {
    /// The direction within the pieces' common tangent plane between them, if any.
    across: Option<Vec3>,
    /// The parts not yet tried, the next on top.
    parts: Vec<PiecePair>,
    /// The parts tried so far.
    tried: usize,
}

impl Halving {
    /// The halving of `pair` about the bisector of its normal cones, no part tried.
    fn new(pair: &PiecePair, bisector: Vec3) -> Self {
        Self {
            across: across_plane(pair, bisector),
            parts: vec![*pair],
            tried: 0,
        }
    }
}

/// What [`Survey::race`] settled.
enum Raced {
    /// Halving proved the pair apart.
    Apart,
    /// The trial solve's outcome, and whether it spent its whole [`TRIAL`] (past it).
    Trial(Result<Vec<ProvedRoot<4>>, SsiError>, bool),
}

/// The most parts [`Survey::apart_by_halving`] tries before leaving a pair to the critical
/// solve.
const APART_NODES: usize = 64;

/// The boxes the critical solve may take on a pair before [`Survey::apart_by_halving`] is
/// tried (module docs, "Apart before the solve"): above all but a few solves of a pair that
/// crosses (5 of about 1,300 in the survey tests take more), far below a sweep to the
/// resolution (thousands to hundreds of thousands).
const TRIAL: u64 = 256;

/// The most work units one survey spends on its pairs, whatever the caller's budget (whose
/// default is no limit): past them the pair of surfaces is refused at the part being examined
/// ([`SsiError::Ceiling`], row PF7135). Two surfaces a hair apart and nearly parallel are
/// halved down to their gap, which takes `(size / gap)^2` parts, and every piece made is kept
/// ([`Candidates::piece_of_a`]), so the limit bounds the memory too. A stop for a search that
/// is not getting there, not a tolerance: it refuses, and never changes an answer.
///
/// Chosen, not derived: the most the full check grants a pair of faces (`PAIR_WORK` in
/// `scx-check`, row PF6737), so no survey the check would let run is stopped here. A valid
/// swept body's check needs over 2^22.
pub const SURVEY_WORK: u64 = 1 << 24;

/// The boxes a sweep past its trial takes before the pair is halved across its rulings alone
/// (module docs, "Whole rulings beside the sweep"): sixteen times what that may take.
const SWEEP: u64 = RULINGS << 4;

/// The most boxes [`Survey::apart_by_rulings`] takes. It takes some 25 more for each halving of
/// the offset between the rulings: 423 at a turn of 3e-5, 627 at 1e-6.
const RULINGS: u64 = 1 << 10;

/// The most boxes the critical solve outside a flat valley's box may take (module docs, "Flat
/// contacts"): past it the valley's refusal stands. An isolated contact of order 4 in a pair of
/// Bézier pieces takes about 6000; a line of such contacts sweeps along the line to the
/// resolution, which no box isolates, and would take the caller's whole budget.
const CONFINE: u64 = 1 << 14;

/// The most steps [`Iso::beside_bound`] takes, those halved among them. A wall bent at 60 needs
/// some 20 over a reach of 0.25; past it the run itself is measured, box by box.
const BESIDE: usize = 64;

/// Steps in a row that may fail to halve the residual before [`descend`] stops.
const PATIENCE: usize = 3;

/// The damping a [`descend`] search starts with, and the factor it is multiplied by after a
/// step that does not lower the residual and divided by after one that does: Marquardt's
/// scheme as Numerical Recipes gives it (§15.5, `λ = 0.001`, factor 10). A search setting,
/// not a tolerance: it decides how fast the search moves, never what the proof accepts.
const DAMPING: f64 = 1e-3;

/// See [`DAMPING`].
const DAMPING_FACTOR: f64 = 10.0;

/// The critical system at `x` as numbers: the middles of its values and of its columns.
fn crit_at(sys: &Crit<'_>, x: &[f64; 4]) -> Option<([f64; 4], [[f64; 4]; 4], bool)> {
    let e = sys.over(&x.map(Ivl::from))?;
    let zero = e.f.iter().all(|f| !excludes_zero(*f));
    Some((e.f.map(Ivl::mid), e.columns.map(|c| c.map(Ivl::mid)), zero))
}

/// Levenberg-Marquardt on the critical system from the middle of `start`, bounded to it
/// (module docs, "Valleys", row PF4203). Its equations are in different units (two lengths,
/// two products of three derivatives), so each is weighed once, at the start, by the inverse
/// length of its row of the Jacobian whose columns are scaled to unit length: the residual
/// then reads each equation in the same measure, and the step is not taken for the largest
/// one alone. Marquardt's damping (each diagonal entry of the normal matrix raised by
/// `λ` times itself) keeps the step independent of the variables' scales, which differ by
/// orders of magnitude between a cone's angle and its height. A step that does not lower the
/// residual is not taken and the damping grows ([`DAMPING`]); one that does is taken and the
/// damping falls. A variable at a side of `start` whose descent leaves it is held there for
/// the step (the active set of a bound-constrained search) and the step is solved for the
/// others, so a contact on a side of the pieces (two faces meeting tangentially along their
/// common edge) is reached along that side, not lost in a corner where clamping each
/// coordinate would stop it.
///
/// It stops at a point where every equation's enclosure holds 0 (a zero to rounding), after
/// [`PATIENCE`] steps in a row that fail to halve the residual, at a step that leaves the
/// point where it is (to a few ulps), or after [`DESCENT`] steps; `None` when the system
/// cannot be evaluated at the start. One unit of the budget per evaluation. It proves
/// nothing: its callers judge the point.
fn descend(
    sys: &Crit<'_>,
    start: &[Ivl; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 4]>, SsiError> {
    let dot4 = |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut x = start.map(Ivl::mid);
    budget.charge(1)?;
    let Some((f, columns, zero)) = crit_at(sys, &x) else {
        return Ok(None);
    };
    if zero {
        return Ok(Some(x));
    }
    // Each equation's weight: the inverse length of its row once the columns are unit.
    let lengths = columns.map(|c| dot4(c, c).sqrt());
    let mut weight = [0.0_f64; 4];
    for (i, w) in weight.iter_mut().enumerate() {
        let row = columns
            .iter()
            .zip(lengths)
            .map(|(c, l)| c.get(i).map_or(0.0, |v| v / l))
            .filter(|v| v.is_finite())
            .map(|v| v * v)
            .sum::<f64>()
            .sqrt();
        if !row.is_finite() {
            return Ok(None);
        }
        // An equation no variable moves at the start (a plane's normal along a cylinder's
        // rulings: 0 all along them) cannot be lowered by any step, and is not weighed.
        *w = if row > 0.0 { row.recip() } else { 0.0 };
    }
    let weigh = |f: [f64; 4]| -> [f64; 4] {
        let mut out = f;
        for (o, w) in out.iter_mut().zip(weight) {
            *o *= w;
        }
        out
    };
    let (mut f, mut columns) = (weigh(f), columns.map(weigh));
    let mut residual = dot4(f, f);
    let mut damping = DAMPING;
    let mut slow = 0_usize;
    for _ in 1..DESCENT {
        stop.check()?;
        let g = columns.map(|c| dot4(c, f));
        // Held: at a side, with the descent (along `-g`) leaving it, or not moving `F` at all.
        let mut held = [false; 4];
        for (((h, xi), s), (gi, c)) in held.iter_mut().zip(x).zip(start).zip(g.iter().zip(columns))
        {
            *h = (xi <= s.lo && *gi > 0.0) || (xi >= s.hi && *gi < 0.0) || dot4(c, c) == 0.0;
        }
        // The damped normal matrix over the free variables, the identity over the held ones.
        let mut m = [[0.0_f64; 4]; 4];
        for (k, (row, (ck, hk))) in m.iter_mut().zip(columns.iter().zip(held)).enumerate() {
            for (j, (mkj, (cj, hj))) in row.iter_mut().zip(columns.iter().zip(held)).enumerate() {
                *mkj = if hk || hj {
                    if k == j { 1.0 } else { 0.0 }
                } else if k == j {
                    dot4(*ck, *cj) * (1.0 + damping)
                } else {
                    dot4(*ck, *cj)
                };
            }
        }
        let mut gf = g;
        for (gi, h) in gf.iter_mut().zip(held) {
            if h {
                *gi = 0.0;
            }
        }
        let Some(inv) = m.inverse_of_columns() else {
            break;
        };
        let mut next = x;
        let mut moved = false;
        for ((n, row), s) in next.iter_mut().zip(inv).zip(start) {
            let old = *n;
            *n = (old - dot4(row, gf)).clamp(s.lo, s.hi);
            if !n.is_finite() {
                return Ok(None);
            }
            moved |= (*n - old).abs() > 4.0 * f64::EPSILON * old.abs().max(1.0);
        }
        if !moved {
            break;
        }
        budget.charge(1)?;
        let tried = crit_at(sys, &next).and_then(|(fy, cy, zero)| {
            let fy = weigh(fy);
            let r = dot4(fy, fy);
            r.is_finite().then(|| (fy, cy.map(weigh), zero, r))
        });
        match tried {
            Some((fy, cy, zero, r)) if r < residual => {
                // Near a zero of the system the residual falls by at least half a step (a
                // root of any order up to 4); a search that fails to halve it `PATIENCE`
                // times in a row has met a minimum that is not a zero, or a side.
                slow = if r > 0.5 * residual { slow + 1 } else { 0 };
                (x, f, columns, residual) = (next, fy, cy, r);
                damping /= DAMPING_FACTOR;
                if zero || slow >= PATIENCE {
                    break;
                }
            }
            _ => damping *= DAMPING_FACTOR,
        }
    }
    Ok(Some(x))
}

/// Whether box `a` is before box `b`: by their least corners (x, then y, then z), then their
/// greatest.
fn before(a: &Extent3d, b: &Extent3d) -> bool {
    let key = |e: &Extent3d| {
        let (lo, hi) = (e.min(), e.max());
        [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
    };
    key(a)
        .iter()
        .zip(key(b))
        .map(|(x, y)| x.total_cmp(&y))
        .find(|o| o.is_ne())
        .is_some_and(core::cmp::Ordering::is_lt)
}

/// The componentwise hull of two boxes.
fn hull3(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// Whether two points are within `tol` of each other (the distance rounded up).
fn within_tol(a: Point3, b: Point3, tol: f64) -> bool {
    let d = a - b;
    // A difference past `tol` along one axis is a norm past it: the same answer as the
    // enclosure's, without its square root (row PF3757: the seeds are compared pairwise).
    if d.x.abs() > tol || d.y.abs() > tol || d.z.abs() > tol {
        return false;
    }
    lift(d).norm().hi <= tol
}

/// A flat valley's critical system and point, for the box around it ([`Survey::confined`]).
struct Lens<'a, 's> {
    sys: &'a Crit<'s>,
    /// The pair's box in `[u, v, s, t]`.
    start: [Ivl; 4],
    /// The valley's point.
    x: [f64; 4],
    /// The two surfaces' jets there.
    at: (Jet, Jet),
    /// A touch's reach: the square root of the coincidence times the pieces' size.
    reach: f64,
}

impl Lens<'_, '_> {
    /// The box around the point, each side at most the reach in space, clipped to the pair,
    /// and the bound on the height `k . (S_A - S_B)` over it (`k = e1 x e2`) by the mean value
    /// form from the point: at a critical point in it the surfaces differ along `k` alone, so
    /// this bounds the gap there, the depth of any lens in the pair.
    fn depth(&self) -> Option<([Ivl; 4], f64)> {
        let (a, b) = &self.at;
        let lens = [a.su.norm(), a.sv.norm(), b.su.norm(), b.sv.norm()];
        let mut u = self.start;
        for ((ui, &xi), len) in u.iter_mut().zip(&self.x).zip(lens) {
            let r = 0.5 * self.reach / len.hi;
            if !(r.is_finite() && r > 0.0) {
                return None;
            }
            *ui = Ivl::new((xi - r).max(ui.lo), (xi + r).min(ui.hi));
        }
        let k = lift(self.sys.e1).cross(lift(self.sys.e2));
        let (ja, jb) = self.sys.jets(&u)?;
        let (ca, cb) = self.sys.jets(&self.x.map(Ivl::from))?;
        let mut h = dot(k, ca.p - cb.p).mag();
        for ((d, ui), &xi) in [ja.su, ja.sv, jb.su, jb.sv]
            .into_iter()
            .zip(&u)
            .zip(&self.x)
        {
            let r = Ivl::new(ui.lo - xi, ui.hi - xi).mag();
            h = round_up(h + round_up(dot(k, d).mag() * r));
        }
        h.is_finite().then_some((u, h))
    }
}

/// The boxes of `start` outside `u` (`u` within it): for each coordinate in turn, the parts
/// below and above `u`'s range, over `u`'s ranges in the coordinates before it and `start`'s in
/// those after.
fn shell(start: &[Ivl; 4], u: &[Ivl; 4]) -> Vec<[Ivl; 4]> {
    let mut out = Vec::new();
    for d in 0..4 {
        let (Some(s), Some(w)) = (start.get(d), u.get(d)) else {
            continue;
        };
        for part in [Ivl::new(s.lo, w.lo), Ivl::new(w.hi, s.hi)] {
            if part.hi <= part.lo {
                continue;
            }
            let mut b = *start;
            for (i, bi) in b.iter_mut().enumerate() {
                if i < d {
                    if let Some(&ui) = u.get(i) {
                        *bi = ui;
                    }
                } else if i == d {
                    *bi = part;
                }
            }
            out.push(b);
        }
    }
    out
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// Node enclosure `e` (`[u, v, s, t]`, the critical solve's) as a root of the system of the
/// edge of surface `surface` along `u` (`along_u`) or `v` at `fixed`: `[along, other's u,
/// other's v]`, where the node's enclosure holds the edge's line; `None` otherwise.
fn node_on_edge(e: &[Ivl; 4], surface: usize, along_u: bool, fixed: f64) -> Option<[Ivl; 3]> {
    let [u, v, s, t] = *e;
    let (own, other) = if surface == 0 {
        ([u, v], [s, t])
    } else {
        ([s, t], [u, v])
    };
    let [across, along] = if along_u { [own[1], own[0]] } else { own };
    (across.lo <= fixed && fixed <= across.hi).then_some([along, other[0], other[1]])
}

/// Whether every point of the box `p` lies within `reach` of `at` along each axis.
fn within_of(p: Vec3<Ivl>, at: Point3, reach: f64) -> bool {
    [(p.x, at.x), (p.y, at.y), (p.z, at.z)]
        .iter()
        .all(|(i, a)| {
            (Ivl::from(i.hi) - Ivl::from(*a)).hi <= reach
                && (Ivl::from(*a) - Ivl::from(i.lo)).hi <= reach
        })
}

fn ivl_u(e: &Extent2d) -> Ivl {
    Ivl::new(e.min().x, e.max().x)
}

fn ivl_v(e: &Extent2d) -> Ivl {
    Ivl::new(e.min().y, e.max().y)
}

/// The critical-point system (module docs) over `[u, v, s, t]`.
struct Crit<'s> {
    a: Patch<'s>,
    b: Patch<'s>,
    e1: Vec3,
    e2: Vec3,
    /// Each patch's expansions, kept by box ([`Expansions`]).
    near: [Expansions<'s, 2>; 2],
    /// The pair's whole box and the two jets over it, where the caller has them
    /// ([`Crit::of_pair`]).
    whole: Option<([Ivl; 4], Jet, Jet)>,
}

impl<'s> Crit<'s> {
    fn new(a: Patch<'s>, b: Patch<'s>, e1: Vec3, e2: Vec3) -> Self {
        Self {
            a,
            b,
            e1,
            e2,
            near: [Expansions::new(a), Expansions::new(b)],
            whole: None,
        }
    }

    /// [`Crit::new`] over a pair whose box `start` the caller has the jets `whole` of (the
    /// survey's [`Survey::whole_jet`]): the solve's first box and the valley test ask that box,
    /// and get those jets, the same bits `a.jet` and `b.jet` give over it (row PF2824).
    fn of_pair(
        a: Patch<'s>,
        b: Patch<'s>,
        e1: Vec3,
        e2: Vec3,
        start: [Ivl; 4],
        whole: &(Jet, Jet),
    ) -> Self {
        Self {
            whole: Some((start, whole.0, whole.1)),
            ..Self::new(a, b, e1, e2)
        }
    }
}

impl Crit<'_> {
    fn jets(&self, x: &[Ivl; 4]) -> Option<(Jet, Jet)> {
        if let Some((start, ja, jb)) = &self.whole
            && x.iter()
                .zip(start)
                .all(|(p, q)| p.lo.to_bits() == q.lo.to_bits() && p.hi.to_bits() == q.hi.to_bits())
        {
            return Some((*ja, *jb));
        }
        Some((self.a.jet(x[0], x[1])?, self.b.jet(x[2], x[3])?))
    }
}

impl<'s> System<4> for Crit<'s> {
    type Near<'a>
        = CritNear<'s>
    where
        Self: 'a;

    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let (a, b) = self.jets(x)?;
        Some(crit(&a, &b, self.e1, self.e2))
    }

    fn near(&self, x: &[Ivl; 4]) -> Option<CritNear<'s>> {
        let [na, nb] = &self.near;
        Some(CritNear {
            a: na.near(x[0], x[1])?,
            b: nb.near(x[2], x[3])?,
            e1: self.e1,
            e2: self.e2,
        })
    }
}

/// [`Crit`] expanded at a box's middle.
struct CritNear<'s> {
    a: Near<'s, 2>,
    b: Near<'s, 2>,
    e1: Vec3,
    e2: Vec3,
}

impl solve::Near<4> for CritNear<'_> {
    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let a = self.a.jet(x[0], x[1])?;
        let b = self.b.jet(x[2], x[3])?;
        Some(crit(&a, &b, self.e1, self.e2))
    }
}

/// The critical-point system from the jets of its two surfaces.
fn crit(a: &Jet, b: &Jet, e1: Vec3, e2: Vec3) -> Enclosed<4> {
    let (e1, e2) = (lift(e1), lift(e2));
    let n = a.normal();
    let nu = a.suu.cross(a.sv) + a.su.cross(a.suv);
    let nv = a.suv.cross(a.sv) + a.su.cross(a.svv);
    let d = a.p - b.p;
    let zero = Ivl::from(0.0);
    let f = [dot(e1, d), dot(e2, d), dot(n, b.su), dot(n, b.sv)];
    let columns = [
        [dot(e1, a.su), dot(e2, a.su), dot(nu, b.su), dot(nu, b.sv)],
        [dot(e1, a.sv), dot(e2, a.sv), dot(nv, b.su), dot(nv, b.sv)],
        [
            zero - dot(e1, b.su),
            zero - dot(e2, b.su),
            dot(n, b.suu),
            dot(n, b.suv),
        ],
        [
            zero - dot(e1, b.sv),
            zero - dot(e2, b.sv),
            dot(n, b.suv),
            dot(n, b.svv),
        ],
    ];
    Enclosed {
        f,
        columns,
        size: a.size().max(b.size()),
        at: a.mid(),
    }
}

/// The relative form `Q = L_A - C^T L_B C` (`[q11, q12, q22]`) over the jets' boxes, in the
/// first surface's uv: both second forms along `N_A`, with `C = (π J_B)^-1 (π J_A)` the map
/// from the first surface's uv to the second's through the projection along `e1 x e2`.
fn relative_form(a: &Jet, b: &Jet, e1: Vec3<Ivl>, e2: Vec3<Ivl>) -> [Ivl; 3] {
    let n = a.normal();
    let la = [dot(n, a.suu), dot(n, a.suv), dot(n, a.svv)];
    let lb = [dot(n, b.suu), dot(n, b.suv), dot(n, b.svv)];
    let pa = [
        [dot(e1, a.su), dot(e1, a.sv)],
        [dot(e2, a.su), dot(e2, a.sv)],
    ];
    let pb = [
        [dot(e1, b.su), dot(e1, b.sv)],
        [dot(e2, b.su), dot(e2, b.sv)],
    ];
    let det_b = pb[0][0] * pb[1][1] - pb[0][1] * pb[1][0];
    let inv_b = [
        [pb[1][1] / det_b, Ivl::from(0.0) - pb[0][1] / det_b],
        [Ivl::from(0.0) - pb[1][0] / det_b, pb[0][0] / det_b],
    ];
    // C = inv_b pa, then Q = L_A - C^T L_B C, entry by entry.
    let [[i00, i01], [i10, i11]] = inv_b;
    let [[a00, a01], [a10, a11]] = pa;
    let [c00, c01] = [i00 * a00 + i01 * a10, i00 * a01 + i01 * a11];
    let [c10, c11] = [i10 * a00 + i11 * a10, i10 * a01 + i11 * a11];
    let [l0, l1, l2] = lb;
    let [lc00, lc01] = [l0 * c00 + l1 * c10, l0 * c01 + l1 * c11];
    let [lc10, lc11] = [l1 * c00 + l2 * c10, l1 * c01 + l2 * c11];
    let [la0, la1, la2] = la;
    [
        la0 - (c00 * lc00 + c10 * lc10),
        la1 - (c00 * lc01 + c10 * lc11),
        la2 - (c01 * lc01 + c11 * lc11),
    ]
}

/// The kind of a proved root of the critical system, from the jets over its tight box;
/// `None` when they cannot be enclosed there.
fn classify(sys: &Crit<'_>, r: &ProvedRoot<4>, tol: f64) -> Option<Critical> {
    let (a, b) = sys.jets(&r.root)?;
    let (e1, e2) = (lift(sys.e1), lift(sys.e2));
    let n = a.normal();
    let k = e1.cross(e2);
    let kn = dot(k, n);
    let d = a.p - b.p;
    let gap = d.norm();
    let height = dot(k, d);
    let [q11, q12, q22] = relative_form(&a, &b, e1, e2);
    let det = q11 * q22 - q12 * q12;
    // The height's Hessian is Q / (k . N_A): its first entry's sign is q11's times kn's.
    let h11 = q11 * kn;
    let contact = gap.lo <= tol;
    let mut lens = false;
    let kind = if det.lo > 0.0 {
        let max = h11.hi < 0.0;
        let min = h11.lo > 0.0;
        let above = height.lo > 0.0;
        let below = height.hi < 0.0;
        let crossing = !((max && below) || (min && above));
        // A contact is a touch however wide a loop around it is (04 11-30, SS4 thin lens):
        // a loop of the pair surrounding it (a maximum proved above 0, a minimum proved
        // below) bounds a lens no deeper than the gap, the height's extreme over the lens.
        // Both pieces are graphs across `k`, so the offset along `k` between them is
        // `height / |k|`, extreme inside the loop at a point of collinear normals; the pair
        // has only this one, and there the points differ along `k` alone, so the extreme
        // offset is the gap. No point of the lens is farther from the other surface than
        // its offset. A gap within `tol` on the other side, or of a sign not proved, is a
        // touch (§4.6).
        lens = contact && ((max && above) || (min && below));
        if contact {
            CriticalKind::Touch
        } else {
            CriticalKind::Extremum { crossing }
        }
    } else if det.hi < 0.0 {
        if contact {
            CriticalKind::Node
        } else {
            CriticalKind::Saddle
        }
    } else if contact {
        CriticalKind::Singular(SingularKind::DegenerateForm)
    } else {
        CriticalKind::Degenerate
    };
    let m = r.root.map(Ivl::mid);
    let (pa_at, pb_at) = (a.mid(), b.mid());
    Some(Critical {
        point: pa_at + (pb_at - pa_at) * 0.5,
        uv: [Point2::new(m[0], m[1]), Point2::new(m[2], m[3])],
        gap: Length::from_mm(round_up(gap.hi)),
        kind,
        ray: Vec::new(),
        enclosure: r.root,
        lens,
        crossing: false,
    })
}

/// Where the root of a line on a surface beside a touch past a piece lies
/// ([`Iso::root_beside`]).
enum Beside {
    /// Not decided: the touch's offset or the feet are not proved, or no halving settles it.
    Undecided,
    /// None there, or it misses the piece.
    Past,
    /// The one root there, enclosed inside the piece.
    Inside([Ivl; 3]),
    /// The one root there, enclosed across a bound of the piece: no halving parts the two.
    Across([Ivl; 3]),
}

/// The floor boxes of one edge's solve decided at a bound ([`Iso::at_bound`]), those that touch
/// taken together: each run's hull and the hull of its boxes' images (module docs, "Floor boxes
/// at a bound").
struct Runs {
    /// How wide a run may be and still be one root: the edge's reach over the whole surfaces.
    reach: f64,
    list: Vec<([Ivl; 3], Vec3<Ivl>)>,
}

/// What a floor box at a bound is to the runs before it ([`Runs::take`]).
#[derive(Debug, PartialEq, Eq)]
enum Run {
    /// It touches none of them.
    Opened,
    /// It is in one, still no wider than one root's reach.
    Joined,
    /// It is in one wider than that.
    Long,
}

impl Runs {
    const fn new(reach: f64) -> Self {
        let list = Vec::new();
        Self { reach, list }
    }

    /// Adds the box `x`, decided by `image`. The runs it touches are one from here on.
    fn take(&mut self, x: &[Ivl; 3], image: Vec3<Ivl>) -> Run {
        let (mut hull, mut all) = (*x, image);
        let before = self.list.len();
        self.list.retain(|(run, images)| {
            let touches = meets(run, x);
            if touches {
                for (h, r) in hull.iter_mut().zip(run) {
                    *h = h.hull(*r);
                }
                all = hull3(all, *images);
            }
            !touches
        });
        let opened = self.list.len() == before;
        self.list.push((hull, all));
        if !narrow(&all, self.reach) {
            Run::Long
        } else if opened {
            Run::Opened
        } else {
            Run::Joined
        }
    }
}

/// Whether every two points of `b` are within `reach` of each other.
fn narrow(b: &Vec3<Ivl>, reach: f64) -> bool {
    let wide = [b.x, b.y, b.z]
        .iter()
        .map(|w| w.hi - w.lo)
        .fold(0.0_f64, f64::max);
    wide.is_finite() && round_up(wide * 3.0_f64.sqrt()) <= reach
}

/// A floor box of an edge's solve, decided ([`Iso::floor_box`]).
#[derive(Debug, PartialEq)]
struct Decided {
    /// The root it is taken as, with the region its solve skips.
    at: ProvedRoot<3>,
    /// The crossings `at` stands between (module docs, "Edge touches"); none where it is the
    /// place itself.
    crossings: Vec<[Ivl; 3]>,
}

impl From<ProvedRoot<3>> for Decided {
    fn from(at: ProvedRoot<3>) -> Self {
        let crossings = Vec::new();
        Self { at, crossings }
    }
}

/// A line of constant `v` (`along_u`) or `u` on one patch, against another: three equations
/// `S(tau) - S_o(s, t) = 0` over `[tau, s, t]`.
struct Iso<'s> {
    curve: Patch<'s>,
    along_u: bool,
    fixed: f64,
    other: Patch<'s>,
    /// The line's patch's expansions and the other's, kept by box ([`Expansions`]).
    near: [Expansions<'s, 1>; 2],
}

impl<'s> Iso<'s> {
    fn new(curve: Patch<'s>, along_u: bool, fixed: f64, other: Patch<'s>) -> Self {
        Self {
            curve,
            along_u,
            fixed,
            other,
            near: [Expansions::new(curve), Expansions::new(other)],
        }
    }
}

impl Iso<'_> {
    fn curve_jet(&self, tau: Ivl) -> Option<Jet1> {
        let f = Ivl::from(self.fixed);
        if self.along_u {
            self.curve.jet1(tau, f)
        } else {
            self.curve.jet1(f, tau)
        }
    }

    /// A floor box `x` of the edge's solve in `start` (module docs): where the line crosses
    /// the other surface over all of `x` ([`Iso::transversal`]) and `x` is decided at the
    /// bound it reaches ([`Iso::at_bound`], "Floor boxes at a bound"), that root; else the
    /// touch ([`Iso::touch`], "Edge touches"). A transversal box holds no touch (the line's
    /// tangent is off the other's tangent plane over all of it), so the bound is read first
    /// and the touch solve is not run there (row SD189: an edge with triple contact at a
    /// turn mitre's side point left 294 floor boxes in a row, each a 4-D touch solve that
    /// could not succeed). `size` is the longer of the pieces'. A box at the bound in a run of
    /// them longer than one root's reach is undecided (`runs`, those of this solve before it).
    ///
    /// # Errors
    ///
    /// As [`Iso::touch`].
    #[allow(clippy::too_many_arguments)]
    fn floor_box(
        &self,
        x: &[Ivl; 3],
        start: &[Ivl; 3],
        floor: f64,
        [tol, size]: [f64; 2],
        runs: &mut Runs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Decided>, SsiError> {
        let reach = (tol * size).sqrt();
        if self.transversal(x)
            && let Some((r, image)) = self.at_bound(x, start, reach)
        {
            // Where the run is too wide to isolate a root `x` stays undecided, and the edge's solve refuses it: a
            // transversal box holds no touch to ask for.
            let one = match runs.take(x, image) {
                Run::Opened => !self.beside_bound(&r.root, start, floor, runs.reach, stop)?,
                Run::Joined => true,
                Run::Long => false,
            };
            return Ok(one.then(|| r.into()));
        }
        self.touch(x, start, floor, [tol, size], budget, stop)
    }

    /// The touch of the line on the other patch in `x` (a box at `floor` the solve could not
    /// decide, in `start`), as a root of this system: the one point near `x` where the line
    /// is tangent to the other surface within `tol` of it (module docs, "Edge touches");
    /// `size` is the longer of the pieces'.
    /// `None` where [`IsoTouch`] holds no such single point there.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`] (one unit per box of its solve).
    fn touch(
        &self,
        x: &[Ivl; 3],
        start: &[Ivl; 3],
        floor: f64,
        [tol, size]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Decided>, SsiError> {
        // The box about `x`'s middle whose sides reach a touch's reach in space,
        // `sqrt(tol size)` (as a flat contact's, module docs): a line within `tol` of a
        // surface it is tangent to stays so that far, so the stalled boxes of the double root
        // lie in it. It runs past `start` on both surfaces' own continuations (module docs,
        // "Edge touches", row PF2397): a touch just past a piece's side is decided there, and
        // `start`'s bounds then read which of its two roots lie inside.
        let reach = (tol * size).sqrt();
        let Some(near) = self.reach_box(x, reach) else {
            return Ok(None);
        };
        let (Some(c), Some(o)) = (self.curve_jet(near[0]), self.other.jet1(near[1], near[2]))
        else {
            return Ok(None);
        };
        // The gap along the other surface's normal, in units of its length.
        let n = o.su.cross(o.sv).norm();
        if n.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        let offset = round_up((c.p - o.p).norm().hi / n.lo);
        if !offset.is_finite() {
            return Ok(None);
        }
        let sys = IsoTouch {
            iso: self,
            near: [Expansions::new(self.curve), Expansions::new(self.other)],
        };
        let box4 = [near[0], near[1], near[2], Ivl::new(-offset, offset)];
        let found = match solve::roots(&sys, box4, floor, budget, stop) {
            Ok(found) => found,
            // The touch system is singular here too (the line lies along the surface, or
            // their curvatures agree): `x` stays undecided, and the edge's solve refuses it
            // as before (no second try).
            Err(SsiError::Unresolved { .. }) => return Ok(None),
            Err(e) => return Err(e),
        };
        let [r] = found.as_slice() else {
            return Ok(None);
        };
        let [t, s, u, lambda] = r.root;
        let (Some(c), Some(o)) = (self.curve_jet(t), self.other.jet1(s, u)) else {
            return Ok(None);
        };
        let n = o.su.cross(o.sv);
        let gap = round_up(lambda.mag() * n.norm().hi);
        // The surfaces cross there (their normals are apart): a point where they are tangent
        // is a node or a touch of the pair, the critical solve's and the node judge's.
        let crossing = c.su.cross(c.sv).cross(n).norm().lo > 0.0;
        if gap.partial_cmp(&tol).is_none_or(core::cmp::Ordering::is_gt) || !crossing {
            return Ok(None);
        }
        let root = [t, s, u];
        if meets(&root, start) {
            return Ok(Some(Decided {
                at: ProvedRoot { root, region: near },
                crossings: self.crossings_beside(r.root, near[0], start, tol, budget)?,
            }));
        }
        // The touch lies past `start`: of the line's two roots it stands for, at most one on
        // each side of it, `start` holds those its bounds read inside.
        let mut inside = None;
        for far in [near[0].lo, near[0].hi] {
            match self.root_beside(r.root, far, start, budget)? {
                Beside::Past => {}
                Beside::Inside(found) if inside.is_none() => inside = Some(found),
                // Undecided with no root found on the other side: the line's height beside
                // the touch is within its rounding, so no sign brackets a root. The touch,
                // within the coincidence (`gap`), is then read at the bound as a floor box
                // at a bound is: the edge's touch at that bound when its image lies within
                // the edge's reach of the bound's (module docs, "Edge touches"; row PF2475,
                // 12-09 ruling). Only this case: a decided bracket is never read so.
                Beside::Undecided | Beside::Across(_) if inside.is_none() => {
                    return Ok(self.at_bound(&root, start, reach).map(|(at, _)| {
                        let root = at.root;
                        ProvedRoot { root, region: near }.into()
                    }));
                }
                // Undecided beside a root found, or both inside around a touch past
                // `start`: not a case the argument covers.
                Beside::Undecided | Beside::Across(_) | Beside::Inside(_) => return Ok(None),
            }
        }
        // None inside: the touch as it is, past `start`, decides the box empty.
        let root = match inside {
            Some(found) => found,
            None => root,
        };
        Ok(Some(ProvedRoot { root, region: near }.into()))
    }

    /// The line's crossings either side of `touch` over its box `over`, those `start` holds
    /// (module docs, "Edge touches"); none where a side is not decided.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`].
    fn crossings_beside(
        &self,
        touch: [Ivl; 4],
        over: Ivl,
        start: &[Ivl; 3],
        tol: f64,
        budget: &mut Budget,
    ) -> Result<Vec<[Ivl; 3]>, SsiError> {
        let mut out = Vec::new();
        for far in [over.lo, over.hi] {
            match self.root_beside(touch, far, start, budget)? {
                Beside::Past => {}
                Beside::Inside(root) => out.push(root),
                // At the bound it straddles, where the whole bracket is one place.
                Beside::Across(root) => match self.clipped(&root, start, tol) {
                    Some(root) => out.push(root),
                    None => return Ok(Vec::new()),
                },
                Beside::Undecided => return Ok(Vec::new()),
            }
        }
        Ok(out)
    }

    /// A floor box `x` that reaches a bound of `start`, read against it by its certified
    /// image (module docs, "Floor boxes at a bound"): the root it may hold is decided at the
    /// bound when the hull of the box's images on both surfaces and of the bound's own image
    /// is no wider than `reach`, the edge's reach. The root is then `x` with each coordinate
    /// that reaches a bound set to that bound. `None` where the surfaces are not proved to
    /// cross over `x` (their normals apart), where `x` reaches no bound, the images
    /// cannot be enclosed, or the hull is wider.
    /// With the root, the hull it was decided by.
    fn at_bound(
        &self,
        x: &[Ivl; 3],
        start: &[Ivl; 3],
        reach: f64,
    ) -> Option<(ProvedRoot<3>, Vec3<Ivl>)> {
        let mut root = *x;
        let mut any = false;
        for (r, (w, s)) in root.iter_mut().zip(x.iter().zip(start)) {
            let b = if w.lo <= s.lo {
                s.lo
            } else if w.hi >= s.hi {
                s.hi
            } else {
                continue;
            };
            *r = Ivl::from(b);
            any = true;
        }
        if !any {
            return None;
        }
        // The surfaces cross over the reach about `x` (their normals proved apart there), as
        // a touch's must: where they may be tangent, the root may be a touch or node of the
        // pair, the critical solve's and the node judge's, and a crossing's seed there would
        // march into it. Over the whole reach, not `x` alone: the bound's point lies within
        // it, and a pair nearly tangent within it has its normals proved apart over a box as
        // narrow as `x` all the same (two equal tubes crossing at right angles: a seed 1e-9
        // from their tangency marched into it and stalled).
        if !self
            .reach_box(x, reach)
            .is_some_and(|near| self.crosses(&near))
        {
            return None;
        }
        let (c, o) = (self.curve_jet(x[0])?, self.other.jet1(x[1], x[2])?);
        let image = |y: &[Ivl; 3]| -> Option<Vec3<Ivl>> {
            let c = self.curve_jet(y[0])?;
            let o = self.other.jet1(y[1], y[2])?;
            Some(hull3(c.p, o.p))
        };
        let all = hull3(hull3(c.p, o.p), image(&root)?);
        narrow(&all, reach).then_some((ProvedRoot { root, region: *x }, all))
    }

    /// Whether the line, from the root `at` that [`Iso::at_bound`] put on one side of the other
    /// surface's piece, is proved to run beside that side for longer than `reach` within `start`:
    /// every point of the stretch within half of `floor` of the side's own line (module docs,
    /// "Floor boxes at a bound"). `false` proves nothing.
    ///
    /// The stretch is taken in steps. Over one, the side is followed at the speed that keeps
    /// beside the line where the step starts, and the gap is enclosed by the mean value theorem
    /// from there. A step that does not prove it is halved, down to `at`'s own width.
    // perf: at most `BESIDE` steps for a run's first box, on the unit the solve charged for that
    // box: one jet of the line, then up to three of the line and three of the side a step. A line
    // that crosses the side is told in some fifteen steps, by the halving.
    ///
    /// # Errors
    ///
    /// [`SsiError::Stopped`], polled at each step.
    fn beside_bound(
        &self,
        at: &[Ivl; 3],
        start: &[Ivl; 3],
        floor: f64,
        reach: f64,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let point = |w: &Ivl| (w.lo.total_cmp(&w.hi).is_eq()).then_some(w.lo);
        // The side and the unknown that runs along it; a corner has no line beside it.
        let (fixed, u_runs) = match [point(&at[0]), point(&at[1]), point(&at[2])] {
            [None, Some(s), None] => (s, false),
            [None, None, Some(t)] => (t, true),
            _ => return Ok(false),
        };
        let (run, held) = if u_runs {
            (at[1], start[1])
        } else {
            (at[2], start[2])
        };
        // The side's point and its partial along the side.
        let side = |w: Ivl| {
            let f = Ivl::from(fixed);
            let j = if u_runs {
                self.other.jet1(w, f)?
            } else {
                self.other.jet1(f, w)?
            };
            Some((j.p, if u_runs { j.su } else { j.sv }))
        };
        let line = |w: Ivl| {
            let j = self.curve_jet(w)?;
            Some((j.p, if self.along_u { j.su } else { j.sv }))
        };
        let (mut tau, mut w) = (at[0].mid(), run.mid());
        let Some((from, speed)) = line(Ivl::from(tau)) else {
            return Ok(false);
        };
        let least = at[0].hi - at[0].lo;
        let mut step = reach / speed.norm().hi;
        for _ in 0..BESIDE {
            stop.check()?;
            if !(step.is_finite() && step > least) {
                return Ok(false);
            }
            let next = tau + step;
            let (Some((p, dp)), Some((q, dq))) = (line(Ivl::from(tau)), side(Ivl::from(w))) else {
                return Ok(false);
            };
            let square = dot(dq, dq).mid();
            let rate = dot(dp, dq).mid() / square;
            // The side's point nearest the line's, to first order.
            let near = w + dot(p - q, dq).mid() / square;
            let over = Ivl::new(tau, next);
            let gone =
                Ivl::from(near).hull(Ivl::from(near) + Ivl::from(rate) * (over - Ivl::from(tau)));
            // Past either piece its surface runs on, but the run of boxes ends there. The side is
            // read over all of `gone`, so all of it must lie in the piece.
            if !(next <= start[0].hi && held.lo <= gone.lo && gone.hi <= held.hi) {
                return Ok(false);
            }
            let (Some((_, dp)), Some((q, _)), Some((_, dq))) =
                (line(over), side(Ivl::from(near)), side(gone))
            else {
                return Ok(false);
            };
            let gap = (p - q) + (dp - dq * Ivl::from(rate)) * (over - Ivl::from(tau));
            if gap.norm().hi.partial_cmp(&(0.5 * floor)) != Some(core::cmp::Ordering::Less) {
                step *= 0.5;
                continue;
            }
            let Some((to, _)) = line(Ivl::from(next)) else {
                return Ok(false);
            };
            if (to - from).norm().lo > reach {
                return Ok(true);
            }
            (tau, w) = (next, near + rate * (next - tau));
        }
        Ok(false)
    }

    /// The box about `x`'s middle whose sides reach `reach` in space on both surfaces
    /// (each side at most `reach / 2` from the middle, by the partials' bounds over `x`),
    /// hulled with `x`: not clipped to the pieces, it runs on both surfaces' own
    /// continuations. `None` where the partials are not bounded away from 0 and infinity.
    fn reach_box(&self, x: &[Ivl; 3], reach: f64) -> Option<[Ivl; 3]> {
        let (cx, ox) = (self.curve_jet(x[0])?, self.other.jet1(x[1], x[2])?);
        let ct = if self.along_u { cx.su } else { cx.sv };
        let mut near = *x;
        for (w, len) in near.iter_mut().zip([ct, ox.su, ox.sv]) {
            let r = 0.5 * reach / len.norm().hi;
            if !(r.is_finite() && r > 0.0) {
                return None;
            }
            let m = w.mid();
            *w = Ivl::new(m - r, m + r).hull(*w);
        }
        Some(near)
    }

    /// The region a node `n` (a root of this system, the critical solve's node on the edge)
    /// stands for when it takes the floor box `x` ([`Survey::edges`], row PF3656): the box
    /// about `n` whose sides reach half of `reach` in space ([`Iso::reach_box`]: each side a
    /// quarter from the middle, so the other surface's image over both of its directions
    /// stays within half of `reach` of the node's own), hulled with `x`, when the line's
    /// image over it and the other surface's both lie within `reach` of the node's point
    /// `at` along each axis. Every root there is then within `reach` of the node on both
    /// surfaces, as a floor box the node takes is. Else `x` alone: the same node, only a
    /// smaller region (the choice is read from the geometry, nothing is re-run).
    fn node_region(&self, n: &[Ivl; 3], x: &[Ivl; 3], at: Point3, reach: f64) -> [Ivl; 3] {
        let held = |r: &[Ivl; 3]| {
            self.curve_jet(r[0])
                .is_some_and(|c| within_of(c.p, at, reach))
                && self
                    .other
                    .jet1(r[1], r[2])
                    .is_some_and(|o| within_of(o.p, at, reach))
        };
        match self.reach_box(n, 0.5 * reach) {
            Some(r) => {
                let r = [r[0].hull(x[0]), r[1].hull(x[1]), r[2].hull(x[2])];
                if held(&r) { r } else { *x }
            }
            None => *x,
        }
    }

    /// Whether the line crosses the other surface over all of `x`: its tangent is proved off
    /// the other's tangent plane (`|t . N_o|` above 0), so the system's Jacobian is
    /// nonsingular there and a root it holds is a point, not a stretch along which the line
    /// lies in the surface. A floor box at a bound is read there only so (module docs,
    /// "Floor boxes at a bound"): a run of floor boxes along a bound the line follows within
    /// the coincidence (pin test 0145b3fe: 89,007 of them, each seeded) is the coincident
    /// stretch's, not a root's.
    fn transversal(&self, x: &[Ivl; 3]) -> bool {
        let (Some(c), Some(o)) = (self.curve_jet(x[0]), self.other.jet1(x[1], x[2])) else {
            return false;
        };
        let t = if self.along_u { c.su } else { c.sv };
        let d = t.dot(o.su.cross(o.sv));
        d.lo > 0.0 || d.hi < 0.0
    }

    /// Whether the two surfaces' normals are proved apart over all of `x` (the line's
    /// surface over `x[0]`, the other over `x[1] x x[2]`): they cross there, nowhere tangent.
    fn crosses(&self, x: &[Ivl; 3]) -> bool {
        let (Some(c), Some(o)) = (self.curve_jet(x[0]), self.other.jet1(x[1], x[2])) else {
            return false;
        };
        c.su.cross(c.sv).cross(o.su.cross(o.sv)).norm().lo > 0.0
    }

    /// The root of the line on the other surface between the touch `touch` (of
    /// [`Iso::touch`]'s solve) and the line's parameter `far` (an end of the touch's box),
    /// placed against `start` (module docs, "Edge touches").
    ///
    /// Along the line, the offset `lambda` of each point's foot on the other surface (as in
    /// [`IsoTouch`]) has its only critical point in `near` at the touch (the module docs'
    /// argument for the touch: the line's height over the surface has one critical point in
    /// the box). So on this side `lambda` is strictly monotone: a sign at `far` opposite to
    /// the touch's proves exactly one root there, and the same sign proves none.
    /// The root is bracketed by halving the parameter at proved signs of `lambda` until the
    /// bracket and its feet lie inside `start` or miss it: halving by a stated bound, not a
    /// retry. Where no further sign is proved the bracket is answered across the bound
    /// ([`Beside::Across`]). Each halving costs one unit of the budget.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`].
    fn root_beside(
        &self,
        touch: [Ivl; 4],
        far: f64,
        start: &[Ivl; 3],
        budget: &mut Budget,
    ) -> Result<Beside, SsiError> {
        let [t, s, u, lambda] = touch;
        // Whether `lambda` is proved above 0, below it, or neither.
        let sign = |l: Ivl| (l.lo > 0.0 || l.hi < 0.0).then_some(l.lo > 0.0);
        let Some(own) = sign(lambda) else {
            return Ok(Beside::Undecided);
        };
        let from = [s.mid(), u.mid(), lambda.mid()];
        let (lo, hi) = if far < t.lo { (far, t.lo) } else { (t.hi, far) };
        if lo >= hi {
            return Ok(Beside::Past);
        }
        let at = |tau: f64| self.foot(Ivl::from(tau), from).and_then(|f| sign(f[2]));
        // The bracket's end at the touch keeps the touch's sign, the other end the other.
        let (mut a, mut b) = if far < t.lo { (hi, lo) } else { (lo, hi) };
        match at(b) {
            None => return Ok(Beside::Undecided),
            Some(x) if x == own => return Ok(Beside::Past),
            Some(_) => {}
        }
        loop {
            budget.charge(1)?;
            let bracket = Ivl::new(a.min(b), a.max(b));
            // The bracket's feet, all at once; a bracket too wide for one enclosure is halved.
            if let Some(f) = self.foot(bracket, from) {
                let root = [bracket, f[0], f[1]];
                if !meets(&root, start) {
                    return Ok(Beside::Past);
                }
                if within(&root, start) {
                    return Ok(Beside::Inside(root));
                }
            }
            let m = 0.5 * (a + b);
            let sign = if m == a || m == b { None } else { at(m) };
            match sign {
                None => {
                    return Ok(self
                        .foot(bracket, from)
                        .map_or(Beside::Undecided, |f| Beside::Across([bracket, f[0], f[1]])));
                }
                Some(x) if x == own => a = m,
                Some(_) => b = m,
            }
        }
    }

    /// `root` cut to `start`, which it meets, where all of it is within `tol` in space.
    fn clipped(&self, root: &[Ivl; 3], start: &[Ivl; 3], tol: f64) -> Option<[Ivl; 3]> {
        let (c, o) = (
            self.curve_jet(root[0])?.p,
            self.other.jet1(root[1], root[2])?.p,
        );
        let all = hull3(c, o);
        let wide = Vec3::new(
            Ivl::from(all.x.hi) - Ivl::from(all.x.lo),
            Ivl::from(all.y.hi) - Ivl::from(all.y.lo),
            Ivl::from(all.z.hi) - Ivl::from(all.z.lo),
        );
        let mut cut = *root;
        for (w, b) in cut.iter_mut().zip(start) {
            *w = Ivl::new(w.lo.max(b.lo), w.hi.min(b.hi));
        }
        (wide.norm().hi <= tol).then_some(cut)
    }

    /// The feet `(s, t, lambda)` on the other surface of the line's points `tau`, `S(tau) -
    /// S_o(s, t) = lambda N_o(s, t)`, enclosed for every point of `tau` at once by one
    /// Krawczyk test (the value at the box's middle over all of `tau`) about Newton's foot of
    /// `tau`'s middle from `from`; `None` where it is not proved.
    fn foot(&self, tau: Ivl, from: [f64; 3]) -> Option<[Ivl; 3]> {
        let enclosed = |tau: Ivl, x: [Ivl; 3]| -> Option<([Ivl; 3], [[Ivl; 3]; 3])> {
            let c = self.curve_jet(tau)?;
            let o = self.other.jet(x[0], x[1])?;
            let n = o.normal();
            let ns = o.suu.cross(o.sv) + o.su.cross(o.suv);
            let nt = o.suv.cross(o.sv) + o.su.cross(o.svv);
            let d = c.p - o.p - n * x[2];
            let zero = Ivl::from(0.0);
            let neg = |v: Vec3<Ivl>| [zero - v.x, zero - v.y, zero - v.z];
            Some((
                [d.x, d.y, d.z],
                [neg(o.su + ns * x[2]), neg(o.sv + nt * x[2]), neg(n)],
            ))
        };
        let mids = |e: ([Ivl; 3], [[Ivl; 3]; 3])| (e.0.map(Ivl::mid), e.1.map(|c| c.map(Ivl::mid)));
        let tm = Ivl::from(tau.mid());
        let point = |p: [f64; 3]| Ok::<_, Infallible>(enclosed(tm, p.map(Ivl::from)).map(mids));
        let Ok(Some(m)) = newton(from, point) else {
            return None;
        };
        let c = mids(enclosed(tm, m.map(Ivl::from))?)
            .1
            .inverse_of_columns()?;
        let value = |y: [Ivl; 3]| Ok::<_, Infallible>(enclosed(tau, y).map(|e| e.0));
        let jacobian = |y: [Ivl; 3]| Ok::<_, Infallible>(enclosed(tau, y).map(|e| e.1));
        let Ok(proved) = krawczyk_region(m, c, value, jacobian);
        proved.map(|r| r.root)
    }

    /// Newton's root of the line's crossing from the middle of `root`, where it settles
    /// inside `root`; `None` for a box that is one point already, or where Newton does not
    /// settle in it.
    fn settled(&self, root: &[Ivl; 3]) -> Option<[f64; 3]> {
        if root.iter().all(|w| w.lo == w.hi) {
            return None;
        }
        let at = |y: [f64; 3]| {
            Ok::<_, Infallible>(
                self.over(&y.map(Ivl::from))
                    .map(|e| (e.f.map(Ivl::mid), e.columns.map(|c| c.map(Ivl::mid)))),
            )
        };
        let Ok(Some(y)) = newton(root.map(Ivl::mid), at) else {
            return None;
        };
        y.iter()
            .zip(root)
            .all(|(v, w)| w.lo <= *v && *v <= w.hi)
            .then_some(y)
    }

    /// The seed of a root; `surface` is the curve's (0 or 1). `None` when the jets cannot
    /// be enclosed at it.
    fn seed(&self, r: &ProvedRoot<3>, surface: usize, site: Site) -> Option<Seed> {
        // The point is the root Newton settles on from the box's middle where it stays in
        // the box (the proved root is the only one there), else the middle. A box proved
        // wide holds the root anywhere in it (row PF4397: 5.4e-4 along the edge on the tilted
        // thread's outward offset, its middle 6.7 coincidences off the curve, past the
        // march's reach, which passed the seed and later stalled on it); the pin's start
        // points are converged point solves.
        let m = self
            .settled(&r.root)
            .unwrap_or_else(|| r.root.map(Ivl::mid));
        let point = self.curve_jet(Ivl::from(m[0]))?.mid();
        let f = Ivl::from(self.fixed);
        let own = if self.along_u {
            [r.root[0], f]
        } else {
            [f, r.root[0]]
        };
        let theirs = [r.root[1], r.root[2]];
        let line = if self.along_u {
            Point2::new(m[0], self.fixed)
        } else {
            Point2::new(self.fixed, m[0])
        };
        let other = Point2::new(m[1], m[2]);
        let (uv, enclosure) = if surface == 0 {
            ([line, other], [own, theirs])
        } else {
            ([other, line], [theirs, own])
        };
        Some(Seed {
            point,
            uv,
            site,
            enclosure,
        })
    }
}

impl<'s> System<3> for Iso<'s> {
    type Near<'a>
        = IsoNear<'s>
    where
        Self: 'a;

    fn over(&self, x: &[Ivl; 3]) -> Option<Enclosed<3>> {
        let c = self.curve_jet(x[0])?;
        let o = self.other.jet1(x[1], x[2])?;
        Some(iso(&c, &o, self.along_u))
    }

    fn near(&self, x: &[Ivl; 3]) -> Option<IsoNear<'s>> {
        let f = Ivl::from(self.fixed);
        let (u, v) = if self.along_u { (x[0], f) } else { (f, x[0]) };
        let [curve, other] = &self.near;
        Some(IsoNear {
            curve: curve.near(u, v)?,
            along_u: self.along_u,
            fixed: f,
            other: other.near(x[1], x[2])?,
        })
    }

    /// The other surface's normal at the box's middle, `S_s x S_t` (`solve` module docs,
    /// "Apart along a combination"): along it the system is the line's distance from that
    /// surface, which `s` and `t` move only at second order there. An edge beside a curve
    /// of intersection a few tolerances off along its whole length is then dropped once the
    /// box is narrow across the curve to the root of the gap over the surface's curvature,
    /// not to the gap itself (row PF1813).
    fn combination(&self, at: &Enclosed<3>) -> Option<[f64; 3]> {
        let [_, s, t] = at
            .columns
            .map(|c| Vec3::new(c[0].mid(), c[1].mid(), c[2].mid()));
        let n = s.cross(t);
        (n.length_squared() > 0.0).then_some([n.x, n.y, n.z])
    }
}

/// [`Iso`] expanded at a box's middle (the line's fixed parameter stays one point).
struct IsoNear<'s> {
    curve: Near<'s, 1>,
    along_u: bool,
    fixed: Ivl,
    other: Near<'s, 1>,
}

impl solve::Near<3> for IsoNear<'_> {
    fn over(&self, x: &[Ivl; 3]) -> Option<Enclosed<3>> {
        let c = if self.along_u {
            self.curve.jet1(x[0], self.fixed)?
        } else {
            self.curve.jet1(self.fixed, x[0])?
        };
        let o = self.other.jet1(x[1], x[2])?;
        Some(iso(&c, &o, self.along_u))
    }
}

/// Where the line of an [`Iso`] is tangent to the other patch: four equations over
/// `[tau, s, t, lambda]`,
///
/// ```text
/// S(tau) - S_o(s, t) = lambda N_o(s, t),   S'(tau) . N_o(s, t) = 0,
/// ```
///
/// `N_o = S_o,s x S_o,t`: the line's points where its tangent lies in the other surface's
/// tangent plane, at their offsets `lambda |N_o|` from it along its normal. A touch, a double
/// root of [`Iso`], is a simple root of this system when the line's normal curvature there
/// differs from the surface's (module docs, "Edge touches").
struct IsoTouch<'i, 's> {
    iso: &'i Iso<'s>,
    /// The line's patch's expansions and the other's, kept by box ([`Expansions`]).
    near: [Expansions<'s, 2>; 2],
}

impl IsoTouch<'_, '_> {
    fn jets(&self, x: &[Ivl; 4]) -> Option<(Jet, Jet)> {
        let i = self.iso;
        let f = Ivl::from(i.fixed);
        let c = if i.along_u {
            i.curve.jet(x[0], f)?
        } else {
            i.curve.jet(f, x[0])?
        };
        Some((c, i.other.jet(x[1], x[2])?))
    }
}

impl<'s> System<4> for IsoTouch<'_, 's> {
    type Near<'a>
        = IsoTouchNear<'s>
    where
        Self: 'a;

    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let (c, o) = self.jets(x)?;
        Some(iso_touch(&c, &o, x[3], self.iso.along_u))
    }

    fn near(&self, x: &[Ivl; 4]) -> Option<IsoTouchNear<'s>> {
        let i = self.iso;
        let f = Ivl::from(i.fixed);
        let (u, v) = if i.along_u { (x[0], f) } else { (f, x[0]) };
        let [curve, other] = &self.near;
        Some(IsoTouchNear {
            curve: curve.near(u, v)?,
            along_u: i.along_u,
            fixed: f,
            other: other.near(x[1], x[2])?,
        })
    }

    /// Across the side of `tau`, `s` or `t` whose image in space is widest (its width times
    /// the largest of its column's first three rows, the points' partials). The resolution
    /// reads the size of the points' box, which those three set and `lambda` does not, so
    /// each halving brings an undecided box toward the floor: on a coincident stretch the
    /// solve meets the floor at its first undecided box instead of walking the stretch box
    /// by box (PF1535). `lambda` is decided by the zero and Krawczyk tests as the box
    /// shrinks about it.
    ///
    /// The partials are the surfaces' own, not the columns, whose terms in `lambda` say
    /// nothing of the points' box (PF8675). Near a ball's pole the normal goes to nothing and
    /// `lambda` runs to the gap over it, `5e4` against a radius of 1: read by the columns, the
    /// solve halved `v` alone, for ever, its box `1.5e-5` long in the line's own direction.
    // perf: the other surface's first partials once more per halving.
    fn halve(&self, x: &[Ivl; 4], e: &Enclosed<4>) -> Option<[[Ivl; 4]; 2]> {
        let o = self.iso.other.jet1(x[1], x[2])?;
        solve::halve_by(x, |i, side| match i {
            0 => Some(solve::reach(side, e.columns.first()?.get(..3)?)),
            1 => Some(solve::reach(side, &[o.su.x, o.su.y, o.su.z])),
            2 => Some(solve::reach(side, &[o.sv.x, o.sv.y, o.sv.z])),
            _ => None,
        })
    }
}

/// [`IsoTouch`] expanded at a box's middle.
struct IsoTouchNear<'s> {
    curve: Near<'s, 2>,
    along_u: bool,
    fixed: Ivl,
    other: Near<'s, 2>,
}

impl solve::Near<4> for IsoTouchNear<'_> {
    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let c = if self.along_u {
            self.curve.jet(x[0], self.fixed)?
        } else {
            self.curve.jet(self.fixed, x[0])?
        };
        let o = self.other.jet(x[1], x[2])?;
        Some(iso_touch(&c, &o, x[3], self.along_u))
    }
}

/// The touch system from the line's and the patch's second partials, at offset `lambda`.
fn iso_touch(c: &Jet, o: &Jet, lambda: Ivl, along_u: bool) -> Enclosed<4> {
    let (ct, ctt) = if along_u {
        (c.su, c.suu)
    } else {
        (c.sv, c.svv)
    };
    let n = o.normal();
    let ns = o.suu.cross(o.sv) + o.su.cross(o.suv);
    let nt = o.suv.cross(o.sv) + o.su.cross(o.svv);
    let d = c.p - o.p - n * lambda;
    let zero = Ivl::from(0.0);
    let ds = o.su + ns * lambda;
    let dt = o.sv + nt * lambda;
    Enclosed {
        f: [d.x, d.y, d.z, dot(ct, n)],
        columns: [
            [ct.x, ct.y, ct.z, dot(ctt, n)],
            [zero - ds.x, zero - ds.y, zero - ds.z, dot(ct, ns)],
            [zero - dt.x, zero - dt.y, zero - dt.z, dot(ct, nt)],
            [zero - n.x, zero - n.y, zero - n.z, zero],
        ],
        size: c.size().max(o.size()),
        at: c.mid(),
    }
}

/// The line-against-patch system from the line's and the patch's first partials.
fn iso(c: &Jet1, o: &Jet1, along_u: bool) -> Enclosed<3> {
    let ct = if along_u { c.su } else { c.sv };
    let d = c.p - o.p;
    let zero = Ivl::from(0.0);
    let neg = |v: Vec3<Ivl>| [zero - v.x, zero - v.y, zero - v.z];
    Enclosed {
        f: [d.x, d.y, d.z],
        columns: [[ct.x, ct.y, ct.z], neg(o.su), neg(o.sv)],
        size: c.size().max(o.size()),
        at: c.mid(),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A biquadratic sheet over `[0, 1]^2`, arched across `u` (`z` down to `-0.6` in the
    /// middle row of its net) and straight along `v`: each line of constant `u` lies in it
    /// along a ruling.
    fn arched() -> Surface {
        let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for i in 0..3_u32 {
            for j in 0..3_u32 {
                let z = if i == 1 { -0.6 } else { 0.0 };
                pts.push([f64::from(i) - 1.0, f64::from(j) - 1.0, z]);
            }
        }
        let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// A flat sheet over `[0, 1]^2` through height `z` at `y = 0`, sloped across `y` (`x =
    /// 2u - 1`, `y = 2v - 1`, `z + y / 2`): each line of constant `v` is straight along `x`.
    fn flat(z: f64) -> Surface {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for i in 0..2_u32 {
            for j in 0..2_u32 {
                let y = 2.0 * f64::from(j) - 1.0;
                pts.push([2.0 * f64::from(i) - 1.0, y, z + 0.5 * y]);
            }
        }
        let n = NurbsSurface::new(kv(), kv(), Net::new(2, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// The touch of the flat sheet's middle line (`v = 0.5`, `z = -0.3 + 1e-8`) on
    /// [`arched`] (`z = 0.3 x^2 - 0.3`) at `x = 0`, asked from a floor box about the root at
    /// `u = 0.5 + h` (`h = sqrt(1e-8 / 0.3) / 2`), with the arched piece starting at `u =
    /// 0.5 + cut`: the touch lies past the piece, and the piece's bound reads which root lies
    /// inside (module docs, "Edge touches", row PF2397).
    fn touch_past(cut: f64) -> Option<ProvedRoot<3>> {
        let (line, arch) = (flat(-0.3 + 1e-8), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let start = [
            Ivl::new(0.0, 1.0),
            Ivl::new(0.5 + cut, 1.0),
            Ivl::new(0.0, 1.0),
        ];
        let x = [
            Ivl::new(0.500_09, 0.500_093),
            Ivl::new(0.500_09, 0.500_093),
            Ivl::new(0.5, 0.500_003),
        ];
        let mut budget = Budget::new(4096);
        sys.touch(&x, &start, 1e-5, [1e-5, 2.0], &mut budget, &Stop::new())
            .unwrap()
            .map(|d| d.at)
    }

    #[test]
    fn a_touch_just_past_a_piece_seeds_the_root_its_bound_holds() {
        // PF2397: the line meets the arch at u = 0.5 -/+ h, h = 9.13e-5, its touch at 0.5.
        // The piece from u = 0.5 + 5e-5 holds the second root alone; a box clipped at the
        // piece's side held no touch, and the floor box stayed undecided.
        let h = (1e-8_f64 / 0.3).sqrt() / 2.0;
        let r = touch_past(5e-5).unwrap();
        let [tau, s, t] = r.root;
        assert!(tau.lo <= 0.5 + h && 0.5 + h <= tau.hi, "{tau:?}");
        assert!(
            s.lo >= 0.5 + 5e-5 && s.lo <= 0.5 + h && 0.5 + h <= s.hi,
            "{s:?}"
        );
        assert!(t.lo <= 0.5 && 0.5 <= t.hi, "{t:?}");
    }

    /// The flat sheet's middle line at `z = -0.3` exactly touches [`arched`] at `x = 0`
    /// (`u = 0.5`), its offset 0 to the rounding, asked from a floor box at the arched
    /// piece's side `u = 0.5 + cut`.
    fn touch_exact_past(cut: f64) -> Option<ProvedRoot<3>> {
        let (line, arch) = (flat(-0.3), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let b = 0.5 + cut;
        let start = [Ivl::new(0.0, 1.0), Ivl::new(b, 1.0), Ivl::new(0.0, 1.0)];
        let x = [
            Ivl::new(b, b + 3e-6),
            Ivl::new(b, b + 3e-6),
            Ivl::new(0.5, 0.500_003),
        ];
        let mut budget = Budget::new(4096);
        sys.touch(&x, &start, 1e-5, [1e-5, 2.0], &mut budget, &Stop::new())
            .unwrap()
            .map(|d| d.at)
    }

    /// Where the flat sheet's middle line at height `z` crosses [`arched`] about `x = 0`, the
    /// arched piece starting at `u = from`, asked from a floor box about the middle.
    fn crossings(z: f64, from: f64) -> Vec<[Ivl; 3]> {
        let (line, arch) = (flat(z), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let start = [Ivl::new(0.0, 1.0), Ivl::new(from, 1.0), Ivl::new(0.0, 1.0)];
        let mid = Ivl::new(0.5 - 2e-6, 0.5 + 1e-6);
        let mut budget = Budget::new(4096);
        let got = sys.touch(
            &[mid; 3],
            &start,
            1e-5,
            [1e-5, 2.0],
            &mut budget,
            &Stop::new(),
        );
        got.unwrap().unwrap().crossings
    }

    /// Row PF6772: a line 1e-8 past the arch meets it at `u = 0.5 -/+ h`, 3.7e-4 apart, and each
    /// is a seed, also where the piece starts at one of them (the corner of two windows). One
    /// that stays 1e-8 short of it, or touches it, has no crossing: the touch is the seed.
    #[test]
    fn a_line_that_dips_past_a_surface_is_its_two_crossings() {
        let h = (1e-8_f64 / 0.3).sqrt() / 2.0;
        for from in [0.0, 0.5 - h] {
            let got = crossings(-0.3 + 1e-8, from);
            assert_eq!(got.len(), 2, "{got:?}");
            for ([tau, s, _], at) in got.iter().zip([0.5 - h, 0.5 + h]) {
                let r = 1e-12;
                assert!(tau.lo <= at + r && at - r <= tau.hi, "{at}: {tau:?}");
                assert!(s.lo <= at + r && at - r <= s.hi && s.lo >= from, "{s:?}");
            }
        }
        assert!(crossings(-0.3 - 1e-8, 0.0).is_empty());
        assert!(crossings(-0.3, 0.0).is_empty());
    }

    #[test]
    fn an_undecided_touch_just_past_a_piece_is_read_at_its_bound() {
        // PF2475 (12-09 ruling): a touch whose offset is within its rounding has no sign to
        // bracket a root by. Just past the piece (1e-9 in u, 2e-9 in space, well inside the
        // reach sqrt(1e-5 * 2)) it is the edge's touch at the piece's side; 0.01 past (0.02
        // in space) it is not, and the floor box keeps its refusal.
        let r = touch_exact_past(1e-9).unwrap();
        assert_eq!(r.root[1], Ivl::from(0.5 + 1e-9), "{r:?}");
        assert!(r.root[2].lo <= 0.5 && 0.5 <= r.root[2].hi, "{r:?}");
        assert!(touch_exact_past(1e-2).is_none());
    }

    #[test]
    fn a_touch_past_a_piece_that_holds_neither_root_decides_the_box_empty() {
        // The piece from u = 0.5 + 2e-4 holds neither root: the touch is answered as it is,
        // past the piece, so the edge's solve drops the box and keeps no seed.
        let r = touch_past(2e-4).unwrap();
        assert!(r.root[1].hi < 0.5 + 2e-4, "{r:?}");
    }

    #[test]
    fn a_floor_box_is_read_at_a_bound_only_where_the_line_crosses() {
        // OE2-1's CI (pin tests 0145b3fe, 6a51543d, abc02c36): a line following a bound within
        // the coincidence left a run of floor boxes along it, each read at the bound as a root.
        // The flat sheet's middle line at z = -0.27 crosses the arch at x = sqrt(0.1) (u =
        // (1 + x) / 2); the arch's own middle line lies in the arch, so its floor boxes are a
        // stretch's, not a root's.
        let (line, arch) = (flat(-0.27), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (w, u) = (1e-6, 0.5 * (1.0 + 0.1_f64.sqrt()));
        let x = [
            Ivl::new(u - w, u + w),
            Ivl::new(u - w, u + w),
            Ivl::new(0.5 - w, 0.5 + w),
        ];
        let crossing = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        assert!(crossing.transversal(&x));
        let lying = Iso::new(
            Patch::new(&arch, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        assert!(!lying.transversal(&x));
    }

    #[test]
    fn a_transversal_floor_box_at_a_bound_is_read_there_without_a_touch_solve() {
        // SD189: the flat sheet's middle line at z = -0.27 crosses the arch at x = sqrt(0.1)
        // (u0 = (1 + x) / 2). A floor box about the crossing that reaches the arch piece's
        // low `u` bound is transversal, so it is decided at the bound and the touch solve
        // (one budget unit per box) is never asked.
        let (line, arch) = (flat(-0.27), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let (w, u) = (1e-6, 0.5 * (1.0 + 0.1_f64.sqrt()));
        let x = [
            Ivl::new(u - w, u + w),
            Ivl::new(u - w, u + w),
            Ivl::new(0.5 - w, 0.5 + w),
        ];
        let start = [Ivl::new(0.0, 1.0), Ivl::new(u - w, 1.0), Ivl::new(0.0, 1.0)];
        assert!(sys.transversal(&x));
        let mut budget = Budget::new(4096);
        let r = sys
            .floor_box(
                &x,
                &start,
                1e-5,
                [1e-5, 2.0],
                &mut Runs::new((1e-5_f64 * 2.0).sqrt()),
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
            .unwrap()
            .at;
        assert_eq!(budget.used(), 0, "no touch solve");
        assert_eq!(r.root[1], Ivl::from(u - w), "{r:?}");
        assert_eq!(r.region, x);
        let read = sys.at_bound(&x, &start, (1e-5_f64 * 2.0).sqrt());
        assert_eq!(Some(r), read.map(|(r, _)| r));
    }

    #[test]
    fn a_floor_box_about_a_touch_still_finds_the_touch() {
        // SD189: the flat sheet's middle line at z = -0.3 + 1e-8 touches the arch's crown
        // (x = 0, u = 0.5) within the coincidence. A floor box about the crown is not
        // transversal, so it is the touch's, at the crown, as before.
        let (line, arch) = (flat(-0.3 + 1e-8), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let w = 1.5e-6;
        let x = [
            Ivl::new(0.5 - w, 0.5 + w),
            Ivl::new(0.5 - w, 0.5 + w),
            Ivl::new(0.5 - w, 0.5 + w),
        ];
        let start = [
            Ivl::new(0.0, 1.0),
            Ivl::new(0.5 - w, 1.0),
            Ivl::new(0.0, 1.0),
        ];
        assert!(!sys.transversal(&x));
        let mut budget = Budget::new(4096);
        let got = sys
            .floor_box(
                &x,
                &start,
                1e-5,
                [1e-5, 2.0],
                &mut Runs::new((1e-5_f64 * 2.0).sqrt()),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
        let mut again = Budget::new(4096);
        let touch = sys
            .touch(&x, &start, 1e-5, [1e-5, 2.0], &mut again, &Stop::new())
            .unwrap();
        assert!(budget.used() > 0, "the touch solve ran");
        assert_eq!(got, touch);
        let r = got.unwrap().at;
        assert!(r.root[0].lo <= 0.5 && 0.5 <= r.root[0].hi, "{r:?}");
    }

    #[test]
    fn a_touch_beside_a_balls_pole_is_halved_where_its_box_is_longest() {
        // PF8675: a swept tube's rim, 3e-6 off the ball about its end, beside the ball's pole.
        // The ball's normal is nearly nothing there, so `lambda` runs to 5e4, and the columns it
        // is in made `v`, 1e-8 long in space, look the longest side: the solve halved it for
        // ever, the line's 5e-6 left as it was. The box is halved across the line.
        use scx_num::frame::{Frame, Sense};
        use scx_surface::Sphere;
        let ball = Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let (line, ball) = (flat(-1.0 - 3e-6), Surface::Sphere(ball));
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // one quarter arc each way, from the pole: a patch reads its arcs at its middle
        let piece = Extent2d::from_bounds(0.0, 0.0, 0.25, 0.5).unwrap();
        let iso = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&ball, &piece).unwrap(),
        );
        let sys = IsoTouch {
            iso: &iso,
            near: [Expansions::new(iso.curve), Expansions::new(iso.other)],
        };
        let about = |m: f64, w: f64| Ivl::new(m - 0.5 * w, m + 0.5 * w);
        let x = [
            about(0.5, 2.6e-6),
            about(0.2, 3.8e-4),
            about(6.0e-6, 4.5e-9),
            Ivl::new(-5e4, 5e4),
        ];
        let [lo, hi] = sys.halve(&x, &sys.over(&x).unwrap()).unwrap();
        assert_eq!((lo[0].hi, hi[0].lo), (x[0].mid(), x[0].mid()));
        assert_eq!(
            (lo[1..].to_vec(), hi[1..].to_vec()),
            (x[1..].to_vec(), x[1..].to_vec())
        );
    }

    #[test]
    fn a_floor_box_at_a_bound_is_decided_there_by_its_image() {
        // PF2397 (12-09 ruling): the flat sheet's middle line crosses the arch at its middle
        // (0, 0, -0.3). A floor box about it that reaches the arch piece's low `u` bound is
        // decided at that bound when its image is within the edge's reach; wider, or one
        // reaching no bound, is not.
        let (line, arch) = (flat(-0.3), arched());
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&line, &whole).unwrap(),
            true,
            0.5,
            Patch::new(&arch, &whole).unwrap(),
        );
        let w = 1e-6;
        let x = [
            Ivl::new(0.5 - w, 0.5 + w),
            Ivl::new(0.5 - w, 0.5 + w),
            Ivl::new(0.5 - w, 0.5 + w),
        ];
        let start = [
            Ivl::new(0.0, 1.0),
            Ivl::new(0.5 - w, 1.0),
            Ivl::new(0.0, 1.0),
        ];
        let (r, _) = sys.at_bound(&x, &start, 1e-3).unwrap();
        assert_eq!(r.root[1], Ivl::from(0.5 - w), "{r:?}");
        assert_eq!(r.root[0], x[0]);
        assert_eq!(r.region, x);
        // the image (about 4e-6 across) is wider than a reach of 1e-6
        assert!(sys.at_bound(&x, &start, 1e-6).is_none());
        // a box inside the pieces reaches no bound
        let inside = [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)];
        assert!(sys.at_bound(&x, &inside, 1e-3).is_none());
    }

    /// The bilinear sheet over `[0, 1]^2` with the corners `[(0, 0), (0, 1), (1, 0), (1, 1)]`.
    fn bilinear(corners: [[f64; 3]; 4]) -> Surface {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, corners.to_vec()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
    }

    /// Two walls 100 long share a border, one weaving 1e-6 across the other's side, each cut into
    /// `count` pieces: their length is that of the walls, and the search along the border ends, undecided.
    #[test]
    fn a_long_shared_border_in_short_pieces_ends() {
        for count in [1_u32, 64] {
            let wall = |level: bool| {
                let n = f64::from(count);
                let mut knots = vec![0.0];
                knots.extend((0..=count).map(|i| f64::from(i) / n));
                knots.push(1.0);
                let points = (0..=count)
                    .flat_map(|i| {
                        let x = 100.0 * f64::from(i) / n;
                        let z = if i % 2 == 0 { -1e-6 } else { 1e-6 };
                        if level {
                            [[x, 0.0, z], [x, 1.0, z]]
                        } else {
                            [[x, 0.0, 0.0], [x, 0.0, 1.0]]
                        }
                    })
                    .collect();
                let along = KnotVector::new(1, knots).unwrap();
                let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let net = Net::new(count as usize + 1, 2, points).unwrap();
                Surface::Nurbs(Arc::new(NurbsSurface::new(along, up, net, None).unwrap()))
            };
            let (a, b) = (wall(true), wall(false));
            let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
            let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
            let (mut budget, stop) = (Budget::new(100_000), Stop::new());
            let survey = Survey::new(&a, &whole, &b, &whole, [acc, acc], res, &mut budget, &stop);
            let survey = survey.unwrap();
            assert!((survey.found.length() - 100.0).abs() < 1e-3, "{count}");
            let found = survey.plans(&mut budget, &stop).map(|p| p.len());
            assert!(
                matches!(found, Err(SsiError::Unresolved { .. })),
                "{count}: {found:?}"
            );
        }
    }

    /// Whether the line from `(0, 0, z0)` to `(1, 0, z1)` is proved to run beside the low side
    /// (`v = 0`, `z = 0`) of a wall in `y = 0`, 100 long, from `x = at` on for longer than 0.05,
    /// at a floor of 1e-5. The wall's piece ends at `end` of its length.
    fn beside([z0, z1]: [f64; 2], at: f64, end: f64) -> bool {
        let level = bilinear([
            [0.0, 0.0, z0],
            [0.0, 1.0, z0],
            [100.0, 0.0, z1],
            [100.0, 1.0, z1],
        ]);
        let wall = bilinear([
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [100.0, 0.0, 0.0],
            [100.0, 0.0, 1.0],
        ]);
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&level, &whole).unwrap(),
            true,
            0.0,
            Patch::new(&wall, &whole).unwrap(),
        );
        let start = [1.0, end, 1.0].map(|hi| Ivl::new(0.0, hi));
        let on = Ivl::new(at, at + 5e-8);
        sys.beside_bound(&[on, on, Ivl::from(0.0)], &start, 1e-5, 0.05, &Stop::new())
            .unwrap()
    }

    #[test]
    fn a_line_beside_a_side_is_told_from_one_that_crosses_it() {
        // PF9485: no floor box tells the line from the side while it is within half the floor.
        assert!(beside([1e-6, 1e-6], 0.3, 1.0));
        // crossing the side at a slope of 1e-6, it leaves it by 5e-8 over the reach
        assert!(beside([-3e-5, 7e-5], 0.3, 1.0));
        // at a slope of 1e-3 it leaves it by 5e-5, and at 1 at once: one crossing each
        for ends in [[-0.03, 0.07], [-30.0, 70.0]] {
            assert!(!beside(ends, 0.3, 1.0), "{ends:?}");
        }
        // as near as the floor but not half of it, a floor box may tell them apart
        assert!(!beside([1e-5, 1e-5], 0.3, 1.0));
        // the line's piece or the wall's ends before the reach does
        assert!(!beside([1e-6, 1e-6], 0.9999, 1.0));
        assert!(!beside([1e-6, 1e-6], 0.3, 0.3001));
    }

    /// Whether the line `(10 (u - a), 0, 4e-6)` is proved beside the side `(36 (u - a), 0, 0)` of
    /// a wall whose piece ends at `u = end`, from `x = 0` on for longer than 0.05, both over `u`
    /// in `[2^30, 2^30 + 1]` with `a` its middle: there an end of `u` is rounded by 1e-7, 4e-6 of
    /// the side.
    fn beside_far_from_zero(end: f64) -> bool {
        let h = f64::from(1_u32 << 30);
        let a = h + 0.5;
        let sheet = |corners: [[f64; 3]; 4]| {
            let u = KnotVector::new(1, vec![h, h, h + 1.0, h + 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 2, corners.to_vec()).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        let level = sheet([
            [-5.0, 0.0, 4e-6],
            [-5.0, 1.0, 4e-6],
            [5.0, 0.0, 4e-6],
            [5.0, 1.0, 4e-6],
        ]);
        let wall = sheet([
            [-18.0, 0.0, 0.0],
            [-18.0, 0.0, 1.0],
            [18.0, 0.0, 0.0],
            [18.0, 0.0, 1.0],
        ]);
        let whole = Extent2d::from_bounds(h, 0.0, h + 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&level, &whole).unwrap(),
            true,
            0.0,
            Patch::new(&wall, &whole).unwrap(),
        );
        let on = Ivl::new(a, a.next_up());
        let start = [Ivl::new(h, h + 1.0), Ivl::new(h, end), Ivl::new(0.0, 1.0)];
        sys.beside_bound(&[on, on, Ivl::from(0.0)], &start, 1e-5, 0.05, &Stop::new())
            .unwrap()
    }

    #[test]
    fn a_side_that_ends_within_a_rounding_of_the_reach_is_not_read_past_its_end() {
        let middle = f64::from(1_u32 << 30) + 0.5;
        // The side ends at x = 0.049996; at 0.05 the line is 5.4e-6 from it, over half the floor,
        // and 4e-6 from the surface run on.
        assert!(!beside_far_from_zero(middle + 0.05 / 36.0));
        // the same with the wall running on
        assert!(beside_far_from_zero(middle + 0.5));
    }

    #[test]
    fn a_stop_ends_the_proof_of_a_line_beside_a_side() {
        let level = flat(1e-6);
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let patch = Patch::new(&level, &whole).unwrap();
        let sys = Iso::new(patch, true, 0.5, patch);
        let on = Ivl::new(0.3, 0.3 + 5e-8);
        let stop = Stop::new();
        stop.set();
        let start = [Ivl::new(0.0, 1.0); 3];
        let r = sys.beside_bound(&[on, on, Ivl::from(0.5)], &start, 1e-5, 0.05, &stop);
        assert_eq!(r, Err(SsiError::Stopped));
    }

    #[test]
    fn floor_boxes_at_a_bound_that_touch_are_one_run() {
        let mut runs = Runs::new(7.0);
        let mut take = |i: u32| {
            let at = Ivl::new(f64::from(i), f64::from(i) + 1.0);
            let zero = Ivl::from(0.0);
            runs.take(&[at, at, zero], Vec3::new(at, zero, zero))
        };
        assert_eq!(take(0), Run::Opened);
        assert_eq!(take(1), Run::Joined);
        // apart from the first run, then joined to it by the box between them
        assert_eq!(take(3), Run::Opened);
        assert_eq!(take(2), Run::Joined);
        // five boxes are 5 long, 8.7 by the bound of a cube's diagonal; the reach is 7
        assert_eq!(take(4), Run::Long);
        assert_eq!(take(20), Run::Opened);
    }

    #[test]
    fn an_edge_along_a_coincident_stretch_is_undecided_at_its_first_floor_box() {
        // PF1535: a piece's edge (here the line u = 0.3 of the sheet) lying along the other
        // surface (the same sheet) is tangent to it all along, so the touch system has no
        // single root there. Its solve halves across the side that sets the box's size in
        // space and so stops at its first box at the floor, where halving by image width
        // (the `lambda` column and the tangency row) walked the stretch box by box.
        let s = arched();
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sys = Iso::new(
            Patch::new(&s, &uv).unwrap(),
            false,
            0.3,
            Patch::new(&s, &uv).unwrap(),
        );
        let start = [Ivl::new(0.0, 1.0); 3];
        let w = 1e-6;
        let x = [
            Ivl::new(0.5, 0.5 + w),
            Ivl::new(0.3, 0.3 + w),
            Ivl::new(0.5, 0.5 + w),
        ];
        let (floor, tol) = (1e-5, 1e-5);
        // 33 boxes (55 halving by image width).
        let mut budget = Budget::new(64);
        let r = sys.touch(&x, &start, floor, [tol, 2.0], &mut budget, &Stop::new());
        assert!(matches!(r, Ok(None)), "{r:?}");
    }

    /// A cone of `Frame::from_axes(origin, x, z)`, radius `r` and half-angle `half`, whose
    /// slope is `slope` to the bit (the recorded corner join's).
    fn recorded_cone(
        o: [f64; 3],
        x: [f64; 3],
        z: [f64; 3],
        r: f64,
        half: f64,
        slope: f64,
    ) -> Surface {
        let f = scx_num::frame::Frame::from_axes(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(x[0], x[1], x[2]),
            Vec3::new(z[0], z[1], z[2]),
        )
        .unwrap();
        let c = scx_surface::Cone::new(f, Length::from_mm(r), half, scx_num::frame::Sense::Forward)
            .unwrap();
        assert_eq!(c.slope().to_bits(), slope.to_bits(), "slope");
        Surface::Cone(c)
    }

    /// The plan of the pair of pieces `ae` of `a` and `be` of `b` (resolution `1e-5` mm, the
    /// document default), and the budget its loops took.
    fn corner_join_plan(a: &Surface, ae: Extent2d, b: &Surface, be: Extent2d) -> (Loops, u64) {
        let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let stop = Stop::new();
        let s = Survey::new(
            a,
            &ae,
            b,
            &be,
            [acc, acc],
            res,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        let found = s.candidates();
        let p = PiecePair::new(found.piece_of_a(ae).unwrap(), found.piece_of_b(be).unwrap());
        let (pa, pb) = (
            Patch::new(a, &p.a.uv).unwrap(),
            Patch::new(b, &p.b.uv).unwrap(),
        );
        // Main took the whole of 2^22 boxes on the moved frame's pair and more than an hour
        // without a limit.
        let mut budget = Budget::new(1 << 22);
        let plan = s
            .loops(&p, &pa, &pb, &mut budget, &stop)
            .unwrap()
            .unwrap()
            .unwrap();
        (plan, budget.used())
    }

    /// Whether `plan` is one valley of order 2 (refused as untraced).
    fn one_valley(plan: &Loops) -> bool {
        matches!(plan, Loops::Critical { points, .. }
            if points.len() == 1
                && points.iter().all(|c| c.kind == CriticalKind::Valley { flat: false }))
    }

    #[test]
    fn a_tangent_corner_join_moved_far_is_a_valley_found_on_the_pieces_sides() {
        // PF4203: a swept rectangle's corner join (fuzz family 1, seed 5, case 79) turned
        // 1.234 rad and moved about 1.4 m. Two cones of consecutive swept arcs meet G1 along
        // their common section: the pieces touch along the line of the first's side u = 1 and
        // the second's u = 0.0813, gap about 2e-13 mm. The valley search's Gauss-Newton,
        // with the equations in mixed units and each coordinate clamped, stopped in a corner
        // 0.84 mm off the contact; the solve then swept the line box by box (2^22 boxes,
        // more than an hour unlimited). The bounded search walks the sides to the contact.
        let a = recorded_cone(
            [37.84424660964862, -6.418755799387213, 13.8727418914782],
            [-0.4766815852776024, 0.8000797934735664, -0.3642073452479061],
            [0.4176786641893128, 0.5706890511657458, 0.7070067470403464],
            4.9071002078009895,
            -1.5605229329912245,
            -97.33539256731433,
        );
        let b = recorded_cone(
            [33.36210272577841, -5.357605457687782, 8.477304429535707],
            [
                0.9184675445183771,
                -0.24607722446816527,
                0.30961810228800773,
            ],
            [
                -0.10461056781202333,
                -0.9061337267608964,
                -0.4098515564548406,
            ],
            9.825248281060219,
            1.0273645222045156,
            1.6553436633190168,
        );
        let ae = Extent2d::from_bounds(
            0.9999999999999942,
            0.024430792314804762,
            1.0246496253748858,
            0.030926680861600678,
        )
        .unwrap();
        let be = Extent2d::from_bounds(
            0.060319840013488696,
            -3.257371489431325,
            0.08126073018118067,
            -2.996958030315181,
        )
        .unwrap();
        let (plan, used) = corner_join_plan(&a, ae, &b, be);
        assert!(one_valley(&plan), "{plan:?}");
        // 335 units (the race of halving and the trial solve, 256 boxes, first).
        assert!(used <= 512, "{used}");
    }

    #[test]
    fn a_tangent_corner_join_in_its_own_frame_is_a_valley() {
        // PF4203: the same corner join in the frame it was drawn in, a pair of pieces along
        // the same contact (here on the first's side u = 0.0813 and the second's u = 0).
        let a = recorded_cone(
            [-7.3045640816677, 0.33314288682001925, 15.141693138469819],
            [
                0.48783673513643483,
                -0.8593354134844906,
                -0.15348604817006578,
            ],
            [
                -0.7918115388675152,
                -0.5096280142929501,
                0.33662111336647077,
            ],
            9.825248281060295,
            1.0273645222045107,
            1.6553436633189984,
        );
        let b = recorded_cone(
            [-1.7859562254598387, -3.8483329220327946, 16.6865642135161],
            [
                -0.0974518831414925,
                0.8929783311137164,
                -0.43942329323050106,
            ],
            [
                0.9911517726148724,
                0.04709967899265235,
                -0.12409586568933434,
            ],
            4.907100207800973,
            -1.5605229329912245,
            -97.33539256731433,
        );
        let ae = Extent2d::from_bounds(
            0.03937894984579829,
            -3.2573714894312937,
            0.0812607301811772,
            -2.73654457119901,
        )
        .unwrap();
        let be = Extent2d::from_bounds(
            -3.469446951953615e-16,
            0.02443079231488993,
            0.04929925074978118,
            0.030926680861678213,
        )
        .unwrap();
        let (plan, used) = corner_join_plan(&a, ae, &b, be);
        // Main halved this pair (298 units, the clamped search 0.8 mm off the contact) and
        // went on to the next.
        assert!(one_valley(&plan), "{plan:?}");
        // 24 units.
        assert!(used <= 64, "{used}");
    }

    /// The survey of two whole sheets over `[0, 1]^2`, accuracy and resolution `1e-9` mm.
    fn survey_of<'s>(a: &'s Surface, b: &'s Surface, whole: &'s Extent2d) -> Survey<'s> {
        let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
        let mut budget = Budget::unlimited();
        Survey::new(
            a,
            whole,
            b,
            whole,
            [acc, acc],
            res,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// The flat sheet through the origin bent by `x y`: the two cross at the origin along both axes,
    /// tangent there.
    fn saddle() -> Surface {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut pts = Vec::new();
        for x in [-1.0, 1.0] {
            for y in [-1.0, 1.0] {
                pts.push([x, y, 0.5 * y + x * y]);
            }
        }
        let n = NurbsSurface::new(kv(), kv(), Net::new(2, 2, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// The origin on two sheets over `[-1, 1]^2`.
    fn origin() -> TouchEnd {
        TouchEnd {
            point: Point3::ORIGIN,
            uv: [Point2::new(0.5, 0.5); 2],
            err: 1e-9,
            by: 1e-9,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        }
    }

    /// The pair of the two sheets' pieces over `x` and `y`.
    fn over(survey: &Survey<'_>, x: [f64; 2], y: [f64; 2]) -> PiecePair {
        let [u0, u1, v0, v1] = [x[0], x[1], y[0], y[1]].map(|t| 0.5 + 0.5 * t);
        let uv = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
        let (a, b) = (survey.found.piece_of_a(uv), survey.found.piece_of_b(uv));
        PiecePair::new(a.unwrap(), b.unwrap())
    }

    /// A crossing answers for the parts within its own reach alone, though a wider ball is proved to
    /// hold nothing but its arms: a side may cut one of those in two there (rows PF7255, PF7767).
    #[test]
    fn a_crossing_answers_for_its_own_reach_alone() {
        let (bent, flat) = (saddle(), flat(0.0));
        let res = 1e-9;
        for from in [0.0, 0.5] {
            let whole = Extent2d::from_bounds(from, 0.0, 1.0, 1.0).unwrap();
            let survey = survey_of(&bent, &flat, &whole);
            let big = over(&survey, [0.0, 0.1], [-0.05, 0.05]);
            let mut t = survey.stand(&origin(), &big);
            assert!(touch_end::alone(survey.surfaces, &t.end, 0.1, res).is_some());
            assert!(!t.holds(&big, survey.surfaces, res), "{from}");
            let r = 0.5 * t.reach;
            assert!(r < 1e-3, "{r}");
            let small = over(&survey, [0.0, r], [-0.5 * r, 0.5 * r]);
            assert!(t.holds(&small, survey.surfaces, res), "{from}");
            // beside the crossing and off it, well within its reach: halved to it, not planned
            let beside = over(&survey, [0.2 * r, 4.0 * r], [-0.5 * r, 0.5 * r]);
            assert!(t.about(&beside, survey.surfaces, res), "{from}");
        }
    }

    /// A crossing at the seam of a net that closes round and records no period stands at both ends of
    /// the net, and answers for the parts at either by that end's own ball: the inner equator of the
    /// torus `R 7, r 2` against its tangent plane there, the net's seam through the touch, the crossing
    /// found at one end and the part at the other. No part there was held before, so the last ones were
    /// passed over with no proof and the pair refused (#1085). With the seam elsewhere it stands once.
    #[test]
    fn a_crossing_at_the_seam_of_a_net_with_no_period_answers_at_both_its_ends() {
        use scx_num::frame::{Frame, Sense};
        use scx_surface::{Plane, Torus};

        let mm = Length::from_mm;
        let axes = |x, z| Frame::new(Point3::ORIGIN, z, x).unwrap();
        let [x, y, z] =
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|[a, b, c]| Vec3::new(a, b, c));
        let torus = Torus::new(axes(x, z), mm(7.0), mm(2.0), Sense::Forward).unwrap();
        let touch = Point3::new(5.0, 0.0, 0.0);
        let plane = Surface::Plane(Plane::new(Frame::new(touch, x, y).unwrap()));
        let ground = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
        let acc = Accuracy::new(mm(1e-9)).unwrap();
        let res = Resolution::new(mm(1e-9)).unwrap();
        for (from, ends) in [(0.0, vec![0.0, 1.0]), (-0.3, vec![0.0])] {
            let whole = Extent2d::from_bounds(from, -0.5, from + 1.0, -0.25).unwrap();
            let net = Surface::from(Surface::Torus(torus).to_nurbs(&whole).unwrap());
            assert_eq!(
                [net.domain().u.period(), net.domain().v.period()],
                [None; 2]
            );
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let survey = Survey::new(
                &net,
                &whole,
                &plane,
                &ground,
                [acc, acc],
                res,
                &mut budget,
                &stop,
            )
            .unwrap();
            let foot = plane.invert(touch, None, None, &mut budget, &stop).unwrap();
            for &found in &ends {
                let end = TouchEnd {
                    point: touch,
                    uv: [Point2::new(found, -0.5), foot.into_foot().at],
                    ..origin()
                };
                let near = |u: f64| {
                    let r = 1e-7;
                    let (lo, hi) = ((u - r).max(whole.x_min()), (u + r).min(whole.x_max()));
                    let a = Extent2d::from_bounds(lo, -0.5, hi, -0.5 + r).unwrap();
                    let b = end.uv[1];
                    let b = Extent2d::from_bounds(b.x - r, b.y - r, b.x + r, b.y + r).unwrap();
                    let pieces = (survey.found.piece_of_a(a), survey.found.piece_of_b(b));
                    PiecePair::new(pieces.0.unwrap(), pieces.1.unwrap())
                };
                let mut t = survey.stand(&end, &near(found));
                t.reach = 1e-4;
                assert_eq!(t.places.each_ref().map(Vec::len), [ends.len(), 1], "{from}");
                for &at in &ends {
                    let held = t.holds(&near(at), survey.surfaces, 1e-9);
                    assert!(held, "seam at {from}, found at {found}, part at {at}");
                }
            }
        }
    }

    /// The last parts, too small to halve, with no ball proved (one sheet twice: no form). One that
    /// reaches from 0.9 to 1.8 resolutions off is not the crossing, though it comes within a
    /// resolution of it and is no longer than one: it is passed over with no proof. One
    /// about the crossing is the crossing.
    #[test]
    fn a_last_part_that_reaches_past_the_crossing_is_passed_with_no_proof() {
        let sheet = flat(0.0);
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let survey = survey_of(&sheet, &sheet, &whole);
        let r = survey.found.floor();
        for (x, all) in [([0.9 * r, 1.8 * r], false), ([-0.4 * r, 0.4 * r], true)] {
            let p = over(&survey, x, [-0.1 * r, 0.1 * r]);
            let mut t = survey.stand(&origin(), &p);
            assert!(t.meets(&p, r));
            let at = (t.end.point, Length::from_mm(r));
            let (mut left, budget) = (LeftOut::default(), &mut Budget::unlimited());
            let made = survey.beside(&p, &mut t, Some(&mut left), at, budget, &Stop::new());
            assert!(made.unwrap().0.is_empty());
            assert_eq!(left.passed.is_none(), all, "{x:?}");
        }
    }

    /// Row SD288: the sloped flat sheet (`z = c + y / 2`) crosses the arched one (`z = 0.3
    /// x^2 - 0.3`) for `c = -0.1` (along `y = 0.6 x^2 - 0.4`, inside both: closed form),
    /// so [`Survey::meet`] finds a point of each within the coincidence, and halving, which
    /// can then never prove the pair apart, is not run: the halving still answers `false`.
    /// Two flat sheets `0.01` apart in `z` (`0.0089` square to them) hold no such point, so
    /// `meet` answers `false` (their pieces, paired by hand: the slab proof drops the pair).
    #[test]
    fn a_crossing_pair_meets_and_a_parallel_pair_does_not() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (line, arch) = (flat(-0.1), arched());
        let s = survey_of(&line, &arch, &whole);
        let pairs = s.candidates().pairs().to_vec();
        assert!(!pairs.is_empty());
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        for p in &pairs {
            assert!(s.meet(p, &mut budget, &stop).unwrap(), "{p:?}");
            let e = Vec3::new(0.0, 0.0, 1.0);
            let halved =
                s.apart_by_halving(&mut Halving::new(p, e), APART_NODES, &mut budget, &stop);
            assert_ne!(halved.unwrap(), Some(true));
        }
        let (low, high) = (flat(0.0), flat(0.01));
        let s = survey_of(&low, &high, &whole);
        let found = s.candidates();
        let p = PiecePair::new(
            found.piece_of_a(whole).unwrap(),
            found.piece_of_b(whole).unwrap(),
        );
        assert!(found.apart(&p));
        assert!(!s.meet(&p, &mut budget, &stop).unwrap());
    }

    /// Row SD288: [`Survey::race`] keeps what one of its methods alone gives: halving's proof
    /// on [`APART_NODES`] tries, or the trial solve's outcome on its whole [`TRIAL`], never
    /// anything else. Over the pieces of the crossing sheets above (both with the bisector
    /// `z`) and of the two flat sheets `0.01` apart: a pair the race answers apart is proved
    /// apart by halving alone, and a solve it keeps is the whole trial's, root for root. The
    /// flat pair is proved apart in the first round's one try, for one unit.
    #[test]
    fn the_race_keeps_what_one_method_alone_gives() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let e = Vec3::new(0.0, 0.0, 1.0);
        let (e1, e2) = across(e);
        let check = |s: &Survey<'_>, p: &PiecePair| {
            let [sa, sb] = s.surfaces;
            let sys = Crit::new(
                Patch::new(sa, &p.a.uv).unwrap(),
                Patch::new(sb, &p.b.uv).unwrap(),
                e1,
                e2,
            );
            let start = [
                ivl_u(&p.a.uv),
                ivl_v(&p.a.uv),
                ivl_u(&p.b.uv),
                ivl_v(&p.b.uv),
            ];
            let mut budget = Budget::unlimited();
            let mut stalled = None;
            let raced = s
                .race(p, e, &sys, start, &mut stalled, &mut budget, &stop)
                .unwrap();
            let mut alone = Budget::unlimited();
            let halved = s
                .apart_by_halving(&mut Halving::new(p, e), APART_NODES, &mut alone, &stop)
                .unwrap()
                == Some(true);
            let mut trial = Budget::new(TRIAL);
            let tried = s.critical_roots(&sys, start, &mut stalled, &mut trial, &stop);
            match raced {
                Raced::Apart => assert!(halved, "{p:?}"),
                Raced::Trial(r, past) => {
                    // Past the trial, the error's limit is the last round's; the outcome is
                    // the same.
                    assert_eq!(past, matches!(tried, Err(SsiError::Budget(_))));
                    if !past {
                        assert_eq!(format!("{r:?}"), format!("{tried:?}"), "{p:?}");
                    }
                    if r.is_err() {
                        assert!(!halved, "{p:?}");
                    }
                }
            }
            budget.used()
        };
        let (line, arch) = (flat(-0.1), arched());
        let s = survey_of(&line, &arch, &whole);
        let pairs = s.candidates().pairs().to_vec();
        assert!(!pairs.is_empty());
        for p in &pairs {
            check(&s, p);
        }
        let (low, high) = (flat(0.0), flat(0.01));
        let s = survey_of(&low, &high, &whole);
        let found = s.candidates();
        let p = PiecePair::new(
            found.piece_of_a(whole).unwrap(),
            found.piece_of_b(whole).unwrap(),
        );
        assert_eq!(check(&s, &p), 1);
    }

    /// Row PF2824: the jets the survey keeps over a piece, and the critical system made with
    /// them, give the bits the patch gives over that box, asked once or again; and a piece
    /// the candidates keep is the piece a fresh survey makes over the same box.
    #[test]
    fn kept_jets_and_pieces_are_the_ones_made_again() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (line, arch) = (flat(-0.1), arched());
        let bits = |j: Option<Jet>| format!("{j:?}");
        let s = survey_of(&line, &arch, &whole);
        let fresh = survey_of(&line, &arch, &whole);
        let boxes = [
            whole,
            Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap(),
            Extent2d::from_bounds(0.25, 0.5, 0.75, 0.625).unwrap(),
        ];
        let (e1, e2) = across(Vec3::new(0.0, 0.0, 1.0));
        for uv in &boxes {
            let (pa, pb) = (
                Patch::new(&line, uv).unwrap(),
                Patch::new(&arch, uv).unwrap(),
            );
            for _ in 0..2 {
                assert_eq!(
                    bits(s.whole_jet(0, &pa, uv)),
                    bits(pa.jet(ivl_u(uv), ivl_v(uv)))
                );
                assert_eq!(
                    bits(s.whole_jet(1, &pb, uv)),
                    bits(pb.jet(ivl_u(uv), ivl_v(uv)))
                );
                assert_eq!(
                    s.candidates().piece_of_a(*uv),
                    fresh.candidates().piece_of_a(*uv)
                );
                assert_eq!(
                    s.candidates().piece_of_b(*uv),
                    fresh.candidates().piece_of_b(*uv)
                );
            }
            let start = [ivl_u(uv), ivl_v(uv), ivl_u(uv), ivl_v(uv)];
            let kept = (
                s.whole_jet(0, &pa, uv).unwrap(),
                s.whole_jet(1, &pb, uv).unwrap(),
            );
            let made = Crit::new(pa, pb, e1, e2);
            let with = Crit::of_pair(pa, pb, e1, e2, start, &kept);
            let inner = [
                Ivl::new(0.5, 0.75),
                Ivl::new(0.5, 0.625),
                Ivl::new(0.25, 0.5),
                Ivl::new(0.5, 0.625),
            ];
            for x in [start, inner] {
                let (a, b) = with.jets(&x).unwrap();
                let (c, d) = made.jets(&x).unwrap();
                assert_eq!(format!("{a:?}{b:?}"), format!("{c:?}{d:?}"));
            }
        }
    }

    /// Row PF4331: under [`Seeding::Sampled`] the plans carry the rim seeds the proved
    /// seeding has, and no pair's interior start: those are searched by `settled` after the
    /// march, one pair at a time, each passed over where a curve found runs through it (the
    /// pin's `find_interior_curves_from_node_pairs`). Two spheres of radius 2 crossing at a
    /// shallow angle (centres about `0.22` apart), as NURBS: the survey leaves many pairs along each
    /// curve. Seeding every pair's start up front put one seed per pair into the march, which
    /// on aircraft feature 94's fairing (117468 pairs) marched until memory ran out.
    #[test]
    fn sampled_plans_carry_no_interior_start() {
        use scx_num::frame::{Frame, Sense};
        use scx_surface::Sphere;
        let ball = |c: [f64; 3]| {
            let f = Frame::new(
                Point3::new(c[0], c[1], c[2]),
                Vec3::new(0.3, -0.4, 0.866_025_403_784_438_6),
                Vec3::new(0.0, 0.908, 0.419),
            )
            .unwrap();
            let s = Sphere::new(f, Length::from_mm(2.0), Sense::Forward).unwrap();
            let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            (
                Surface::Nurbs(Arc::new(Surface::Sphere(s).to_nurbs(&whole).unwrap())),
                whole,
            )
        };
        let ((a, ae), (b, be)) = (ball([0.0; 3]), ball([0.2, 0.1, 0.0]));
        let acc = Accuracy::new(Length::from_mm(1e-6)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let survey = Survey::new(&a, &ae, &b, &be, [acc, acc], res, &mut budget, &stop).unwrap();
        let plans = |seeding| {
            survey
                .planned(
                    None,
                    None,
                    &[],
                    seeding,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
        };
        let (proved, sampled) = (plans(Seeding::Proved), plans(Seeding::Sampled));
        assert!(proved.len() > 8, "{} plans", proved.len());
        let seeds = |ps: &[Plan]| ps.iter().map(|p| p.seeds.len()).sum::<usize>();
        assert!(
            sampled
                .iter()
                .flat_map(|p| &p.seeds)
                .all(|s| s.site != Site::Interior)
        );
        assert!(
            seeds(&sampled) <= seeds(&proved),
            "{} sampled seeds, {} proved, {} plans",
            seeds(&sampled),
            seeds(&proved),
            proved.len()
        );
    }

    /// Over the first eighth of a turn from the ruling of the cone `0.5 - 0.05 z` in the plane `y = 0`, and the
    /// rod of radius 0.5 inside it along that ruling, its axis turned about the ruling by
    /// `turn` and leaning by `lean` to the cone's normal there: `ask` of the survey, the critical
    /// system and the pair's box.
    fn beside_a_ruling<T>(
        turn: f64,
        lean: f64,
        ask: impl Fn(&Survey<'_>, &Crit<'_>, [Ivl; 4]) -> T,
    ) -> T {
        use core::f64::consts::FRAC_PI_4;
        use scx_num::fmath;
        use scx_num::frame::{Frame, Sense};
        use scx_surface::{Cone as ConeSurface, Cylinder};
        let mm = Length::from_mm;
        let (k, r) = (-0.05, 0.5);
        let c = 1.0 / fmath::hypot(k, 1.0);
        let (d, n) = (Vec3::new(k * c, 0.0, c), Vec3::new(c, 0.0, -k * c));
        let (sin, cos) = fmath::sin_cos(turn);
        let side = n * cos + Vec3::new(0.0, sin, 0.0);
        let cone = ConeSurface::new(Frame::WORLD, mm(r), fmath::atan(k), Sense::Forward).unwrap();
        let foot = Point3::new(r, 0.0, 0.0) + side * -r;
        let frame = Frame::new(foot, d + n * lean, side).unwrap();
        let rod = Cylinder::new(frame, mm(r), Sense::Forward).unwrap();
        let over = |to: &dyn Fn(Point2) -> Point2, h: [f64; 2]| {
            Extent2d::spanning(to(Point2::new(0.0, h[0])), to(Point2::new(FRAC_PI_4, h[1])))
                .unwrap()
        };
        let ae = over(&|p| cone.from_step(p), [-0.5, 4.0]);
        let be = over(&|p| rod.from_step(p), [-1.0, 5.0]);
        let (a, b) = (Surface::Cone(cone), Surface::Cylinder(rod));
        let acc = Accuracy::new(mm(1e-5)).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let survey = Survey::new(
            &a,
            &ae,
            &b,
            &be,
            [acc; 2],
            Resolution::DEFAULT,
            &mut budget,
            &stop,
        )
        .unwrap();
        let found = survey.candidates();
        let pair = PiecePair::new(found.piece_of_a(ae).unwrap(), found.piece_of_b(be).unwrap());
        let (pa, pb, [ca, cb], _) = survey.cones(&pair).unwrap();
        let sign = if ca.axis.dot(cb.axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let (e1, e2) = across((ca.axis + cb.axis * sign).normalized().unwrap().as_vec());
        let sys = Crit::new(pa, pb, e1, e2);
        ask(
            &survey,
            &sys,
            [ivl_u(&ae), ivl_v(&ae), ivl_u(&be), ivl_v(&be)],
        )
    }

    #[test]
    fn a_cone_and_a_rod_turned_a_hair_about_their_ruling_are_proved_by_whole_rulings() {
        // PF7646: no point of parallel normals, which the sweep alone took 2.3 million boxes to say.
        let stop = Stop::new();
        for turn in [3e-6, 4.714e-6, 1e-5, -1e-5, 3e-5, -3e-5] {
            beside_a_ruling(turn, 0.0, |survey, sys, start| {
                let mut budget = Budget::unlimited();
                let roots = survey.swept(sys, start, &mut None, &mut budget, &stop);
                assert!(roots.unwrap().is_empty(), "{turn}");
                assert!(
                    budget.used() <= SWEEP + RULINGS,
                    "{turn}: {}",
                    budget.used()
                );
            });
        }
        // Nearer each other yet the sweep stalls at the resolution in its first hundred boxes, and
        // that refusal stands; the rulings are told apart all the same.
        for turn in [1e-6, -1e-6, -3e-6] {
            beside_a_ruling(turn, 0.0, |survey, sys, start| {
                let budget = &mut Budget::unlimited();
                assert!(survey.apart_by_rulings(sys, start, budget, &stop).unwrap());
                let roots = survey.swept(sys, start, &mut None, budget, &stop);
                assert!(matches!(roots, Err(SsiError::Unresolved { .. })), "{turn}");
            });
        }
        // Where the sweep is short enough to run whole it says the same.
        for turn in [1e-2, -1e-2] {
            beside_a_ruling(turn, 0.0, |survey, sys, start| {
                let budget = &mut Budget::unlimited();
                assert!(
                    survey.apart_by_rulings(sys, start, budget, &stop).unwrap(),
                    "{turn}"
                );
                let roots = survey.critical_roots(sys, start, &mut None, budget, &stop);
                assert!(roots.unwrap().is_empty(), "{turn}");
            });
        }
    }

    #[test]
    fn whole_rulings_prove_nothing_of_a_pair_with_a_critical_point() {
        let stop = Stop::new();
        // Not turned, the two touch all along the ruling, every point of it critical.
        beside_a_ruling(0.0, 0.0, |survey, sys, start| {
            let budget = &mut Budget::unlimited();
            assert!(!survey.apart_by_rulings(sys, start, budget, &stop).unwrap());
            assert!(budget.used() <= RULINGS);
        });
        // Leaning by -1e-3 the rod's normal is the cone's `0.2` of a turn's angle off the ruling (`0.05 (1 -
        // cos u) = 1e-3`), and they stand over each other where the cone's radius is `0.5 cos`
        // of its half angle, 0.012 up: one point.
        beside_a_ruling(0.0, -1e-3, |survey, sys, start| {
            let budget = &mut Budget::unlimited();
            assert!(!survey.apart_by_rulings(sys, start, budget, &stop).unwrap());
            let roots = survey.swept(sys, start, &mut None, budget, &stop).unwrap();
            assert_eq!(roots.len(), 1);
        });
        // A caller's own smaller limit stays the caller's.
        beside_a_ruling(3e-6, 0.0, |survey, sys, start| {
            for limit in [100, SWEEP + 100] {
                let budget = &mut Budget::new(limit);
                match survey.swept(sys, start, &mut None, budget, &stop) {
                    Err(SsiError::Budget(e)) => assert_eq!(e.limit, limit),
                    r => assert!(r.is_err(), "{limit}"),
                }
            }
            // And so does what the caller's payer has ([`Budget::within`]), for the same work.
            for payer in [0, 100, SWEEP - 1, SWEEP, SWEEP + 100] {
                let budget = &mut Budget::within(1 << 20, payer);
                match survey.swept(sys, start, &mut None, budget, &stop) {
                    Err(SsiError::Budget(e)) => assert_eq!(e.limit, 1 << 20, "{payer}"),
                    r => panic!("{payer}: {r:?}"),
                }
                assert_eq!(budget.charged(), payer + 1);
            }
        });
    }

    /// The heights that make [`quartic`] `x^4 + y^4`.
    const FOURTH: [f64; 5] = [1.0, -1.0, 1.0, -1.0, 1.0];

    /// The sheet over `[0, 1]^2` whose height over `[-1, 1]^2` is `f(x) + f(y)`, `f` the
    /// polynomial of degree 4 with the heights `side`.
    fn quartic(side: [f64; 5]) -> Surface {
        let kv = || {
            let ends = [0.0, 1.0].into_iter();
            KnotVector::new(4, ends.flat_map(|t| [t; 5]).collect()).unwrap()
        };
        let at = [-1.0, -0.5, 0.0, 0.5, 1.0];
        let mut pts = Vec::new();
        for (x, p) in at.iter().zip(side) {
            for (y, q) in at.iter().zip(side) {
                pts.push([*x, *y, p + q]);
            }
        }
        let n = NurbsSurface::new(kv(), kv(), Net::new(5, 5, pts).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// That `ask` ends where its budget's payer has no more ([`Budget::within`]), one unit past it
    /// and with the limit named, for the work it does on a budget of that limit; and that with
    /// enough to pay from it is the same as without a limit.
    fn ends_with_its_payer<T: PartialEq + core::fmt::Debug>(
        name: &str,
        ask: impl Fn(&mut Budget) -> Result<T, SsiError>,
    ) {
        let on = |mut budget: Budget| (ask(&mut budget), budget.charged());
        let limit = 1 << 30;
        let free = on(Budget::unlimited());
        let work = free.1;
        assert!(work > 0, "{name}");
        let step = usize::try_from(work / 9 + 1).unwrap();
        for payer in (0..work).step_by(step).chain([work - 1]) {
            let (got, charged) = on(Budget::within(limit, payer));
            let ended = Budget::new(limit).charge(limit + 1).unwrap_err();
            assert_eq!(got, Err(ended.into()), "{name}: {payer} of {work}");
            assert_eq!(charged, payer + 1, "{name}: {payer} of {work}");
            assert_eq!(charged, on(Budget::new(payer)).1, "{name}: {payer}");
        }
        for payer in [work, work + 1] {
            assert_eq!(on(Budget::within(limit, payer)), free, "{name}");
        }
    }

    /// A survey ends where its caller's payer has no more in every part that has units of its own:
    /// its plans, also under a low limit of its own, which is its ceiling and not the caller's end,
    /// the race of a pair, and the starts about a common normal.
    #[test]
    fn a_survey_ends_where_its_payer_has_no_more() {
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let pair = |s: &Survey<'_>| {
            let found = s.candidates();
            PiecePair::new(
                found.piece_of_a(whole).unwrap(),
                found.piece_of_b(whole).unwrap(),
            )
        };
        for (name, a, b) in [
            ("crossing", flat(-0.1), arched()),
            ("tangent", flat(0.0), saddle()),
            (
                "flat touch",
                quartic([0.0; 5]),
                quartic(FOURTH.map(|h| h / 10.0)),
            ),
        ] {
            for own in [SURVEY_WORK, 300] {
                let s = survey_of(&a, &b, &whole).with_work(own);
                ends_with_its_payer(&format!("{name}, {own}"), |budget| s.plans(budget, &stop));
            }
        }
        let up = Vec3::new(0.0, 0.0, 1.0);
        let (e1, e2) = across(up);
        for (name, a, b) in [
            ("race, crossing", flat(-0.1), arched()),
            ("race, apart", flat(0.0), flat(0.01)),
            ("race, tangent", flat(0.0), saddle()),
        ] {
            let s = survey_of(&a, &b, &whole);
            let p = pair(&s);
            let of = |s| Patch::new(s, &whole).unwrap();
            let sys = Crit::new(of(&a), of(&b), e1, e2);
            let start = [Ivl::new(0.0, 1.0); 4];
            ends_with_its_payer(name, |budget| {
                let raced = s.race(&p, up, &sys, start, &mut None, budget, &stop)?;
                Ok(match raced {
                    Raced::Apart => "apart".to_owned(),
                    Raced::Trial(tried, past) => format!("{past} {tried:?}"),
                })
            });
        }
        // `(x^2 + y^2) / 2 - 0.2` over a plane: a loop about their common normal
        let bowl = quartic([1.0, 0.0, -1.0 / 3.0, 0.0, 1.0].map(|h| h / 2.0 - 0.1));
        let plane = quartic([0.0; 5]);
        let s = survey_of(&plane, &bowl, &whole);
        let p = pair(&s);
        ends_with_its_payer("starts", |budget| s.loop_starts(&p, budget, &stop));
    }
}
