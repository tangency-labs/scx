// Written for solidcorex. Apache-2.0.
use super::*;
use scx_num::{frame::Sense, vector2d::Point2};
use scx_planar::{Region, Segment};

fn plate() -> Result<scx_make::Made<scx_make::ExtrudeFaces>, Error> {
    let doc = Document::default();
    let p = Point2::new;
    let (a, b, c, d) = (p(0., 0.), p(64., 0.), p(64., 64.), p(0., 64.));
    let mut holes = Vec::new();
    for x in (4..64).step_by(8) {
        for y in (4..64).step_by(8) {
            let center = p(f64::from(x), f64::from(y));
            holes.push(vec![Segment::circle(center, 1., Sense::Reversed)]);
        }
    }
    let region = Region::new(
        vec![
            Segment::line(a, b),
            Segment::line(b, c),
            Segment::line(c, d),
            Segment::line(d, a),
        ],
        holes,
        doc.resolution(),
    )
    .map_err(|_| Error::Invalid)?;
    let span = scx_make::Span {
        start: Length::ZERO,
        end: Length::from_mm(7.),
    };
    scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Invalid)
}

fn drilled_plate() -> Result<BrepSolid, Error> {
    BrepSolid::metered_only(plate()?.body)
}

#[test]
fn keeping_the_overrun_face_still_misses_the_nearest_point() -> Result<(), Error> {
    use scx_num::extent2d::Extent2d;
    let made = plate()?;
    let cap = made.faces.end;
    let wall = *made
        .faces
        .walls
        .first()
        .and_then(|w| w.get(1))
        .ok_or(Error::Defect)?;
    // On the analytic plate the cap is 15 steps away and the x=64
    // wall is 16 steps away. All offsets are exactly representable.
    let step = 1. / 8_388_608.; // 2^-23 mm
    let end = 64. - 32. * step;
    let p = Point3::new(64. - 16. * step, 32., 7. - 15. * step);
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let original = BrepSolid::metered_only(made.body)?;
    assert!(original.index.is_some());
    let nearest = original.closest_with(p, &mut budget, &stop)?;
    assert!(nearest.exact);
    assert_eq!(nearest.member, Entity::Face(cap));
    assert_eq!(nearest.point, Point3::new(p.x, p.y, 7.));
    assert_eq!(nearest.distance.mm(), 15. * step);

    // Replace only the supporting plane by the same bilinear surface
    // with an earlier end knot. Its continuation contains that same foot.
    let mut draft = original.body.edit();
    let top = draft.face_mut(cap).ok_or(Error::Defect)?;
    let uv = Extent2d::from_bounds(0., 0., end, 64.).ok_or(Error::Defect)?;
    top.surface = top
        .surface
        .to_nurbs(&uv)
        .map_err(|_| Error::Invalid)?
        .into();
    let (body, _) = draft
        .finish(&Document::default())
        .map_err(|_| Error::Defect)?;
    let face = body.face(cap).ok_or(Error::Defect)?;
    let uv = Point2::new(p.x, p.y);
    assert!(face.uv_box().ok_or(Error::Defect)?.x_max() < uv.x);
    assert_eq!(face.contains_uv(uv), Some(UvSide::Inside));
    assert_eq!(face.surface().point(uv), nearest.point);

    // Characterize the reason for refusing this snapshot. Even passing
    // every face to the kernel leaves the cap's interior foot unsearched.
    // Revisit the refusal when inversion covers the continuation.
    let ids = body.faces().map(Face::id).collect::<Vec<_>>();
    assert_eq!(ids.len(), 70);
    let foot = face_uv(&body, cap, p, &mut budget, &stop).map_err(query_error)?;
    assert_eq!(foot.uv.x, end);
    assert_eq!(foot.side, Some(UvSide::Inside));
    assert!(foot.gap.mm() > 16. * step);
    let hit = closest_to_point(&body, &ids, &[], p, &mut budget, &stop)
        .map_err(query_error)?
        .ok_or(Error::Defect)?;
    assert_eq!(hit.member, Entity::Face(wall));
    assert_eq!(hit.distance.mm(), 16. * step);
    assert!(hit.exact && hit.distance > nearest.distance);
    assert!(matches!(
        BrepSolid::metered_only(body),
        Err(Error::Unsupported)
    ));
    Ok(())
}

fn block_with_spline_cap(end: f64) -> Result<(Brep, FaceId), Error> {
    use scx_num::extent2d::Extent2d;
    let doc = Document::default();
    let made = scx_make::block(
        &Frame::WORLD,
        [Length::from_mm(1.); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|_| Error::Invalid)?;
    let id = made.faces.top;
    // The same top plane x=u, y=v, z=1. Only the end knot changes.
    // The outer trim still reaches x=1 on the end piece's continuation.
    let uv = Extent2d::from_bounds(0., 0., end, 1.).ok_or(Error::Invalid)?;
    let mut draft = made.body.edit();
    let top = draft.face_mut(id).ok_or(Error::Defect)?;
    top.surface = top
        .surface
        .to_nurbs(&uv)
        .map_err(|_| Error::Invalid)?
        .into();
    draft
        .finish(&doc)
        .map(|(body, _)| (body, id))
        .map_err(|_| Error::Defect)
}

#[test]
fn a_spline_continuation_cannot_hide_outside_the_face_box() -> Result<(), Error> {
    let (short, id) = block_with_spline_cap(1. - 1e-6)?;
    let face = short.face(id).ok_or(Error::Defect)?;
    let uv = face.uv_box().ok_or(Error::Defect)?;
    assert!(uv.x_max() < 1.);
    assert!(face.net_reach().ok_or(Error::Defect)?.x_max() >= 1.);
    // The ungrown box omits the strip. Resolution padding on this
    // particular unit plane masks the error in the grown box.
    assert!(face.surface_box().ok_or(Error::Defect)?.x_max() < 1.);
    assert!(matches!(
        BrepSolid::metered_only(short),
        Err(Error::Unsupported)
    ));
    // One step short leaves a genuine continuation. Its travel fits
    // within the rounding allowance. The original trim is unchanged.
    let (rounded, id) = block_with_spline_cap(1.0_f64.next_down())?;
    let pad = continuation(rounded.face(id).ok_or(Error::Defect)?).ok_or(Error::Defect)?;
    assert!(pad >= 1. - 1.0_f64.next_down());
    let bx = rounded.bounding_box().ok_or(Error::Defect)?;
    let solid = BrepSolid::metered_only(rounded)?;
    assert!(solid.spatial_bounds().max[0] > bx.max().x);
    let boxes = solid.boxes.as_ref().ok_or(Error::Defect)?;
    for (face, padded) in solid.body().faces().zip(boxes) {
        let original = index::cover(face).ok_or(Error::Defect)?;
        assert!(padded.x_min() < original.x_min());
        assert!(padded.x_max() > original.x_max());
    }
    assert_eq!(
        solid
            .body()
            .face(id)
            .ok_or(Error::Defect)?
            .uv_box()
            .ok_or(Error::Defect)?
            .x_max(),
        1.0_f64.next_down()
    );
    for x in [0.5, 0.95] {
        let d = solid.query([x, 0.5, 1.25], &mut Budget::unlimited(), &Stop::new())?;
        assert!((d - 0.25).abs() < 1e-14);
    }
    // At the seam the surface and wall tie. Even if the sign or
    // global proof is inconclusive, the trim witness must survive.
    let seam = solid.closest_with(
        Point3::new(1., 0.5, 1.25),
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    assert_eq!(seam.distance.mm(), 0.25);
    assert_eq!(seam.point, Point3::new(1., 0.5, 1.));
    let exact = BrepSolid::metered_only(block_with_spline_cap(1.)?.0)?;
    assert!(exact.boxes.is_some());
    let [x, y, z] = exact.spatial_bounds().max;
    assert!(x >= 1. && y >= 1. && z >= 1.);
    Ok(())
}

#[test]
fn a_clamped_inside_foot_can_hide_a_closer_point_on_an_admitted_strip() -> Result<(), Error> {
    let step = 1. / 1_073_741_824.; // 2^-30 mm
    let end = 1. - 4. * step;
    let (body, cap) = block_with_spline_cap(end)?;
    let block = BrepSolid::metered_only(body)?;
    let height = 1. / 8192.;
    let above = |x| Point3::new(x, 0.5, 1. + height);
    let stop = Stop::new();
    let mut work = Budget::unlimited();

    // The wall wins when closer to x=1 than to the clamped foot.
    // Replacing the same wall by a spline forces the rim-verification
    // path as well as the fast path on the original block.
    let Entity::Face(wall) = block
        .nearest(above(1. - step), &mut work, &stop)?
        .hit
        .member
    else {
        return Err(Error::Defect);
    };
    assert_ne!(wall, cap);
    let uv = block
        .body
        .face(wall)
        .and_then(Face::uv_box)
        .ok_or(Error::Defect)?;
    let mut draft = block.body.edit();
    let side = draft.face_mut(wall).ok_or(Error::Defect)?;
    side.surface = side
        .surface
        .to_nurbs(&uv)
        .map_err(|_| Error::Invalid)?
        .into();
    let second = BrepSolid::metered_only(
        draft
            .finish(&Document::default())
            .map_err(|_| Error::Defect)?
            .0,
    )?;

    for (solid, fast) in [(&block, true), (&second, false)] {
        for (x, winner) in [(end + step, cap), (1. - step, wall)] {
            let p = above(x);
            let trim = solid.body.face(cap).ok_or(Error::Defect)?;
            let uv = Point2::new(x, p.y);
            assert_eq!(trim.contains_uv(uv), Some(UvSide::Inside));
            assert_eq!(trim.surface().point(uv), Point3::new(x, p.y, 1.));
            let foot = face_uv(&solid.body, cap, p, &mut work, &stop).map_err(query_error)?;
            assert_eq!(foot.side, Some(UvSide::Inside));
            assert_eq!(foot.uv.x, end);
            let raw = solid.nearest(p, &mut work, &stop)?.hit;
            assert_eq!(raw.exact, fast);
            assert_eq!(
                solid.unresolved_continuation(p, &raw, &mut work, &stop)?,
                Some(cap)
            );
            let mut budget = Budget::unlimited();
            let hit = solid.closest_with(p, &mut budget, &stop)?;
            assert_eq!(hit.member, Entity::Face(winner));
            assert!(hit.distance.mm() > height);
            assert!(!hit.exact);
            assert_eq!(
                solid.query(p.to_array(), &mut work, &stop),
                Err(Error::Unknown)
            );
            assert_eq!(
                solid.closest_with(p, &mut Budget::new(budget.used() - 1), &stop),
                Err(Error::Limit)
            );
        }
        // A nearby foot in the natural span still gives the signed distance.
        assert_eq!(
            solid.query(above(end - step).to_array(), &mut work, &stop)?,
            height
        );
    }
    let contact = Point3::new(end, 0.5, 1.);
    let zero = block.closest_with(contact, &mut work, &stop)?;
    assert_eq!(zero.point, contact);
    assert!(zero.exact);
    Ok(())
}

#[test]
fn bore_rims_match_full_verification_and_direct_search() -> Result<(), Error> {
    let mut solid = drilled_plate()?;
    assert_eq!(solid.faces.len(), 70);
    let stop = Stop::new();
    let mut initial = Budget::unlimited();
    let mut verified = Budget::unlimited();
    let mut scanned = Budget::unlimited();
    let mut total = Budget::unlimited();
    let mut direct = Budget::unlimited();
    let mut direct_initial = Budget::unlimited();
    let mut count = 0;
    for x in (4..64).step_by(8) {
        for y in (4..64).step_by(8) {
            // The nearest point is on the rim shared by the bore and
            // cap. Either may own the tie, in ascending face ID order.
            let p = Point3::new(f64::from(x), f64::from(y) + 0.5, 8.);
            let search = solid.nearest(p, &mut initial, &stop)?;
            assert!(!search.hit.exact, "{p:?}");
            assert!(solid.boundary_minima_checked(p, &search, &mut verified, &stop)?);
            let indexed = solid.closest_with(p, &mut total, &stop)?;
            let tree = solid.index.take();
            let all = solid.nearest(p, &mut direct_initial, &stop)?;
            assert_eq!(search.hit, all.hit, "{p:?}");
            assert!(solid.boundary_minima_checked(p, &all, &mut scanned, &stop)?);
            let brute = solid.closest_with(p, &mut direct, &stop)?;
            solid.index = tree;
            assert_eq!(indexed, brute, "{p:?}");
            assert!(indexed.exact);
            assert!((indexed.distance.mm() - hypot(0.5, 1.)).abs() < 1e-12);
            count += 1;
        }
    }
    eprintln!(
        "{count} bore rims, initial {} vs {}, verification {} vs {}, full closest {}",
        initial.used(),
        direct_initial.used(),
        verified.used(),
        scanned.used(),
        direct.used()
    );
    assert_eq!(direct.used(), direct_initial.used() + scanned.used());
    assert_eq!(total.used(), initial.used() + verified.used());
    assert!(verified.used() < scanned.used());
    assert!(total.used() < direct.used());
    Ok(())
}

#[test]
fn check_the_cutoff_and_the_callers_remaining_budget() -> Result<(), Error> {
    let solid = drilled_plate()?;
    let p = Point3::new(28., 28.5, 8.);
    let stop = Stop::new();
    let mut work = Budget::unlimited();
    let search = solid.nearest(p, &mut work, &stop)?;
    let zone = solid.body.resolution().zone().mm();
    let radius = support::upper(p, &search.hit, zone, 0.).ok_or(Error::Defect)?;
    let kept = search
        .verification_faces(Some(radius))
        .ok_or(Error::Defect)?;
    assert!(kept.len() < solid.faces.len());
    assert!(kept.windows(2).all(|pair| matches!(pair, [a, b] if a < b)));
    assert!(kept.iter().any(|&id| Entity::Face(id) == search.hit.member));
    let boxes = solid.boxes.as_ref().ok_or(Error::Defect)?;
    for (&id, b) in solid.faces.iter().zip(boxes) {
        if !kept.contains(&id) {
            assert!(b.separation_lower(p) > radius);
        }
    }
    // The smallest item radius is also the final tree cutoff. Its box
    // cannot be pruned by a larger one, and ancestor radii are no smaller.
    let cutoff = boxes
        .iter()
        .map(|b| b.radius_upper(p))
        .fold(f64::INFINITY, f64::min);
    assert_eq!(search.verification_faces(Some(cutoff)), Some(kept));
    assert!(search.verification_faces(Some(cutoff.next_up())).is_none());
    assert!(search.verification_faces(None).is_none());

    let initial = work.used();
    assert!(solid.boundary_minima_checked(p, &search, &mut work, &stop)?);
    assert!(work.used() > initial);
    let run = |limit| solid.closest_with(p, &mut Budget::new(limit), &stop);
    assert!(run(work.used())?.exact);
    for limit in initial..work.used() {
        assert_eq!(run(limit), Err(Error::Limit));
    }
    stop.set();
    assert_eq!(
        solid.boundary_minima_checked(p, &search, &mut work, &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn equal_and_nearby_bores_preserve_ties_and_uncertainty() -> Result<(), Error> {
    // Reinsert the first face. Live IDs now have a gap, so a box's
    // position in the dense snapshot no longer matches its face ID.
    let plate = drilled_plate()?;
    let id = *plate.faces.first().ok_or(Error::Defect)?;
    let mut draft = plate.body.into_draft();
    let face = draft.remove_face(id).ok_or(Error::Defect)?;
    let new = draft.add_face(face).map_err(|_| Error::Defect)?;
    let (body, _) = draft
        .finish(&Document::default())
        .map_err(|_| Error::Defect)?;
    let mut solid = BrepSolid::metered_only(body)?;
    assert!(new.index() >= solid.faces.len());
    let zone = solid.body.resolution().zone().mm();
    let stop = Stop::new();
    let mut uncertain = 0;
    let mut signed = 0;
    // x=32 bisects adjacent bores. x=29 meets a seam, with a shared
    // rim at either end. Include one-ulp steps as well as the trim band.
    for x in [29_f64, 32.] {
        for u in [x.next_down(), x, x.next_up(), x - zone / 2., x + zone / 2.] {
            for z in [-1., 0., 3.5, 7., 8.] {
                let p = Point3::new(u, 28., z);
                let read = |s: &BrepSolid| {
                    let mut budget = Budget::unlimited();
                    (
                        s.closest_with(p, &mut budget, &stop),
                        s.query(p.to_array(), &mut budget, &stop),
                    )
                };
                let indexed = read(&solid);
                let tree = solid.index.take();
                let brute = read(&solid);
                solid.index = tree;
                assert_eq!(indexed, brute, "{p:?}");
                if !indexed.0?.exact {
                    assert_eq!(indexed.1, Err(Error::Unknown));
                    uncertain += 1;
                }
                match indexed.1 {
                    Ok(_) => signed += 1,
                    Err(Error::Unknown) => {}
                    Err(e) => return Err(e),
                }
            }
        }
    }
    eprintln!("50 near-ties, {uncertain} upper estimates, {signed} signed distances");
    assert!(uncertain > 0 && signed > 0);
    Ok(())
}
