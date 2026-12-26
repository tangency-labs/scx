// Written for solidcorex. Apache-2.0.
use super::*;
use scx_num::{frame::Sense, vector2d::Point2};
use scx_planar::{Region, Segment};

fn plate() -> Result<scx_make::Made<scx_make::ExtrudeFaces>, Error> {
    plate_of_side(64)
}

fn plate_of_side(side: i32) -> Result<scx_make::Made<scx_make::ExtrudeFaces>, Error> {
    let span = f64::from(side);
    let doc = Document::default();
    let p = Point2::new;
    let (a, b, c, d) = (p(0., 0.), p(span, 0.), p(span, span), p(0., span));
    let mut holes = Vec::new();
    for x in (4..side).step_by(8) {
        for y in (4..side).step_by(8) {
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

#[test]
fn a_spline_continuation_cannot_hide_outside_the_face_box() -> Result<(), Error> {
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
    let with_top = |end| {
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
            .map(|(body, _)| body)
            .map_err(|_| Error::Defect)
    };
    let short = with_top(1. - 1e-6)?;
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
    let exact = BrepSolid::metered_only(with_top(1.)?)?;
    assert!(exact.boxes.is_some());
    let [x, y, z] = exact.spatial_bounds().max;
    assert!(x >= 1. && y >= 1. && z >= 1.);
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
            assert!(
                solid
                    .unresolved_face(p, &search, &mut verified, &stop)?
                    .is_none()
            );
            let indexed = solid.closest_with(p, &mut total, &stop)?;
            let tree = solid.index.take();
            let all = solid.nearest(p, &mut direct_initial, &stop)?;
            assert_eq!(search.hit, all.hit, "{p:?}");
            assert!(
                solid
                    .unresolved_face(p, &all, &mut scanned, &stop)?
                    .is_none()
            );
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
    assert!(
        solid
            .unresolved_face(p, &search, &mut work, &stop)?
            .is_none()
    );
    assert!(work.used() > initial);
    let run = |limit| solid.closest_with(p, &mut Budget::new(limit), &stop);
    assert!(run(work.used())?.exact);
    for limit in initial..work.used() {
        assert_eq!(run(limit), Err(Error::Limit));
    }
    stop.set();
    assert_eq!(
        solid.unresolved_face(p, &search, &mut work, &stop),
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
                let report = solid.distance_report_at(p, &mut Budget::unlimited(), &stop)?;
                match (indexed.1, report) {
                    (Ok(d), DistanceReport::Value(v)) if d.to_bits() == v.mm().to_bits() => {
                        signed += 1;
                    }
                    (Err(Error::Unknown), DistanceReport::Undecided { range, .. }) => {
                        // Here only the bores at x=28 and 36 and the end
                        // planes can be nearest. Outside both the material
                        // annulus and the slab, distance is to the rim.
                        let bore = (29. - u).max(u - 35.);
                        let cap = (-z).max(z - 7.);
                        let d = hypot(bore.max(0.), cap.max(0.)) + bore.max(cap).min(0.);
                        assert!(range.lo <= d && d <= range.hi, "{p:?} {range:?} {d}");
                    }
                    _ => return Err(Error::Defect),
                }
            }
        }
    }
    eprintln!("50 near-ties, {uncertain} upper estimates, {signed} signed distances");
    assert!(uncertain > 0 && signed > 0);
    Ok(())
}

#[test]
fn unresolved_plate_rim_still_has_positive_clearance() -> Result<(), Error> {
    let made = plate()?;
    let cap = made.faces.end;
    let solid = BrepSolid::metered_only(made.body)?;
    let stop = Stop::new();
    // Just outside the bore, the retained upper cap at z = 7 is exactly
    // 1 mm away. The independent rim search stops in the trim band.
    let p = Point3::new(29_f64.next_up(), 28., 8.);
    let mut scalar = Budget::unlimited();
    assert_eq!(
        solid.distance_at(p, &mut scalar, &stop)?,
        Answer::Undecided { node: None }
    );
    let mut budget = Budget::unlimited();
    let report = solid.distance_report_at(p, &mut budget, &stop)?;
    let DistanceReport::Undecided { limit, range } = report else {
        return Err(Error::Defect);
    };
    assert_eq!(limit, DistanceLimit::Nearest { face: cap });
    assert!(range.lo <= 1. && 1. <= range.hi);
    eprintln!(
        "plate rim {report:?} scalar {} diagnostic {}",
        scalar.used(),
        budget.used()
    );
    let zone = solid.body().resolution().zone().mm();
    assert!(
        range.lo > 1. - 2. * zone && range.hi < 1. + 2. * zone,
        "{range:?}"
    );
    let uses = solid.body().face(cap).ok_or(Error::Defect)?.uses().count();
    let mut bounds = Budget::unlimited();
    solid.distance_bounds_at(p, &mut bounds, &stop)?;
    assert_eq!(budget.used(), scalar.used() + bounds.used() + uses as u64);
    let run = |units| solid.distance_report_at(p, &mut Budget::new(units), &stop);
    assert_eq!(run(budget.used()), Ok(report));
    for units in scalar.used()..budget.used() {
        assert_eq!(run(units), Err(Error::Limit));
    }
    Ok(())
}

#[test]
fn point_bounds_use_the_region_even_when_outer_planes_allow_both_signs() -> Result<(), Error> {
    let src = drilled_plate()?;
    let stop = Stop::new();
    // A bore, solid web, exact wall, then a point above the cap. The web
    // is midway between two bores and has no unique closest point.
    for (x, z, d) in [(4., 3.5, 1.), (8., 3.5, -3.), (5., 3.5, 0.), (8., 8., 1.)] {
        let p = Point3::new(x, 4., z);
        let mut work = Budget::unlimited();
        let bounds = src.distance_bounds_at(p, &mut work, &stop)?;
        assert!(bounds.lo <= d && d <= bounds.hi, "{p:?} {bounds:?}");
        if d < 0. {
            assert!(bounds.hi <= 0.);
        }
        if d > 0. {
            assert!(bounds.lo >= 0.);
        }
        if d == 0. {
            assert!(bounds.lo < 0. && bounds.hi > 0.);
        }
        let run = |n| src.distance_bounds_at(p, &mut Budget::new(n), &stop);
        assert_eq!(run(work.used()), Ok(bounds));
        assert_eq!(run(work.used() - 1), Err(Error::Limit));
        if z == 3.5 {
            let mut boxes = Budget::unlimited();
            src.index.as_ref().ok_or(Error::Defect)?.magnitude(
                src.boxes.as_deref().ok_or(Error::Defect)?,
                p,
                &mut boxes,
                &stop,
            )?;
            assert!(work.used() > 1 + boxes.used());
        }
    }
    let mut work = Budget::unlimited();
    assert_eq!(
        src.distance_bounds_at(Point3::from([f64::NAN; 3]), &mut work, &stop),
        Err(Error::Invalid)
    );
    stop.set();
    assert_eq!(
        src.distance_bounds_at(Point3::new(4., 4., 3.5), &mut work, &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn diagonal_gaps_round_down_from_subnormal_to_overflow() -> Result<(), Error> {
    let b = Extent3d::from_point(Point3::ORIGIN).ok_or(Error::Defect)?;
    // A 3-4-12 diagonal has length 13. All scales are powers of two,
    // so even the subnormal reference products are exact.
    for s in [
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        1.,
        f64::from_bits(2042_u64 << 52),
    ] {
        let p = Point3::new(-3. * s, 4. * s, -12. * s);
        let lower = index::gap(&b, p);
        assert!(b.separation_lower(p) <= lower && lower <= 13. * s);
        assert!(13. * s <= b.radius_upper(p));
        if s >= f64::MIN_POSITIVE {
            assert!(lower > 12.99 * s);
        }
    }
    let p = Point3::from([f64::MAX; 3]);
    assert_eq!(index::gap(&b, p), f64::MAX.next_down());
    assert_eq!(b.radius_upper(p), f64::INFINITY);
    let other = Extent3d::from_point(Point3::from([-f64::MAX; 3])).ok_or(Error::Defect)?;
    assert_eq!(index::gap(&other, p), f64::MAX);
    for p in [Point3::ORIGIN, Point3::new(0., -3., 0.)] {
        assert_eq!(index::gap(&b, p), b.separation_lower(p));
    }
    Ok(())
}

#[test]
fn equal_diagonal_boxes_keep_both_endpoints_and_meter_every_visit() -> Result<(), Error> {
    let mut boxes = Vec::new();
    for x in -32..=32 {
        if x != 0 {
            boxes.push(
                Extent3d::from_point(Point3::new(3. * f64::from(x), 4., 0.))
                    .ok_or(Error::Defect)?,
            );
        }
    }
    let tree = index::FaceIndex::new(&boxes).ok_or(Error::Defect)?;
    let stop = Stop::new();
    // Two equal minima. Tiny offsets to either side break the geometric tie.
    for x in [0., -f64::EPSILON, f64::EPSILON] {
        let p = Point3::new(x, 0., 0.);
        let full = boxes
            .iter()
            .fold((f64::INFINITY, f64::INFINITY), |(lo, hi), b| {
                (lo.min(index::gap(b, p)), hi.min(b.radius_upper(p)))
            });
        let mut work = Budget::unlimited();
        assert_eq!(tree.magnitude(&boxes, p, &mut work, &stop)?, full);
        assert!(full.0 > 4.99 && full.0 <= 5. && full.1 >= 5.);
        assert!(work.used() < boxes.len() as u64);
        let run = |n| tree.magnitude(&boxes, p, &mut Budget::new(n), &stop);
        assert_eq!(run(work.used()), Ok(full));
        for n in 0..work.used() {
            assert_eq!(run(n), Err(Error::Limit));
        }
    }
    stop.set();
    assert_eq!(
        tree.magnitude(&boxes, Point3::ORIGIN, &mut Budget::unlimited(), &stop),
        Err(Error::Cancelled)
    );
    Ok(())
}

#[test]
fn diagonal_gaps_tighten_the_signed_bound_between_two_bores() -> Result<(), Error> {
    let mut src = drilled_plate()?;
    let stop = Stop::new();
    // Nearest bores at (4,4) and (12,4), each with radius 1. The
    // distance to either wall is sqrt(20)-1, smaller than the 3.5
    // to either cap. Each wall box separates by nearly 3 and 1.
    let p = Point3::new(8., 6., 3.5);
    let d = 1. - 20_f64.sqrt();
    let boxes = src.boxes.as_deref().ok_or(Error::Defect)?;
    let old = boxes
        .iter()
        .map(|b| b.separation_lower(p))
        .fold(f64::INFINITY, f64::min);
    let mut work = Budget::unlimited();
    let fast = src.distance_bounds_at(p, &mut work, &stop)?;
    assert!(fast.lo <= d && d <= fast.hi);
    assert!(old <= 3. && fast.hi < -3.16, "{old} {fast:?}");
    let run = |n| src.distance_bounds_at(p, &mut Budget::new(n), &stop);
    assert_eq!(run(work.used()), Ok(fast));
    assert_eq!(run(work.used() - 1), Err(Error::Limit));
    src.index = None;
    let mut scan = Budget::unlimited();
    assert_eq!(src.distance_bounds_at(p, &mut scan, &stop)?, fast);
    eprintln!(
        "diagonal {old} {fast:?} indexed {} scan {}",
        work.used(),
        scan.used()
    );
    Ok(())
}

#[test]
fn indexed_bounds_agree_with_a_full_scan() -> Result<(), Error> {
    for side in [32, 64, 128, 256] {
        let mut src = BrepSolid::metered_only(plate_of_side(side)?.body)?;
        let stop = Stop::new();
        let mut indexed = Budget::unlimited();
        let mut brute = Budget::unlimited();
        for i in 0..512 {
            let p = Point3::new(
                f64::from(i * 17 % (side + 17)) - 8.,
                f64::from(i * 31 % (side + 15)) - 7.,
                f64::from(i * 11 % 25) - 8.,
            );
            let fast = src.distance_bounds_at(p, &mut indexed, &stop)?;
            let tree = src.index.take().ok_or(Error::Defect)?;
            let full = src.distance_bounds_at(p, &mut brute, &stop)?;
            src.index = Some(tree);
            assert_eq!(fast, full, "{p:?}");
        }
        eprintln!(
            "bounds side {side} indexed {} scan {}",
            indexed.used(),
            brute.used()
        );
        if side == 32 {
            assert_eq!(indexed.used(), brute.used());
        } else {
            assert!(indexed.used() < brute.used());
        }
    }
    Ok(())
}

#[test]
fn threshold_on_closed_balls_preserves_ties_and_shared_work() -> Result<(), Error> {
    let src = motor(&Frame::WORLD, 3.)?;
    let stop = Stop::new();
    let check = |p, r, n| {
        src.distance_threshold_at(
            Point3::from(p),
            Length::from_mm(r),
            &mut Budget::new(n),
            &stop,
        )
    };
    assert_eq!(check([0., 2., 3.], 0., 30)?, Threshold::Within);
    assert_eq!(check([0., 4., 3.], 0.99, 30)?, Threshold::Farther);
    assert_eq!(check([0., 4., 3.], 1.01, 30)?, Threshold::Within);
    assert_ne!(check([0., 4., 3.], 1., 30)?, Threshold::Farther);
    assert_eq!(check([0., 2., 3.], 0.5, 1), Err(Error::Limit));
    for r in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(check([0., 4., 3.], r, 30), Err(Error::Invalid));
    }
    assert_eq!(check([0., f64::INFINITY, 3.], 1., 30), Err(Error::Invalid));
    stop.set();
    assert_eq!(check([0., 4., 3.], 0.5, 30), Err(Error::Cancelled));
    Ok(())
}

#[test]
fn threshold_matches_point_bounds_in_one_walk() -> Result<(), Error> {
    let stop = Stop::new();
    for side in [32, 64, 128, 256] {
        let src = BrepSolid::metered_only(plate_of_side(side)?.body)?;
        let mut direct = Budget::unlimited();
        let mut compared = Budget::unlimited();
        for i in 0..512 {
            let p = Point3::new(
                f64::from(i * 17 % (side + 17)) - 8.,
                f64::from(i * 31 % (side + 15)) - 7.,
                f64::from(i * 11 % 25) - 8.,
            );
            let r = match i % 4 {
                0 => 0.,
                1 => 0.05,
                2 => 0.5,
                _ => 2.,
            };
            let b = src.distance_bounds_at(p, &mut direct, &stop)?;
            let expected = if b.lo > r {
                Threshold::Farther
            } else if b.hi <= r {
                Threshold::Within
            } else {
                Threshold::Undecided
            };
            let got = src.distance_threshold_at(p, Length::from_mm(r), &mut compared, &stop)?;
            assert_eq!(got, expected, "{side} {p:?} {r}");
        }
        eprintln!(
            "threshold side {side} one walk {} bounds {}",
            compared.used(),
            direct.used()
        );
        if side == 256 {
            assert!(compared.used() < direct.used());
        }
    }
    Ok(())
}

#[test]
fn threshold_agrees_with_known_plate_distances() -> Result<(), Error> {
    let mut src = drilled_plate()?;
    let stop = Stop::new();
    let mut yes = 0;
    let mut no = 0;
    let mut open = 0;
    for i in 0..512 {
        // The web between bores has a radial distance given by the
        // nearest centre. Keep probes within one pitch of a central bore.
        let x = f64::from(i * 17 % 33) / 4. - 4.;
        let y = f64::from(i * 11 % 31) / 4. - 3.75;
        let z = f64::from(i * 13 % 29) / 2. - 3.;
        let bore = 1. - hypot(x, y);
        let slab = (-z).max(z - 7.);
        let d = hypot(bore.max(0.), slab.max(0.)) + bore.max(slab).min(0.);
        let p = Point3::new(28. + x, 28. + y, z);
        let r = f64::from(i % 13) / 4.;
        let radius = Length::from_mm(r);
        let run =
            |s: &BrepSolid, work: &mut Budget| s.distance_threshold_at(p, radius, work, &stop);
        let mut budget = Budget::unlimited();
        let got = run(&src, &mut budget)?;
        let tree = src.index.take().ok_or(Error::Defect)?;
        assert_eq!(run(&src, &mut Budget::unlimited())?, got);
        src.index = Some(tree);
        match got {
            Threshold::Farther => {
                assert!(d > r, "{p:?} {d} {r}");
                yes += 1;
            }
            Threshold::Within => {
                assert!(d <= r, "{p:?} {d} {r}");
                no += 1;
            }
            Threshold::Undecided => open += 1,
        }
        assert_eq!(run(&src, &mut Budget::new(budget.used())), Ok(got));
        assert_eq!(
            run(&src, &mut Budget::new(budget.used() - 1)),
            Err(Error::Limit)
        );
    }
    eprintln!("threshold plate: {yes} farther, {no} within, {open} undecided");
    assert!(yes > 0 && no > 0 && open > 0);
    src.report_domains = false;
    assert_eq!(
        src.distance_threshold_at(
            Point3::new(1., 1., 100.),
            Length::ZERO,
            &mut Budget::unlimited(),
            &stop
        )?,
        Threshold::Undecided
    );
    Ok(())
}

// The circular arc reaches y=5 between the samples taken by finish.
// Restate the cap with exactly the same affine map (u,v,8), changing
// only its stated V domain. The trims and all 3D edges are unchanged.
fn procedural_cap(end: f64) -> Result<Brep, String> {
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_surface::{Extrusion, Procedural, Surface};
    use std::sync::Arc;

    fn explain(e: impl std::fmt::Debug) -> String {
        format!("{e:?}")
    }
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let a = Point2::new(4., 3.);
    let b = Point2::new(-3., 4.);
    let profile = Region::new(
        vec![
            Segment::Arc {
                centre: Point2::ORIGIN,
                start: a,
                end: b,
                sense: Sense::Forward,
            },
            Segment::line(b, a),
        ],
        vec![],
        doc.resolution(),
    )
    .map_err(explain)?;
    let block = scx_make::extrude(
        &profile,
        &Frame::WORLD,
        scx_make::Span::new(Length::ZERO, Length::from_mm(8.)),
        &mut plain.cx(&doc),
    )
    .map_err(explain)?;
    let top = block.faces.end;
    let mut draft = block.body.into_draft();
    let curve = Curve::Line(Line::new(Point3::new(0., 0., 8.), Axis::X).map_err(explain)?);
    let cap = Extrusion::new(
        &curve,
        Extent1d::new(-10., 10.).ok_or("u")?,
        Axis::Y,
        Extent1d::new(-10., end).ok_or("v")?,
    )
    .map_err(explain)?;
    let surface = Surface::Procedural(Arc::new(Procedural::new(cap).map_err(explain)?));
    draft.restate_surface(top, surface, 0.).ok_or("replace")?;
    let (body, _) = draft.finish(&doc).map_err(|e| explain(e.cause))?;
    let checked = scx_check::contract(&body, &mut plain.cx(&doc), scx_check::Contacts::Manifold)
        .map_err(explain)?;
    Ok(checked.into_body())
}

#[test]
fn shortened_procedural_cap_does_not_certify_a_gap() -> Result<(), String> {
    let full = BrepSolid::metered_only(procedural_cap(10.)?).map_err(|e| format!("{e:?}"))?;
    let short = procedural_cap(4.999)?;
    // The cap is 0.0003 mm above the point. The cylindrical wall is
    // 0.0005 mm away. Previously the report named the wall and returned
    // a positive value, while the bounds excluded every negative value.
    let p = Point3::new(0., 4.9995, 7.9997);
    let stop = Stop::new();
    let range = full
        .distance_bounds_at(p, &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("{e:?}"))?;
    let d = p.z - 8.;
    assert!(range.lo <= d && d <= range.hi);
    let actual = full
        .query(p.to_array(), &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("{e:?}"))?;
    assert!((actual - d).abs() < 1e-12);
    assert_eq!(
        full.distance_at(p, &mut Budget::unlimited(), &stop),
        Ok(Answer::Value(Length::from_mm(actual)))
    );
    let read =
        |body| BrepSolid::metered_only(body)?.distance_at(p, &mut Budget::unlimited(), &stop);
    assert_eq!(read(short.clone()), Err(Error::Unsupported));
    assert!(matches!(
        BrepSolid::new(short, 100_000),
        Err(Error::Unsupported)
    ));
    Ok(())
}

#[test]
fn unverified_report_domain_still_charges_and_observes_cancel() -> Result<(), Error> {
    let mut solid = drilled_plate()?;
    solid.report_domains = false;
    let p = Point3::new(0., 4.9995, 7.9997);
    let stop = Stop::new();
    let run = |n| solid.distance_bounds_at(p, &mut Budget::new(n), &stop);
    assert_eq!(run(0), Err(Error::Limit));
    assert_eq!(run(1), Err(Error::Unsupported));
    assert_eq!(
        solid.distance_report_at(p, &mut Budget::new(1), &stop),
        Err(Error::Unsupported)
    );
    stop.set();
    assert_eq!(run(1), Err(Error::Cancelled));
    Ok(())
}
