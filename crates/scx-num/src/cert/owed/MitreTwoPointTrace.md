The rib of a turn mitre of two nets traced between its ends as the pin's two-point intersection
traces it (row PF4352; `turn::traced_or_marched`, `turn::sampled::two_point_mitre`,
`scx_ssi::two_point::between`), where the general intersector refuses the pair: under
`Proofs::Sample` the curve of the two nets from the side point, headed for the shared rails'
crossing, to where it reaches the first net's shared row (as the intersector's branch is cut
there, `turn::traced_mitre`; its end then within reach of both shared rails) is stepped by the
pin's `TraceCurve` (steps from `100 tol`, shortened and lengthened by 1.5, each point refined
onto both nets in the plane across the previous tangent) and each span taken by the pin's span
test (its tangent turn within 30 degrees, five Hermite samples within the resolution's
approximation tolerance of both nets). Beyond the pin (row PF8590), the distance
to the line the nets cross in is read off their tangent planes at five inner stations and at both
ends of every span, computed stations included: a sample may pass the larger distance of the two
ends by at most twice that tolerance. It is not asked wherever the normals run together as at the
touch at the rails' crossing, which has no cutoff by distance and may be the whole trace. This is
a first-order check at samples, with no certificate of a whole span; a snapped landing with its
own tangent gets it too but records only its distances from the two nets. The reason: at a corner
a few degrees wide a curve within the tolerance of both nets may stand twenty times as far from
their crossing, and the rounds then cross beside the rib. Where the nets meet nearly tangent at the side point (a
crease's chamfers, `creased_island`: their normals 6e-5 to 7e-4 rad apart there) the march
(`rib_march`, which takes normals under a thousandth of a radian as touching) declines and the
intersector refuses, while the pin's trace, whose threshold is its rounding (`EFF_ZERO_RAD`),
builds the rib. Under `Proofs::Prove` and `Proofs::Defer` the march is tried as before (RD48).
The pin traces first and falls back to its general intersector; scx keeps the intersector first
(ruling 12-05, RD48), so the trace is reached only on its refusal and the rib owes `ScxRetry` as
well. A decision site (class `decision`): the rib decides the two faces' trims, recorded
`Basis::Decided` on the rib, settled only by a re-run of the feature under Prove. Its folds of
1e-3 and 8e-5 add the pin's volume within the build's claims.
Twin: scx-blend::creased_island::a_creased_chamfer_mitre_is_traced_between_two_points_under_sample_only
Owed: the rib certified on both nets to the tolerance (the intersector's certificate where the
nets meet nearly tangent, or a proved march), which would let Prove build the corner.
