The error stated for a face's integral (volume, area, moments) is an estimate where a trim's turn was
not found: over some piece the quadrature's sum of `du/dt` still falls short of `u`'s run between the
piece's ends after the last halving, or after the halvings one integral may make for it (row `PF8596`,
`scx-mass`'s `kronrod::Travel`). The run missed is known. The largest `|G|` over the stretch the nodes
did not see is not, nor that `u` runs one way there: what is stated is the run times the largest `|G|`
read at the nodes and at three points along the run. It stands on the measure ([`Estimate::owed`],
[`Mass::owed`]), before a retry's debt, not on the body. The pin has no such check.

Also where a trim of a net may pass one of the net's knot lines with no sample to show it and the
search for that was given up: over a stretch the trim has no finite enclosure however short, or it was
halved as often as one trim may be (row `PF12234`, `scx-mass`'s `hidden`). What is stated is sixteen
times the face's mean on the area that may lie between them. For a trim that was not enclosed all along
that area is not known, and the area of the ranges the face's trims are seen in is taken besides: an
allowance, no bound. A measure that owes this never says that it reached the accuracy asked.
Twin: scx-mass::kronrod::tests::a_run_short_everywhere_is_stated_and_not_refused
Owed: a bound of `|G|` and of `u`'s variation over the stretch, or the turn placed in closed form.
