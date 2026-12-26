The volume, area and centroid a STEP file states for a part, or the area it states for a PMI record's
faces, have an error that counts gaps between the faces' trims and their edges as they are recorded or
sampled, and no proof bounds each gap by that (row `PF8739`, `scx-mass`'s `Mass::gaps_proved`). The error
so counted is within the accuracy the write asked for; a gap wider between the samples could take a figure
past it. It stands on the written file (its `not certified` lines) and on the write's provenance, not on
the body. The pin states these figures with no error.
Twin: scx-step::write::figures_on_sampled_gaps_are_written_and_the_file_says_so
Owed: every gap the figures rest on proved within its record, or searched for until it is.
