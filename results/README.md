# Curated results

Keep each reviewed result in `results/<study>/<run-id>/`. The first entry
should be a short README explaining what was tested, the outcome, and how
to reproduce it from the repository root.

Include the exact input or a versioned link, source revision, command, seeds,
backend, precision, units, numerical settings and a small data table. For a
comparison, include the control, relevant error estimates and convergence
checks. Link the entry from the study STATUS and label inconclusive outcomes.

Keep raw logs, checkpoints and large arrays in the ignored
`runs/<study>/<run-id>/` tree. Use relative paths and remove private metadata
from extracts before staging. An excerpt that lacks its source files belongs
in research notes until reproduced.
