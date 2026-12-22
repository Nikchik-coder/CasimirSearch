# What makes six walls effective?

[Interactive explorer](report.html) · [Protocol](../../../research/electromagnetic/MANY_BODY.md) · [Reproduction commands](../../../scripts/campaigns/electromagnetic/README.md) · [Paired mesh ranges](sensitivity.csv)

**Adjacent pairs drive the enhancement.** With six disconnected PEC sheets,
area 18 L² and gap 0.10 L around a 0.30 L cube, twelve adjacent pairs
contribute −0.14788 and three opposite pairs −0.02004. The largest group
is the four z–x pairs (−0.07166). Independent volume calculations give
−0.15910 and −0.02101 respectively. These are signed contributions to
mean electromagnetic energy density in ℏc/L⁴ with free space removed.

| Method | Individual | Pairs | Three through six | Total |
|---|---:|---:|---:|---:|
| Surface, 50 | +0.04438 | −0.16792 | +0.02154 | −0.10201 |
| Volume, graded 18 | +0.04053 | −0.18012 | +0.02178 | −0.11780 |

In all five [decompositions](balance.csv), higher orders offset 11.3–12.9%
of the pair term. See the [63 masks](subsets.csv) and [volume checks](orders/subsets.csv).
Mask bits follow z−, z+, x−, x+, y−, y+. We held each wall fixed on removal.
The null decomposition uses the same +z direction throughout.

## What changes the result?

- [Phase 5 discrepancy](../topology-01/resolution/scores.csv). Starting at
  −0.10146570, changing mesh 46 to 50 gives −0.10200749. Increasing
  frequency nodes to 48 gives −0.10200750. Using 20³ target points gives
  −0.10208603. Mesh and spatial sampling account for 87% and 13% of the shift.
- [Count](scaling/scores.csv). The best magnitude at floor 0.10 grew from
  0.01155 at two to 0.10075 at six. It stayed within 1% of that at 8, 12,
  16 and 20 before falling to 0.09708 at 32. The pair led at floor 1.00.
  On the [matched 50 mesh](edges/scores.csv), moving material to six
  extra caps cost +0.000489 on the inner walls and gained −0.001130 on
  adding the caps. The net 0.63% advantage is unresolved.
- [Seams](scores.csv). At gaps 0.10, 0.05, 0.025 and 0.01 the 48-cell
  edge mesh gave −0.10379, −0.14178, −0.16697 and −0.18799. The second
  area-preserving cut changed the last value by less than 0.4%. At 0.01
  the 52-cell edge result was −0.18827. The volume result moved from
  −0.230 on a uniform grid to −0.19874 with [0.003 rim spacing](focus/scores.csv)
  and −0.20247 with a finer core and 0.006 spacing. The residual disagreement
  exceeds the latest surface drift. No ranking at 0.01 or inference about
  closure is justified. Even the sign at 0.30 depends on the method.
  The [welded unit cube](closed.csv) uses the image series and only 6 L².
- [Search](box/scores.csv). In the 0.10 channel A0-6-09 reached −0.102420
  against −0.102042. The 0.37% improvement changes sign across [volume
  grids](finalists/scores.csv). B0-1-11 reached −0.179051 least mean null
  stress against −0.164284, sacrificing density. Staircase approximations
  to its tilt are sensitive to resolution. The optional tilted trace is
  unit-tested only. Larger B winners lack independent checks.
- [Target size](targets.csv). As side rose from 0.30 through 0.45, 0.60 and
  0.90, A magnitudes fell from 0.10242 to 0.06879, 0.04895 and 0.02673.
  Integrated negative magnitude rose from 0.00277 to 0.01949 ℏc/L while
  relative spatial standard deviation rose from 5.6% to 29.6%.

Eight FP64 GPU runs completed 1,539 distinct solves in 0.940 allocated
GPU-hours plus one CPU image study. Each summary records settings, revision
and measured costs. Search seeds were 610041 and 610088 plus 100 per target
index. All caches passed replay. Recreate the derived tables with
`python scripts/campaigns/electromagnetic/phase6_analysis.py results/electromagnetic/mechanism-01`
followed by `python scripts/campaigns/electromagnetic/view_many_body.py`.
Sensitivity ranges are observed differences, without a statistical coverage
claim. These families establish no upper bound.
