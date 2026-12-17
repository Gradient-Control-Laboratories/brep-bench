# omega-core

[omega-core](https://github.com/Gradient-Control-Laboratories/omega-core) models a solid as an
implicit (signed-distance) field, written in GSL, and meshes it. It has no boundary representation,
so it writes no STEP and has no exact measures of its own: its runner (`kernels/omega-core/run.py`)
has `gsl compile -t stl` mesh each case, and the harness measures the triangles, to 1e-3 and with a
closed mesh required ([SPEC.md](../SPEC.md#a-runner)). The runner sets no meshing option: the
compiler's own defaults apply (dual contouring, octree depth 9, over the box the field fills), and it
stops the compile when the time limit passes. The kernel is the `omega-core` wheel built from
omega-core's source at one commit, by `kernels/omega-core/build.py` (which names the commit): the
0.2.0 release plus one later change, "gsl compile meshes mesh booleans by their plan", without which
the four cases that subtract a mesh crash.

This page says what the run found, which implementations are workarounds and why, and what would
have to change in omega-core for them, and the failures, to go.

## The run

omega-core 0.2.0, one full run on an Apple-silicon Mac with 14 cores, at a limit of 60 s a case
(120 s in CI). The harness runs one case per core at once, so its times are not comparable with
CI's; the median finished case took 1.2 s.

| category | pass | built | wrong | crashed | timeout | not written |
|---|---:|---:|---:|---:|---:|---:|
| boolean | 34 | | | | | 4 |
| chamfer | 40 | | | | | 3 |
| cnc | 4 | | 1 | | | |
| draft | 15 | | | | | |
| edit | 52 | | | | | 1 |
| feature | 4 | | | | | |
| fill | 2 | | | | | |
| fillet | 42 | | 1 | | | 6 |
| geometry | 20 | | | | | |
| integration | | | 1 | | 1 | 6 |
| loft | 7 | | | | | |
| nurbs | 12 | | | | 1 | |
| offset | 62 | 1 | | | | 1 |
| parts | 7 | | | | | 3 |
| primitives | 8 | | | | | |
| scale | 10 | | 2 | 3 | | |
| shell | 51 | | | | | |
| singular | 12 | | | | | |
| spline | 7 | | | | | |
| sweep | 13 | | 1 | | | 1 |
| swept | 53 | 2 | 1 | | 40 | 2 |
| tangent | 38 | | 8 | | | 5 |
| thicken | 24 | | | | | |
| **all** | **517** | **3** | **15** | **3** | **42** | **32** |

580 of the 612 cases have an implementation. The 32 not written are the cases added to `main` after
the run's branch point, and `chamfer/spline-boss-rim`. Of the 517 passes, 165 are by workaround.

## Workarounds (213, in `kernels/omega-core/workarounds.toml`)

A case is flagged wherever GSL writes the shape directly rather than through an operation omega-core
has. Each line of the file says what is missing and how the case is written instead.

| what omega-core lacks | cases |
|---|---:|
| a sweep of a solid | 96 |
| a direct edit | 52 |
| a B-spline, Bézier or NURBS surface or curve | 24 |
| a sweep along a path or curve, a loft, a ruled sweep | 18 |
| a revolve through part of a turn or up to a face, an extrusion up to a face, a hole to the next face, a draft, a surface fill | 10 |
| a union of solids that share a face (it leaves the face in the mesh) | 5 |
| a wall thinner than a mesh cell | 4 |
| a rational curve, or the revolve of a curve | 3 |
| an exact sphere-to-plane round, a conic blend, a four-face corner chamfer, a ruled surface | 4 |

A case can lack more than one, so the counts add to more than 213. The largest groups:
- **Sweeps of a solid** are written as the least distance to the tool over its motion: a closed form
  where there is one (the least at the motion's ends and where the distance is stationary, or the
  prism on the tool's shadow for a slide), otherwise sampled along the motion and refined by ternary
  search.
- **Direct edits** write the starting solid as a tree of its faces' half-spaces, each face once, and
  drop or move faces in that tree.
- **B-spline and NURBS surfaces** are written as their exact implicit equation, their height field
  normalized by its gradient, or the quadric they lie on; a B-spline is first split into Bézier
  pieces by knot insertion.
- **Walls thinner than a cell** (`shell/box-paper-thin` and three `tangent/` cases) are meshed as
  separate solids and the mesh subtracted, which needs the build's one change past 0.2.0.

`fillet/tee-of-two-cylinders` passes by tolerance, not by exactness: it is the natural `unionRound` of the two
cylinders, which is exact where they meet square and only close to the rolling ball's round where they meet at
60 degrees. `fillet/ball-and-post` passes the same way: it is `unionRoundExact` of the ball and the post grown by
the radius, shrunk back by it, as that function's documentation gives the round. `fillet/bezier-dome-one-edge`
uses `intersectRound`, since `intersectRoundExact` left the mesh open on 0.1.3; against the case's reference it is
now wrong (below).

## What fails, and why

Evidence is marked *tested* where a probe isolated it, *on 0.1.3* where that probe was made on the
first run's build and not repeated, and *inferred* where it is the likely reading.

1. **Timeouts (42).** 40 of the 91 `swept/` cases, `integration/utah-teapot` and
   `nurbs/lens-of-two-nurbs-balls`. 24 of the 40 swept ones are the sampled sweeps; the other 16 are
   closed forms that are long to evaluate (gears cut by their pinions or worms, tools carried along
   splines, tumbles). In a run at 600 s on the previous build, 37 of the 42 finished (17 inside
   120 s) and 25 passed. `geometry/nurbs-sphere` and `offset/nurbs-ball-grown` pass at 59 s and
   60 s, so a busier machine may time them out.
2. **A feature thinner than a cell vanishes (8 wrong).** Seven `tangent/` cases (three cylinders
   bored to a thin wall, a cone hollowed to a thousandth wall, a pole cap a ten-thousandth high, a
   thin lens, a wedge a millionth steep) come out empty or nearly so, and
   `tangent/knife-edge-dish` is off in area by 1.8%. On 0.1.3, tested: a wall of 0.2, 0.05 or 0.03
   meshes to 1e-5 or better, 0.02 is 32% off, 0.01 and 0.005 are 59% off, and 0.001 gives an empty
   mesh.
3. **A declared box reaching 5×10⁴ is set aside (3 crashed, 1 wrong).** All four cases declare
   their box, but the compiler reads any box coordinate of 5×10⁴ or more as unbounded
   (`returnBoxReach` in `eval/mesh.go`: 1e5 is how `.box` marks an axis it cannot bound) and falls
   back to `--bbox auto`, which looks only within 1024 mm of the origin.
   `scale/balls-united-a-million-from-the-origin`, `scale/cylinders-crossed-a-million-from-the-origin`
   and `scale/villarceau-half-torus-ten-thousand-times-larger` then stop with `--bbox auto: the field
   is nowhere inside within 1024 mm of the origin`, which the harness records as a crash;
   `scale/balls-united-tens-of-metres-across`, whose box reaches 10⁵, comes out an empty mesh.
   Tested on 0.2.0: a ball of radius 5 at x = 40000 with its box declared meshes, and at x = 60000
   it does not. Past the box, the two cases a million from the origin would also meet the STL's
   float32 coordinates, spaced 0.0625 there, on parts a few units across (inferred).
4. **The mesh's cells are too coarse for the grade (2 wrong).** `sweep/helical-pipe-forty-turns`
   (area +3.6e-3) is meshed at the default depth over a box 202 tall, so its cells are about 0.39
   across a pipe of radius 1; tested on its mesh, the excess is even along the coil, +3.5e-3 on every
   turn, and no part of it lies off the pipe. `scale/viviani-cut-a-thousand-times-larger` (area
   −1.0e-3) is the same mesh as `tangent/viviani-cut` scaled: the case at unit scale misses its area
   by 9.4e-4 at the tangency and passes, and a thousand times larger it misses by 1.05e-3.
5. **Not yet diagnosed (2 wrong).** `swept/fine-thread-with-sharp-crests` (area 2.5% low) and
   `integration/benchy` (area 0.9% low).
6. **Close but not to 1e-3 (2 wrong).** `cnc/five-axis-dome` (area +1.3e-3) and
   `fillet/bezier-dome-one-edge` (volume −1.5e-3, area −2.1e-3), both closed. Both were built,
   with no reference, on the previous run.
7. **Built (3).** `offset/elliptic-cylinder-shrunk-past-its-curvature`,
   `swept/bull-nose-along-a-looping-spline` and `swept/tumbling-torus` mesh closed; those cases
   have no reference yet.

### Fixed since the first run

The first full run (omega-core 0.1.3) passed 153 of 185 written cases. These of its failures now
pass:
- a union whose shared face lies on a grid plane (`shell/box-walls-meeting`), though the five flagged
  cases above still avoid the shared face and have not been retried in their natural form;
- the thirteen `tangent/small-*` cases, which the automatic box missed (two of them by the mesh
  subtraction above);
- a cone's apex left open where the cut plane holds the apex and the axis
  (`singular/cone-halved-through-its-apex`, `offset/ball-tipped-cone-shrunk-past-its-tip`);
- the area at the pinches of `tangent/villarceau-half-torus` and `tangent/viviani-cut`, though the
  latter passes at 9.4e-4, close to the grade;
- the knife-edge ridge of `draft/l-block-sides-drafted-until-its-arms-close`.

The ellipse and paraboloid cases no longer need workarounds: GSL now has `ellipseXY` and
`paraboloid`, and the cases use them.

## Follow-up for omega-core

In the order I would take them. The fixes are suggestions and none is tested.

1. **Take a declared box at its word, however far out** (failure 3): mark an unbounded axis some way
   other than a large number, so a box past 5×10⁴ is used; and when the automatic box finds
   nothing, report it as the compiler's own refusal, not a crash.
2. **Say so when a feature is dropped.** A wall or sliver thinner than a cell yields nothing, and
   nothing says that it did (failure 2); a warning, or refinement near a thin surface, would do.
3. **A sweep of a solid** would retire 96 workarounds and most of the timeouts (failure 1).
4. **Retry the five shared-face workarounds** in their natural form, and drop their lines if they pass.
5. **Diagnose failure 5**, `swept/fine-thread-with-sharp-crests` and `integration/benchy`.

After a fix, move `COMMIT` in `kernels/omega-core/build.py`, run the suite, and delete the lines of
`workarounds.toml` for any case that then passes in its natural form.

## Reproduce

```bash
python3 harness/build.py omega-core          # build omega-core from source (Go, Rust, cmake)
python3 harness/run.py --kernel omega-core   # every case: results/omega-core.json
python3 harness/run.py --kernel omega-core --case offset/    # one category, not recorded
```

Meshes are kept in `results/meshes/omega-core/`.
