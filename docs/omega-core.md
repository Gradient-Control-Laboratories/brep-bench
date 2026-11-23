# omega-core

[omega-core](https://github.com/Gradient-Control-Laboratories/omega-core) models a solid as an
implicit (signed-distance) field, written in GSL, and meshes it. It has no boundary representation,
so it writes no STEP and has no exact measures of its own: its runner (`kernels/omega-core/run.py`)
has `gsl compile -t stl` mesh each case, and the harness measures the triangles, to 1e-3 and with a
closed mesh required ([SPEC.md](../SPEC.md#a-runner)). The runner sets no meshing option: the
compiler's own defaults apply (dual contouring, octree depth 9, over the box the field fills). The
kernel is the `omega-core` wheel built from omega-core's source at one commit, by
`kernels/omega-core/build.py` (which names the commit), not a release from PyPI.

This page says what the first full run found, which implementations are workarounds and why, and
what would have to change in omega-core for them, and the failures, to go.

## The run

omega-core 0.1.3, one full run on an Apple-silicon Mac with 14 cores, run at the lowest CPU priority.
Its times are therefore not comparable with CI's; its median case took 0.94 s of the kernel's own
time and its slowest 16 s (the ellipse cases below), against a limit of 60 s (120 s in CI).

| category | pass | wrong | crashed | built | refused | not written |
|---|---:|---:|---:|---:|---:|---:|
| primitives | 8 | | | | | |
| boolean | 29 | | | | | |
| fillet | 1 | | | | | 20 |
| shell | 46 | 2 | | | | |
| offset | 40 | 1 | | 1 | 1 | |
| singular | 9 | 1 | | | | |
| tangent | 20 | 19 | 7 | | | |
| **all** | **153** | **23** | **7** | **1** | **1** | **309** |

185 of the 494 cases have an implementation. Nothing is written yet for chamfer, cnc, draft, edit,
feature, fill, geometry, integration, loft, nurbs, parts, spline, sweep, swept and thicken, and only
one of fillet's 21. A case with no file is *missing*, which says nothing about the kernel. Of the
cases that were written, 153 of 185 pass, and 17 of those passes are by workaround.

## Workarounds (19, in `kernels/omega-core/workarounds.toml`)

| cases | what omega-core lacks | what the implementation does |
|---|---|---|
| `primitives/revolved-sector` | a revolve through part of a turn | revolves a full turn and cuts it to the quadrant |
| `boolean/boxes-sharing-a-face`, `boxes-sharing-part-of-a-face`, `stepped-shaft` | a union of solids that share a face that keeps no face (see failure 1) | writes the solid as unions and intersections of half-space-like regions in which the shared face is no operand's face |
| `shell/rounded-hemisphere-hollowed-past-its-round` | an exact round between a sphere and a plane (failure 5) | builds the rim as a revolved arc profile grown by the rim's radius |
| ten `offset/` cases on an ellipse: `elliptic-cylinder-grown`, `-shrunk`, `-shrunk-past-its-curvature`, the six `slant-cut-cylinder-grown*` and `cylinder-cut-at-thirty-degrees-grown` | an ellipse | writes the ellipse's exact distance in GSL (the closed form of the nearest point's quartic, and a Newton step to clear single-precision error), then offsets it |
| `tangent/ball-in-a-paraboloid-cup`, `paraboloid-tip-on-face`, `paraboloid-tip-a-ten-thousandth-high` | a paraboloid | writes its implicit equation, normalized by its gradient |
| `singular/saddle-drum-cut-level-through-its-saddle` | a B-spline surface | writes the exact surface of the bilinear patch, z = 10 + xy/8, as an implicit equation |

One case is refused, `offset/nurbs-ball-grown`: a field has no NURBS face to offset along its
normal, and the case forbids the plain sphere. Two shells of a rounded-tip cone
(`shell/ball-tipped-cone-hollowed-past-its-tip`, `...-shelled-open-past-its-tip`) are a truncated
cone united with a ball, built from the tangent circle the description gives; they are not flagged.

`fillet/tee-of-two-cylinders` passes by tolerance, not by exactness: it is the natural `unionRound` of the two
cylinders, which is exact where they meet square and only close to the rolling ball's round where they meet at
60 degrees. Its round is graded against the consensus of two kernels at 1e-3. `fillet/ball-and-post` passes the
same way: it is `unionRoundExact` of the ball and the post grown by the radius, shrunk back by it, as that function's
documentation gives the round; its one step is exact for flat faces and close where a sphere meets a cylinder.
`fillet/bezier-dome-one-edge` uses `intersectRound` instead: the same construction with `intersectRoundExact`
leaves the mesh open (1887 unmatched edges), its one step's region test being discontinuous where a face is curved.

## What fails, and why

Evidence is marked *tested* where a probe isolated it and *inferred* where it is the likely reading.

1. **A shared interface on a grid plane is meshed as two coincident sheets.** Three booleans and
   `shell/box-walls-meeting`. A union of two solids that share a face is `min(d1, d2)`, which is
   exactly zero across that face while negative on both sides of it. Tested: the same union passes
   to 2.5e-7 when the face lies off the middle of the meshing box, and fails identically at depths
   8, 9 and 10 and with marching cubes when it lies on the middle plane, which the box's symmetry
   makes a grid plane; `unionRound` and `unionChamfer` at radius 0 do not change it. Inferred: the
   mesher counts an exact zero as outside. `tangent/hairline-slot` passes only by this alignment:
   the mesh holds the slot's two walls, at x = 5 and x = 5.000001, only because they lie on the
   middle grid plane; moved to x = 5.003, the slot vanishes and the mesh is the intact cube. Exact tangent contact does no harm (every tangent union and intersection passes):
   the defect needs a zero set that is negative on both sides.
2. **A feature thinner than a cell vanishes.** Ten `tangent/` cases, `shell/box-paper-thin`.
   Tested on the paper-thin box's construction: a wall of 0.2, 0.05 or 0.03 meshes to 1e-5 or
   better, 0.02 is 32% off, 0.01 and 0.005 are 59% off, and 0.001 gives an empty mesh. A cushion
   about eight cells thick (`tangent/grazing-cylinders`) is off by 6.8e-3 in volume.
3. **The automatic box has an absolute floor.** Thirteen `tangent/small-*` cases. Tested: a cube
   of 0.01 meshes; one of 0.0015 gives an empty mesh; and `--bbox auto` of the small cylinders stops
   with `the field is nowhere inside within 1024 mm of the origin`, which the harness records as a
   crash. A declared `.box` does not help; an `@scene(0.004)` in the case file (tested in scratch,
   not shipped) meshes about 9 of the 13, the other 4 being only one to three cells thick.
4. **A cone's apex is left open when the cut plane holds the apex and the axis.**
   `singular/cone-halved-through-its-apex` and `offset/ball-tipped-cone-shrunk-past-its-tip`.
   Tested: volume and area are right and the mesh has 10 and 12 unmatched edges. Four different
   constructions of the first give the same 10; depth 8 leaves 4 and depth 10 leaves 10; marching
   cubes leaves 1244. A whole cone, a cone cut off its apex and an aslant cut through it are
   closed, and moving the second case's apex 0.05 either way closes it. Inferred: exact zeros where
   the apex meets the cut.
5. **Some fields are not Euclidean where an offset or a blend needs them to be.** Tested:
   - `cylinderCapped` reads 1.4739 at (6, 0, 11) where the distance to it is 1.4142, and
     `intersectRound(0)` does not change that, so a grown cylinder is 1.6e-3 low in volume;
     `extrude(circleXY…, intersectRound(0))`, `coneCapped` and `box` are exact, and the
     implementations use them where an offset depends on it.
   - `intersectRound(0)` is exact for two fields (documented) and not for three or more: the
     four planes of a tetrahedron grown by 1 are 1.9% off in volume and 3.7% or more in area however
     they are combined (a list, nested pairs, each corner's three, all six edges, a sharp
     intersection), and at
     (4, 4, 4) the three-plane field reads 1.0 where the distance to the corner is √3. The
     implementation instead unites the tetrahedron, a slab on each face, a cylinder on each edge
     and a ball on each corner.
   - The sphere-to-plane round of the blends is not a torus: a rounded hemisphere is +0.58% in
     volume and +1.2% in area with `intersectRoundExact`, +1.1% and +1.7% with `intersectRound`.
6. **Area has a floor on curved surfaces that depth does not lower.** Tested: a sphere's area is
   off by 4.1e-4, 6.6e-4 and 6.0e-4 at depths 8, 9 and 10 (its volume converges). That leaves about
   a factor of two under the grade, and `tangent/villarceau-half-torus` and `tangent/viviani-cut`
   are over it at their pinches (+1.3e-3 and +2.0e-3, their volumes exact); the grown tetrahedron
   passes at 8.3e-4.
7. **An ellipse is expensive.** The ellipse cases take 6 to 16 s of the kernel's time, against
   under a second for a circle, and up to 78 s of CPU; no other case took longer than 6 s. Inferred: a ternary is lowered as
   `c*a + (1-c)*b`, which stops interval pruning.
8. **`shell/sphere-pinhole-opening` passes on its measures only.** Tested: its hole is open but
   has a radius of about 0.13, not the 0.028 described, with no vertex nearer the axis on that
   plane; the grade cannot tell.
9. **A knife-edge ridge is left open.** `draft/l-block-sides-drafted-until-its-arms-close`, run with
   an omega-core build that has the `draft` package, not yet released. Tested: its volume and area
   are within 8e-4, and its 327 unmatched edges all lie along one ridge, x = 2.5 at z = 4.33, where
   the mesh leaves a strip 0.017 wide open; the other arm's ridge, the hip roof's in
   `draft/box-top-drafted-away` and the T-block's ridges close. Inferred: as in failure 4, exact
   zeros where the ridge lies on a grid plane.

## Follow-up for omega-core

In the order I would take them. The fixes are suggestions and none is tested.

1. **Treat an exact zero sample as inside** (or perturb the sampling grid), so a shared face is no
   surface. This would turn failure 1 into passes, retire three workarounds and fix
   `shell/box-walls-meeting`.
2. **Close the mesh at an apex or pole** where the cut plane holds it (failure 4); two cases.
3. **Make the automatic box relative to the solid** (failure 3) so a solid of any size is found,
   and report it as the compiler's own refusal, not a crash.
4. **Say so when a feature is dropped.** A wall or sliver thinner than a cell yields nothing, and
   nothing says that it did (failure 2); a warning, or refinement near a thin surface, would do.
5. **Exact distances where they are cheap:** a capped cylinder's rim, a convex polyhedron from a
   list of planes (the corner needs the nearest point of a trihedral cone), and the sphere-to-plane
   round (failure 5).
6. **Primitives that would retire workarounds:** an ellipse and an elliptic cylinder (ten
   workarounds and the slowest cases), a paraboloid (three) and a partial revolve (one). A B-spline
   surface (one workaround and the refusal) is likely out of scope for a field.
7. **Look at the area bias on curved surfaces** (failure 6), since depth does not lower it.

After a fix, bump the pin in `kernels.json`, run the suite, and delete the lines of
`workarounds.toml` for any case that then passes in its natural form.

## Reproduce

```bash
python3 harness/build.py omega-core          # build omega-core from source (Go, Rust, cmake)
python3 harness/run.py --kernel omega-core   # every case: results/omega-core.json
python3 harness/run.py --kernel omega-core --case offset/    # one category, not recorded
```

Meshes at depth 9 run from 0.1 to 69 MB a case (a dozen are empty); a full run keeps about 2.3 GB of
them in `results/meshes/omega-core/`.
