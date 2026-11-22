"""vertexcheck.py STEP TAPE TOL PROBE: mesh the STEP's solid with OCC as finely as harness/occt.py does
(deflection 1e-4 of its bounding box's diagonal), evaluate the field at every mesh vertex (they lie on
the exact B-rep surfaces), and print one line of JSON: vertices, worst |f|/|grad f| and where, how many
exceed TOL. Vertices on B-spline faces, which occt fits to the shape (up to ~4.5e-5 off it where measured),
are held to 1e-4 of the diagonal instead, and so are those on their edges. Run with Studio's python (it has OCP)."""
import json
import subprocess
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.GeomAbs import GeomAbs_SurfaceType
from OCP.IFSelect import IFSelect_ReturnStatus
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS

step, tape, tol, probe = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
r = STEPControl_Reader()
assert r.ReadFile(step) == IFSelect_ReturnStatus.IFSelect_RetDone
r.TransferRoots()
shape = r.OneShape()
box = Bnd_Box()
BRepBndLib.Add_s(shape, box)
diag = box.CornerMin().Distance(box.CornerMax())
BRepMesh_IncrementalMesh(shape, 1e-4 * diag, False, 0.1, True)
pts, tols = [], []
spline_tol = 1e-4 * diag
ex = TopExp_Explorer(shape, TopAbs_FACE)
while ex.More():
    f = TopoDS.Face(ex.Current())
    loc = TopLoc_Location()
    tri = BRep_Tool.Triangulation_s(f, loc)
    if tri is not None:
        tr = loc.Transformation()
        spline = BRepAdaptor_Surface(f).GetType() == GeomAbs_SurfaceType.GeomAbs_BSplineSurface
        for i in range(1, tri.NbNodes() + 1):
            p = tri.Node(i).Transformed(tr)
            pts.append((p.X(), p.Y(), p.Z()))
            tols.append(spline_tol if spline else tol)
    ex.Next()
# a vertex on the edge of a B-spline face lies on that face too (each face's mesh holds the edge's points)
on_spline = {pts[i] for i in range(len(pts)) if tols[i] == spline_tol}
tols = [spline_tol if q in on_spline else t for q, t in zip(pts, tols)]
out = subprocess.run([probe, tape], input="".join(f"{x!r} {y!r} {z!r}\n" for x, y, z in pts),
                     capture_output=True, text=True, check=True).stdout.split("\n")
vals = [tuple(map(float, l.split())) for l in out if l]
# where the gradient is 0 or not finite (sharp edges and corners), |f| itself is compared with TOL
d = [abs(v) / g if g > 0 and g == g and g != float("inf") else abs(v) for v, g in vals]
worst = max(range(len(d)), key=lambda i: d[i])
bad = [i for i in range(len(d)) if d[i] > tols[i]]
ratio = max(range(len(d)), key=lambda i: d[i] / tols[i])
print(json.dumps({"vertices": len(pts), "worst": d[worst], "at": pts[worst], "over": len(bad),
                  "spline_vertices": sum(t == spline_tol for t in tols), "spline_tol": spline_tol,
                  "worst_over_tol": d[ratio] / tols[ratio],
                  "bad_points": [[*pts[i], d[i], vals[i][0], tols[i]] for i in bad[:5000]],
                  "all_points": pts[::max(1, len(pts) // 20000)] if bad else []}))
