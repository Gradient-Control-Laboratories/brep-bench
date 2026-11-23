"""vertexcheck.py STEP TAPE TOL PROBE [GSL SOURCE]: mesh the STEP's solid with OCC as finely as harness/occt.py does
(deflection 1e-4 of its bounding box's diagonal), evaluate the field at every mesh vertex (they lie on
the exact B-rep surfaces), and print one line of JSON: vertices, worst |f|/|grad f| and where, how many
exceed TOL, which is raised to two float32 roundings (2 x 2^-24) of the part's largest coordinate where
it is finer. Vertices on B-spline faces, which occt fits to the shape (up to ~4.5e-5 off it where measured),
are held to 1e-4 of the diagonal instead, and so are those on their edges; a point on any edge is held to no
finer than the tolerance OCC carries on that edge and its end vertices. Where the dual gradient is finite
but shorter than 0.5, the probe takes it by central differences at 1e-7 of the diagonal.

Where vertices fail and GSL and SOURCE are given, a rigid move (rotation and translation) that best puts the
vertices on the field's surface is fitted, from omega's box centre (gsl eval bounds) by damped point-to-plane
steps; if every vertex then passes and the move carries some vertex more than 1e-3 of the diagonal, the caller
reports "placement differs": the two kernels placed the part differently (a smaller move only nudges a near miss).
Run with Studio's python (it has OCP)."""
import json
import math
import subprocess
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.GProp import GProp_GProps
from OCP.GeomAbs import GeomAbs_SurfaceType
from OCP.IFSelect import IFSelect_ReturnStatus
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS

import numpy as np

step, tape, tol, probe = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
gsl, source = (sys.argv[5], sys.argv[6]) if len(sys.argv) > 6 else (None, None)
r = STEPControl_Reader()
assert r.ReadFile(step) == IFSelect_ReturnStatus.IFSelect_RetDone
r.TransferRoots()
shape = r.OneShape()
# OCC's own measure of the solid it read: where OCC reads the file differently from harness/mass (a face
# trimmed through a pole, say), its mesh is not of the reference, and the caller compares these with the
# expected values
props = GProp_GProps()
BRepGProp.SurfaceProperties_s(shape, props)
read_area = props.Mass()
props = GProp_GProps()
BRepGProp.VolumeProperties_s(shape, props)
read_volume = props.Mass()
box = Bnd_Box()
BRepBndLib.Add_s(shape, box)
diag = box.CornerMin().Distance(box.CornerMax())
# omega is a float32 system (its tape's constants are float32 values): no tolerance finer than two float32
# roundings at the part's largest coordinate is asked of it
lo_c, hi_c = box.CornerMin(), box.CornerMax()
largest = max(abs(c) for c in (lo_c.X(), lo_c.Y(), lo_c.Z(), hi_c.X(), hi_c.Y(), hi_c.Z()))
tol = max(tol, 2 * 2.0 ** -24 * largest)
BRepMesh_IncrementalMesh(shape, 1e-4 * diag, False, 0.1, True)
pts, tols = [], []
spline_tol = 1e-4 * diag
# the reference's own word on where it is accurate: a mesh point on an edge is held to no finer than the
# tolerance OCC carries on that edge and on its end vertices (occt fits some edges, a sphere's seam say, as
# B-spline curves good to 1e-5)
edge_tol = {}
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
        ee = TopExp_Explorer(f, TopAbs_EDGE)
        while ee.More():
            e = TopoDS.Edge(ee.Current())
            poly = BRep_Tool.PolygonOnTriangulation_s(e, tri, loc)
            if poly is not None:
                v0, v1 = TopExp.FirstVertex_s(e), TopExp.LastVertex_s(e)
                et = BRep_Tool.Tolerance_s(e)
                ends = max(et, BRep_Tool.Tolerance_s(v0), BRep_Tool.Tolerance_s(v1))
                nodes = poly.Nodes()
                for k in range(nodes.Lower(), nodes.Upper() + 1):
                    p = tri.Node(nodes.Value(k)).Transformed(tr)
                    q = (p.X(), p.Y(), p.Z())
                    t = ends if k in (nodes.Lower(), nodes.Upper()) else et
                    edge_tol[q] = max(edge_tol.get(q, 0.0), t)
            ee.Next()
    ex.Next()
# a vertex on the edge of a B-spline face lies on that face too (each face's mesh holds the edge's points)
on_spline = {pts[i] for i in range(len(pts)) if tols[i] == spline_tol}
tols = [spline_tol if q in on_spline else t for q, t in zip(pts, tols)]
tols = [max(t, edge_tol.get(q, 0.0)) for q, t in zip(pts, tols)]


def field(points):
    """(f, |grad f|, grad f) at each point, from the probe."""
    out = subprocess.run([probe, tape, repr(1e-7 * diag)], input="".join(f"{float(x)!r} {float(y)!r} {float(z)!r}\n" for x, y, z in points),
                         capture_output=True, text=True, check=True).stdout.split("\n")
    return [tuple(map(float, l.split())) for l in out if l]


def distances(vals):
    # where the gradient is 0 or not finite (sharp edges and corners), |f| itself is compared with TOL
    return [abs(q[0]) / q[1] if q[1] > 0 and q[1] == q[1] and q[1] != float("inf") else abs(q[0]) for q in vals]


vals = field(pts)
d = distances(vals)
worst = max(range(len(d)), key=lambda i: d[i])
bad = [i for i in range(len(d)) if d[i] > tols[i]]
ratio = max(range(len(d)), key=lambda i: d[i] / tols[i])


def rotation(w):
    a = float(np.linalg.norm(w))
    if a == 0:
        return np.eye(3)
    k = w / a
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


placement = None
if bad and gsl:
    P = np.array(pts)
    lo, hi = P.min(axis=0), P.max(axis=0)
    t0 = np.zeros(3)
    try:
        m = hi - lo
        req = {"id": 1, "op": "bounds", "source": source, "region": [*(lo - m), *(hi + m)], "resolution": 128}
        b = json.loads(subprocess.run([gsl, "eval", "-"], input=json.dumps(req), capture_output=True, text=True,
                                      timeout=120).stdout)
        t0 = (np.array(b["bboxMin"]) + np.array(b["bboxMax"])) / 2 - (lo + hi) / 2
    except Exception:
        pass
    S = P[::max(1, len(P) // 3000)]
    R, t = np.eye(3), t0

    def cost(R, t):
        v = field([tuple(q) for q in S @ R.T + t])
        r = np.array([q[0] for q in v]); g = np.array([q[2:5] for q in v])
        ok = np.isfinite(r) & np.isfinite(g).all(axis=1)
        return float((r[ok] ** 2).sum()), r, g, ok

    c0, r, g, ok = cost(R, t)
    lam = 1e-3
    for _ in range(60):
        Q = S @ R.T + t
        c = Q[ok].mean(axis=0)
        J = np.hstack([np.cross(Q[ok] - c, g[ok]), g[ok]])
        A = J.T @ J
        step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), -J.T @ r[ok])
        Rn = rotation(step[:3]) @ R
        tn = rotation(step[:3]) @ (t - c) + c + step[3:]
        c1, r1, g1, ok1 = cost(Rn, tn)
        if c1 < c0:
            R, t, c0, r, g, ok, lam = Rn, tn, c1, r1, g1, ok1, lam / 3
            if np.abs(step).max() < 1e-13 * diag:
                break
        else:
            lam *= 10
            if lam > 1e12:
                break
    moved = [tuple(q) for q in P @ R.T + t]
    dm = distances(field(moved))
    over = sum(dm[i] > tols[i] for i in range(len(dm)))
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2))))
    largest_move = float(np.linalg.norm(P @ R.T + t - P, axis=1).max())
    placement = {"passes": over == 0, "largest_move": largest_move, "diag": diag, "over": over, "worst": max(dm), "turn_degrees": angle,
                 "axis": (np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) /
                          max(1e-300, 2 * math.sin(math.radians(angle)))).tolist() if angle > 1e-9 else None,
                 "shift": t.tolist(), "start_shift": t0.tolist()}
print(json.dumps({"tol_used": tol, "read_area": read_area, "read_volume": read_volume, "vertices": len(pts), "worst": d[worst], "at": pts[worst], "over": len(bad),
                  "spline_vertices": sum(t == spline_tol for t in tols), "spline_tol": spline_tol,
                  "worst_over_tol": d[ratio] / tols[ratio],
                  "placement": placement,
                  "bad_points": [[*pts[i], d[i], vals[i][0], tols[i]] for i in bad[:5000]],
                  "all_points": pts[::max(1, len(pts) // 20000)] if bad else []}))
