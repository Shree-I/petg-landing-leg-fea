"""Minimal reader for the ASCII legacy VTK POLYDATA files that OpenFOAM's surface functions write."""
import numpy as np


def read_polydata(path, fields=("T", "U", "wallHeatFlux")):
    """Return (points, polygons, data) from an ASCII legacy .vtk surface.

    points   : (n, 3) array, in the file's units (OpenFOAM writes metres)
    polygons : list of vertex-index lists
    data     : dict name -> (m, ncomp) array, for each requested field found (point or cell data)
    """
    tok = open(path).read().split()
    i = tok.index("POINTS")
    n = int(tok[i + 1])
    pts = np.array(tok[i + 3:i + 3 + 3 * n], float).reshape(n, 3)
    j = i + 3 + 3 * n
    if tok[j] != "POLYGONS":
        raise ValueError(f"{path}: expected POLYGONS after POINTS")
    npoly = int(tok[j + 1])
    k = j + 3
    polys = []
    for _ in range(npoly):
        m = int(tok[k])
        polys.append([int(x) for x in tok[k + 1:k + 1 + m]])
        k += m + 1
    data = {}
    while k < len(tok):
        if tok[k] in fields and k + 3 < len(tok):
            name, ncomp, nval = tok[k], int(tok[k + 1]), int(tok[k + 2])
            data[name] = np.array(tok[k + 4:k + 4 + ncomp * nval], float).reshape(nval, ncomp)
            k += 4 + ncomp * nval
        else:
            k += 1
    return pts, polys, data


def polygon_areas_centroids(pts, polys):
    """Area and centroid of each (planar, possibly non-triangular) polygon."""
    areas = np.zeros(len(polys))
    cents = np.zeros((len(polys), 3))
    for c, f in enumerate(polys):
        p = pts[f]
        cents[c] = p.mean(0)
        s = np.zeros(3)
        for a in range(1, len(f) - 1):
            s += np.cross(p[a] - p[0], p[a + 1] - p[0])
        areas[c] = 0.5 * np.linalg.norm(s)
    return areas, cents


def fan_triangles(polys):
    """Split polygons into triangles (fan from the first vertex), for plotting."""
    return np.array([[f[0], f[a], f[a + 1]] for f in polys for a in range(1, len(f) - 1)])
