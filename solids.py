"""Build simple solids (boxes, cylinders, spheres, cones) by adding and cutting them on a grid, and mesh them.

Used by the tests. Distances are in mm; negative values are inside.
"""
import math

import numpy as np
import openvdb as vdb

H = 0.2            # grid spacing


class Solid:
    """Signed distance on a box-shaped grid; negative inside."""

    def __init__(self, lo, hi, h=H):
        self.h = h
        self.lo = np.round(np.array(lo, float) / h) * h
        n = np.ceil((np.array(hi, float) - self.lo) / h).astype(int) + 1
        ax = [(self.lo[i] + np.arange(n[i]) * h).astype(np.float32) for i in range(3)]
        self.X, self.Y, self.Z = np.meshgrid(*ax, indexing='ij')
        self.d = np.full(self.X.shape, 10.0, np.float32)

    def box(self, a, b):
        a, b = np.array(a, float), np.array(b, float)
        c, e = (a + b) / 2, (b - a) / 2
        q = np.stack([np.abs(self.X - c[0]) - e[0], np.abs(self.Y - c[1]) - e[1], np.abs(self.Z - c[2]) - e[2]])
        return (np.linalg.norm(np.maximum(q, 0), axis=0) + np.minimum(q.max(0), 0)).astype(np.float32)

    def sphere(self, c, r):
        return (np.sqrt((self.X - c[0]) ** 2 + (self.Y - c[1]) ** 2 + (self.Z - c[2]) ** 2) - r).astype(np.float32)

    def cyl_z(self, c, r, z0, z1):
        dr = np.sqrt((self.X - c[0]) ** 2 + (self.Y - c[1]) ** 2) - r
        dz = np.abs(self.Z - (z0 + z1) / 2) - (z1 - z0) / 2
        return (np.minimum(np.maximum(dr, dz), 0) + np.sqrt(np.maximum(dr, 0) ** 2 + np.maximum(dz, 0) ** 2)).astype(np.float32)

    def cyl_x(self, c, r, x0, x1):
        dr = np.sqrt((self.Y - c[0]) ** 2 + (self.Z - c[1]) ** 2) - r
        dx = np.abs(self.X - (x0 + x1) / 2) - (x1 - x0) / 2
        return (np.minimum(np.maximum(dr, dx), 0) + np.sqrt(np.maximum(dr, 0) ** 2 + np.maximum(dx, 0) ** 2)).astype(np.float32)

    def cone_z(self, apex, half_angle_deg, height):
        """Cone with its tip at `apex`, opening upward."""
        r = np.sqrt((self.X - apex[0]) ** 2 + (self.Y - apex[1]) ** 2)
        z = self.Z - apex[2]
        t = math.radians(half_angle_deg)
        side = r * math.cos(t) - z * math.sin(t)
        return np.maximum(np.maximum(side, z - height), -z).astype(np.float32)

    def capsule(self, a, b, ra, rb=None):
        """Rounded stick from a to b; radius ra at a and rb at b (a cone with round ends when they differ)."""
        rb = ra if rb is None else rb
        a, b = np.array(a, float), np.array(b, float)
        ab = b - a
        px, py, pz = self.X - a[0], self.Y - a[1], self.Z - a[2]
        t = np.clip((px * ab[0] + py * ab[1] + pz * ab[2]) / (ab @ ab), 0, 1)
        d = np.sqrt((px - t * ab[0]) ** 2 + (py - t * ab[1]) ** 2 + (pz - t * ab[2]) ** 2)
        return (d - (ra + (rb - ra) * t)).astype(np.float32)

    def torus_y(self, c, R, r):
        """Ring around the y axis through c: ring radius R, tube radius r."""
        q = np.sqrt((self.X - c[0]) ** 2 + (self.Z - c[2]) ** 2) - R
        return (np.sqrt(q * q + (self.Y - c[1]) ** 2) - r).astype(np.float32)

    def blend(self, f, k):
        """Add f with a rounded joint of size k."""
        hh = np.clip(0.5 + 0.5 * (f - self.d) / k, 0, 1)
        self.d = (f + (self.d - f) * hh - k * hh * (1 - hh)).astype(np.float32)
        return self

    def half_space(self, n, offset):
        n = np.array(n, float) / np.linalg.norm(n)
        return (self.X * n[0] + self.Y * n[1] + self.Z * n[2] - offset).astype(np.float32)

    def add(self, f):
        self.d = np.minimum(self.d, f)
        return self

    def cut(self, f):
        self.d = np.maximum(self.d, -f)
        return self

    def keep(self, f):
        self.d = np.maximum(self.d, f)
        return self

    def mesh(self):
        g = vdb.FloatGrid(10.0)
        g.transform = vdb.createLinearTransform(voxelSize=self.h)
        g.copyFromArray(np.ascontiguousarray(self.d), ijk=tuple(int(round(x)) for x in self.lo / self.h), tolerance=0.0)
        pts, tris, quads = g.convertToPolygons(isovalue=0.0, adaptivity=0.0)
        F = np.concatenate([tris.reshape(-1, 3), quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])[:, ::-1]
        return np.asarray(pts, np.float64), np.ascontiguousarray(F).astype(np.int32)
