#!/usr/bin/env python3
"""Generate the NetCDF files of the Gulf Stream-like timing case inputs/jet_perf.in.

    python3 Tests/perf/make_jet_data.py --dir <run directory> --n-cell 512 384 40

Writes ROMS-style files for a level-0 grid of NX x NY x NZ cells of --dx (3000) metres:

    jet_grd.nc    grid and land mask: land in the northwest behind a diagonal coast with bays,
                  a 100 m shelf and a slope down to --depth (4000) metres
    jet_ini.nc    temp, salt, u, v, ubar, vbar, zeta
    jet_bry.nc    the same fields on the four edges, daily records
    jet_clm.nc    the same fields on the whole grid, daily records
    jet_nud.nc    nudging coefficients, largest at the open edges
    jet_frc.nc    hourly Uwind, Vwind, Tair, qair, Pair, swrad, rain and cloud

The flow is a meandering eastward surface jet in geostrophic and hydrostatic balance over a
resting deep ocean, for the linear equation of state of inputs/jet_perf.in (theta_s 5,
theta_b 0.5, tcline 100, Tcoef 1.7e-4). The jet enters and leaves through the open edges, and
its strength changes by a few percent from record to record, so boundary, climatology and
forcing values all have to be interpolated in time. Needs numpy and netCDF4 (python).
"""
import argparse
import os

import numpy as np
import netCDF4

THETA_S, THETA_B, TCLINE = 5.0, 0.5, 100.0
G, F0, TCOEF = 9.81, 1.0e-4, 1.7e-4
AMP, WIDTH, HSCALE = 0.4, 60.0e3, 500.0   # sea level step (m), jet half width (m), depth scale (m)


def depths(h, nz):
    """z at rho levels, (nz, ...), and layer thicknesses, for a flat surface."""
    def cs(s):
        csur = (1.0 - np.cosh(THETA_S * s)) / (np.cosh(THETA_S) - 1.0)
        return (np.exp(THETA_B * csur) - 1.0) / (1.0 - np.exp(-THETA_B))

    def z(s):
        s = s.reshape((-1,) + (1,) * h.ndim)
        return h * (TCLINE * s + cs(s) * h) / (TCLINE + h)
    zw = z((np.arange(nz + 1) - nz) / nz)
    return z((np.arange(nz) + 0.5 - nz) / nz), zw[1:] - zw[:-1]


class Jet:
    def __init__(self, nx, ny, nz, dx, depth):
        self.nx, self.ny, self.nz, self.dx, self.depth = nx, ny, nz, dx, depth
        self.lx, self.ly = nx * dx, ny * dx

    def coast_distance(self, x, y):
        """Distance (m) seaward of the coast, negative on land."""
        along = x / self.lx
        coast = self.ly * (0.62 + 0.45 * along + 0.03 * np.sin(14.0 * along)
                           + 0.012 * np.sin(47.0 * along))
        return (coast - y) * 0.85

    def h(self, x, y):
        d = self.coast_distance(x, y)
        return 100.0 + (self.depth - 100.0) * 0.5 * (1.0 + np.tanh((d - 150.0e3) / 50.0e3))

    def fields(self, x, y, h, fac=1.0):
        """zeta, u, v, temp at rho levels of the columns (x, y)."""
        k = 4.0 * np.pi / self.lx
        off = y - self.ly * 0.42 - 25.0e3 * np.sin(k * x)
        th = np.tanh(off / WIDTH)
        zeta = -AMP * fac * th
        dzdy = -AMP * fac * (1.0 - th * th) / WIDTH
        dzdx = -dzdy * 25.0e3 * k * np.cos(k * x)
        z, dz = depths(h, self.nz)
        e = np.exp(z / HSCALE)
        u, v = -G / F0 * dzdy * e, G / F0 * dzdx * e
        background = 4.0 + 16.0 * np.exp(z / 700.0)
        return zeta, u, v, background + zeta / (HSCALE * TCOEF) * e, dz


def create(path, dims, tname=None):
    ds = netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_DATA")
    for name, size in dims.items():
        ds.createDimension(name, size)
    if tname:
        ds.createDimension(tname, None)
        ds.createVariable(tname, "f8", (tname,)).units = "days since 2020-01-01 00:00:00"
    return ds


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--n-cell", nargs=3, type=int, required=True, metavar=("NX", "NY", "NZ"))
    ap.add_argument("--dx", type=float, default=3000.0)
    ap.add_argument("--depth", type=float, default=4000.0)
    ap.add_argument("--days", type=int, default=3, help="daily boundary and climatology records")
    a = ap.parse_args()
    nx, ny, nz = a.n_cell
    dx = a.dx
    jet = Jet(nx, ny, nz, dx, a.depth)
    os.makedirs(a.dir, exist_ok=True)
    out = lambda f: os.path.join(a.dir, f)

    # x and y at each staggering, one ring of ghost points as in ROMS
    pts = {"rho": ((np.arange(nx + 2) - 0.5) * dx, (np.arange(ny + 2) - 0.5) * dx),
           "u": (np.arange(nx + 1) * dx, (np.arange(ny + 2) - 0.5) * dx),
           "v": ((np.arange(nx + 2) - 0.5) * dx, np.arange(ny + 1) * dx),
           "psi": (np.arange(nx + 1) * dx, np.arange(ny + 1) * dx)}
    xy = {s: np.meshgrid(*p) for s, p in pts.items()}
    dims = {}
    for s, (x, y) in pts.items():
        dims["xi_" + s], dims["eta_" + s] = x.size, y.size
    d2 = {s: ("eta_" + s, "xi_" + s) for s in pts}
    hr = jet.h(*xy["rho"])
    hs = {"rho": hr, "u": 0.5 * (hr[:, 1:] + hr[:, :-1]), "v": 0.5 * (hr[1:] + hr[:-1])}
    mask = (jet.coast_distance(*xy["rho"]) > 0.0).astype(float)
    masks = {"rho": mask, "u": mask[:, 1:] * mask[:, :-1], "v": mask[1:] * mask[:-1]}
    masks["psi"] = masks["u"][1:] * masks["u"][:-1]

    with create(out("jet_grd.nc"), dims) as ds:
        for name, val in (("pm", np.full(hr.shape, 1.0 / dx)), ("pn", np.full(hr.shape, 1.0 / dx)),
                          ("h", hr), ("f", np.full(hr.shape, F0)), ("angle", 0.0 * hr)):
            ds.createVariable(name, "f8", d2["rho"])[:] = val
        for s in pts:
            ds.createVariable("mask_" + s, "f8", d2[s])[:] = masks[s]
            ds.createVariable("x_" + s, "f8", d2[s])[:] = xy[s][0]
            ds.createVariable("y_" + s, "f8", d2[s])[:] = xy[s][1]

    def state(fac):
        zeta, _, _, temp, _ = jet.fields(*xy["rho"], hs["rho"], fac)
        _, u, _, _, dzu = jet.fields(*xy["u"], hs["u"], fac)
        _, _, v, _, dzv = jet.fields(*xy["v"], hs["v"], fac)
        u, v = u * masks["u"], v * masks["v"]
        return {"zeta": ("rho", zeta * mask), "temp": ("rho", temp),
                "salt": ("rho", np.full(temp.shape, 35.0)), "u": ("u", u), "v": ("v", v),
                "ubar": ("u", (u * dzu).sum(0) / hs["u"]),
                "vbar": ("v", (v * dzv).sum(0) / hs["v"])}

    def write_state(ds, rec, fac):
        ds.variables["ocean_time"][rec] = float(rec)
        for name, (s, val) in state(fac).items():
            if name not in ds.variables:
                ds.createVariable(name, "f8", ("ocean_time",) + ("s_rho",) * (val.ndim - 2) + d2[s])
            ds.variables[name][rec] = val

    def write_edges(ds, rec, fac):
        ds.variables["ocean_time"][rec] = float(rec)
        for name, (s, val) in state(fac).items():
            for edge, sl, dim in (("west", (Ellipsis, 0), "eta_"), ("east", (Ellipsis, -1), "eta_"),
                                  ("south", (Ellipsis, 0, slice(None)), "xi_"),
                                  ("north", (Ellipsis, -1, slice(None)), "xi_")):
                vn = name + "_" + edge
                if vn not in ds.variables:
                    ds.createVariable(vn, "f8", ("ocean_time",) + ("s_rho",) * (val.ndim - 2)
                                      + (dim + s,))
                ds.variables[vn][rec] = val[sl]

    dims3 = dict(dims, s_rho=nz)
    with create(out("jet_ini.nc"), dims3, "ocean_time") as ds:
        write_state(ds, 0, 1.0)
    with create(out("jet_clm.nc"), dims3, "ocean_time") as ds:
        for rec in range(a.days):
            write_state(ds, rec, 1.0 + 0.05 * np.sin(rec))
    with create(out("jet_bry.nc"), dims3, "ocean_time") as ds:
        for rec in range(a.days):
            write_edges(ds, rec, 1.0 + 0.05 * np.sin(rec))

    # nudging rates in 1/day: 1 at the open edges, falling to 0 over ten cells
    jj, ii = np.indices(hr.shape)
    edge = np.minimum(np.minimum(ii, nx + 1 - ii), np.minimum(jj, ny + 1 - jj))
    rate = np.clip(1.0 - edge / 10.0, 0.0, None)
    with create(out("jet_nud.nc"), dims3) as ds:
        ds.createVariable("M2_NudgeCoef", "f8", d2["rho"])[:] = rate
        for name in ("M3_NudgeCoef", "temp_NudgeCoef", "salt_NudgeCoef"):
            ds.createVariable(name, "f8", ("s_rho",) + d2["rho"])[:] = np.broadcast_to(
                rate, (nz,) + rate.shape)

    x, y = xy["rho"]
    nrec = 25
    with create(out("jet_frc.nc"), dims, "frc_time") as ds:
        for rec in range(nrec):
            c, s = np.cos(2 * np.pi * rec / 24.0), np.sin(2 * np.pi * rec / 24.0)
            wave = np.sin(2 * np.pi * x / jet.lx + 0.2 * rec)
            vals = {"Uwind": 6.0 + 3.0 * wave * np.cos(np.pi * y / jet.ly), "Vwind": 2.0 * wave + s,
                    "Tair": 14.0 - 6.0 * y / jet.ly + 2.0 * s, "qair": 0.75 + 0.05 * wave,
                    "Pair": 1013.0 + 5.0 * wave, "swrad": np.full(x.shape, max(0.0, -600.0 * c)),
                    "rain": 1.0e-5 * (1.0 + wave), "cloud": 0.5 + 0.3 * wave}
            ds.variables["frc_time"][rec] = rec / 24.0
            for name, val in vals.items():
                if name not in ds.variables:
                    ds.createVariable(name, "f8", ("frc_time",) + d2["rho"])
                ds.variables[name][rec] = val
    print(f"{a.dir}: jet_*.nc, {nx} x {ny} x {nz} cells, land {1.0 - mask[1:-1, 1:-1].mean():.3f}")


if __name__ == "__main__":
    main()
