"""reads the h5 fluid diagnostics of a run directly: all primal, order 1"""
import h5py, numpy as np, json, sys, functools
def params(name): return json.load(open(f"runs/{name}/params.json"))
@functools.lru_cache(64)
def load(name, qty, comp=None, level=0):
    """times, x, values[time, node] on the physical nodes of a level"""
    fn = {"ni": "ions_charge_density", "n": "ions_pop_protons_density", "F": "ions_pop_protons_flux",
          "M": "ions_pop_protons_momentum_tensor", "B": "EM_B", "E": "EM_E"}[qty]
    ts, out, xs = [], [], None; P = params(name); H = P["dx"]/(2 if P["level"] == "uniform" else 1)/2**level
    with h5py.File(f"runs/{name}/{fn}.h5") as f:
        g = f["t"]
        for t in sorted(g, key=float):
            if f"pl{level}" not in g[t]: continue
            acc = {}
            for pid, p in g[t][f"pl{level}"].items():
                ds = [d for d in p if comp is None or d.endswith("_" + comp)]
                d = p[ds[0]]; o = p.attrs["origin"][0]; h = H
                a = d[:]; nb = p.attrs["nbrCells"][0]
                dual = (qty == "B" and comp in ("y", "z")) or (qty == "E" and comp == "x")
                m = nb + (0 if dual else 1); gh = (len(a) - m)//2
                a = a[gh:gh + m]
                for i, v in enumerate(a): acc[round((o + (i + .5*dual)*h)/h*2)] = v
            k = np.array(sorted(acc)); xs = k*h/2
            out.append([acc[i] for i in k]); ts.append(float(t))
    return np.array(ts), xs, np.array(out)
def ions(name, level=0):
    """n, V(3), T tensor diag (3), momentum flux Pxx total of the ions a level really holds"""
    t, x, n = load(name, "n", None, level)
    F = [load(name, "F", c, level)[2] for c in "xyz"]
    M = {c: load(name, "M", c, level)[2] for c in ("xx", "yy", "zz")}
    T = [M[c + c]/n - (F[i]/n)**2 for i, c in enumerate("xyz")]
    return dict(t=t, x=x, n=n, V=[f/n for f in F], Txx=T[0], Tyy=T[1], Tzz=T[2], T=(T[0] + T[1] + T[2])/3,
                Tp=(T[0] + T[1])/2, Mxx=M["xx"])
def flux(name, level=0):
    q = ions(name, level); Te = params(name)["Te"]
    tb, xb, bz = load(name, "B", "z", level); _, _, by = load(name, "B", "y", level)
    b2 = np.array([np.interp(q["x"], xb, z*z + y*y) for z, y in zip(bz, by)])
    return q["Mxx"] + q["n"]*Te + b2/2
def mean(name, key, lo, hi, t0=20., t1=30., level=0):
    """mean over x-x0 in [lo,hi] and t in [t0,t1]"""
    q = ions(name, level); p = params(name); a = flux(name, level) if key == "P" else q[key]
    X = q["x"] - p["x0"]
    return a[np.ix_((q["t"] >= t0 - 1e-6) & (q["t"] <= t1 + 1e-6), (X >= lo) & (X <= hi))].mean()
