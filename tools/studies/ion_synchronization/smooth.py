"""1D periodic problems without a stationary shock, fine level in the middle half.
prob: rest | entropy | alfven | fast | beam ; amp: amplitude ; w: width or wavelength ; V: drift through the level"""
import os, sys, json, ast, time
P = dict(resE=0, mode="none", band=0, every=1, seed=1, prob="rest", amp=0.0, w=10.0, V=0.0, Ti=0.33, Te=0.2, ppc=100,
         dx=0.5, dt=0.01, tend=60.0, level="fine", order=1, eta=0.0, nu=0.005, every_out=1.0, L=200.0)
name = sys.argv[1]
for a in sys.argv[2:]:
    k, v = a.split("=", 1); assert k in P, k
    P[k] = v if isinstance(P[k], str) else type(P[k])(ast.literal_eval(v))
os.environ.update(PHARE_IONS_FEEL_RESISTIVE_E=str(P["resE"]), PHARE_ION_SYNC=P["mode"], PHARE_ION_SYNC_BAND=str(P["band"]),
                  PHARE_ION_SYNC_EVERY=str(P["every"]), PHARE_ION_SYNC_SEED=str(P["seed"]))
import numpy as np
import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator, startMPI
ph.NO_GUI(); startMPI()
L, a, w, V, Ti, Te = (P[k] for k in ("L", "amp", "w", "V", "Ti", "Te"))
dx = P["dx"]/(2 if P["level"] == "uniform" else 1); n = int(round(L/dx))
k = 2*np.pi/w
one = lambda x: 1.0 + 0*x
zero = lambda x: 0*x
bx, by, bz = one, zero, zero
dens, vx, vy, vz, T = one, (lambda x: V + 0*x), zero, zero, (lambda x: Ti + 0*x)
pops = None
if P["prob"] == "entropy":           # pressure balanced density slab carried through the level; B along x
    prof = lambda x: a*.5*(np.tanh((x - L*.25 + 15)/w) - np.tanh((x - L*.25 - 15)/w))
    dens = lambda x: 1 + prof(x)
    T = lambda x: (Ti + Te)/dens(x) - Te if a < (Ti + Te)/Te - 1.05 else Ti/dens(x)
elif P["prob"] == "alfven":          # circularly polarized wave, dispersion of the Hall branch
    om = k*k/2*(np.sqrt(1 + 4/k/k) + 1); v = a*k/om
    by, bz = (lambda x: a*np.cos(k*x)), (lambda x: a*np.sin(k*x))
    vy, vz = (lambda x: -v*np.cos(k*x)), (lambda x: -v*np.sin(k*x))
elif P["prob"] == "fast":            # perpendicular magnetosonic wave, steepens when a is large
    c = np.sqrt(1 + 2*Ti + Te); bx = zero
    f = lambda x: a*np.sin(k*x)
    dens = lambda x: 1 + f(x); bz = dens; vx = lambda x: V + c*f(x)
    T = lambda x: Ti*(1 + f(x))
elif P["prob"] == "beam":            # field aligned counterstreaming ions, unstable
    nb = .1; pops = dict(protons=dict(density=1 - nb, vbulkx=V - nb*a), beam=dict(density=nb, vbulkx=V + (1 - nb)*a))
elif P["prob"] == "friction":        # n and J correlated: momentum given to ions by the resistive E is known
    dens = lambda x: 1 + .5*np.cos(k*x); by = lambda x: .5*np.sin(k*x)
i0, i1 = n//4, 3*n//4 - 1
kw = dict(refinement_boxes={"L0": {"B0": [(i0,), (i1,)]}}) if P["level"] == "fine" else {}
out = f"runs/{name}"; os.makedirs(out, exist_ok=True)
sim = ph.Simulation(time_step=P["dt"], final_time=P["tend"], cells=n, dl=dx, interp_order=P["order"], refined_particle_nbr=2,
    resistivity=P["eta"], hyper_resistivity=P["nu"], hyper_mode="constant", largest_patch_size=min(400, n//2 + 20), smallest_patch_size=10,
    diag_options={"format": "phareh5", "options": {"dir": out, "mode": "overwrite"}}, **kw)
th = lambda x: np.sqrt(np.maximum(T(x), .01))
common = dict(charge=1, mass=1, vthx=th, vthy=th, vthz=th, nbr_part_per_cell=P["ppc"], init={"seed": 1000 + P["seed"]})
if pops: pops = {q: {**common, **d} for q, d in pops.items()}
else: pops = dict(protons=dict(density=dens, vbulkx=vx, vbulky=vy, vbulkz=vz, **common))
ph.MaxwellianFluidModel(bx=bx, by=by, bz=bz, **pops)
ph.ElectronModel(closure="isothermal", Te=Te)
ts = np.arange(0, P["tend"] + 1e-9, P["every_out"])
for q in "BE": ph.ElectromagDiagnostics(quantity=q, write_timestamps=ts)
ph.FluidDiagnostics(quantity="charge_density", write_timestamps=ts)
for p in pops:
    for q in ("density", "flux", "momentum_tensor"): ph.FluidDiagnostics(quantity=q, write_timestamps=ts, population_name=p)
t0 = time.time(); Simulator(sim, print_one_line=False).run()
P.update(x0=L/2, wall=time.time() - t0); json.dump(P, open(f"{out}/params.json", "w")); print("wall", P["wall"])
