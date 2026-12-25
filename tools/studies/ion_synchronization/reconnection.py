"""2D reconnection: PHARE's double Harris sheet (tests/functional/harris), periodic, two current sheets.
usage: recon.py name key=value ...
level = uniform (fine cells everywhere) | coarse (coarse cells everywhere) | box (a fixed fine box on each X line) | tagging (PHARE's own criterion)"""
import os, sys, json, ast, time
P = dict(mode="none", band=4, seed=1, ppc=50, nx=128, ny=64, dx=0.4, dt=0.01, tend=40.0, level="box", bx=10.0, by=4.0, L=0.5, nb=0.4,
         eta=0.001, nu=0.002, every_out=1.0, parts=0.0, tag=0.1, buf=2, patch=32, log=0)
name = sys.argv[1]
for a in sys.argv[2:]:
    k, v = a.split("=", 1); assert k in P, k
    P[k] = v if isinstance(P[k], str) else type(P[k])(ast.literal_eval(v))
os.environ.update(PHARE_ION_SYNC=P["mode"], PHARE_ION_SYNC_BAND=str(P["band"]), PHARE_ION_SYNC_SEED=str(P["seed"]), PHARE_ION_SYNC_LOG=str(P["log"]), PHARE_IONS_FEEL_RESISTIVE_E="0")
import numpy as np, pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator, startMPI
ph.NO_GUI(); startMPI()
u = P["level"] == "uniform"; dx = P["dx"]/(2 if u else 1); n = (P["nx"]*(2 if u else 1), P["ny"]*(2 if u else 1)); dt = P["dt"]/(4 if u else 1)
Lx, Ly = P["nx"]*P["dx"], P["ny"]*P["dx"]; y1, y2 = .25*Ly, .75*Ly; L = P["L"]; kw = {}
if P["level"] == "box":
    f = lambda c, h: (int(round((c - h)/dx)), int(round((c + h)/dx)) - 1); X = f(Lx/2, P["bx"])
    kw = dict(refinement_boxes={"L0": {f"B{i}": [(X[0], f(y, P["by"])[0]), (X[1], f(y, P["by"])[1])] for i, y in enumerate((y1, y2))}})
if P["level"] == "tagging": kw = dict(refinement="tagging", max_nbr_levels=2, tagging_threshold=P["tag"], tag_buffer=P["buf"], nesting_buffer=1)
out = f"runs/{name}"; os.makedirs(out, exist_ok=True)
sim = ph.Simulation(time_step=dt, final_time=P["tend"], cells=n, dl=(dx, dx), refined_particle_nbr=4, resistivity=P["eta"], hyper_resistivity=P["nu"],
    largest_patch_size=P["patch"], smallest_patch_size=8, diag_options={"format": "phareh5", "options": {"dir": out, "mode": "overwrite"}}, **kw)
sech2 = lambda z: 1/np.cosh(z)**2
dens = lambda x, y: P["nb"] + sech2((y - y1)/L) + sech2((y - y2)/L)
G = lambda x, y, c: .1*np.exp(-((x - Lx/2)**2 + (y - c)**2))
by = lambda x, y: 2*(x - Lx/2)*(G(x, y, y1) - G(x, y, y2))
bx = lambda x, y: -1 + np.tanh((y - y1)/L) - np.tanh((y - y2)/L) - 2*(y - y1)*G(x, y, y1) + 2*(y - y2)*G(x, y, y2)
vth = lambda x, y: np.sqrt((.7 - .5*(bx(x, y)**2 + by(x, y)**2))/dens(x, y))
ph.MaxwellianFluidModel(bx=bx, by=by, bz=0., protons=dict(charge=1, mass=1, density=dens, vbulkx=0., vbulky=0., vbulkz=0., vthx=vth, vthy=vth, vthz=vth,
    nbr_part_per_cell=P["ppc"], init={"seed": 1000 + P["seed"]}))
ph.ElectronModel(closure="isothermal", Te=0.0)
ts = np.arange(0, P["tend"] + 1e-9, P["every_out"])
for q in "EB": ph.ElectromagDiagnostics(quantity=q, write_timestamps=ts)
for q in ("density", "flux", "momentum_tensor"): ph.FluidDiagnostics(quantity=q, write_timestamps=ts, population_name="protons")
if P["parts"]: ph.ParticleDiagnostics(quantity="domain", write_timestamps=np.arange(0, P["tend"] + 1e-9, P["parts"]), population_name="protons")
t0 = time.time(); Simulator(sim, print_one_line=False).run(); P.update(Lx=Lx, Ly=Ly, wall=time.time() - t0)
json.dump(P, open(f"{out}/params.json", "w")); print("wall", P["wall"])
