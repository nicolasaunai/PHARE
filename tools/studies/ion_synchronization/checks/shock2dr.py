"""2D (planar, periodic in y) shock at rest on the mesh, upstream wind from the right, one fixed fine level.
usage: shock.py name key=value ...   (values are python literals)"""
import os, sys, json, ast, time
P = dict(resE=0, mode="none", band=4, every=1, seed=1, mach=5.0, Ti=0.33, Te=0.2, theta=90.0, ppc=100,
         dx=0.5, dt=0.01, tend=30.0, behind=8.0, ahead=12.0, level="fine", order=1,
         eta=0.0, nu=0.005, every_out=0.5, down=150.0, up=220.0, ramp=250.0, shift=0.0, tag=0.1, parts=0.0, ny=16, rounds=2, log=0, parts0=0, buf=8, win="", save=0.0, load=0.0, d0=0.0, ck="", regrid="auto")
name = sys.argv[1]; RANK = int(os.environ.get("OMPI_COMM_WORLD_RANK", 0))
for a in sys.argv[2:]:
    k, v = a.split("=", 1)
    assert k in P, k
    try: P[k] = type(P[k])(ast.literal_eval(v)) if not isinstance(P[k], str) else v
    except ValueError: P[k] = v
os.environ.update(PHARE_ION_SYNC_LOG=str(P["log"]), PHARE_IONS_FEEL_RESISTIVE_E=str(P["resE"]), PHARE_ION_SYNC=P["mode"], PHARE_ION_SYNC_BAND=str(P["band"]),
                  PHARE_ION_SYNC_EVERY=str(P["every"]), PHARE_ION_SYNC_SEED=str(P["seed"]), PHARE_ION_SYNC_ROUNDS=str(P["rounds"]))
if P["win"]: os.environ["PHARE_TAG_WINDOW"] = P["win"].replace(",", " ")  # needs tag_window.patch
import numpy as np
from scipy.optimize import brentq, fsolve
import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator, startMPI
ph.NO_GUI(); startMPI()
# the nesting check of pyphare ignores that y is periodic and refuses a fine box as wide as the domain
from pyphare.core import box as boxm
_shrink = boxm.shrink
boxm.shrink = lambda b, size: _shrink(b, np.array([np.atleast_1d(size)[0], 0]))

M, Ti, Te = P["mach"], P["Ti"], P["Te"]
th = np.radians(P["theta"]); Bn, Bt = np.cos(th), np.sin(th)
if abs(Bn) < 1e-12: Bn = 0.0
def jump():
    """gyrotropic perpendicular jump (gamma=2) or isotropic oblique one (gamma=5/3)"""
    if Bn == 0:
        T2 = lambda r: (M**2 + Ti + Te + .5 - M**2/r - r*Te - r*r/2)/r
        f = lambda r: (M/r)**2/2 + 2*T2(r) + Te*np.log(r) + r - (M**2/2 + 2*Ti + 1)
        r = brentq(f, 1.03, 2.9999)
        return r, M/r, 0.0, r, T2(r)
    # unknown r ; Vz2 and Bz2 from tangential momentum and Ez continuity
    def st(r):
        u2 = M/r                                 # speed toward -x
        Bz2 = Bt*(M - Bn**2/M)/(u2 - Bn**2/M)      # rho u Vz + Bn Bz continuous (u=-Vx)
        Vz2 = -(Bn*(Bz2 - Bt))/M
        T2 = (M**2 + Ti + Te + Bt**2/2 - M*u2 - Bz2**2/2)/r - Te
        return u2, Vz2, Bz2, T2
    def f(r):
        u2, Vz2, Bz2, T2 = st(r)
        en = lambda n, u, vz, bz, T: n*u*((u*u + vz*vz)/2 + 2.5*T + Te*np.log(n)) + u*bz*bz + vz*Bn*bz
        return en(r, u2, Vz2, Bz2, T2) - en(1., M, 0., Bt, Ti)
    rs = np.linspace(1.03, 3.98, 3000); v = np.array([f(r) for r in rs])
    i = np.where(np.sign(v[1:]) != np.sign(v[:-1]))[0][-1]
    r = brentq(f, rs[i], rs[i+1]); u2, Vz2, Bz2, T2 = st(r)
    return r, u2, Vz2, Bz2, T2
r, V2, Vz2, B2, T2 = jump()

dx = P["dx"] / (2 if P["level"] == "uniform" else 1)
L = P["down"] + P["up"] + P["ramp"]; n = int(round(L/dx)); n -= n % 20; L = n*dx; ny = P["ny"]*(2 if P["level"] == "uniform" else 1)
x0 = P["down"]; xr = x0 + P["up"]
def mix(x):
    """0 upstream, 1 downstream: front at x0, wide return ramp at the end of the box"""
    s = np.clip((x - xr)/(L - xr), 0, 1); s = s*s*(3 - 2*s)
    return np.where(x < xr, .5*(1 - np.tanh((x - x0)/.5)), s)
fn = lambda a, b: (lambda x, y=0: a + (b - a)*mix(x))
dens = fn(1., r)
kw = {}
if P["level"] == "fine":
    i0 = int(round((x0 - P["behind"])/dx)); i1 = int(round((x0 + P["ahead"])/dx)) - 1
    kw = dict(refinement_boxes={"L0": {"B0": [(i0, 0), (i1, ny - 1)]}})
if P["level"] == "tagging":
    kw = dict(refinement="tagging", max_nbr_levels=2, tagging_threshold=P["tag"], tag_buffer=P["buf"], clustering="tile", regrid=P["regrid"])
out = f"runs/{name}"; os.makedirs(out, exist_ok=True)
sim = ph.Simulation(time_step=P["dt"], final_time=P["tend"], cells=(n, ny), dl=(dx, dx), interp_order=P["order"],
    refined_particle_nbr=4, resistivity=P["eta"], hyper_resistivity=P["nu"], hyper_mode="constant",
    largest_patch_size=P["ny"], smallest_patch_size=8,
    restart_options=dict(dir=f"runs/{P['ck']}", mode="overwrite", **({"timestamps": [P["save"]]} if P["save"] else {}), **({"restart_time": P["load"]} if P["load"] else {})),
    diag_options={"format": "phareh5", "options": {"dir": out, "mode": "overwrite"}}, **kw)
ph.MaxwellianFluidModel(bx=Bn, by=0., bz=fn(Bt, B2),
    protons=dict(charge=1, mass=1, density=dens, vbulkx=lambda x, y: P["shift"] - M/dens(x), vbulky=0.,
                 vbulkz=fn(0., Vz2), vthx=lambda x, y: np.sqrt(fn(Ti, T2)(x)),
                 vthy=lambda x, y: np.sqrt(fn(Ti, T2)(x)), vthz=lambda x, y: np.sqrt(fn(Ti, T2)(x)),
                 nbr_part_per_cell=P["ppc"], init={"seed": 1000 + P["seed"]}))
ph.ElectronModel(closure="isothermal", Te=Te)
ts = np.arange(P["d0"], P["tend"] + 1e-9, P["every_out"])
ph.ElectromagDiagnostics(quantity="B", write_timestamps=ts)
ph.ElectromagDiagnostics(quantity="E", write_timestamps=ts)
ph.FluidDiagnostics(quantity="charge_density", write_timestamps=ts)
for q in ("density", "flux", "momentum_tensor"):
    ph.FluidDiagnostics(quantity=q, write_timestamps=ts, population_name="protons")
if P["parts0"]:  # ions at the first steps
    ph.ParticleDiagnostics(quantity="domain", write_timestamps=np.arange(P["parts0"] + 1)*P["dt"], population_name="protons")
if P["parts"]:
    ph.ParticleDiagnostics(quantity="domain", write_timestamps=np.arange(P["d0"], P["tend"] + 1e-9, P["parts"]), population_name="protons")
t0 = time.time(); Simulator(sim, print_one_line=False).run()
P.update(r=r, V2=V2, T2=T2, B2=B2, x0=x0, L=L, wall=time.time() - t0)
if RANK == 0: json.dump(P, open(f"{out}/params.json", "w"))
print("RH", r, V2, T2, B2, "wall", P["wall"])
