"""Faces that the tests of the boundaries declare."""

from pyphare.pharein import boundary

OPEN = {"type": "open"}


def hybrid_inflow(**changes):
    """A wind along x and B, without its keys that are changed to others."""
    return {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": 1.0,
        "B": [1.0, 0.0, 0.0],
        "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        **changes,
    }


def mhd_inflow(**changes):
    return {
        "type": "super-magnetofast-inflow",
        "velocity": 2.0,
        "density": 1.0,
        "pressure": 1.0,
        "B": [0.5, 1.0, 0.0],
        **changes,
    }


def opposite(location):
    return location[0] + ("upper" if location.endswith("lower") else "lower")


def resolve(faces, ndim=2, model="HybridModel"):
    """The dict location -> Boundary."""
    return boundary.resolve_boundaries(ndim, domain_boundaries=faces, model_options=[model])[1]


def resolve_face(location, face, model="HybridModel"):
    """The Boundary of a face of a 2D domain, open on the other side."""
    return resolve({location: face, opposite(location): OPEN}, model=model)[location]
