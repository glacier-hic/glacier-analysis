"""The decay level of the hadrons the analyses read (after js-contrib v1.7), set once per script
from --decay-to and passed to worker processes.  "auto" (the default: base-level files decayed
to "standard", stable at c*tau > 10 mm; older files as stored), None (as stored), a level, pids
or a dict per file type, as pyglacier.hadrons_h5's readers take it.  The reading itself is
pyglacier.hadrons_h5.read_units / unit_momenta (the readers' decays, so the same hadrons as
HadronFileReader and the HepMC3 converter).

    D.add_decay_to_option(parser); a = parser.parse_args(); D.set_decay_to(a)
    with ProcessPoolExecutor(max_workers=j, **D.pool_kwargs(files)) as ex: ...
    r = D.read_hadrons(h5file, n)            # at DECAY_TO
"""
from __future__ import annotations

import pyglacier.hadrons_h5 as H

#: the scripts' level (set_decay_to); the workers get it through pool_kwargs
DECAY_TO = "auto"
_MODULE = object()


def add_decay_to_option(parser):
    """--decay-to on a script's parser; the value goes to DECAY_TO with set_decay_to(args)."""
    parser.add_argument("--decay-to", default="auto", dest="decay_to",
                        type=lambda t: H.parse_decay_to(t),
                        help="the hadrons' decay level (after v1.7): auto (default: base-level files "
                             "decayed to standard, older files as stored), stored, standard, "
                             "pi0_stable, alice_primary, pids (111,221) or per file type "
                             "(jet_frag=standard,bulk_bg=base)")
    return parser


def set_decay_to(args):
    global DECAY_TO
    DECAY_TO = getattr(args, "decay_to", "auto")


def _init_worker(decay_to):
    global DECAY_TO
    DECAY_TO = decay_to
    H.quiet_auto_info()


def pool_kwargs(paths=()):
    """ProcessPoolExecutor keyword arguments: the workers get DECAY_TO (also where processes are
    spawned, macOS) and print no "auto" info line; it is printed here once, from the first file."""
    if len(paths):
        import h5py
        import hdf5plugin  # noqa: F401
        with h5py.File(paths[0]) as f:
            decay_level(f)
    return {"initializer": _init_worker, "initargs": (DECAY_TO,)}


def decay_level(f, decay_to=_MODULE):
    """The level read_hadrons applies to the open hadron file f (None: as stored)."""
    return H.decay_level_for(f, DECAY_TO if decay_to is _MODULE else decay_to)


def read_hadrons(f, n, decay_to=_MODULE):
    """pyglacier.hadrons_h5.read_units at DECAY_TO (or the level given)."""
    return H.read_units(f, n, DECAY_TO if decay_to is _MODULE else decay_to)


def units(f, n, charged=True, with_pid=False, decay_to=_MODULE):
    """pyglacier.hadrons_h5.unit_momenta at DECAY_TO (or the level given)."""
    return H.unit_momenta(f, n, charged, with_pid, DECAY_TO if decay_to is _MODULE else decay_to)
