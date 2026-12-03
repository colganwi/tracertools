from importlib.metadata import version

from . import cli, seq, solver, tree, config, root, edit_clones, edit_clones_sim

__all__ = ["seq", "cli", "solver", "tree", "config", "root", "edit_clones", "edit_clones_sim"]

__version__ = version("tracertools")
