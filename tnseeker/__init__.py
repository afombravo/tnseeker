from importlib.metadata import version, PackageNotFoundError

try:  # single source of truth: the version of the installed package (setup.py)
    __version__ = version("tnseeker")
except PackageNotFoundError:
    __version__ = "unknown (not installed)"
