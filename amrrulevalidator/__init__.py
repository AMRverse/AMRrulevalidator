from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("amrrulevalidator")
except PackageNotFoundError:
    __version__ = "unknown"
