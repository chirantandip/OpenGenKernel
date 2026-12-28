"""Writes the generated files to stdout.

    python -m pyOGK EQUATIONS AXES CACHE_PATH PACKAGE KERNEL_ORDER=4 ...

pystencils() in src/generator.cpp calls this. AXES are the axes of the
mesh with more than one cell, such as xy. PACKAGE is the build folder of the
library, for the CMakeLists.txt in the cache folder. The KERNEL_ settings follow.
"""
import sys

from . import ParseError, generate

equations, axes, cache_path, package, *settings = sys.argv[1:]
try:
    sys.stdout.write(generate(equations, axes, cache_path, package, dict(s.split("=", 1) for s in settings)))
except ParseError as e:
    sys.exit(f"pyOGK: {e}")
