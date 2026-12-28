"""Writes the generated files to stdout.

    python -m pyOGK EQUATIONS AXES CACHE_PATH PACKAGE

pystencils() in src/generator.cpp calls this. AXES are the axes of the
mesh with more than one cell, such as xy. PACKAGE is the build folder of the
library, for the CMakeLists.txt in the cache folder.
"""
import sys

from . import ParseError, generate

try:
    sys.stdout.write(generate(*sys.argv[1:]))
except ParseError as e:
    sys.exit(f"pyOGK: {e}")
