"""Writes the generated files to stdout, each after a line `//@ file NAME`.

    python -m pyOGK EQUATIONS AXES CACHE_PATH PACKAGE KERNEL_ORDER=4 NumComps=2 Kappa=[[1,0],[0,1]] ...

generate() in src/generator.cpp calls this. AXES are the axes of the mesh with more than one cell, such as xy.
PACKAGE is the build folder of the library, for the CMakeLists.txt in the cache folder. The KERNEL_ settings and the
constants follow; bind in parse.py tells what is given of a constant.
"""
import json
import sys

from . import ParseError, generate

equations, axes, cache_path, package, *words = sys.argv[1:]
given = dict(word.split("=", 1) for word in words)
settings = {name: value for name, value in given.items() if name.startswith("KERNEL_")}
constants = {name: json.loads(value) for name, value in given.items() if name not in settings}
try:
    for name, text in generate(equations, axes, cache_path, package, settings, constants).items():
        sys.stdout.write(f"//@ file {name}\n{text}")
except ParseError as e:
    sys.exit(f"pyOGK: {e}")
