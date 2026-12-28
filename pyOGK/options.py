"""The KERNEL_ settings of a .code file, which say how the kernels are generated.

C++ passes them on without knowing them. A new one needs a line in OPTIONS and its use in the generator.
"""
from .parse import ParseError


def order(text):
    if not text.isdecimal() or int(text) < 2 or int(text) % 2:
        raise ParseError(f"KERNEL_ORDER = {text}: the order of the finite differences is 2, 4, 6, ...")
    return int(text)


OPTIONS = {"KERNEL_ORDER": order}        # name -> function that reads the value


def read_options(settings):
    """{"KERNEL_ORDER": "4"} -> {"KERNEL_ORDER": 4}"""
    for name in settings.keys() - OPTIONS.keys():
        raise ParseError(f"unknown setting {name}; there are: {' '.join(OPTIONS)}")
    for name in OPTIONS.keys() - settings.keys():
        raise ParseError(f"the .code file needs {name} = ...;")
    return {name: read(settings[name]) for name, read in OPTIONS.items()}
