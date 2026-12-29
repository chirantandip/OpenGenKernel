"""The KERNEL_ settings of a .code file, which say how the kernels are generated.

C++ passes them on without knowing them. A new one needs a line in OPTIONS and its use in the generator.
"""
import re

from .optimize import AUTO, STRATEGIES
from .parse import ParseError


def order(text):
    if not text.isdecimal() or int(text) < 2 or int(text) % 2:
        raise ParseError(f"KERNEL_ORDER = {text}: the order of the finite differences is 2, 4, 6, ...")
    return int(text)


def strategy(text):
    if text not in STRATEGIES:
        raise ParseError(f"KERNEL_OPTIMIZE = {text}: there are {', '.join(STRATEGIES)}")
    return text


OPTIONS = {"KERNEL_ORDER": order, "KERNEL_OPTIMIZE": strategy}        # name -> function that reads the value
DEFAULTS = {"KERNEL_OPTIMIZE": AUTO}
FOR_ONE_FIELD = re.compile(r"(KERNEL_OPTIMIZE)\[(\w+)\]")               # KERNEL_OPTIMIZE[mu]


def read_options(settings):
    """{"KERNEL_ORDER": "4", "KERNEL_OPTIMIZE[mu]": "none"} ->
    {"KERNEL_ORDER": 4, "KERNEL_OPTIMIZE": "auto"}, {"mu": "none"}"""
    general, of_field = dict(DEFAULTS), {}
    for name, text in settings.items():
        if match := FOR_ONE_FIELD.fullmatch(name):
            of_field[match[2]] = OPTIONS[match[1]](text)
        elif name in OPTIONS:
            general[name] = OPTIONS[name](text)
        else:
            raise ParseError(f"unknown setting {name}; there are: {' '.join(OPTIONS)}")
    for name in OPTIONS.keys() - general.keys():
        raise ParseError(f"the .code file needs {name} = ...;")
    return general, of_field


def strategies(general, of_field, fields):
    """Field -> its strategy, for the fields that have a kernel."""
    if unknown := sorted(set(of_field) - set(fields)):
        raise ParseError(f"KERNEL_OPTIMIZE[{unknown[0]}]: there are kernels for {', '.join(fields)}")
    return {f: of_field.get(f, general) for f in fields}
