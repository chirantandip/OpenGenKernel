"""Parser for the equations of a .code file.

It only builds declarations and expression trees. indices.py finds the sums, lower.py evaluates the trees.
"""
import re
from collections import Counter, namedtuple
from dataclasses import dataclass, field

import numpy as np

from .storage import KINDS


class ParseError(Exception):
    def __init__(self, message, line=None):
        super().__init__(f"line {line}: {message}" if line else message)


# ---------------------------------------------------------------- expression trees

@dataclass(frozen=True, eq=False)
class Num:
    value: object                 # int or float


@dataclass(frozen=True, eq=False)
class Ref:
    name: str
    indices: tuple                # index letters (str) or integer literals


@dataclass(frozen=True, eq=False)
class Op:
    name: str                     # one of OPERATORS, + - * /, NEG, or ENTRY(DIRECTION[k], entries for x, y, z)
    args: tuple


@dataclass(frozen=True, eq=False)
class Sum:                        # SUM(j, f), or inserted by indices.py
    index: str
    size: int                     # of the index space summed over; None until indices.py fills it in
    arg: object


SPACE = "space"                   # the built-in index space of the axes x, y, z
AXES = {"x": 0, "y": 1, "z": 2}
DIRECTION = "x, y, z"             # its values, as a Ref: DIFF(f, k) has the arguments f and DIRECTION[k]

FUNCTIONS = {"EXP", "LOG", "SQRT", "SIN", "COS", "TAN", "ATAN", "TANH", "ABS"}        # of the value at one point
OPERATORS = {                     # name -> its arguments
    "GRAD": "f", "DIV": "v", "DOT": "uv", "LAPLACIAN": "f", "BIHARMONIC": "f", "DIFF": "fk", "DERIVATIVE": "fX",
    "SUM": "jf", "POW": "ab", **dict.fromkeys(FUNCTIONS, "f")}
RESERVED = {*OPERATORS, "DDT", *AXES, SPACE, "IDENTITY", "ROTATION_MATRIX", "LEVI_CIVITA", "SYMMETRIC"}


# ---------------------------------------------------------------- program

@dataclass
class Equation:
    target: str                   # declared field, or a new name (inlined)
    indices: tuple                # free index letters of the left-hand side
    rhs: object
    ddt: bool                     # DDT(x[i]) = ...
    line: int
    kind: str = None              # DDT<i32>(x[i]) = ...: what its kernel computes in; None: real_t


@dataclass
class Program:
    solver: str = ""
    scalars: list = field(default_factory=list)       # SCALAR_t names
    index_spaces: dict = field(default_factory=lambda: {SPACE: len(AXES)})  # name -> size (name or int)
    tensors: dict = field(default_factory=dict)       # name -> tuple of index spaces
    fields: dict = field(default_factory=dict)        # name -> tuple of index spaces
    properties: dict = field(default_factory=dict)    # field -> set of properties, such as {SUM_TO_ONE, i32}
    equations: list = field(default_factory=list)

    @property
    def declared(self):
        return {*self.scalars, *self.index_spaces, *self.tensors, *self.fields}

    @property
    def size_names(self):
        return {s for s in self.index_spaces.values() if isinstance(s, str)}


# ---------------------------------------------------------------- lexer

TOKEN = re.compile(r"""
    (?P<ws>\s+) | (?P<comment>(?://|\#)[^\n]*)
  | (?P<num>\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+(?:[eE][-+]?\d+)?)
  | (?P<name>[A-Za-z_]\w*)
  | (?P<op>[-+*/^=(),;\[\]{}<>])    # ^ only for its error message
""", re.X)

Token = namedtuple("Token", "kind value line")        # kind: name, num, op or eof


def tokenize(text):
    pos, line, out = 0, 1, []
    while pos < len(text):
        m = TOKEN.match(text, pos)
        if not m:
            raise ParseError(f"unexpected character {text[pos]!r}", line)
        value = m.group()
        if m.lastgroup == "num":
            out.append(Token("num", float(value) if re.search(r"[.eE]", value) else int(value), line))
        elif m.lastgroup in ("name", "op"):
            out.append(Token(m.lastgroup, value, line))
        line += value.count("\n")
        pos = m.end()
    return out + [Token("eof", None, line)]


# ---------------------------------------------------------------- parser

class Parser:
    def __init__(self, text):
        self.tokens = tokenize(text)
        self.i = 0
        self.program = Program()

    # -- token helpers
    @property
    def ahead(self):
        return self.tokens[self.i]

    def next(self):
        self.i += 1
        return self.tokens[self.i - 1]

    def accept(self, value):
        return self.next() if self.ahead.value == value else None

    def expect(self, value):
        t = self.next()
        if t.value != value:
            raise ParseError(f"expected {value!r}, got {t.value!r}", t.line)

    def listed(self, start, read, end):
        """What read() returns for each of the things between start and end, separated by commas."""
        self.expect(start)
        out = [read()]
        while self.accept(","):
            out.append(read())
        self.expect(end)
        return tuple(out)

    def name(self):
        t = self.next()
        if t.kind != "name":
            raise ParseError(f"expected a name, got {t.value!r}", t.line)
        return t.value

    def free_name(self):
        line, name = self.ahead.line, self.name()
        if name in RESERVED:
            raise ParseError(f"{name} has a meaning in the language, so it cannot be a name", line)
        return name

    def new_name(self):
        """The name in a declaration."""
        line, name = self.ahead.line, self.free_name()
        if name in self.program.declared:
            raise ParseError(f"{name} is declared twice", line)
        return name

    # -- statements
    def parse(self):
        while self.ahead.kind != "eof":
            self.statement()
        return self.program

    def statement(self):
        p, line = self.program, self.ahead.line
        match self.name():
            case "SOLVER":
                p.solver = self.name()
            case "SCALAR_t":
                p.scalars.append(self.new_name())
            case "INDEX_t":
                name = self.new_name()
                p.index_spaces[name], = self.listed("(", lambda: self.next().value, ")")
            case "TENSOR_t":
                name = self.new_name()
                p.tensors[name] = self.listed("[", self.name, "]")
            case "NDFIELD_t":
                properties = set(self.listed("<", self.name, ">")) if self.ahead.value == "<" else set()
                name = self.new_name()
                p.fields[name] = self.listed("[", self.name, "]") if self.ahead.value == "[" else ()
                p.properties[name] = properties
                if self.ahead.value == "(":
                    raise ParseError(f"properties come before the name: NDFIELD_t<SUM_TO_ONE> {name}", line)
            case "SOLVERLOOP":
                self.expect("{")
                while not self.accept("}"):
                    p.equations.append(self.equation())
                return
            case "ASSIGN":
                raise ParseError("expected ASSIGN NAME = VALUE;", line)
            case "FUNCTIONAL":
                raise ParseError("FUNCTIONAL is planned but not implemented yet", line)
            case keyword:
                raise ParseError(f"unknown keyword {keyword!r}", line)
        self.expect(";")

    def equation(self):
        line, ddt = self.ahead.line, bool(self.accept("DDT"))
        kind = None
        if ddt:
            if self.accept("<"):
                kind = self.name()
                if kind not in KINDS:
                    raise ParseError(f"DDT<{kind}>: there are {', '.join(KINDS)}", line)
                self.expect(">")
            self.expect("(")
        target = self.free_name()
        letters = self.subscripts()
        if ddt:
            self.expect(")")
        self.expect("=")
        rhs = self.entries(line, letters) if self.ahead.value == "[" else self.expression()
        self.expect(";")
        if any(not isinstance(i, str) or i in AXES for i in letters):
            raise ParseError("left-hand side indices must be letters", line)
        if len(set(letters)) != len(letters):
            raise ParseError("repeated index on the left-hand side", line)
        return Equation(target, letters, rhs, ddt, line, kind)

    # -- a list as the whole right-hand side: [a, b, c] or [[a, b, c], [...], [...]]
    def entries(self, line, letters):
        """Its last level belongs to the last letter on the left-hand side, the level around it to the one before."""
        def nested():
            return self.listed("[", nested, "]") if self.ahead.value == "[" else self.expression()

        def depth(level):
            return 1 + depth(level[0]) if isinstance(level, tuple) else 0

        def entry(level, letters):
            if not letters:
                if isinstance(level, tuple):
                    raise ParseError("the list is not nested evenly", line)
                return level
            if not isinstance(level, tuple) or len(level) != len(AXES):
                raise ParseError(f"a list needs {len(AXES)} entries on every level, for x, y, z", line)
            return Op("ENTRY", (Ref(DIRECTION, letters[:1]), *(entry(inner, letters[1:]) for inner in level)))

        levels = nested()
        if depth(levels) > len(letters):
            raise ParseError("the left-hand side needs a letter for each level of the list", line)
        return entry(levels, letters[len(letters) - depth(levels):])

    # -- expressions, one function per line of the grammar in doc/language.md
    def expression(self):
        out = Op("NEG", (self.term(),)) if self.accept("-") else self.term()
        while sign := self.accept("+") or self.accept("-"):
            out = Op(sign.value, (out, self.term()))
        return out

    def term(self):
        out = self.factor()
        while self.accept("*"):
            out = Op("*", (out, self.factor()))
        if self.accept("/"):
            out = Op("/", (out, self.factor()))
            if self.ahead.value in ("*", "/"):
                raise ParseError("more than one factor after a division; write (a / b) * c or a / (b * c)",
                                 self.ahead.line)
        return out

    def factor(self):
        kind, value, line = self.next()
        if value == "(":
            out = self.expression()
            self.expect(")")
        elif kind == "num":
            out = Num(value)
        elif kind == "name" and self.ahead.value == "(":
            out = self.operator(value, line)
        elif kind == "name" and value not in RESERVED:
            out = Ref(value, self.subscripts())
        elif value in AXES:
            out = Ref(value, ())                        # DIFF(f, x)
        elif value == "-":
            raise ParseError("put the negative factor in parentheses: a * (-b)", line)
        else:
            raise ParseError(f"unexpected {value!r}", line)
        for old, new in {"^": "POW(a, b) instead of a^b", "DOT": "DOT(u, v) instead of u DOT v"}.items():
            if self.ahead.value == old:
                raise ParseError(f"write {new}", line)
        return out

    def subscripts(self):
        """[i, j], or nothing."""
        return self.listed("[", self.subscript, "]") if self.ahead.value == "[" else ()

    def subscript(self):
        t = self.next()
        if t.kind not in ("name", "num") or isinstance(t.value, float):
            raise ParseError(f"bad index {t.value!r}", t.line)
        return t.value

    def operator(self, name, line):
        """NAME(arguments), after the name."""
        if name not in OPERATORS:
            hint = f"; write {name.upper()}" if name.upper() in OPERATORS else ""
            raise ParseError(f"unknown operator {name}{hint}", line)
        args = self.listed("(", self.expression, ")")
        if len(args) != len(OPERATORS[name]):
            raise ParseError(f"expected {name}({', '.join(OPERATORS[name])})", line)
        if name == "DIFF":
            axis = self.letter(args[1], "DIFF(f, k): k is x, y, z or an index letter", line)
            return Op(name, (args[0], Ref(DIRECTION, (axis,))))
        if name == "SUM":
            index = self.letter(args[0], "SUM(j, f): j is an index letter", line)
            if index in AXES:
                raise ParseError(f"{index} is an axis, so SUM needs another letter", line)
            return Sum(index, None, args[1])
        if name == "DERIVATIVE" and not isinstance(args[1], Ref):
            raise ParseError("DERIVATIVE(f, X): X is a name such as c[i]", line)
        return Op(name, args)

    @staticmethod
    def letter(node, expected, line):
        if not isinstance(node, Ref) or node.indices:
            raise ParseError(expected, line)
        return node.name


# ---------------------------------------------------------------- checks

def check(p):
    for name, size in p.index_spaces.items():
        if isinstance(size, str) and size not in p.scalars:
            raise ParseError(f"INDEX_t {name}: size {size} is not a declared SCALAR_t")
    for name, spaces in {**p.tensors, **p.fields}.items():
        for unknown in set(spaces) - set(p.index_spaces):
            raise ParseError(f"{name}: unknown index space {unknown}")
    for name, properties in p.properties.items():
        for unknown in sorted(properties - {"SUM_TO_ONE", *KINDS}):
            raise ParseError(f"{name}: unknown property {unknown}")
        kinds = [k for k in KINDS if k in properties]
        if len(kinds) > 1:
            raise ParseError(f"{name} can be stored as {' or '.join(kinds)}, not both")
        if kinds and KINDS[kinds[0]].is_unsigned and SPACE in p.fields[name]:
            raise ParseError(f"{name} is a spatial vector, which has negative values, so it cannot be {kinds[0]}")
    for (name, _), times in Counter((e.target, e.ddt) for e in p.equations).items():
        if times > 1:
            raise ParseError(f"{name} is defined twice")
    evolved = {e.target for e in p.equations if e.ddt}
    for e in p.equations:
        if e.ddt and e.target not in p.fields:
            raise ParseError(f"DDT of undeclared field {e.target}", e.line)
        if not e.ddt and e.target in p.declared - set(p.fields):
            raise ParseError(f"{e.target} is a constant and cannot be assigned", e.line)
        if not e.ddt and e.target in evolved:
            raise ParseError(f"{e.target} is both assigned and evolved by DDT", e.line)
        if not e.ddt and p.properties.get(e.target):
            raise ParseError(f"properties of {e.target} only apply to DDT fields", e.line)


def parse_code(text):
    program = Parser(text).parse()
    check(program)
    return program


# ---------------------------------------------------------------- constants

def bind(program, constants):
    """The size of each index space, and an array for each constant, with names and shapes checked.

    constants has the value of each size. Of the others it only tells what the kernels rely on. A single number is 0 if
    it is zero, else 1. In a constant with indices, 0, 1 and -1 are these values. The other entries have a number from 2
    on: the same for entries of equal size, and negative if the sign is not the one of the first of them.
    """
    declared = {*program.scalars, *program.tensors}
    if missing := sorted(declared - set(constants)):
        raise ParseError(f"no ASSIGN for {', '.join(missing)}")
    if extra := sorted(set(constants) - declared):
        raise ParseError(f"ASSIGN to {', '.join(extra)}, which is not a declared constant")

    sizes = {space: constants.get(size, size) for space, size in program.index_spaces.items()}
    for space, size in sizes.items():
        if not isinstance(size, int) or size < 1:
            raise ParseError(f"INDEX_t {space}: size must be a positive integer, got {size}")
    arrays = {}
    for name in [*program.scalars, *program.tensors]:
        shape = tuple(sizes[s] for s in program.tensors.get(name, ()))
        arrays[name] = np.array(constants[name])
        if arrays[name].shape != shape:
            raise ParseError(f"{name} has shape {arrays[name].shape}, declared {shape}")
    return sizes, arrays
