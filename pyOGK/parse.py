"""Parser for the equations of a .code file.

The parser only builds declarations and expression trees; index expansion and discretisation happen in lower.py.
"""
import re
from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------- AST nodes


@dataclass(frozen=True, eq=False)
class Num:
    value: object                 # int or float


@dataclass(frozen=True, eq=False)
class Ref:
    name: str
    indices: tuple                # index letters (str) or integer literals


@dataclass(frozen=True, eq=False)
class Neg:
    arg: object


@dataclass(frozen=True, eq=False)
class Bin:
    op: str                       # + - * / ^ DOT
    a: object
    b: object


@dataclass(frozen=True, eq=False)
class Call:
    name: str                     # operator keyword or pointwise function
    args: tuple


@dataclass(frozen=True, eq=False)
class Sum:                        # inserted by index analysis, not by the parser
    index: str
    n: int                        # size of the index space summed over
    arg: object


OPERATORS = {"GRAD", "DIV", "LAPLACIAN", "BIHARMONIC", "DIFF"}
FUNCTIONS = {"exp", "log", "sqrt", "sin", "cos", "tan", "atan", "tanh", "abs"}

# ---------------------------------------------------------------- program


@dataclass
class Equation:
    target: str                   # declared field, or a new name (inlined)
    indices: tuple                # free index letters of the left-hand side
    rhs: object
    ddt: bool                     # DDT(x[i]) = ...
    line: int


@dataclass
class Program:
    solver: str = ""
    scalars: list = field(default_factory=list)       # SCALAR_t names
    index_spaces: dict = field(default_factory=dict)  # name -> size (name or int)
    tensors: dict = field(default_factory=dict)       # name -> tuple of index spaces
    fields: dict = field(default_factory=dict)        # name -> tuple of index spaces
    properties: dict = field(default_factory=dict)    # field -> set of properties
    values: dict = field(default_factory=dict)        # constant -> number or nested list
    equations: list = field(default_factory=list)

    @property
    def size_names(self):
        return {s for s in self.index_spaces.values() if isinstance(s, str)}


# ---------------------------------------------------------------- lexer

TOKEN = re.compile(r"""
    (?P<ws>\s+) | (?P<comment>(?://|\#)[^\n]*)
  | (?P<num>\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+(?:[eE][-+]?\d+)?)
  | (?P<name>[A-Za-z_]\w*)
  | (?P<op>[-+*/^=(),;\[\]{}])
""", re.X)


class ParseError(Exception):
    pass


def tokenize(text):
    pos, line, out = 0, 1, []
    while pos < len(text):
        m = TOKEN.match(text, pos)
        if not m:
            raise ParseError(f"line {line}: unexpected character {text[pos]!r}")
        kind = m.lastgroup
        if kind == "num":
            v = m.group()
            out.append(("num", float(v) if re.search(r"[.eE]", v) else int(v), line))
        elif kind in ("name", "op"):
            out.append((kind, m.group(), line))
        line += m.group().count("\n")
        pos = m.end()
    out.append(("eof", None, line))
    return out


class Parser:
    def __init__(self, text):
        self.toks = tokenize(text)
        self.i = 0

    # -- token helpers
    def peek(self, k=0):
        return self.toks[self.i + k]

    def next(self):
        t = self.toks[self.i]
        self.i += 1
        return t

    def accept(self, value):
        if self.peek()[1] == value and self.peek()[0] in ("op", "name"):
            return self.next()
        return None

    def expect(self, value):
        t = self.next()
        if t[1] != value:
            raise ParseError(f"line {t[2]}: expected {value!r}, got {t[1]!r}")
        return t

    def name(self):
        t = self.next()
        if t[0] != "name":
            raise ParseError(f"line {t[2]}: expected a name, got {t[1]!r}")
        return t[1]

    # -- program
    def program(self):
        p = Program()
        while self.peek()[0] != "eof":
            kw = self.name()
            if kw == "SOLVER":
                p.solver = self.name()
                self.expect(";")
            elif kw == "SCALAR_t":
                p.scalars.append(self.name())
                self.expect(";")
            elif kw == "INDEX_t":
                n = self.name()
                self.expect("(")
                t = self.next()
                p.index_spaces[n] = t[1]
                self.expect(")")
                self.expect(";")
            elif kw == "TENSOR_t":
                n = self.name()
                p.tensors[n] = self.index_list()
                self.expect(";")
            elif kw == "NDFIELD_t":
                n = self.name()
                p.fields[n] = self.index_list() if self.peek()[1] == "[" else ()
                props = set()
                if self.accept("("):
                    props.add(self.name())
                    while self.accept(","):
                        props.add(self.name())
                    self.expect(")")
                p.properties[n] = props
                self.expect(";")
            elif kw == "ASSIGN":
                n = self.name()
                if n in p.values:
                    raise ParseError(f"{n} is assigned twice")
                self.expect("=")
                p.values[n] = self.value(p.values)
                self.expect(";")
            elif kw == "FUNCTIONAL":
                raise ParseError("FUNCTIONAL is planned but not implemented yet")
            elif kw == "SOLVERLOOP":
                self.expect("{")
                while not self.accept("}"):
                    p.equations.append(self.equation())
            else:
                raise ParseError(f"line {self.toks[self.i - 1][2]}: unknown keyword {kw!r}")
        self.validate(p)
        return p

    def index_list(self):
        self.expect("[")
        out = [self.name()]
        while self.accept(","):
            out.append(self.name())
        self.expect("]")
        return tuple(out)

    # -- values of constants: 0.5, [[1, 0], [0, 1]], {{1, 0}, {0, 1}} or IDENTITY(n)
    def value(self, assigned):
        for start, end in ("[]", "{}"):
            if self.accept(start):
                out = [self.value(assigned)]
                while self.accept(","):
                    out.append(self.value(assigned))
                self.expect(end)
                return out
        if self.accept("IDENTITY"):
            self.expect("(")
            n = self.size(assigned)
            self.expect(")")
            return np.eye(n).tolist()
        sign = -1 if self.accept("-") else 1
        t = self.next()
        if t[0] != "num":
            raise ParseError(f"line {t[2]}: expected a number, got {t[1]!r}")
        return sign * t[1]

    def size(self, assigned):
        """A whole number, or the name of a constant that was assigned one before."""
        t = self.next()
        n = assigned.get(t[1]) if t[0] == "name" else t[1]
        if not isinstance(n, int):
            raise ParseError(f"line {t[2]}: {t[1]} is not a whole number assigned before")
        return n

    def equation(self):
        line = self.peek()[2]
        ddt = bool(self.accept("DDT"))
        if ddt:
            self.expect("(")
        target = self.name()
        idx = self.subscripts() if self.peek()[1] == "[" else ()
        if ddt:
            self.expect(")")
        self.expect("=")
        rhs = self.expr(0)
        self.expect(";")
        if any(not isinstance(i, str) for i in idx):
            raise ParseError(f"line {line}: left-hand side indices must be letters")
        if len(set(idx)) != len(idx):
            raise ParseError(f"line {line}: repeated index on the left-hand side")
        return Equation(target, idx, rhs, ddt, line)

    def subscripts(self):
        self.expect("[")
        out = []
        while True:
            t = self.next()
            if t[0] not in ("name", "num") or isinstance(t[1], float):
                raise ParseError(f"line {t[2]}: bad index {t[1]!r}")
            out.append(t[1])
            if not self.accept(","):
                break
        self.expect("]")
        return tuple(out)

    # -- expressions (Pratt parser)
    BINARY = {"+": (10, 11), "-": (10, 11), "*": (20, 21), "/": (20, 21),
              "DOT": (20, 21), "^": (31, 30)}

    def expr(self, min_bp):
        t = self.next()
        if t[1] == "-" and t[0] == "op":
            lhs = Neg(self.expr(25))
        elif t[1] == "+" and t[0] == "op":
            lhs = self.expr(25)
        elif t[1] == "(":
            lhs = self.expr(0)
            self.expect(")")
        elif t[0] == "num":
            lhs = Num(t[1])
        elif t[0] == "name":
            if self.peek()[1] == "(":
                if t[1] not in OPERATORS and t[1] not in FUNCTIONS:
                    raise ParseError(f"line {t[2]}: unknown function {t[1]!r}")
                self.next()
                args = [self.expr(0)]
                while self.accept(","):
                    args.append(self.expr(0))
                self.expect(")")
                lhs = Call(t[1], tuple(args))
            else:
                idx = self.subscripts() if self.peek()[1] == "[" else ()
                lhs = Ref(t[1], idx)
        else:
            raise ParseError(f"line {t[2]}: unexpected {t[1]!r}")

        while True:
            op = self.peek()[1]
            if op not in self.BINARY or self.peek()[0] == "num":
                break
            lbp, rbp = self.BINARY[op]
            if lbp < min_bp:
                break
            self.next()
            lhs = Bin(op, lhs, self.expr(rbp))
        return lhs

    # -- checks
    @staticmethod
    def validate(p):
        known = set(p.scalars) | set(p.tensors) | set(p.fields) | set(p.index_spaces)
        for n, s in p.index_spaces.items():
            if isinstance(s, str) and s not in p.scalars:
                raise ParseError(f"INDEX_t {n}: size {s} is not a declared SCALAR_t")
        for n, spaces in list(p.tensors.items()) + list(p.fields.items()):
            for s in spaces:
                if s not in p.index_spaces:
                    raise ParseError(f"{n}: unknown index space {s}")
        assigned = [e.target for e in p.equations if not e.ddt]
        evolved = [e.target for e in p.equations if e.ddt]
        for names in (assigned, evolved):
            for n in names:
                if names.count(n) > 1:
                    raise ParseError(f"{n} is defined twice")
        for e in p.equations:
            if e.ddt and e.target not in p.fields:
                raise ParseError(f"line {e.line}: DDT of undeclared field {e.target}")
            if not e.ddt and e.target in known - set(p.fields):
                raise ParseError(f"line {e.line}: {e.target} is a constant and cannot be assigned")
            if not e.ddt and e.target in evolved:
                raise ParseError(f"line {e.line}: {e.target} is both assigned and evolved by DDT")
            if not e.ddt and p.properties.get(e.target):
                raise ParseError(f"line {e.line}: properties of {e.target} only apply to DDT fields")
        for n, props in p.properties.items():
            if props - {"SUM_TO_ONE"}:
                raise ParseError(f"{n}: unknown property {', '.join(props - {'SUM_TO_ONE'})}")


def parse_code(text):
    return Parser(text).program()


# ---------------------------------------------------------------- values

def bind(program):
    """Index-space sizes and constant values, with names and shapes checked."""
    data = program.values
    declared = set(program.scalars) | set(program.tensors)
    if missing := sorted(declared - set(data)):
        raise ParseError(f"no ASSIGN for {', '.join(missing)}")
    if extra := sorted(set(data) - declared):
        raise ParseError(f"ASSIGN to {', '.join(extra)}, which is not a declared constant")

    sizes = {}
    for space, s in program.index_spaces.items():
        n = data[s] if isinstance(s, str) else s
        if not isinstance(n, int) or n < 1:
            raise ParseError(f"INDEX_t {space}: size must be a positive integer, got {n}")
        sizes[space] = n
    values = {}
    shapes = {n: () for n in program.scalars}
    shapes |= {n: tuple(sizes[s] for s in spaces) for n, spaces in program.tensors.items()}
    for n, want in shapes.items():
        try:
            values[n] = np.array(data[n], dtype=float)
        except (ValueError, TypeError):
            raise ParseError(f"{n} is not a regular array of numbers")
        if values[n].shape != want:
            raise ParseError(f"{n} has shape {values[n].shape}, declared {want}")
    return sizes, values
