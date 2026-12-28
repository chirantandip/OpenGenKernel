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
    op: str                       # + - * / POW DOT
    a: object
    b: object


@dataclass(frozen=True, eq=False)
class Call:
    name: str                     # any other operator
    args: tuple


@dataclass(frozen=True, eq=False)
class Sum:                        # SUM(j, f), or inserted by the index analysis
    index: str
    n: int                        # size of the index space summed over; None until the index analysis
    arg: object


@dataclass(frozen=True, eq=False)
class Pick:                       # the entry of a list that belongs to an axis
    axis: object                  # Ref to DIRECTION
    entries: tuple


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


@dataclass
class Program:
    solver: str = ""
    scalars: list = field(default_factory=list)       # SCALAR_t names
    index_spaces: dict = field(default_factory=lambda: {SPACE: len(AXES)})  # name -> size (name or int)
    tensors: dict = field(default_factory=dict)       # name -> tuple of index spaces
    fields: dict = field(default_factory=dict)        # name -> tuple of index spaces
    properties: dict = field(default_factory=dict)    # field -> set of properties
    values: dict = field(default_factory=dict)        # constant -> number or nested list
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
  | (?P<op>[-+*/^=(),;\[\]{}])      # ^ only for its error message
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


def rotation_matrix(*degrees):
    """Turns a vector about x, then about y, then about z. Also in src/constants.cpp."""
    (cx, cy, cz), (sx, sy, sz) = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    matrix = np.array([[cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx],
                       [sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx],
                       [-sy, cy * sx, cy * cx]])
    return np.where(abs(matrix) < 1e-12, 0.0, matrix).tolist()        # cos(90 degrees) is exactly 0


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
                p.scalars.append(self.new_name(p))
                self.expect(";")
            elif kw == "INDEX_t":
                n = self.new_name(p)
                self.expect("(")
                t = self.next()
                p.index_spaces[n] = t[1]
                self.expect(")")
                self.expect(";")
            elif kw == "TENSOR_t":
                n = self.new_name(p)
                p.tensors[n] = self.index_list()
                self.expect(";")
            elif kw == "NDFIELD_t":
                n = self.new_name(p)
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

    def new_name(self, p):
        """The name in a declaration."""
        line, n = self.peek()[2], self.free_name()
        if n in p.declared:
            raise ParseError(f"line {line}: {n} is declared twice")
        return n

    def free_name(self):
        line, n = self.peek()[2], self.name()
        if n in RESERVED:
            raise ParseError(f"line {line}: {n} has a meaning in the language, so it cannot be a name")
        return n

    def index_list(self):
        self.expect("[")
        out = [self.name()]
        while self.accept(","):
            out.append(self.name())
        self.expect("]")
        return tuple(out)

    # -- values of constants: 0.5, [[1, 0], [0, 1]], {{1, 0}, {0, 1}} or a call; the calls are also in src/constants.cpp
    def value(self, assigned):
        for start, end in ("[]", "{}"):
            if self.accept(start):
                out = [self.value(assigned)]
                while self.accept(","):
                    out.append(self.value(assigned))
                self.expect(end)
                return out
        line = self.peek()[2]
        if self.accept("IDENTITY"):
            n, = self.arguments(1, self.number, assigned)
            if not isinstance(n, int):
                raise ParseError(f"line {line}: IDENTITY needs a whole number")
            return np.eye(n).tolist()
        if self.accept("LEVI_CIVITA"):
            return [[[(i - j) * (j - k) * (k - i) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
        if self.accept("ROTATION_MATRIX"):
            return rotation_matrix(*self.arguments(3, self.number, assigned))
        if self.accept("SYMMETRIC"):
            rows, = self.arguments(1, self.value, assigned)
            if not isinstance(rows, list) or any(not isinstance(row, list) or len(row) != len(rows) - i
                                                 for i, row in enumerate(rows)):
                raise ParseError(f"line {line}: SYMMETRIC needs the rows from the diagonal on: [[a, b, c], [d, e], [f]]")
            return [[rows[min(i, j)][abs(i - j)] for j in range(len(rows))] for i in range(len(rows))]
        return self.number({})

    def arguments(self, count, read, assigned):
        self.expect("(")
        out = [read(assigned)]
        for _ in range(count - 1):
            self.expect(",")
            out.append(read(assigned))
        self.expect(")")
        return out

    def number(self, assigned):
        """A number, or the name of a constant that was assigned one before."""
        sign = -1 if self.accept("-") else 1
        t = self.next()
        x = assigned.get(t[1]) if t[0] == "name" else t[1]
        if not isinstance(x, (int, float)):
            raise ParseError(f"line {t[2]}: expected a number, got {t[1]!r}")
        return sign * x

    def equation(self):
        line = self.peek()[2]
        ddt = bool(self.accept("DDT"))
        if ddt:
            self.expect("(")
        target = self.free_name()
        idx = self.subscripts() if self.peek()[1] == "[" else ()
        if ddt:
            self.expect(")")
        self.expect("=")
        rhs = self.entries(line, idx) if self.peek()[1] == "[" else self.expression()
        self.expect(";")
        if any(not isinstance(i, str) or i in AXES for i in idx):
            raise ParseError(f"line {line}: left-hand side indices must be letters")
        if len(set(idx)) != len(idx):
            raise ParseError(f"line {line}: repeated index on the left-hand side")
        return Equation(target, idx, rhs, ddt, line)

    # -- a list as the whole right-hand side: [a, b, c] or [[a, b, c], [...], [...]]
    def entries(self, line, letters):
        """Its last level belongs to the last letter on the left-hand side, the level around it to the one before."""
        def nested():
            if not self.accept("["):
                return self.expression()
            out = [nested()]
            while self.accept(","):
                out.append(nested())
            self.expect("]")
            return out

        def depth(level):
            return 1 + depth(level[0]) if isinstance(level, list) else 0

        def pick(level, letters):
            if not letters:
                if isinstance(level, list):
                    raise ParseError(f"line {line}: the list is not nested evenly")
                return level
            if not isinstance(level, list) or len(level) != len(AXES):
                raise ParseError(f"line {line}: a list needs {len(AXES)} entries on every level, for x, y, z")
            return Pick(Ref(DIRECTION, letters[:1]), tuple(pick(entry, letters[1:]) for entry in level))

        levels = nested()
        if depth(levels) > len(letters):
            raise ParseError(f"line {line}: the left-hand side needs a letter for each level of the list")
        return pick(levels, letters[len(letters) - depth(levels):])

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

    # -- expressions, one function per line of the grammar in doc/language.md
    def expression(self):
        out = Neg(self.term()) if self.accept("-") else self.term()
        while op := self.accept("+") or self.accept("-"):
            out = Bin(op[1], out, self.term())
        return out

    def term(self):
        out = self.factor()
        while self.accept("*"):
            out = Bin("*", out, self.factor())
        if self.accept("/"):
            out = Bin("/", out, self.factor())
            if self.peek()[1] in ("*", "/"):
                raise ParseError(f"line {self.peek()[2]}: more than one factor after a division; "
                                 "write (a / b) * c or a / (b * c)")
        return out

    def factor(self):
        kind, value, line = self.next()
        if value == "(":
            out = self.expression()
            self.expect(")")
        elif kind == "num":
            out = Num(value)
        elif kind == "name" and self.peek()[1] == "(":
            out = self.operator(value, line)
        elif kind == "name" and value not in RESERVED:
            out = Ref(value, self.subscripts() if self.peek()[1] == "[" else ())
        elif kind == "name" and value in AXES:
            out = Ref(value, ())                        # DIFF(f, x)
        elif value == "-":
            raise ParseError(f"line {line}: put the negative factor in parentheses: a * (-b)")
        else:
            raise ParseError(f"line {line}: unexpected {value!r}")
        for old, new in {"^": "POW(a, b) instead of a^b", "DOT": "DOT(u, v) instead of u DOT v"}.items():
            if self.peek()[1] == old:
                raise ParseError(f"line {line}: write {new}")
        return out

    def operator(self, name, line):
        """NAME(arguments), after the name."""
        if name not in OPERATORS:
            hint = f"; write {name.upper()}" if name.upper() in OPERATORS else ""
            raise ParseError(f"line {line}: unknown operator {name}{hint}")
        self.expect("(")
        args = [self.expression()]
        while self.accept(","):
            args.append(self.expression())
        self.expect(")")
        if len(args) != len(OPERATORS[name]):
            raise ParseError(f"line {line}: expected {name}({', '.join(OPERATORS[name])})")
        if name == "DIFF":
            return Call(name, (args[0], Ref(DIRECTION, (self.letter(args[1], "DIFF(f, k): k is x, y, z or an index letter", line),))))
        if name == "SUM":
            if isinstance(args[0], Ref) and args[0].name in AXES:
                raise ParseError(f"line {line}: {args[0].name} is an axis, so SUM needs another letter")
            return Sum(self.letter(args[0], "SUM(j, f): j is an index letter", line), None, args[1])
        if name == "DERIVATIVE" and not isinstance(args[1], Ref):
            raise ParseError(f"line {line}: DERIVATIVE(f, X): X is a name such as c[i]")
        return Bin(name, *args) if name in ("POW", "DOT") else Call(name, tuple(args))

    @staticmethod
    def letter(node, expected, line):
        if not isinstance(node, Ref) or node.indices:
            raise ParseError(f"line {line}: {expected}")
        return node.name

    # -- checks
    @staticmethod
    def validate(p):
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
            if not e.ddt and e.target in p.declared - set(p.fields):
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
