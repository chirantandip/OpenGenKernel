"""Einstein notation: where an expression is summed over a letter.

A letter that is not on the left-hand side is summed over the smallest product with all its uses, term by term in
+ and -. A single use in a term is an error, unless SUM says where the sum is.
"""
from dataclasses import replace

from .parse import AXES, Op, ParseError, Ref, Sum


def children(node):
    match node:
        case Op():
            return node.args
        case Sum():
            return (node.arg,)
    return ()


def with_children(node, change):
    """Copy of the node with change(child) in place of each child."""
    match node:
        case Op():
            return replace(node, args=tuple(map(change, node.args)))
        case Sum():
            return replace(node, arg=change(node.arg))
    return node


def refs(node):
    if isinstance(node, Ref):
        yield node
    for child in children(node):
        yield from refs(child)


def letters(node):
    """The index letters in a node, without those that belong to a SUM inside it. x, y, z are no letters."""
    if isinstance(node, Ref):
        return {i for i in node.indices if isinstance(i, str) and i not in AXES}
    found = set().union(*map(letters, children(node)))
    return found - {node.index} if isinstance(node, Sum) else found


def insert_sum(node, letter, size):
    """Sum over the letter around the smallest product with all its uses, in each term of + and -."""
    if letter not in letters(node):
        return node
    if isinstance(node, Ref):
        if node.indices.count(letter) == 1:
            raise ParseError(f"index {letter} is used only once in a term; write SUM({letter}, ...) if a sum is meant")
        return Sum(letter, size, node)
    is_product = isinstance(node, Op) and node.name not in ("+", "-", "ENTRY")
    if is_product and sum(letter in letters(c) for c in children(node)) > 1:
        return Sum(letter, size, node)
    return with_children(node, lambda child: insert_sum(child, letter, size))


def complete_sums(node, size_of, outside):
    """Check the letters of the written SUMs, and fill in their sizes. outside: the letters that a SUM cannot have."""
    if isinstance(node, Sum):
        if node.index not in letters(node.arg):
            raise ParseError(f"SUM({node.index}, ...) does not use {node.index}")
        if node.index in outside:
            raise ParseError(f"index {node.index} belongs to SUM({node.index}, ...), "
                             "so it cannot be used outside of it")
        return Sum(node.index, size_of[node.index], complete_sums(node.arg, size_of, outside | letters(node.arg)))
    return with_children(node, lambda child: complete_sums(child, size_of, outside))


def add_sums(rhs, free, size_of):
    """rhs with a Sum node for each sum. free: the letters on the left-hand side."""
    summed = letters(rhs) - set(free)
    rhs = complete_sums(rhs, size_of, letters(rhs) | set(free))
    for letter in sorted(summed):
        rhs = insert_sum(rhs, letter, size_of[letter])
    return rhs
