"""Root fitted Newick trees on an observed outgroup split, retaining edge support."""

from collections import defaultdict
from pathlib import Path
import re

TOKEN = re.compile(r"\[[^\]]*\]|'[^']*'|[(),:;]|[^\s(),:;\[\]]+")
NUM = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")

def read_tree(text):
    translate = {}
    if text.lstrip().upper().startswith("#NEXUS"):
        block = re.search(r"\btranslate\s+([^;]+);", text, re.I).group(1)
        for entry in block.split(","):
            index, label = entry.split()
            translate[index] = label.strip("'")
        text = re.search(r"^\s*tree\s+(?:\*\s*)?con_50_majrule\s*=\s*([^;]+;)", text, re.I | re.M).group(1)
    tokens = TOKEN.findall(text)
    if tokens[0] in ("[&U]", "[&R]"):
        tokens.pop(0)
    return tokens, translate

def load_graph(text):
    tokens, translate = read_tree(text)
    node_labels = {}
    neighbors = defaultdict(dict)
    next_id = 0
    cursor = 0

    def parse():
        nonlocal next_id, cursor
        node = next_id
        next_id += 1
        if tokens[cursor] == "(":
            cursor += 1
            while True:
                child, attrs = parse()
                neighbors[node][child] = neighbors[child][node] = attrs
                delim = tokens[cursor]
                cursor += 1
                if delim == ")":
                    break
                assert delim == ",", delim
        else:
            label = tokens[cursor]
            node_labels[node] = translate.get(label, label.strip("'"))
            cursor += 1

        attrs = []
        while tokens[cursor] not in (",", ")", ";"):
            attrs.append(tokens[cursor])
            cursor += 1
        return node, tuple(attrs)

    node, _ = parse()
    assert tokens[cursor:] == [";"]
    return neighbors, node_labels

def root_tree(text, outgroups, anchor, expected):
    graph, labels = load_graph(text)
    assert len(labels) == len(expected) and set(labels.values()) == set(expected)
    group = set(outgroups)
    assert anchor in group < set(expected)

    def descendants(node, prev):
        if node in labels:
            return {labels[node]}
        members = set()
        for child in graph[node]:
            if child != prev:
                members.update(descendants(child, node))
        return members

    edge = next(((u, v) for u in graph for v in graph[u]
                 if descendants(v, u) == group), None)
    full_split = edge is not None
    if edge is None:
        tip = next(node for node, label in labels.items() if label == anchor)
        edge = next(iter(graph[tip])), tip
    inside, outside = edge
    attrs = list(graph[inside][outside])
    if ":" in attrs:
        index = attrs.index(":") + 1
        assert NUM.fullmatch(attrs[index]), attrs
        half = format(float(attrs[index]) / 2, ".15g")
        attrs[index] = half
        inner_attrs = [":", half]
    else:
        inner_attrs = []

    def render(node, prev, incoming):
        if node in labels:
            label = labels[node]
            result = label if re.fullmatch(r"[\w.\-]+", label) else "'" + label.replace("'", "''") + "'"
        else:
            children = [render(child, node, payload) for child, payload in graph[node].items() if child != prev]
            result = "(" + ",".join(children) + ")"
        return result + "".join(incoming)

    result = "[&R] (" + render(outside, inside, attrs) + "," + render(inside, outside, inner_attrs) + ");\n"
    reread, tips = load_graph(result)
    assert set(tips.values()) == set(expected)
    return result, "whole_outgroup_split" if full_split else "single_outgroup_anchor"

def publish(source, dest, config):
    tree, mode = root_tree(source.read_text(), config["outgroups"], config["anchor"], config["expected_tips"])
    assert dest != source
    temp = dest.with_suffix(dest.suffix + ".tmp")
    temp.write_text(tree)
    temp.replace(dest)
    return mode
