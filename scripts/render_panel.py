"""Render the manuscript layout from the original workflow's tree and scores.

The archived SVG is a regression fixture and is never read by this renderer.
"""
from xml.sax.saxutils import escape

FEATURES = ("Fd", "PFOR", "PFL", "PDH", "Oxe", "H2ase", "CarB_C180")
PALETTE = {"High": "#D33324", "Intermediate": "#F9AD2E",
           "Low": "#3A85B9", "Unavailable": "#D8DBDD"}


# SVG dimensions and styling follow the archived artwork. The number format
# preserves its original SVG coordinates, including fractional bar lengths.
def num(value):
    return str(int(value)) if value == int(value) else str(value)


def text(x, y, content, size, anchor="middle", bold=False,
         italic=False, color="#132733"):
    weight = "bold" if bold else "normal"
    style = "italic" if italic else "normal"
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial" '
            f'font-size="{size}" font-weight="{weight}" font-style="{style}" '
            f'fill="{color}">{content}</text>')


def rect(x, y, width, height, color):
    return (f'<rect x="{x}" y="{y}" width="{num(width)}" '
            f'height="{height}" fill="{color}"/>')


def line(x1, y1, x2, y2, stroke, width, options=""):
    return (f'<path d="M{num(x1)} {num(y1)} L{num(x2)} {num(y2)}" '
            f'stroke="{stroke}" stroke-width="{width}" fill="none" {options}/>')


def header():
    sub = '<tspan dy="5" font-size="17">2</tspan>'
    yield '<g id="column-headings">'
    yield text(171, 71, "Species", 26, "start", True)
    yield text(681.5, 24, "Predicted metabolic vulnerability", 26, bold=True)
    yield line(408, 36, 955, 36, "#8AA0AA", 1.5)
    for j, col in enumerate(FEATURES[:-1]):
        if col == "H2ase":
            col = 'H<tspan dy="5" font-size="16">2</tspan><tspan dy="-5">ase</tspan>'
        yield text(444.5 + 79*j, 72, col, 23, bold=True)
    yield text(918.5, 58, "CarB", 21, bold=True)
    yield text(918.5, 81, "C180", 21, bold=True)
    yield text(1064, 42, f'Reported O{sub}<tspan dy="-5"></tspan>', 24.5, bold=True)
    yield text(1064, 71, "for growth", 24.5, bold=True)
    yield text(1301, 42, f'O{sub}<tspan dy="-5"> sensitivity</tspan>', 24.5, bold=True)
    yield text(1301, 71, "score", 24.5, bold=True)
    yield '</g>'


def tree_graphics(y, tree):
    """Place internal nodes at the midpoint of their outer children."""
    color = "#344B55"
    nodes, leaders, branches = [], [], []

    def visit(node, depth=0):
        x = 11 + 24*depth
        if isinstance(node, str):
            yy = y[node]
            if x < 155:
                leaders.append(line(x+4, yy, 155, yy, "#a2b4bc", 1.25,
                                    'stroke-dasharray="3 5"'))
            return yy
        levels = [visit(child, depth+1) for child in node]
        yy = (levels[0] + levels[-1]) / 2
        if depth:
            nodes.append((depth, yy, f'<circle cx="{x}" cy="{num(yy)}" r="3.6" fill="{color}"/>'))
        segments = [(x, levels[0], x, levels[-1])] + [(x, h, x+24, h) for h in levels]
        for seg in segments:
            branches.append((depth, yy, line(*seg, color, 2.4, 'stroke-linecap="round"')))
        return yy

    visit(tree)
    yield '<g id="phylogeny">'
    for group in (branches, nodes):
        for _, _, element in sorted(group, key=lambda e: (e[0], e[1])):
            yield element
    yield from leaders
    yield '</g>'


def footer(stats):
    yield '<g id="key-and-correlation">'
    yield line(9, 491, 1430, 491, "#a2b4bc", 1.6)
    for x, (name, color) in zip([11, 125, 319, 421], PALETTE.items()):
        yield rect(x, 511, 25, 25, color)
        yield text(x+35, 532, name, 23, "start")
    rho = f"{stats['rho']:.2f}".replace("-", "−")
    p = stats["two_sided_p"]
    n = stats["n"]
    annotation = (
        '<tspan font-weight="bold">Score vs. reported O<tspan dy="5" font-size="16">2</tspan></tspan>'
        f'<tspan dy="-5">    Spearman’s ρ = {rho},  </tspan>'
        f'<tspan font-style="italic">P</tspan> = {p:.3f}  (<tspan font-style="italic">n</tspan> = {n})')
    yield text(1425, 532, annotation, 22, "end")
    yield '</g>'


def render(rows, stats, tree):
    ys = {key: 112 + 43*i for i, key in enumerate(rows)}
    count = "Seven" if stats["n"] == 7 else str(stats["n"])
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="69.5mm" '
        'viewBox="0 0 1440 556" xml:space="preserve">',
        '<title>Predicted metabolic vulnerability and reported oxygen concentrations supporting growth</title>',
        f'<desc>Comparative matrix of nine bacterial species. {count} have reported oxygen growth values. '
        'Branch topology and values follow the supplied panel.</desc>',
        rect(0, 0, 1440, 556, "#FFF"), *header(), *tree_graphics(ys, tree)]
    for i, (name, (calls, oxygen, score)) in enumerate(rows.items(), 1):
        y = ys[name]
        parts.append(f'<g id="species-{i}">')
        parts.append(text(171, y+8.5, escape(name), 25, "start", italic=True, color="#0f2029"))
        for j, category in enumerate(calls):
            parts.append(rect(407.5+79*j, y-19, 74, 38, PALETTE[category]))
        if oxygen is None:
            parts.append(text(1064, y+8.5, "Not reported", 21, color="#5D7079"))
        else:
            parts.append(text(1064, y+8.5, f"{num(oxygen)}%", 25, color="#0f2029"))
        parts.append(rect(1186, y-10, score*26.5, 20, "#2F5969"))
        parts.append(text(1424, y+8.5, f"{score:.1f}", 25, "end", True, color="#0f2029"))
        parts.append('</g>')
    return "\n".join([*parts, *footer(stats), '</svg>'])
