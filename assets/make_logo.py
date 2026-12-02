"""Generate the GoNebula logo (SVG). Render to PNG with: rsvg-convert -w 512 logo.svg > logo.png"""
import random

random.seed(7)
S = 512

def nebula_defs():
    return """
  <defs>
    <radialGradient id="bg" cx="50%" cy="45%" r="65%">
      <stop offset="0%" stop-color="#1b1748"/><stop offset="60%" stop-color="#0d0f2b"/><stop offset="100%" stop-color="#05060f"/>
    </radialGradient>
    <filter id="blur40" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="38"/></filter>
    <filter id="blur18" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="18"/></filter>
    <filter id="glow" x="-200%" y="-200%" width="500%" height="500%">
      <feGaussianBlur stdDeviation="4" result="b"/><feMerge><feMergeNode in="b"/><feMergeNode in="SourceGraphic"/></feMerge>
    </filter>
    <clipPath id="disc"><circle cx="256" cy="256" r="248"/></clipPath>
  </defs>"""

def nebula_clouds():
    clouds = [  # cx, cy, rx, ry, colour, opacity, rotation, filter
        (210, 230, 170, 95, "#7b2ff7", .55, -25, "blur40"),
        (310, 300, 150, 80, "#f107a3", .45, -30, "blur40"),
        (260, 200, 120, 60, "#00c2ff", .40, -15, "blur40"),
        (180, 330, 110, 55, "#3a86ff", .35, 20, "blur40"),
        (300, 230, 70, 35, "#ff8fd8", .35, -35, "blur18"),
        (230, 280, 60, 30, "#9b5de5", .45, -20, "blur18"),
    ]
    return "\n".join(
        f'    <ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" fill="{c}" opacity="{o}" '
        f'transform="rotate({r} {x} {y})" filter="url(#{f})"/>'
        for x, y, rx, ry, c, o, r, f in clouds)

def background_stars(n=90):
    out = []
    for _ in range(n):
        x, y = random.uniform(20, S - 20), random.uniform(20, S - 20)
        if (x - 256) ** 2 + (y - 256) ** 2 > 240 ** 2:
            continue
        r = random.choice([0.6, 0.8, 1.0, 1.2, 1.6])
        out.append(f'    <circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="#ffffff" opacity="{random.uniform(.35, .9):.2f}"/>')
    return "\n".join(out)

# GO-like DAG: root at the top, children below, a few nodes with two parents.
NODES = {  # id: (x, y, radius, colour)  colour = redundancy cluster
    "root": (256, 92, 9, "#ffffff"),
    "a": (176, 168, 6, "#ffffff"), "b": (336, 160, 6, "#ffffff"),
    "c": (120, 250, 7, "#7ee8fa"), "d": (226, 238, 11, "#ffd166"), "e": (318, 250, 7, "#ffffff"),
    "f": (402, 236, 8, "#ff70c8"),
    "g": (164, 330, 9, "#7ee8fa"), "h": (262, 332, 6, "#ffd166"), "i": (356, 326, 12, "#ff70c8"),
    "j": (214, 408, 6, "#7ee8fa"), "k": (306, 410, 8, "#ffd166"), "l": (404, 384, 5, "#ff70c8"),
}
EDGES = [("root", "a"), ("root", "b"), ("a", "c"), ("a", "d"), ("b", "d"), ("b", "e"), ("b", "f"),
         ("c", "g"), ("d", "g"), ("d", "h"), ("e", "h"), ("e", "i"), ("f", "i"),
         ("g", "j"), ("h", "j"), ("h", "k"), ("i", "k"), ("i", "l")]

def constellation():
    lines = "\n".join(
        f'    <line x1="{NODES[a][0]}" y1="{NODES[a][1]}" x2="{NODES[b][0]}" y2="{NODES[b][1]}" '
        f'stroke="#cfd8ff" stroke-width="2" stroke-linecap="round" opacity=".55"/>' for a, b in EDGES)
    stars = "\n".join(
        f'    <circle cx="{x}" cy="{y}" r="{r}" fill="{c}" filter="url(#glow)"/>' for x, y, r, c in NODES.values())
    return lines + "\n" + stars

def emblem(group_attrs=""):
    return f"""  <g {group_attrs}>
    <circle cx="256" cy="256" r="248" fill="url(#bg)"/>
    <g clip-path="url(#disc)">
{nebula_clouds()}
{background_stars()}
{constellation()}
    </g>
    <circle cx="256" cy="256" r="248" fill="none" stroke="#8ea2ff" stroke-opacity=".35" stroke-width="4"/>
  </g>"""

def logo():
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {S} {S}" width="{S}" height="{S}">{nebula_defs()}\n{emblem()}\n</svg>\n'

def banner():
    w, h = 1280, 400
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">{nebula_defs()}
{emblem('transform="translate(40 40) scale(0.625)"')}
  <text x="400" y="215" font-family="DejaVu Sans, Helvetica, Arial, sans-serif" font-size="120" font-weight="bold" fill="#5b6cff">Go<tspan fill="#b06cf0">Nebula</tspan></text>
  <text x="404" y="285" font-family="DejaVu Sans, Helvetica, Arial, sans-serif" font-size="34" fill="#8a8fb5">GO enrichment for any species, any design</text>
</svg>
"""

if __name__ == "__main__":
    import pathlib
    here = pathlib.Path(__file__).parent
    (here / "logo.svg").write_text(logo())
    random.seed(7)
    (here / "banner.svg").write_text(banner())
