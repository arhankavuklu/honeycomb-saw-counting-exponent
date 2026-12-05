"""Render the three geometric plates. Requires Python 3 and pdflatex with TikZ.

Run from any directory. Coordinates specify the walks exactly; each
construction checks edge adjacency, self-avoidance and its cut conditions.
PDFs are written next to this file. The portrait reads the archived pivot sample.
Reference renderer: pdfTeX 1.40.26 and PGF/TikZ 3.1.10 (TeX Live 2025).
"""
from collections import Counter
from math import cos, exp, hypot, pi, sin, sqrt
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SQRT3 = sqrt(3)
PREAMBLE = r"""\documentclass[tikz,border=0pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usetikzlibrary{arrows.meta}
\definecolor{ink}{HTML}{203B46}
\definecolor{slate}{HTML}{506873}
\definecolor{petrol}{HTML}{007C80}
\definecolor{copper}{HTML}{AF5035}
\definecolor{gold}{HTML}{C28632}
\definecolor{graph}{HTML}{90AFAC}
\definecolor{pale}{HTML}{F3F7F6}
\begin{document}
\begin{tikzpicture}[x=1cm,y=1cm,inner sep=0pt,outer sep=0pt,
 line join=round,line cap=round,font=\sffamily\fontsize{8}{10}\selectfont]
"""
END = "\\end{tikzpicture}\n\\end{document}\n"


def neighbors(v):
    i, j, kind = v
    if kind == 0:
        return (i, j, 1), (i-1, j, 1), (i, j-1, 1)
    return (i, j, 0), (i+1, j, 0), (i, j+1, 0)


def plane(v):
    i, j, k = v
    return SQRT3 * (i+j/2+k/2), 1.5*j+k/2


def decode(moves):
    path = [(0, 0, 0)]
    for step in moves:
        path.append(neighbors(path[-1])[int(step)])
    return path


def crosses(path):
    return Counter(max(a[1], b[1]) for a, b in zip(path, path[1:])
                   if a[1] != b[1])


def verify_walk(path):
    assert len(path) == len(set(path)), "Repeated vertex"
    assert all(b in neighbors(a) for a, b in zip(path, path[1:])), "Broken edge"


def pt(p):
    return "(" + ",".join(f"{v:.4f}" for v in p) + ")"


def stroke(style, points):
    return "\\draw[" + style + "] " + "--".join(map(pt, points)) + ";"


def circle(style, pos, radius):
    return f"\\draw[{style}] {pt(pos)} circle[radius={radius:.4f}cm];"


def label(pos, content, opts=""):
    return f"\\node[text=ink,{opts}] at {pt(pos)} {{{content}}};"


def box(width, height):
    return f"\\path[use as bounding box] (0,0) rectangle ({width},{height});"


def reflect_below(v):
    # Reflect at the cut halfway between rows -1 and 0.
    i, j, k = v
    return i+j+k, -j-1, 1-k


def midpoint(a, b):
    return tuple((x+y)/2 for x, y in zip(a, b))


# At each vertex the digit indexes neighbors(v), in its stated order.
LOWER = "12101201010201212010210102021202101210202010120210202120212101"
MIDDLE = "010102021012121201212102121202021020201202021020102121202120102101201010120202120212120102010"
UPPER = "021210212012101201021012010210120101212021020212010101201021012020121021210120"


def cover_walk():
    lower = list(reversed([reflect_below(v) for v in decode(LOWER)]))
    bridge = decode(MIDDLE)
    i, last_row, k = bridge[-1]
    assert k == 1
    top = last_row+1
    upper = [(a+i, b+top, c) for a, b, c in decode(UPPER)]
    walk = lower+bridge+upper
    verify_walk(walk)
    assert all(v[1] < 0 for v in lower)
    assert all(0 <= v[1] < top for v in bridge)
    assert all(v[1] >= top for v in upper)
    assert 1 not in crosses(lower).values() and 1 not in crosses(upper).values()
    singletons = sorted(h for h, count in crosses(walk).items() if count == 1)
    assert (singletons[0], singletons[-1]) == (0, top)
    return lower, bridge, upper


def split_at_extreme_cuts(walk):
    singleton_rows = sorted(row for row, count in crosses(walk).items() if count == 1)
    assert len(singleton_rows) >= 2
    low, high = singleton_rows[0], singleton_rows[-1]
    offsets = {max(a[1], b[1]): i
               for i, (a, b) in enumerate(zip(walk, walk[1:]), 1)
               if a[1] != b[1] and max(a[1], b[1]) in (low, high)}
    left, right = offsets[low], offsets[high]
    assert left < right and walk[0][1] < low <= high <= walk[-1][1]
    return walk[:left], walk[left:right], walk[right:]


def cover_panel(parts, left, right, panel, short_extent):
    """Draw one panel with a uniform quarter-turn and one physical edge scale."""
    lower, bridge, upper = parts
    vertices = lower + bridge + upper
    physical = list(map(plane, vertices))
    xs, ys = zip(*physical)
    # Rotation sends height y to the right and the transverse coordinate x down.
    width, height = max(ys) - min(ys), max(xs) - min(xs)
    floor, ceiling = .70, 5.33
    side_padding = .16 if panel == "b" else .29
    scale = min((right - left - 2 * side_padding) / width,
                (ceiling - floor - .08) / height)
    center_x, center_y = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2

    def position(point):
        x, y = point
        return ((left + right) / 2 + (y - center_y) * scale,
                (floor + ceiling) / 2 - (x - center_x) * scale)

    projected = list(map(position, physical))
    top = len(lower) + len(bridge)
    lo = midpoint(projected[len(lower)-1], projected[len(lower)])
    hi = midpoint(projected[top-1], projected[top])
    lines = [r"\begin{scope}",
             f"\\clip {pt((left, floor - .13))} rectangle {pt((right, ceiling + .13))};"]
    if panel == "a":
        # Fade whole lattice bonds before the frame. Clipping a row of bonds
        # at the same x-coordinate makes their ends look like another cut.
        for j in range(-14, 27):
            for i in range(-19, 13):
                source = i, j, 0
                for target in neighbors(source):
                    a, b = plane(source), plane(target)
                    pa, pb = position(a), position(b)
                    margin = min(pa[0] - left, pb[0] - left, right - pa[0], right - pb[0])
                    if margin <= .12:
                        continue
                    x, y = midpoint(a, b)
                    distance = min(hypot(x-u, y-v) for u, v in physical)
                    if distance < 4.1:
                        opacity = .83 * exp(-.22 * distance**2) * min(1., (margin - .12) / .48)
                        lines.append(stroke(f"black!36,opacity={opacity:.3f},line width=.23pt",
                                            [pa, pb]))
    for cut_x, _ in (lo, hi):
        lines.append(stroke("slate!73,line width=.48pt,dash pattern=on 1.6pt off 1.6pt",
                            [(cut_x, floor - .10), (cut_x, ceiling + .08)]))
    if panel == "b":
        # The short walk's footprint is measured in this panel's edge units.
        # Anchor its upper-right corner at the true start and draw the dot last.
        sw, sh = (extent * scale for extent in short_extent)
        sx, sy = projected[0]
        lines.append(f"\\filldraw[fill=black!15,draw=black!50,line width=.4pt] "
                     f"{pt((sx-sw, sy-sh))} rectangle {pt((sx, sy))};")
        lines.append(label((sx-sw-.10, sy-sh/2), "235 edges",
                           r"anchor=east,text=black!68,font=\sffamily\fontsize{7}{8}\selectfont"))
    strokes = [(projected[:len(lower)] + [lo], "copper"),
               ([lo] + projected[len(lower):top] + [hi], "petrol"),
               ([hi] + projected[top:], "copper")]
    if panel == "a":
        lines.append(stroke("white,line width=2.5pt", projected))
    weight = "1.40pt" if panel == "a" else ".90pt"
    for points, color in strokes:
        # Keep each PDF path small enough for pdfTeX. Consecutive paths share
        # their endpoint and round caps; every one of the 6,000 edges is drawn.
        for start in range(0, len(points) - 1, 160):
            lines.append(stroke(f"{color},line width={weight}", points[start:start+161]))
    lines.append(circle("ink,fill=ink,line width=.65pt", projected[0], .060))
    # A white surround keeps the finish ring distinct from the last turn
    # and from the nearby cut at the printed size of the figure.
    lines.append(f"\\fill[white] {pt(projected[-1])} circle[radius=.126cm];")
    lines.append(circle("ink,fill=white,line width=.70pt", projected[-1], .078))
    lines.append(r"\end{scope}")

    title = r"(a)\enspace 235 edges" if panel == "a" else r"(b)\enspace 6,000 edges"
    lines.append(label((left + .08, 5.60), title, r"anchor=west,font=\sffamily\bfseries\small"))

    x_min, x_max = min(x for x, y in projected), max(x for x, y in projected)
    for a, b, title, color in [(x_min, lo[0], "Lower end", "copper"),
                               (lo[0], hi[0], "Strict bridge", "petrol"),
                               (hi[0], x_max, "Upper end", "copper")]:
        lines.append(stroke(f"{color}!72,line width=.44pt", [(a+.05,.49),(b-.05,.49)]))
        lines.append(label(((a+b)/2,.24), title,
                           rf"text={color},font=\sffamily\fontsize{{7.6}}{{8}}\selectfont"))
    return lines


def cover():
    example = cover_walk()
    vertices = example[0] + example[1] + example[2]
    assert split_at_extreme_cuts(vertices) == example
    xs, ys = zip(*(plane(v) for v in vertices))
    short_extent = max(ys) - min(ys), max(xs) - min(xs)
    archive = HERE.parents[1] / "checks" / "data" / "pivot-6000.txt"
    long_walk = decode("".join(archive.read_text().split()))
    assert len(long_walk) == 6001
    verify_walk(long_walk)
    sample = split_at_extreme_cuts(long_walk)
    lines = [box(16.16, 5.81)]
    lines.extend(cover_panel(example, 0., 6.95, "a", short_extent))
    lines.extend(cover_panel(sample, 7.27, 16.16, "b", short_extent))
    print(f"walk-portrait: 235 and 6000 edges; "
          f"piece sizes {tuple(map(len, example))} and {tuple(map(len, sample))}")
    return lines


def lift_walk(width=6):
    # One monotone-height bridge in six layers; it winds across one seam.
    path = [(1, 0, 0)]
    for row, horizontal_steps in enumerate([0, 2, 0, 0, 1, 1]):
        for _ in range(horizontal_steps):
            i, j, k = path[-1]
            assert j == row and k == 0
            path.extend([(i, j, 1), (i+1, j, 0)])
        i, j, _ = path[-1]
        path.append((i, j, 1))
        if j < 5:
            path.append((i, j+1, 0))
    verify_walk(path)
    projected = [(i % width,j,k) for i,j,k in path]
    assert len(projected)==len(set(projected))
    xy = [plane(v) for v in path]
    xy.insert(0,(xy[0][0],-.5))
    xy.append((xy[-1][0],8.5))
    return xy


def cylinder():
    period = 6*SQRT3
    seam = -.25*SQRT3
    floor, ceiling = -.5, 8.5
    path = lift_walk()
    def angle(x):
        return 2*pi*(x-seam)/period + .45
    def cyl(x,y):
        return 2.38+1.68*sin(angle(x)),1.02+3.30*(y-floor)/(ceiling-floor)-.34*cos(angle(x))
    def flat(x,y):
        return 5.55+.728*x,1.02+3.30*(y-floor)/(ceiling-floor)
    def split_at_seam(polyline):
        cut=seam+period
        for i,(a,b) in enumerate(zip(polyline,polyline[1:])):
            if a[0]<cut <= b[0]:
                t=(cut-a[0])/(b[0]-a[0])
                middle = (cut,a[1]+t*(b[1]-a[1]))
                return [*polyline[:i+1],middle], [middle,*polyline[i+1:]],middle
        raise AssertionError("Missing seam crossing")
    pre,post,cross = split_at_seam(path)
    assert sum(a[0] < seam+period <= b[0] for a,b in zip(path,path[1:]))==1
    # A second translated seam is beyond the final port.
    assert path[0][0]>seam and path[-1][0]<seam+2*period
    lines = [box(16.16,4.98)]
    # Cylinder silhouette and three latitude guides.
    lines.append(r"\path[fill=pale] (.70,1.02) --(.70,4.32) arc[start angle=180,end angle=0,x radius=1.68,y radius=.34] --(4.06,1.02) arc[start angle=0,end angle=-180,x radius=1.68,y radius=.34] --cycle;")
    for j in (0,2,4,6):
        y=floor+j*1.5
        ring=[cyl(seam+period*k/120,y) for k in range(121)]
        style="graph!75,line width=.45pt" if j in (0,6) else "graph!33,line width=.35pt"
        lines.append(stroke(style,ring))
    for x in (2.38-1.68,2.38+1.68):
        lines.append(stroke("graph!75,line width=.5pt",[(x,1.02),(x,4.32)]))
    lines.append(stroke("slate!80,dash pattern=on 2pt off 1.7pt,line width=.6pt",
                        [cyl(seam,floor),cyl(seam,ceiling)]))
    for vertices,color in ((pre,"petrol"),(post,"copper")):
        # Keep dash phase continuous across a run on the far face.
        back = None
        run = []
        for a,b in zip(vertices,vertices[1:]):
            for k in range(18):
                p0=(a[0]+(b[0]-a[0])*k/18,a[1]+(b[1]-a[1])*k/18)
                p1=(a[0]+(b[0]-a[0])*(k+1)/18,a[1]+(b[1]-a[1])*(k+1)/18)
                is_back=cos(angle((p0[0]+p1[0])/2))<0
                if is_back != back:
                    if run:
                        lines.append(stroke(style, run))
                    run=[cyl(*p0)]
                    back=is_back
                    style=(f"{color}!65,dash pattern=on 2pt off 1.8pt,line width=1.15pt"
                           if back else f"{color},line width=1.75pt")
                run.append(cyl(*p1))
        if run:
            lines.append(stroke(style, run))
    for p,style in ((path[0],"ink,fill=ink"),(path[-1],"ink,fill=white")):
        lines.append(circle(style+",line width=.7pt",cyl(*p),.06))
    lines.append(circle("copper,fill=white,line width=.7pt",cyl(*cross),.055))
    # Flat representation. The two seam copies are exactly one period apart.
    rect=(5.03,.98,16.03,4.36)
    assert rect[0] < flat(*path[0])[0] < flat(*path[-1])[0] < rect[2]
    lines.append(r"\begin{scope}")
    lines.append(f"\\clip {pt(rect[:2])} rectangle {pt(rect[2:])};")
    for j in range(6):
        for i in range(-5,11):
            v=(i,j,0)
            for w in neighbors(v):
                xy=[plane(v),plane(w)]
                lines.append(stroke("graph!52,line width=.37pt",[flat(*p) for p in xy]))
    lines.append(r"\end{scope}")
    for y in (floor,ceiling):
        lines.append(stroke("slate!50,line width=.48pt",[(rect[0],flat(0,y)[1]),(rect[2],flat(0,y)[1])]))
    for x in (seam,seam+period):
        lines.append(stroke("slate!86,dash pattern=on 2pt off 1.7pt,line width=.65pt",
                            [flat(x,floor-.4),flat(x,ceiling+.28)]))
    for vertices,col in ((pre,"petrol"),(post,"copper")):
        lines.append(stroke("white,line width=3.6pt",[flat(*p) for p in vertices]))
        lines.append(stroke(f"{col},line width=1.75pt",[flat(*p) for p in vertices]))
    for p,style in ((path[0],"ink,fill=ink"),(path[-1],"ink,fill=white"),
                    (cross,"copper,fill=white")):
        lines.append(circle(style+",line width=.7pt",flat(*p),.06))
    x0,x1=flat(seam,0)[0],flat(seam+period,0)[0]
    dash=.67
    lines.append(stroke("slate!90,line width=.49pt,{Stealth[length=2pt]}-{Stealth[length=2pt]}",
                        [(x0,dash),(x1,dash)]))
    lines.append(label(((x0+x1)/2,.38),"one circumference","text=slate"))
    lines.append(label((2.38,4.80),"Cylinder","text=slate"))
    lines.append(label((10.55,4.80),"Planar lift","text=slate"))
    print("cylinder-lift: 20 vertices, 6 layers, 6 ports per circumference, 1 seam crossing")
    assert len(path)-2==20
    return lines


def four_bridges():
    # Schematic profile against traversal order. Heights are illustrative.
    lines=[box(16.16,4.33)]
    profiles=[
      ([2.45,2.12,2.35,1.84,1.96,1.66,1.98,1.90,2.46,2.68],.55,2.28,"slate!80"),
      ([2.68,2.83,2.75,3.12,3.02,3.31,3.26,3.57],2.28,4.64,"copper"),
      ([3.57,3.31,3.43,3.06,2.75,2.92,2.53,2.45,1.98,2.10,1.60,1.74,1.30,1.06,.72],4.64,7.34,"petrol"),
      ([.72,1.05,1.18,1.12,1.48,1.52,1.72,1.98,1.83,2.17,2.47,2.36,2.76,3.01,2.91,3.24,3.19,3.56,3.44,3.78],7.34,11.38,"petrol"),
      ([3.78,3.63,3.68,3.46,3.19,3.32,3.02,3.12,2.77,2.62],11.38,13.70,"copper"),
      ([2.62,2.34,2.11,1.92,2.12,1.94,2.14,2.09,2.38],13.70,15.70,"slate!80"),
    ]
    def xy(node):
        heights,x0,x1,col=node
        return [(x0+k*(x1-x0)/(len(heights)-1),y) for k,y in enumerate(heights)]
    for x,y in ((2.28,2.68),(4.64,3.57),(7.34,.72),(11.38,3.78),(13.70,2.62)):
        lines.append(stroke("graph!75,dash pattern=on 1.6pt off 1.6pt,line width=.43pt",
                            [(x,.56),(x,y-.02)]))
    for node in profiles:
        lines.append(stroke(node[-1]+",line width=1.55pt",xy(node)))
    for x,y in [(4.64,3.57),(7.34,.72),(11.38,3.78)]:
        lines.append(circle("ink,fill=white,line width=.85pt",(x,y),.068))
    lines.append(circle("ink,fill=ink,line width=.8pt",xy(profiles[0])[0],.061))
    lines.append(circle("ink,fill=white,line width=.8pt",xy(profiles[-1])[-1],.065))
    for tag, node in zip(["end",r"$B_1$",r"$A_1$",r"$A_2$",r"$B_2$","end"],profiles):
        _,x0,x1,col=node
        lines.append(stroke(col+",line width=.4pt",[(x0+.06,.50),(x1-.06,.50)]))
        lines.append(label(((x0+x1)/2,.23),tag,"text="+col))
    for x,y,t in [(4.64,3.90,"first maximum"),(7.34,1.63,"minimum"),(11.38,4.09,"second maximum")]:
        lines.append(label((x,y),t,"text=slate,font=\\sffamily\\fontsize{7.2}{8}\\selectfont"))
    lines.append(stroke("slate!80,-{Stealth[length=2.5pt]},line width=.6pt",[(.28,.71),(.28,3.50)]))
    lines.append(label((.32,3.69),"height","anchor=west,text=slate"))
    return lines


def render(name, make_lines):
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        tex=work/f"{name}.tex"
        tex.write_text(PREAMBLE+"\n".join(make_lines())+"\n"+END,encoding="utf-8")
        env={**os.environ,"TZ":"UTC","SOURCE_DATE_EPOCH":"946684800",
             "FORCE_SOURCE_DATE":"1"}
        proc=subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error",tex.name],
                            cwd=work,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout[-4000:])
        shutil.copyfile(tex.with_suffix(".pdf"),HERE/f"{name}.pdf")


if __name__=="__main__":
    for identifier, build in [("walk-portrait",cover),("cylinder-lift",cylinder),
                             ("four-bridges",four_bridges)]:
        render(identifier, build)
