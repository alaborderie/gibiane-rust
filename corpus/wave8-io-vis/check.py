#!/usr/bin/env python3
"""Independent readers for what the engine writes, and the checks on them.

Nothing here shares code with the engine. The legacy VTK, AVS UCD, GIBI
listing, CSV, SVG, PostScript and PNG readers below are written from the format
definitions. VTK, meshio, Pillow and Ghostscript cross-check them when present.
"""
import csv
import math
import re
import shutil
import struct
import subprocess
import xml.etree.ElementTree as ET
import zlib

try:
    import vtk
except ImportError:
    vtk = None
try:
    import meshio
except ImportError:
    meshio = None
try:
    from PIL import Image
except ImportError:
    Image = None
GS = shutil.which("gs")

SVG = "{http://www.w3.org/2000/svg}"
WIDTH, HEIGHT, MARGIN = 800, 600, 60


def tools():
    return {"vtk": vtk.vtkVersion.GetVTKVersion() if vtk else None,
            "meshio": meshio.__version__ if meshio else None,
            "pillow": Image.__version__ if Image else None,
            "ghostscript": subprocess.run([GS, "--version"], capture_output=True, text=True)
            .stdout.strip() if GS else None}


def need(condition, what):
    if not condition:
        raise ValueError(what)


def real(token):
    value = float(token)
    need(math.isfinite(value), f"non-finite number {token}")
    return value


def near(got, wanted, atol, what):
    need(len(got) == len(wanted), f"{what}: {len(got)} values, wanted {len(wanted)}")
    need(all(abs(g - w) <= atol for g, w in zip(got, wanted)), f"{what}: got {got}, wanted {wanted}")


def add_unique(table, name, value):
    need(name not in table, f"two data sets named {name}")
    table[name] = value


# Legacy VTK ----------------------------------------------------------------

def read_vtk(path):
    lines = path.read_text().split("\n")
    need(lines[0] == "# vtk DataFile Version 3.0" and lines[2] == "ASCII"
         and lines[3] == "DATASET UNSTRUCTURED_GRID", "VTK header")
    words = " ".join(lines[4:]).split()
    at = 0

    def take(n=1):
        nonlocal at
        need(at + n <= len(words), "VTK file ends early")
        out = words[at:at + n]
        at += n
        return out

    need(take()[0] == "POINTS", "POINTS")
    count = int(take()[0])
    need(take()[0] == "double", "POINTS type")
    points = [[real(t) for t in take(3)] for _ in range(count)]
    need(take()[0] == "CELLS", "CELLS")
    cells_n, size = int(take()[0]), int(take()[0])
    cells = []
    for _ in range(cells_n):
        cells.append([int(t) for t in take(int(take()[0]))])
    need(size == sum(len(c) + 1 for c in cells), "CELLS size")
    need(take(2) == ["CELL_TYPES", str(cells_n)], "CELL_TYPES")
    types = [int(t) for t in take(cells_n)]
    data = {"POINT_DATA": {}, "CELL_DATA": {}}
    block, length = None, 0
    while at < len(words):
        word = take()[0]
        if word in data:
            block, length = word, int(take()[0])
            need(length == (count if word == "POINT_DATA" else cells_n), f"{word} length")
        elif word == "SCALARS":
            name, kind, ncomp = take(3)
            need(kind == "double" and ncomp == "1" and take(2) == ["LOOKUP_TABLE", "default"], name)
            add_unique(data[block], name, [real(t) for t in take(length)])
        elif word == "VECTORS":
            name, kind = take(2)
            need(kind == "double", f"VECTORS {name}: type {kind}")
            add_unique(data[block], name, [[real(t) for t in take(3)] for _ in range(length)])
        else:
            raise ValueError(f"unexpected {word}")
    need(all(0 <= n < count for c in cells for n in c), "cell node out of range")
    return points, cells, types, data["POINT_DATA"], data["CELL_DATA"]


# AVS UCD -------------------------------------------------------------------

def read_ucd(path):
    lines = [l for l in path.read_text().split("\n") if l and not l.startswith("#")]
    nodes_n, cells_n, node_values, cell_values, model = (int(t) for t in lines[0].split())
    need(model == 0, "model data")
    at = 1
    points, ids = [], {}
    for _ in range(nodes_n):
        fields = lines[at].split()
        need(len(fields) == 4, "node line")
        add_unique(ids, int(fields[0]), len(points))
        points.append([real(t) for t in fields[1:]])
        at += 1
    size = {"pt": 1, "line": 2, "tri": 3, "quad": 4, "tet": 4, "pyr": 5, "prism": 6, "hex": 8}
    cells, types, cell_ids = [], [], {}
    for _ in range(cells_n):
        fields = lines[at].split()
        need(len(fields) == 3 + size[fields[2]], "cell line")
        add_unique(cell_ids, int(fields[0]), len(cells))
        types.append(fields[2])
        cells.append([ids[int(t)] for t in fields[3:]])
        at += 1

    def block(total, entities, index):
        nonlocal at
        if not total:
            return {}
        header = [int(t) for t in lines[at].split()]
        need(header[0] == total and header[1:] == [1] * total, "data header")
        at += 1
        names = []
        for _ in range(total):
            label = lines[at].split(",")
            need(len(label) == 2 and label[0] == label[0].strip() and label[0], f"label {lines[at]!r}")
            names.append(label[0])
            at += 1
        values = [None] * entities
        for _ in range(entities):
            fields = lines[at].split()
            need(len(fields) == 1 + total, "data line")
            values[index[int(fields[0])]] = [real(t) for t in fields[1:]]
            at += 1
        out = {}
        for k, name in enumerate(names):
            add_unique(out, name, [row[k] for row in values])
        return out

    node_data = block(node_values, nodes_n, ids)
    cell_data = block(cell_values, cells_n, cell_ids)
    need(at == len(lines), "trailing lines")
    return points, cells, types, node_data, cell_data


# GIBIANE-RUST SUMMARY 1 -----------------------------------------------------

def read_gibi(path):
    lines = path.read_text().split("\n")
    need(lines[0] == "GIBIANE-RUST SUMMARY 1" and lines[-2:] == ["END", ""], "GIBI frame")
    dim, count = int(lines[1].split()[1]), int(lines[2].split()[1])
    at = 3
    points = []
    for i in range(count):
        fields = lines[at].split()
        need(len(fields) == 1 + dim and int(fields[0]) == i + 1, "GIBI node")
        points.append([real(t) for t in fields[1:]] + [0.0] * (3 - dim))
        at += 1
    elements, nodal, cells = [], {}, {}
    while lines[at] != "END":
        head = lines[at].split()
        at += 1
        if head[0] == "ELEMENTS":
            for _ in range(int(head[3])):
                elements.append((head[1], head[2], [int(t) - 1 for t in lines[at].split()]))
                at += 1
        elif head[0] == "CHPOINT":
            values = {}
            for _ in range(int(head[4])):
                node, value = lines[at].split()
                values[int(node) - 1] = real(value)
                at += 1
            add_unique(nodal, f"{head[1]} {head[2]}", values)
        elif head[0] == "MCHAML":
            need(head[3] == "MEAN", "MCHAML support")
            add_unique(cells, f"{head[1]} {head[2]}", [real(lines[at + i]) for i in range(int(head[4]))])
            at += int(head[4])
        else:
            raise ValueError(f"GIBI section {head[0]}")
    return dim, points, elements, nodal, cells


# Checks on the exports ------------------------------------------------------

def triple(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def signed_volume(kind, p):
    """Volume of a linear solid in VTK order; positive when not inside out."""
    d = lambda i, j: [x - y for x, y in zip(p[i], p[j])]
    tet = lambda a, b, c, e: triple(d(b, a), d(c, a), d(e, a)) / 6
    if kind == "tet":
        return tet(0, 1, 2, 3)
    if kind == "pyr":
        return tet(0, 1, 2, 4) + tet(0, 2, 3, 4)
    if kind == "prism":
        return tet(0, 1, 2, 3) + tet(1, 2, 3, 4) + tet(2, 3, 4, 5)
    return sum(tet(0, a, b, 6) for a, b in ((1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)))


def vtk_volumes(reader, path):
    """VTK's own reading: point and cell counts, and the volume of each cell."""
    source = reader()
    source.SetFileName(str(path))
    source.Update()
    grid = source.GetOutput()
    sizes = vtk.vtkCellSizeFilter()
    sizes.SetInputData(grid)
    sizes.Update()
    volume = sizes.GetOutput().GetCellData().GetArray("Volume")
    return grid, [volume.GetValue(i) for i in range(grid.GetNumberOfCells())]


def check_mesh(spec, work, used):
    atol, dim, stem = spec["atol"], spec["dim"], spec["stem"]
    elements = spec["elements"]
    scalar, vector, mean = spec["scalar"], spec["vector"], [e["mean"] for e in elements]
    solid = {"TET4": "tet", "TE10": "tet", "PYR5": "pyr", "PRI6": "prism", "CUB8": "hex", "CU20": "hex"}

    def same_nodes(points, cell, wanted, what):
        near([x for n in cell for x in points[n]], [x for p in wanted for x in p], atol, what)

    def by_point(points, values, what):
        """Each written node carries the value of the input node at its place."""
        need(len(points) == len(spec["points"]), f"{what}: {len(points)} nodes")
        out = []
        for p in points:
            hits = [i for i, q in enumerate(spec["points"]) if max(abs(a - b) for a, b in zip(p, q)) <= atol]
            need(len(hits) == 1, f"{what}: node {p} matches {len(hits)} input nodes")
            out.append(values[hits[0]])
        return out

    points, cells, types, pdata, cdata = read_vtk(work / f"{stem}.vtk")
    need(types == [e["vtk_type"] for e in elements], f"VTK types {types}")
    for e, cell in zip(elements, cells):
        same_nodes(points, cell, e["vtk"], f"VTK {e['kind']}")
        if e["kind"] in solid:
            need(signed_volume(solid[e["kind"]], [points[n] for n in cell]) > 0, f"VTK {e['kind']} inside out")
    near(pdata["temp_T"], by_point(points, scalar, "VTK"), atol, "VTK scalar")
    if dim == 1:
        near(pdata["depl_UX"], [v[0] for v in by_point(points, vector, "VTK")], atol, "VTK UX")
    else:
        near([x for v in pdata["depl"] for x in v],
             [x for v in by_point(points, vector, "VTK") for x in v], atol, "VTK vector")
    if spec["mchaml"]:
        near(cdata["centre_SCAL"] if "centre_SCAL" in cdata else cdata["centre_T"], mean, 1e-9, "VTK MCHAML")

    points, cells, types, pdata, cdata = read_ucd(work / f"{stem}.avs")
    need(types == [e["ucd_type"] for e in elements], f"UCD types {types}")
    for e, cell in zip(elements, cells):
        same_nodes(points, cell, e["ucd"], f"UCD {e['kind']}")
    near(pdata["temp_T"], by_point(points, scalar, "UCD"), atol, "UCD scalar")
    for k, name in enumerate(["depl_UX", "depl_UY", "depl_UZ"][:dim]):
        near(pdata[name], [v[k] for v in by_point(points, vector, "UCD")], atol, name)
    need(len(pdata) == 1 + dim, f"UCD node data {list(pdata)}")
    if spec["mchaml"]:
        near(next(iter(cdata.values())), mean, 1e-9, "UCD MCHAML")

    got_dim, points, listed, nodal, cell_fields = read_gibi(work / f"{stem}.gibi")
    need(got_dim == dim, "GIBI dimension")
    need([(k, c) for k, c, _ in listed] == [(e["kind"], e["color"]) for e in elements], "GIBI elements")
    for e, (_, _, cell) in zip(elements, listed):
        same_nodes(points, cell, e["gibi"], f"GIBI {e['kind']}")
    ordered = lambda name: [nodal[name][i] for i in range(len(points))]
    near(ordered("temp T"), by_point(points, scalar, "GIBI"), atol, "GIBI scalar")
    for k, name in enumerate(["depl UX", "depl UY", "depl UZ"][:dim]):
        near(ordered(name), [v[k] for v in by_point(points, vector, "GIBI")], atol, name)
    if spec["mchaml"]:
        near(next(iter(cell_fields.values())), mean, 1e-9, "GIBI MCHAML")

    if vtk:
        used.add("vtk")
        for reader, extension in ((vtk.vtkUnstructuredGridReader, "vtk"), (vtk.vtkAVSucdReader, "avs")):
            grid, volumes = vtk_volumes(reader, work / f"{stem}.{extension}")
            need(grid.GetNumberOfPoints() == len(spec["points"]) and grid.GetNumberOfCells() == len(elements),
                 f"vtk library, {extension}: counts")
            for e, volume in zip(elements, volumes):
                older_wedge = e["kind"] == "PRI6" and vtk.vtkVersion.GetVTKMajorVersion() == 9 \
                    and vtk.vtkVersion.GetVTKMinorVersion() < 7
                if e["kind"] in solid and not older_wedge:
                    need(volume > 0.1, f"vtk library, {extension} {e['kind']}: volume {volume}")
    if meshio:
        used.add("meshio")
        read = meshio.read(work / f"{stem}.vtk")
        need(len(read.points) == len(spec["points"]), "meshio points")
        got = [[int(n) for n in row] for block in read.cells for row in block.data]
        _, cells, _, pdata, _ = read_vtk(work / f"{stem}.vtk")
        # meshio 5.3.5 still mirrors wedges, as VTK did up to 9.6.
        types = read_vtk(work / f"{stem}.vtk")[2]
        wanted = [[c[i] for i in (0, 2, 1, 3, 5, 4)] if t == 13 else c for c, t in zip(cells, types)]
        need(got == wanted, "meshio VTK connectivity")
        near(list(read.point_data["temp_T"].ravel()), pdata["temp_T"], atol, "meshio scalar")
    # meshio 5 fails on any UCD cell data, so only files without it. It reads
    # hex and tet mirrored (LaGriT's convention): counts and values only.
    if meshio and not spec["mchaml"]:
        read = meshio.read(work / f"{stem}.avs")
        need(len(read.points) == len(spec["points"]), "meshio UCD points")
        need(sum(len(b.data) for b in read.cells) == len(elements), "meshio UCD cells")
        near(list(read.point_data["temp_T"].ravel()), read_ucd(work / f"{stem}.avs")[3]["temp_T"], atol,
             "meshio UCD scalar")


def check_names(spec, work, used):
    for file, wanted in spec["expect"].items():
        path = work / file
        if file.endswith(".vtk"):
            got = list(read_vtk(path)[3])
        elif file.endswith(".avs"):
            got = list(read_ucd(path)[3])
        else:
            got = list(read_gibi(path)[3])
        need(got == wanted, f"{file}: data sets {got}, wanted {wanted}")
        if vtk and not file.endswith(".gibi"):
            used.add("vtk")
            reader = vtk.vtkUnstructuredGridReader if file.endswith(".vtk") else vtk.vtkAVSucdReader
            source = reader()
            source.SetFileName(str(path))
            if file.endswith(".vtk"):
                source.ReadAllScalarsOn()
                source.ReadAllVectorsOn()
            source.Update()
            data = source.GetOutput().GetPointData()
            arrays = [data.GetArrayName(i) for i in range(data.GetNumberOfArrays())]
            need(set(wanted) <= set(arrays), f"vtk library reads {arrays} from {file}")


def check_vectors(spec, work, used):
    data = read_vtk(work / spec["file"])[3]
    need(list(data) == list(spec["expect"]), f"data sets {list(data)}")
    for name, value in spec["expect"].items():
        for row in data[name]:
            near(row, value, 1e-12, name)


def check_csv(spec, work, used):
    with open(work / spec["file"], newline="") as handle:
        rows = list(csv.reader(handle, delimiter=spec["separator"], strict=True))
    columns = spec["columns"]
    need(rows[0] == [name for name, _ in columns], f"header {rows[0]}")
    need(len(rows) == 1 + max(len(v) for _, v in columns), "row count")
    need(all(len(r) == len(columns) for r in rows), "ragged rows")
    for k, (name, values) in enumerate(columns):
        cells = [r[k] for r in rows[1:]]
        need(all(c == "" for c in cells[len(values):]), f"{name}: values after the end")
        got = cells[:len(values)]
        if isinstance(values[0], float):
            # The shortest digits that give the same double back.
            need([float(c) for c in got] == values, f"{name}: {got}")
        else:
            need(got == [str(v) for v in values], f"{name}: {got}")


def labelled(stdout, label):
    hits = [line.split()[1:] for line in stdout.splitlines()
            if not line.lstrip().startswith("$") and line.split()[:1] == [label]]
    need(len(hits) == 1, f"{label}: {len(hits)} lines")
    return hits[0]


def check_mess(spec, work, used, stdout):
    got = labelled(stdout, spec["label"])
    values, rtol = spec["values"], spec["rtol"]
    for token, wanted in zip(got, values):
        need(abs(float(token) - wanted) <= rtol * abs(wanted), f"{spec['label']}: {got}, wanted {values}")
    rest = " ".join(got[len(values):])
    need(len(got) >= len(values) and rest == spec.get("words", ""), f"{spec['label']}: {got}")


def check_line(spec, work, used, stdout):
    got = " ".join(labelled(stdout, spec["label"]))
    need(got == spec["text"], f"{spec['label']}: {got!r}, wanted {spec['text']!r}")


# Drawings --------------------------------------------------------------------

def colour_hex(rgb):
    return "#" + "".join(f"{round(c):02x}" for c in rgb)


def read_svg(path):
    """Polylines, polygons, circles and texts, in the order of painting."""
    root = ET.parse(path).getroot()
    need(root.tag == SVG + "svg" and root.get("viewBox") == f"0 0 {WIDTH} {HEIGHT}", "SVG root")
    out = {"lines": [], "faces": [], "dots": [], "texts": []}

    def pairs(text):
        points = [[real(v) for v in p.split(",")] for p in text.split()]
        need(points and all(0 <= x <= WIDTH and 0 <= y <= HEIGHT for x, y in points), "point off the page")
        return points

    for node in root:
        kind = node.tag.removeprefix(SVG)
        if kind == "polyline":
            out["lines"].append((node.get("stroke"), pairs(node.get("points"))))
        elif kind == "polygon":
            out["faces"].append((node.get("fill"), pairs(node.get("points"))))
        elif kind == "circle":
            centre = pairs(f"{node.get('cx')},{node.get('cy')}")[0]
            out["dots"].append((node.get("fill"), centre))
        elif kind == "text":
            out["texts"].append(node.text or "")
        else:
            need(kind == "rect", f"element {kind}")
    return out


def read_ps(path):
    """The subset of PostScript written: paths, fills, strokes, dots and texts."""
    text = path.read_text("ascii")
    need(text.startswith("%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 800 600\n"), "PS header")
    need(text.endswith("showpage\n%%EOF\n"), "PS end")
    out = {"lines": [], "faces": [], "dots": [], "texts": []}
    stack, path_points, rgb, saved = [], [], "#000000", None
    for token in re.findall(r"\((?:\\.|[^\\)])*\)|/\S+|[^\s]+", "\n".join(text.split("\n")[2:])):
        if re.fullmatch(r"-?\d+(\.\d+)?", token):
            stack.append(real(token))
        elif token.startswith("("):
            stack.append(re.sub(r"\\(.)", r"\1", token[1:-1]))
        elif token.startswith("/") or token.startswith("%%"):
            stack.append(token)
        elif token == "setrgbcolor":
            rgb = colour_hex([v * 255 for v in stack[-3:]])
            del stack[-3:]
        elif token in ("moveto", "lineto"):
            y, x = stack.pop(), stack.pop()
            need(0 <= x <= WIDTH and 0 <= y <= HEIGHT, "point off the page")
            path_points.append([x, HEIGHT - y])
        elif token == "newpath":
            path_points = []
        elif token == "arc":
            x, y, r, a, b = stack[-5:]
            del stack[-5:]
            need(r == 2 and (a, b) == (0, 360), "dot")
            path_points = [[x, HEIGHT - y]]
            saved = "arc"
        elif token == "fill":
            if saved == "arc":
                out["dots"].append((rgb, path_points[0]))
                saved, path_points = None, []
            else:
                out["faces"].append((rgb, path_points))
        elif token == "stroke":
            if saved != "face":
                out["lines"].append((rgb, path_points))
            saved, path_points = None, []
        elif token == "gsave":
            stack.append(rgb)
        elif token == "grestore":
            rgb = stack.pop()
            saved = "face"
        elif token == "show":
            out["texts"].append(stack.pop())
            path_points = []
        elif token in ("findfont", "scalefont", "setfont", "setlinewidth", "closepath", "showpage"):
            if token in ("setlinewidth", "scalefont"):
                stack.pop()
        else:
            raise ValueError(f"PostScript word {token}")
    return out


def read_png(path):
    """Width 800, height 600, 8-bit RGB rows of pixels."""
    data = path.read_bytes()
    need(data[:8] == b"\x89PNG\r\n\x1a\n", "PNG signature")
    at, chunks = 8, []
    while at < len(data):
        size = struct.unpack(">I", data[at:at + 4])[0]
        name, body = data[at + 4:at + 8], data[at + 8:at + 8 + size]
        need(struct.unpack(">I", data[at + 8 + size:at + 12 + size])[0] == zlib.crc32(name + body), "PNG CRC")
        chunks.append((name, body))
        at += 12 + size
    need([c[0] for c in chunks] == [b"IHDR", b"IDAT", b"IEND"], "PNG chunks")
    need(struct.unpack(">IIBBBBB", chunks[0][1]) == (WIDTH, HEIGHT, 8, 2, 0, 0, 0), "PNG header")
    raw = zlib.decompress(chunks[1][1])  # checks Adler-32
    step = 3 * WIDTH + 1
    need(len(raw) == step * HEIGHT and all(raw[step * y] == 0 for y in range(HEIGHT)), "PNG rows")
    return [raw[step * y + 1:step * (y + 1)] for y in range(HEIGHT)]


def pixel(rows, x, y):
    x, y = min(int(x), WIDTH - 1), min(int(y), HEIGHT - 1)
    return colour_hex(rows[y][3 * x:3 * x + 3])


def raster(path, work, used):
    """The pixels of a PNG, or of a PostScript file as Ghostscript renders it."""
    if path.suffix == ".png":
        rows = read_png(path)
        if Image:
            used.add("pillow")
            image = Image.open(path)
            image.load()
            need(image.size == (WIDTH, HEIGHT) and image.convert("RGB").tobytes() == b"".join(rows),
                 "Pillow reads other pixels")
        return rows
    used.add("ghostscript")
    target = work / (path.name + ".ppm")
    subprocess.run([GS, "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=ppmraw", "-r72",
                    f"-g{WIDTH}x{HEIGHT}", f"-sOutputFile={target}", str(path)], check=True,
                   capture_output=True, timeout=60)
    data = target.read_bytes()
    header = re.match(rb"P6\n(?:#.*\n)*800 600\n255\n", data)
    need(header is not None, "Ghostscript image")
    body = data[header.end():]
    return [body[3 * WIDTH * y:3 * WIDTH * (y + 1)] for y in range(HEIGHT)]


def inked(rows, x, y, colour=None):
    """Something other than white, or `colour`, within 2 pixels of (x, y)."""
    around = {pixel(rows, x + i, y + j) for i in range(-2, 3) for j in range(-2, 3)
              if 0 <= x + i < WIDTH and 0 <= y + j < HEIGHT}
    return colour in around if colour else bool(around - {"#ffffff"})


def fit(points):
    """Model to page: one scale for both axes, anchored at the lower left."""
    xs, ys = [p[0] for p in points], [p[1] for p in points]
    spans = [(max(xs) - min(xs)) / (WIDTH - 2 * MARGIN), (max(ys) - min(ys)) / (HEIGHT - 2 * MARGIN)]
    unit = max(spans)
    return lambda p: [MARGIN + (p[0] - min(xs)) / unit, HEIGHT - MARGIN - (p[1] - min(ys)) / unit]


def same_segments(got, wanted, what):
    """Two sets of segments, whatever their order and direction."""
    need(len(got) == len(wanted), f"{what}: {len(got)} segments, wanted {len(wanted)}")
    left = list(got)
    for a, b in wanted:
        for i, (c, d) in enumerate(left):
            close = lambda p, q: math.dist(p, q) <= 0.02
            if close(a, c) and close(b, d) or close(a, d) and close(b, c):
                del left[i]
                break
        else:
            raise ValueError(f"{what}: no segment {a} {b} among {left}")


def drawing(work, spec):
    path = work / spec["file"]
    return path, read_svg(path) if path.suffix == ".svg" else read_ps(path) if path.suffix == ".ps" else None


def check_plot(spec, work, used):
    groups = {spec["color"]: spec["segments"], **spec.get("also", {})}
    place = fit([p for segments in groups.values() for s in segments for p in s])
    path, figure = drawing(work, spec)
    wanted = {c: [[place(a), place(b)] for a, b in s] for c, s in groups.items()}
    if figure:
        need(not figure["faces"] and not figure["dots"], "unexpected faces or dots")
        need({c for c, _ in figure["lines"]} == set(wanted), "colours")
        for colour, segments in wanted.items():
            same_segments([p for c, p in figure["lines"] if c == colour], segments, colour)
    if path.suffix == ".ps" and not GS:
        return
    if path.suffix != ".svg":
        rows = raster(path, work, used)
        for colour, segments in wanted.items():
            for a, b in segments:
                for t in (0.0, 0.25, 0.5, 0.75, 1.0):
                    x, y = (a[k] + t * (b[k] - a[k]) for k in (0, 1))
                    need(inked(rows, x, y, colour if path.suffix == ".png" else None), f"no ink at {x},{y}")
        need(not inked(rows, WIDTH / 2, HEIGHT / 2), "ink inside the outline")


def ramp(t):
    return colour_hex([255 * min(max(1.5 - abs(4 * t - c), 0), 1) for c in (3, 2, 1)])


def check_faces(spec, work, used):
    low, high = spec["range"]
    place = fit([p for f in spec["faces"] for p in f["points"]])
    wanted = [(ramp((f["value"] - low) / (high - low)), [place(p) for p in f["points"]]) for f in spec["faces"]]
    path, figure = drawing(work, spec)
    if figure:
        model = figure["faces"][:len(wanted)]
        need(len(figure["faces"]) == len(wanted) + 20 and not figure["lines"], "faces and colour scale")
        for (colour, points), (c, p) in zip(wanted, model):
            need(c == colour, f"face colour {c}, wanted {colour}")
            near([v for q in p for v in q], [v for q in points for v in q], 0.02, "face outline")
        legend = [t for t in figure["texts"] if t.startswith(spec["component"] + " : ")]
        need(len(legend) == 1, f"legend {figure['texts']}")
        got = [float(v) for v in re.findall(r"-?\d[\d.]*e-?\d+", legend[0])]
        near(got, spec["range"], 1e-9, "legend range")
    if path.suffix == ".ps" and not GS:
        return
    if path.suffix != ".svg":
        rows = raster(path, work, used)
        for colour, points in wanted:
            x, y = (sum(p[k] for p in points) / len(points) for k in (0, 1))
            got = pixel(rows, x, y)
            distance = sum(abs(int(got[i:i + 2], 16) - int(colour[i:i + 2], 16)) for i in (1, 3, 5))
            need(distance <= 3, f"pixel {got}, wanted {colour}")


def isometric(p):
    """View from (-1, -1, 1): x to the right and y to the left, z up."""
    return [math.cos(math.pi / 6) * (p[0] - p[1]), p[2] + 0.5 * (p[0] + p[1])]


def check_isometric(spec, work, used):
    projected = [isometric(p) for p in spec["nodes"]]
    place = fit(projected)
    figure = read_svg(work / spec["file"])
    wanted = [[place(projected[a]), place(projected[b])] for a, b in spec["edges"]]
    same_segments([p for _, p in figure["lines"]], wanted, "edges")


def check_solid(spec, work, used):
    figure = read_svg(work / spec["file"])
    cube = [[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    place = fit([isometric(p) for p in cube])
    faces = figure["faces"][:spec["faces"]]
    need(len(figure["faces"]) == spec["faces"] + 20, "faces")

    sides = {(axis, side): [place(isometric(p)) for p in cube if p[axis] == side]
             for axis in range(3) for side in (0, 1)}

    def which(points):
        hits = [name for name, corners in sides.items()
                if all(min(math.dist(p, c) for p in points) <= 0.02 for c in corners)]
        need(len(hits) == 1, f"face {points} is no face of the cube")
        return hits[0]

    order = [which(points) for _, points in faces]
    # Towards the viewer: x = 0, y = 0 and z = 1.
    need(set(order[3:]) == {(0, 0), (1, 0), (2, 1)}, f"painted order {order}")
    low, high = spec["range"]
    need(faces[order.index((2, 1))][0] == ramp((spec["top_value"] - low) / (high - low)), "top colour")


def check_arrows(spec, work, used):
    tails = [a[0] for a in spec["arrows"]]
    tips = [[a[0][0] + a[1][0], a[0][1] + a[1][1]] for a in spec["arrows"]]
    # The barbs: back a fifth of the arrow, a tenth to each side.
    barbs = []
    for (tail, v), tip in zip(spec["arrows"], tips):
        for side in (1, -1):
            barbs.append([tip[0] - 0.2 * v[0] - side * 0.1 * v[1], tip[1] - 0.2 * v[1] + side * 0.1 * v[0]])
    path, figure = drawing(work, spec)
    # Zero vectors are dots at their node; they also bound the drawing.
    zeros = spec.get("zeros", [])
    shafts = [p for _, p in figure["lines"] if len(p) == 3]
    heads = [p for _, p in figure["lines"] if len(p) == 2]
    need(len(shafts) == len(heads) == len(spec["arrows"]), f"{len(shafts)} arrows")
    need(len(figure["dots"]) == 2 * len(zeros), f"{len(figure['dots'])} dots")
    place = fit(tails + tips + barbs + zeros)
    for node in zeros:
        need(sum(math.dist(p, place(node)) <= 0.02 for _, p in figure["dots"]) == 2, f"no dot at {node}")
    for tail, tip in zip(tails, tips):
        hits = [p for p in shafts if math.dist(p[0], place(tail)) <= 0.02 and math.dist(p[1], place(tip)) <= 0.02]
        need(len(hits) == 1, f"no arrow from {tail} to {tip}: {shafts}")
    if "color" in spec:
        need({c for c, _ in figure["lines"]} == {spec["color"]}, "arrow colour")


def check_dots(spec, work, used):
    place = fit(spec["points"])
    path, figure = drawing(work, spec)
    wanted = [place(p) for p in spec["points"]]
    if figure:
        need(len(figure["dots"]) == len(wanted) and not figure["lines"], f"dots {figure}")
        near([v for _, p in figure["dots"] for v in p], [v for p in wanted for v in p], 0.02, "dots")
    if path.suffix == ".ps" and not GS:
        return
    if path.suffix != ".svg":
        rows = raster(path, work, used)
        for x, y in wanted:
            need(inked(rows, x, y), f"no dot at {x},{y}")


def check_curve(spec, work, used):
    wanted = spec["pixels"]
    path, figure = drawing(work, spec)
    if figure:
        if len(wanted) == 1:
            need(len(figure["dots"]) == 1, "single point")
            near(figure["dots"][0][1], wanted[0], 0.02, "single point")
        else:
            need(len(figure["lines"]) == 1, "one curve")
            near([v for p in figure["lines"][0][1] for v in p], [v for p in wanted for v in p], 0.02, "curve")
        need(any(t.startswith("abscisses") for t in figure["texts"]), "axis text")
    if path.suffix == ".ps" and not GS:
        return
    if path.suffix != ".svg":
        rows = raster(path, work, used)
        for a, b in zip(wanted, wanted[1:]):
            need(inked(rows, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2), "curve not drawn")


CHECKS = {"mesh": check_mesh, "names": check_names, "vectors": check_vectors, "csv": check_csv,
          "plot": check_plot, "faces": check_faces, "isometric": check_isometric, "solid": check_solid,
          "arrows": check_arrows, "dots": check_dots, "curve": check_curve}
ON_STDOUT = {"mess": check_mess, "line": check_line}


def check(spec, work, stdout, used):
    if spec["kind"] in ON_STDOUT:
        ON_STDOUT[spec["kind"]](spec, work, used, stdout)
    else:
        CHECKS[spec["kind"]](spec, work, used)
